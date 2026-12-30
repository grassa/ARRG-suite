use crate::identifiability::{DenseSymMatrix, FisherDiagnosticBuilder, IdentifiabilityReport};
use crate::meiosis_hmm::{
    compute_trd_stats, evaluate_meiosis_hmm, evaluate_selfing_hmm, MeiosisCrossSpec,
    MeiosisHmmResult, NcoParams, SelfingLineObs, TrdLocusStat,
};
use crate::model::{
    haldane_dtheta_dmorgan, haldane_theta, BiologicalScaling, HomologyMapInterval, IntervalKind,
    InversionParams, PairKaryotypeState, RecombinationModel, StructuralLandscape,
};
use anyhow::Result;
use arrg_core::{
    ClassBranchExposure, CrosswalkPafRecord, IdentifiabilityStatus, IndividualId, KnotClass,
    PedigreeEdgeRecord, PedigreeRole, RateMapRecord, RelatednessRecord,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::path::Path;

// =========================================================================
// Source 1: PAF-Lifted External Genetic Maps
// =========================================================================

/// An external genetic-map bin observation in reference physical coordinates.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExternalGeneticBin {
    pub ref_chrom: String,
    pub ref_start: u64,
    pub ref_end: u64,
    pub observed_cm: f64,
    pub se_cm: f64,
    pub is_heterokaryotypic: bool,
    pub inversion_cluster_idx: Option<usize>,
    /// Cross-specific biological multiplier η_cross (1.0 for standard outcross).
    pub cross_eta: f64,
    /// True if cross sex/inbreeding scaling differs from baseline and confounds r_0 with η.
    pub eta_is_confounded: bool,
}

/// An external genetic-map observation lifted onto homology-axis intervals.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExternalMapObservation {
    /// `(interval_idx, fraction_of_interval_covered)`
    pub interval_weights: Vec<(usize, f64)>,
    pub observed_cm: f64,
    pub var_cm: f64,
    pub is_heterokaryotypic: bool,
    pub inversion_cluster_idx: Option<usize>,
    pub cross_eta: f64,
    pub eta_is_confounded: bool,
}

/// Lifts external genetic map bins from reference coordinates onto `HomologyMapInterval`s
/// via `CrosswalkPafRecord`s, propagating PAF mapping quality (`mapq`, `identity`, secondary role)
/// into the observation variance `var_cm`.
pub fn lift_external_map_via_paf(
    bins: &[ExternalGeneticBin],
    paf_records: &[CrosswalkPafRecord],
    intervals: &[HomologyMapInterval],
) -> Vec<ExternalMapObservation> {
    let mut seg_to_iv: HashMap<String, Vec<usize>> = HashMap::new();
    for (idx, iv) in intervals.iter().enumerate() {
        if let Some(ref uid) = iv.stable_uid {
            seg_to_iv.entry(uid.to_string()).or_default().push(idx);
        }
    }

    let mut out = Vec::new();
    for bin in bins {
        if bin.ref_end <= bin.ref_start {
            continue;
        }
        let mut weights_by_iv: BTreeMap<usize, f64> = BTreeMap::new();
        let mut total_ref_cov = 0.0_f64;
        let mut weighted_qual_penalty = 0.0_f64;

        for paf in paf_records {
            if paf.tname != bin.ref_chrom || paf.tend <= paf.tstart || paf.qend <= paf.qstart {
                continue;
            }
            let ov_start = bin.ref_start.max(paf.tstart);
            let ov_end = bin.ref_end.min(paf.tend);
            if ov_end <= ov_start {
                continue;
            }
            let ov_len = (ov_end - ov_start) as f64;
            let t_span = (paf.tend - paf.tstart) as f64;
            let q_span = (paf.qend - paf.qstart) as f64;

            // Project reference overlap onto segment-local query span
            let frac_lo = (ov_start - paf.tstart) as f64 / t_span;
            let frac_hi = (ov_end - paf.tstart) as f64 / t_span;
            let (q_lo, q_hi) = if paf.strand == '-' {
                (
                    paf.qend as f64 - frac_hi * q_span,
                    paf.qend as f64 - frac_lo * q_span,
                )
            } else {
                (
                    paf.qstart as f64 + frac_lo * q_span,
                    paf.qstart as f64 + frac_hi * q_span,
                )
            };

            let mapq_prob = (1.0 - 10.0_f64.powf(-(paf.mapq as f64).max(1.0) / 10.0)).clamp(0.05, 1.0);
            let role_weight = if paf.alignment_role == 'S' { 0.5 } else { 1.0 };
            let qual_weight = paf.identity.clamp(0.2, 1.0) * mapq_prob * role_weight;

            if let Some(iv_indices) = seg_to_iv.get(paf.qname.as_str()) {
                for &iv_idx in iv_indices {
                    let iv = &intervals[iv_idx];
                    let iv_len = iv.homology_len_bp();
                    if iv_len <= 0.0 {
                        continue;
                    }
                    // Map segment-local coordinates onto homology interval
                    let h_lo = iv.left + q_lo.clamp(0.0, iv_len);
                    let h_hi = iv.left + q_hi.clamp(0.0, iv_len);
                    if h_hi > h_lo {
                        let frac = ((h_hi - h_lo) / iv_len).clamp(0.0, 1.0);
                        *weights_by_iv.entry(iv_idx).or_insert(0.0) += frac;
                        total_ref_cov += ov_len;
                        weighted_qual_penalty += ov_len / qual_weight;
                    }
                }
            }
        }

        if weights_by_iv.is_empty() || total_ref_cov <= 0.0 {
            continue;
        }
        let bin_len = (bin.ref_end - bin.ref_start) as f64;
        let coverage_frac = (total_ref_cov / bin_len).clamp(0.1, 1.0);
        let avg_penalty = (weighted_qual_penalty / total_ref_cov).max(1.0);
        let base_var = bin.se_cm.max(1e-4).powi(2);
        let var_cm = base_var * avg_penalty / coverage_frac;

        let interval_weights: Vec<(usize, f64)> = weights_by_iv
            .into_iter()
            .map(|(k, v)| (k, v.min(1.0)))
            .collect();

        out.push(ExternalMapObservation {
            interval_weights,
            observed_cm: bin.observed_cm.max(0.0),
            var_cm,
            is_heterokaryotypic: bin.is_heterokaryotypic,
            inversion_cluster_idx: bin.inversion_cluster_idx,
            cross_eta: bin.cross_eta.max(1e-6),
            eta_is_confounded: bin.eta_is_confounded,
        });
    }
    out
}

// =========================================================================
// Source 2: Class-Stratified ARG Exposure (with Relative Exclusion H_{-fam(i)})
// =========================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ArgClassKind {
    Homokaryotype,
    Heterokaryotype { cluster_idx: usize },
    HemizygousPav,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ArgExposureObservation {
    pub interval_idx: usize,
    pub class_kind: ArgClassKind,
    pub expected_n_rec: f64,
    pub expected_branch_len: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HaplotypeClassExposure {
    pub individual_id: IndividualId,
    pub exposure: ClassBranchExposure,
    pub class_kind: ArgClassKind,
}

/// Identifies 1st- and 2nd-degree relatives `fam(i)` around `focal_individuals` from
/// `PedigreeEdgeRecord` (<= 2 hops) and `RelatednessRecord` (`kinship_phi >= 0.125`),
/// excluding them from ARG exposure aggregation so Source 5 pedigree data is never
/// double-counted inside Source 2.
pub fn filter_exposures_excluding_relatives(
    focal_individuals: &[IndividualId],
    raw_exposures: &[HaplotypeClassExposure],
    pedigree_edges: &[PedigreeEdgeRecord],
    relatedness: &[RelatednessRecord],
) -> Vec<ArgExposureObservation> {
    let mut adj: HashMap<&IndividualId, Vec<&IndividualId>> = HashMap::new();
    for e in pedigree_edges {
        if matches!(
            e.role,
            PedigreeRole::Maternal
                | PedigreeRole::Paternal
                | PedigreeRole::SelfParent
                | PedigreeRole::ClonalRamet
        ) {
            adj.entry(&e.offspring_id).or_default().push(&e.parent_id);
            adj.entry(&e.parent_id).or_default().push(&e.offspring_id);
        }
    }

    let mut excluded: HashSet<&IndividualId> = HashSet::new();
    let mut queue: VecDeque<(&IndividualId, u8)> = VecDeque::new();
    for f in focal_individuals {
        excluded.insert(f);
        queue.push_back((f, 0));
    }
    while let Some((curr, dist)) = queue.pop_front() {
        if dist >= 2 {
            continue;
        }
        if let Some(nbrs) = adj.get(curr) {
            for &nbr in nbrs {
                if excluded.insert(nbr) {
                    queue.push_back((nbr, dist + 1));
                }
            }
        }
    }

    // Also exclude any pair with kinship_phi >= 0.125 (2nd-degree or closer) to a focal individual
    let focal_set: HashSet<&IndividualId> = focal_individuals.iter().collect();
    for r in relatedness {
        if r.kinship_phi >= 0.125 {
            if focal_set.contains(&r.ind_a) {
                excluded.insert(&r.ind_b);
            }
            if focal_set.contains(&r.ind_b) {
                excluded.insert(&r.ind_a);
            }
        }
    }

    let mut agg: BTreeMap<(usize, u8, usize), (ArgClassKind, f64, f64)> = BTreeMap::new();
    for item in raw_exposures {
        if excluded.contains(&item.individual_id) {
            continue;
        }
        let (tag, cid) = match item.class_kind {
            ArgClassKind::Homokaryotype => (0u8, 0usize),
            ArgClassKind::Heterokaryotype { cluster_idx } => (1u8, cluster_idx),
            ArgClassKind::HemizygousPav => (2u8, 0usize),
        };
        let entry = agg
            .entry((item.exposure.interval_idx, tag, cid))
            .or_insert((item.class_kind, 0.0, 0.0));
        entry.1 += item.exposure.expected_n_rec.max(0.0);
        entry.2 += item.exposure.expected_branch_len.max(0.0);
    }

    agg.into_iter()
        .filter(|(_, (_, _, len))| *len > 0.0)
        .map(|((interval_idx, _, _), (class_kind, n_rec, branch_len))| ArgExposureObservation {
            interval_idx,
            class_kind,
            expected_n_rec: n_rec,
            expected_branch_len: branch_len,
        })
        .collect()
}

/// Converts pre-filtered `arrg_core::ClassBranchExposure` records directly into `ArgExposureObservation`s.
pub fn exposures_from_class_branch(
    exposures: &[ClassBranchExposure],
    class_id_to_kind: &HashMap<usize, ArgClassKind>,
) -> Vec<ArgExposureObservation> {
    exposures
        .iter()
        .filter(|e| e.expected_branch_len > 0.0)
        .map(|e| {
            let class_kind = class_id_to_kind
                .get(&e.class_id)
                .copied()
                .unwrap_or(ArgClassKind::Homokaryotype);
            ArgExposureObservation {
                interval_idx: e.interval_idx,
                class_kind,
                expected_n_rec: e.expected_n_rec.max(0.0),
                expected_branch_len: e.expected_branch_len,
            }
        })
        .collect()
}

// =========================================================================
// Source 3: Admixture LAI Switch Expectations
// =========================================================================

/// Expected admixture ancestry switch observation on an interval:
///   E[switches] = n_haplotypes * 2 * m_adm * (1 - m_adm) * t_adm * ν_adm * η * κ * ΔM_{0,t}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdmixtureSwitchObservation {
    pub interval_idx: usize,
    pub class_kind: ArgClassKind,
    pub observed_switches: f64,
    pub n_haplotypes: f64,
    pub m_adm: f64,
    pub t_adm: f64,
}

impl AdmixtureSwitchObservation {
    pub fn pulse_coefficient(&self) -> f64 {
        let m = self.m_adm.clamp(0.0, 1.0);
        self.n_haplotypes.max(0.0) * 2.0 * m * (1.0 - m) * self.t_adm.max(0.0)
    }
}

// =========================================================================
// Source 4: Hierarchical Gaussian + Fused-Difference Genomic Covariate Prior
// =========================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CovariatePriorConfig {
    /// Baseline log(r_0 in cM/Mb) intercept.
    pub intercept_log_r0_cm_mb: f64,
    pub beta_gene_density: f64,
    pub beta_telomere_prox: f64,
    pub beta_centromere_prox: f64,
    pub beta_methylation: f64,
    pub beta_repeat_risk: f64,
    pub knot_offsets: HashMap<KnotClass, f64>,
    pub prior_sd_colinear: f64,
    pub prior_sd_dark_span: f64,
    /// Fused-difference precision on adjacent `(log r_{0,t} - log r_{0,t-1})^2`.
    pub fused_diff_precision: f64,
}

impl Default for CovariatePriorConfig {
    fn default() -> Self {
        let mut knot_offsets = HashMap::new();
        knot_offsets.insert(KnotClass::CentromereSat, -2.5);
        knot_offsets.insert(KnotClass::Telomere, 0.7);
        knot_offsets.insert(KnotClass::RDna, -1.5);
        knot_offsets.insert(KnotClass::LtrTe, -0.8);
        knot_offsets.insert(KnotClass::DnaTe, -0.6);
        knot_offsets.insert(KnotClass::SegDup, -0.5);
        knot_offsets.insert(KnotClass::Unclassified, -0.2);

        Self {
            intercept_log_r0_cm_mb: 0.5, // ~1.65 cM/Mb
            beta_gene_density: 0.6,
            beta_telomere_prox: 0.8,
            beta_centromere_prox: -2.0,
            beta_methylation: -0.4,
            beta_repeat_risk: -0.4,
            knot_offsets,
            prior_sd_colinear: 1.5,
            prior_sd_dark_span: 2.5,
            fused_diff_precision: 2.0,
        }
    }
}

impl CovariatePriorConfig {
    /// Prior mean for `log(r_0 in cM/Mb)` on interval `iv`.
    pub fn prior_mean_log_r0(&self, iv: &HomologyMapInterval) -> f64 {
        let cov = &iv.covariates;
        let knot_term = cov
            .knot_class
            .and_then(|kc| self.knot_offsets.get(&kc).copied())
            .unwrap_or(0.0);
        self.intercept_log_r0_cm_mb
            + self.beta_gene_density * cov.gene_density
            + self.beta_telomere_prox * cov.telomere_proximity
            + self.beta_centromere_prox * cov.centromere_proximity
            + self.beta_methylation * cov.methylation
            + self.beta_repeat_risk * cov.repeat_risk
            + knot_term
    }

    /// Prior mean for `log(ΔM_{0,t})` on interval `iv`.
    pub fn prior_mean_log_dm0(&self, iv: &HomologyMapInterval) -> f64 {
        let mu_r = self.prior_mean_log_r0(iv);
        let bp = match iv.kind {
            IntervalKind::DarkSpan => iv.homology_len_bp().max(1_000.0).min(10_000.0),
            _ => iv.rate_denominator_bp(),
        };
        mu_r + (bp / 1e8).ln()
    }

    pub fn prior_precision_dm0(&self, iv: &HomologyMapInterval) -> f64 {
        let sd = match iv.kind {
            IntervalKind::DarkSpan => self.prior_sd_dark_span.max(1e-3),
            _ => self.prior_sd_colinear.max(1e-3),
        };
        1.0 / (sd * sd)
    }

    /// Fused-difference weight between interval `t - 1` and `t`.
    /// Attenuated across `DARK_SPAN` or `CentromereSat` boundaries so sharp structural suppression
    /// does not bleed into flanking euchromatin.
    pub fn fused_edge_weight(&self, prev: &HomologyMapInterval, curr: &HomologyMapInterval) -> f64 {
        if prev.kind == IntervalKind::DarkSpan
            || curr.kind == IntervalKind::DarkSpan
            || matches!(prev.covariates.knot_class, Some(KnotClass::CentromereSat))
            || matches!(curr.covariates.knot_class, Some(KnotClass::CentromereSat))
        {
            0.05 * self.fused_diff_precision
        } else {
            self.fused_diff_precision
        }
    }
}

// =========================================================================
// Source 5 & Joint Solver Configuration / Results
// =========================================================================

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct PedigreeSource5Input {
    pub crosses: Vec<MeiosisCrossSpec>,
    pub selfing_lines: Vec<SelfingLineObs>,
    pub nco_params: NcoParams,
    /// Optional reference meiotic class whose `η = 1.0` defines the absolute Morgan baseline `r_0`.
    pub reference_meiotic_class: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JointSolverConfig {
    pub max_iters: usize,
    pub grad_tol: f64,
    pub estimate_eta: bool,
    pub estimate_ne_scale: bool,
    pub estimate_adm_scale: bool,
    pub estimate_inversions: bool,
    /// Initial `4 * N_e` multiplier for Source 2 ARG exposure.
    pub init_ne_scale: f64,
    /// Initial admixture time/scale multiplier `ν_adm` for Source 3 (1.0 if `m_adm, t_adm` exact).
    pub init_adm_scale: f64,
    /// Weak ridge on log nuisance scales (`log η`, `log ν_Ne`, `log ν_adm`) & inversion params
    /// purely for numerical stability when unanchored (not included in identifiability Fisher).
    pub nuisance_ridge: f64,
}

impl Default for JointSolverConfig {
    fn default() -> Self {
        Self {
            max_iters: 120,
            grad_tol: 1e-6,
            estimate_eta: false,
            estimate_ne_scale: true,
            estimate_adm_scale: true,
            estimate_inversions: true,
            init_ne_scale: 1.0,
            init_adm_scale: 1.0,
            nuisance_ridge: 1e-4,
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SourceLogLikelihoods {
    pub source1_external_map: f64,
    pub source2_arg_exposure: f64,
    pub source3_admixture_lai: f64,
    pub source4_covariate_prior: f64,
    pub source5_pedigree_hmm: f64,
    pub total_log_posterior: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InversionPosterior {
    pub bp_cluster_id: String,
    pub params: InversionParams,
    pub unconstrained_sd: [f64; 4],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RmapSolution {
    pub model: RecombinationModel,
    pub rate_map_records: Vec<RateMapRecord>,
    pub identifiability: IdentifiabilityReport,
    pub trd_stats: Vec<TrdLocusStat>,
    pub source_log_likelihoods: SourceLogLikelihoods,
    pub estimated_eta: f64,
    pub estimated_ne_scale: f64,
    pub estimated_adm_scale: f64,
    pub r0_log_sd: Vec<f64>,
    pub inversion_posteriors: Vec<InversionPosterior>,
    pub converged: bool,
    pub iterations: usize,
}

pub struct JointRmapInput<'a> {
    pub intervals: &'a [HomologyMapInterval],
    pub landscape: &'a StructuralLandscape,
    pub scaling: &'a BiologicalScaling,
    pub source1_maps: &'a [ExternalMapObservation],
    pub source2_exposures: &'a [ArgExposureObservation],
    pub source3_admixture: &'a [AdmixtureSwitchObservation],
    pub source4_prior: &'a CovariatePriorConfig,
    pub source5_pedigrees: &'a PedigreeSource5Input,
    pub config: &'a JointSolverConfig,
}

/// Evaluates the joint negative log-posterior and its gradient at parameter vector `z`.
struct EvalOutput {
    neg_log_post: f64,
    grad: Vec<f64>,
    ll: SourceLogLikelihoods,
    meiosis_results: Vec<MeiosisHmmResult>,
}

struct ParamLayout {
    n_iv: usize,
    n_clusters: usize,
    eta_off: Option<usize>,
    ne_off: Option<usize>,
    adm_off: Option<usize>,
    inv_off: Option<usize>,
    dim: usize,
}

impl ParamLayout {
    fn new(input: &JointRmapInput<'_>) -> Self {
        let n_iv = input.intervals.len();
        let n_clusters = input.landscape.inversions.len();
        let mut cur = n_iv;
        let eta_off = if input.config.estimate_eta {
            let p = cur;
            cur += 1;
            Some(p)
        } else {
            None
        };
        let ne_off = if input.config.estimate_ne_scale && !input.source2_exposures.is_empty() {
            let p = cur;
            cur += 1;
            Some(p)
        } else {
            None
        };
        let adm_off = if input.config.estimate_adm_scale && !input.source3_admixture.is_empty() {
            let p = cur;
            cur += 1;
            Some(p)
        } else {
            None
        };
        let inv_off = if input.config.estimate_inversions && n_clusters > 0 {
            let p = cur;
            cur += 4 * n_clusters;
            Some(p)
        } else {
            None
        };
        Self {
            n_iv,
            n_clusters,
            eta_off,
            ne_off,
            adm_off,
            inv_off,
            dim: cur,
        }
    }

    fn unpack_model(
        &self,
        z: &[f64],
        base_intervals: &[HomologyMapInterval],
        base_landscape: &StructuralLandscape,
        base_scaling: &BiologicalScaling,
        init_ne: f64,
        init_adm: f64,
    ) -> (RecombinationModel, f64, f64) {
        let mut intervals = base_intervals.to_vec();
        for (t, iv) in intervals.iter_mut().enumerate() {
            iv.delta_m0 = z[t].clamp(-22.0, 4.0).exp();
        }
        let mut scaling = base_scaling.clone();
        if let Some(idx) = self.eta_off {
            scaling.eta_global = z[idx].clamp(-8.0, 8.0).exp();
        }
        let ne_scale = self
            .ne_off
            .map(|idx| z[idx].clamp(-12.0, 20.0).exp())
            .unwrap_or(init_ne);
        let adm_scale = self
            .adm_off
            .map(|idx| z[idx].clamp(-12.0, 20.0).exp())
            .unwrap_or(init_adm);

        let mut landscape = base_landscape.clone();
        if let Some(base) = self.inv_off {
            for (c, inv) in landscape.inversions.iter_mut().enumerate() {
                let off = base + 4 * c;
                inv.params = InversionParams::from_unconstrained(&[
                    z[off],
                    z[off + 1],
                    z[off + 2],
                    z[off + 3],
                ]);
            }
        }
        (
            RecombinationModel::new(intervals, landscape, scaling),
            ne_scale,
            adm_scale,
        )
    }
}

fn kappa_for_arg_class(
    model: &RecombinationModel,
    interval_idx: usize,
    class_kind: ArgClassKind,
) -> f64 {
    match class_kind {
        ArgClassKind::Homokaryotype => 1.0,
        ArgClassKind::HemizygousPav => 0.0,
        ArgClassKind::Heterokaryotype { cluster_idx } => model.interval_kappa(
            interval_idx,
            &PairKaryotypeState::InversionHet { cluster_idx },
        ),
    }
}

fn eval_neg_log_post_only(
    input: &JointRmapInput<'_>,
    layout: &ParamLayout,
    z: &[f64],
    eval_hmm: bool,
) -> (f64, SourceLogLikelihoods, Vec<MeiosisHmmResult>) {
    let (model, ne_scale, adm_scale) = layout.unpack_model(
        z,
        input.intervals,
        input.landscape,
        input.scaling,
        input.config.init_ne_scale,
        input.config.init_adm_scale,
    );

    let mut ll1 = 0.0;
    for obs in input.source1_maps {
        let mut pred_cm = 0.0;
        for &(iv_idx, wt) in &obs.interval_weights {
            let kappa = if obs.is_heterokaryotypic {
                if let Some(cidx) = obs.inversion_cluster_idx {
                    model.interval_kappa(iv_idx, &PairKaryotypeState::InversionHet { cluster_idx: cidx })
                } else {
                    1.0
                }
            } else {
                1.0
            };
            let eta_eff = if obs.eta_is_confounded {
                obs.cross_eta * model.scaling.eta_global
            } else {
                obs.cross_eta
            };
            pred_cm += 100.0 * wt * eta_eff * kappa * model.intervals[iv_idx].delta_m0;
        }
        let diff = pred_cm - obs.observed_cm;
        ll1 -= 0.5 * (diff * diff) / obs.var_cm.max(1e-12);
    }

    let mut ll2 = 0.0;
    for obs in input.source2_exposures {
        let kappa = kappa_for_arg_class(&model, obs.interval_idx, obs.class_kind);
        if kappa <= 0.0 {
            continue;
        }
        let lam = (ne_scale
            * model.scaling.eta_global
            * kappa
            * model.intervals[obs.interval_idx].delta_m0
            * obs.expected_branch_len)
            .max(1e-18);
        ll2 += obs.expected_n_rec * lam.ln() - lam;
    }

    let mut ll3 = 0.0;
    for obs in input.source3_admixture {
        let kappa = kappa_for_arg_class(&model, obs.interval_idx, obs.class_kind);
        let coef = obs.pulse_coefficient();
        if kappa <= 0.0 || coef <= 0.0 {
            continue;
        }
        let mu = (adm_scale
            * coef
            * model.scaling.eta_global
            * kappa
            * model.intervals[obs.interval_idx].delta_m0)
            .max(1e-18);
        ll3 += obs.observed_switches * mu.ln() - mu;
    }

    let mut ll4 = 0.0;
    let prior = input.source4_prior;
    let mut log_r0_prev = 0.0;
    for (t, iv) in model.intervals.iter().enumerate() {
        let log_dm = z[t];
        let mu_dm = prior.prior_mean_log_dm0(iv);
        let prec = prior.prior_precision_dm0(iv);
        ll4 -= 0.5 * prec * (log_dm - mu_dm).powi(2);

        let log_r0 = log_dm - (iv.rate_denominator_bp() / 1e8).ln();
        if t > 0 {
            let w_fuse = prior.fused_edge_weight(&model.intervals[t - 1], iv);
            ll4 -= 0.5 * w_fuse * (log_r0 - log_r0_prev).powi(2);
        }
        log_r0_prev = log_r0;
    }

    // Mild stabilizing priors on nuisance scalars and unconstrained inversion params
    let mut reg_penalty = 0.0;
    let nr = input.config.nuisance_ridge;
    if let Some(idx) = layout.eta_off {
        reg_penalty += 0.5 * nr * z[idx].powi(2);
    }
    if let Some(idx) = layout.ne_off {
        reg_penalty += 0.5 * nr * (z[idx] - input.config.init_ne_scale.max(1e-9).ln()).powi(2);
    }
    if let Some(idx) = layout.adm_off {
        reg_penalty += 0.5 * nr * (z[idx] - input.config.init_adm_scale.max(1e-9).ln()).powi(2);
    }
    if let Some(base) = layout.inv_off {
        for c in 0..layout.n_clusters {
            let u0 = input.landscape.inversions[c].params.to_unconstrained();
            for k in 0..4 {
                reg_penalty += 0.5 * 1e-3 * (z[base + 4 * c + k] - u0[k]).powi(2);
            }
        }
    }

    let mut ll5 = 0.0;
    let mut meiosis_results = Vec::new();
    if eval_hmm {
        meiosis_results.reserve(input.source5_pedigrees.crosses.len());
        for cross in &input.source5_pedigrees.crosses {
            let res = evaluate_meiosis_hmm(&model, cross, &input.source5_pedigrees.nco_params);
            ll5 += res.log_likelihood;
            meiosis_results.push(res);
        }
        for line in &input.source5_pedigrees.selfing_lines {
            let res = evaluate_selfing_hmm(&model, line);
            ll5 += res.log_likelihood;
        }
    }

    let total = ll1 + ll2 + ll3 + ll4 + ll5 - reg_penalty;
    let breakdown = SourceLogLikelihoods {
        source1_external_map: ll1,
        source2_arg_exposure: ll2,
        source3_admixture_lai: ll3,
        source4_covariate_prior: ll4,
        source5_pedigree_hmm: ll5,
        total_log_posterior: total,
    };
    (-total, breakdown, meiosis_results)
}

fn eval_objective_and_grad(
    input: &JointRmapInput<'_>,
    layout: &ParamLayout,
    z: &[f64],
) -> EvalOutput {
    let (model, ne_scale, adm_scale) = layout.unpack_model(
        z,
        input.intervals,
        input.landscape,
        input.scaling,
        input.config.init_ne_scale,
        input.config.init_adm_scale,
    );

    let mut grad = vec![0.0_f64; layout.dim];

    // Source 1
    let mut ll1 = 0.0;
    for obs in input.source1_maps {
        let mut pred_cm = 0.0;
        let mut terms = Vec::with_capacity(obs.interval_weights.len());
        for &(iv_idx, wt) in &obs.interval_weights {
            let kappa = if obs.is_heterokaryotypic {
                if let Some(cidx) = obs.inversion_cluster_idx {
                    model.interval_kappa(iv_idx, &PairKaryotypeState::InversionHet { cluster_idx: cidx })
                } else {
                    1.0
                }
            } else {
                1.0
            };
            let eta_eff = if obs.eta_is_confounded {
                obs.cross_eta * model.scaling.eta_global
            } else {
                obs.cross_eta
            };
            let term = 100.0 * wt * eta_eff * kappa * model.intervals[iv_idx].delta_m0;
            pred_cm += term;
            terms.push((iv_idx, term));
        }
        let diff = pred_cm - obs.observed_cm;
        let inv_var = 1.0 / obs.var_cm.max(1e-12);
        ll1 -= 0.5 * diff * diff * inv_var;
        let d_nll_d_pred = diff * inv_var;
        for &(iv_idx, term) in &terms {
            grad[iv_idx] += d_nll_d_pred * term;
        }
        if obs.eta_is_confounded {
            if let Some(eta_idx) = layout.eta_off {
                grad[eta_idx] += d_nll_d_pred * pred_cm;
            }
        }
    }

    // Source 2
    let mut ll2 = 0.0;
    for obs in input.source2_exposures {
        let kappa = kappa_for_arg_class(&model, obs.interval_idx, obs.class_kind);
        if kappa <= 0.0 {
            continue;
        }
        let lam = (ne_scale
            * model.scaling.eta_global
            * kappa
            * model.intervals[obs.interval_idx].delta_m0
            * obs.expected_branch_len)
            .max(1e-18);
        ll2 += obs.expected_n_rec * lam.ln() - lam;
        let d_nll_d_log_lam = lam - obs.expected_n_rec;
        grad[obs.interval_idx] += d_nll_d_log_lam;
        if let Some(eta_idx) = layout.eta_off {
            grad[eta_idx] += d_nll_d_log_lam;
        }
        if let Some(ne_idx) = layout.ne_off {
            grad[ne_idx] += d_nll_d_log_lam;
        }
    }

    // Source 3
    let mut ll3 = 0.0;
    for obs in input.source3_admixture {
        let kappa = kappa_for_arg_class(&model, obs.interval_idx, obs.class_kind);
        let coef = obs.pulse_coefficient();
        if kappa <= 0.0 || coef <= 0.0 {
            continue;
        }
        let mu = (adm_scale
            * coef
            * model.scaling.eta_global
            * kappa
            * model.intervals[obs.interval_idx].delta_m0)
            .max(1e-18);
        ll3 += obs.observed_switches * mu.ln() - mu;
        let d_nll_d_log_mu = mu - obs.observed_switches;
        grad[obs.interval_idx] += d_nll_d_log_mu;
        if let Some(eta_idx) = layout.eta_off {
            grad[eta_idx] += d_nll_d_log_mu;
        }
        if let Some(adm_idx) = layout.adm_off {
            grad[adm_idx] += d_nll_d_log_mu;
        }
    }

    // Source 4
    let mut ll4 = 0.0;
    let prior = input.source4_prior;
    let mut log_r0_prev = 0.0;
    for (t, iv) in model.intervals.iter().enumerate() {
        let log_dm = z[t];
        let mu_dm = prior.prior_mean_log_dm0(iv);
        let prec = prior.prior_precision_dm0(iv);
        let diff = log_dm - mu_dm;
        ll4 -= 0.5 * prec * diff * diff;
        grad[t] += prec * diff;

        let log_r0 = log_dm - (iv.rate_denominator_bp() / 1e8).ln();
        if t > 0 {
            let w_fuse = prior.fused_edge_weight(&model.intervals[t - 1], iv);
            let rdiff = log_r0 - log_r0_prev;
            ll4 -= 0.5 * w_fuse * rdiff * rdiff;
            grad[t] += w_fuse * rdiff;
            grad[t - 1] -= w_fuse * rdiff;
        }
        log_r0_prev = log_r0;
    }

    // Stabilizing ridge
    let mut reg_penalty = 0.0;
    let nr = input.config.nuisance_ridge;
    if let Some(idx) = layout.eta_off {
        reg_penalty += 0.5 * nr * z[idx].powi(2);
        grad[idx] += nr * z[idx];
    }
    if let Some(idx) = layout.ne_off {
        let d = z[idx] - input.config.init_ne_scale.max(1e-9).ln();
        reg_penalty += 0.5 * nr * d * d;
        grad[idx] += nr * d;
    }
    if let Some(idx) = layout.adm_off {
        let d = z[idx] - input.config.init_adm_scale.max(1e-9).ln();
        reg_penalty += 0.5 * nr * d * d;
        grad[idx] += nr * d;
    }

    // Source 5 (exact Baum gradients)
    let mut ll5 = 0.0;
    let mut meiosis_results = Vec::with_capacity(input.source5_pedigrees.crosses.len());
    for cross in &input.source5_pedigrees.crosses {
        let res = evaluate_meiosis_hmm(&model, cross, &input.source5_pedigrees.nco_params);
        ll5 += res.log_likelihood;
        for (t, &g) in res.grad_log_dm0.iter().enumerate() {
            grad[t] -= g;
        }
        if let Some(eta_idx) = layout.eta_off {
            let is_ref = input
                .source5_pedigrees
                .reference_meiotic_class
                .as_deref()
                .is_some()
                && cross.meiotic_class.as_deref()
                    == input.source5_pedigrees.reference_meiotic_class.as_deref();
            if !is_ref {
                grad[eta_idx] -= res.grad_log_eta;
            }
        }
        meiosis_results.push(res);
    }
    for line in &input.source5_pedigrees.selfing_lines {
        let res = evaluate_selfing_hmm(&model, line);
        ll5 += res.log_likelihood;
        for (t, &g) in res.grad_log_dm0.iter().enumerate() {
            grad[t] -= g;
        }
        if let Some(eta_idx) = layout.eta_off {
            grad[eta_idx] -= res.grad_log_eta;
        }
    }

    // Inversion parameters: central differences on the exact negative log-posterior
    // (small dimension 4 * n_clusters).
    if let Some(base) = layout.inv_off {
        let has_het_hmm = input
            .source5_pedigrees
            .crosses
            .iter()
            .any(|c| !matches!(c.parent_karyotype, PairKaryotypeState::Colinear))
            || input
                .source5_pedigrees
                .selfing_lines
                .iter()
                .any(|l| !matches!(l.karyotype, PairKaryotypeState::Colinear));

        let mut z_work = z.to_vec();
        let eps = 1e-5;
        for c in 0..layout.n_clusters {
            let u0 = input.landscape.inversions[c].params.to_unconstrained();
            for k in 0..4 {
                let idx = base + 4 * c + k;
                reg_penalty += 0.5 * 1e-3 * (z[idx] - u0[k]).powi(2);

                let orig = z_work[idx];
                z_work[idx] = orig + eps;
                let (f_hi, _, _) = eval_neg_log_post_only(input, layout, &z_work, has_het_hmm);
                z_work[idx] = orig - eps;
                let (f_lo, _, _) = eval_neg_log_post_only(input, layout, &z_work, has_het_hmm);
                z_work[idx] = orig;
                grad[idx] = (f_hi - f_lo) / (2.0 * eps);
            }
        }
    }

    let total = ll1 + ll2 + ll3 + ll4 + ll5 - reg_penalty;
    EvalOutput {
        neg_log_post: -total,
        grad,
        ll: SourceLogLikelihoods {
            source1_external_map: ll1,
            source2_arg_exposure: ll2,
            source3_admixture_lai: ll3,
            source4_covariate_prior: ll4,
            source5_pedigree_hmm: ll5,
            total_log_posterior: total,
        },
        meiosis_results,
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

/// Builds the 5-source data-only Fisher Information diagnostic matrix and runs Schur-complement
/// identifiability analysis at the MAP solution.
fn build_identifiability_report(
    input: &JointRmapInput<'_>,
    model: &RecombinationModel,
    ne_scale: f64,
    adm_scale: f64,
    meiosis_results: &[MeiosisHmmResult],
) -> IdentifiabilityReport {
    let n_iv = model.intervals.len();
    let n_clusters = model.landscape.inversions.len();
    let interval_ids: Vec<String> = model.intervals.iter().map(|iv| iv.interval_id.clone()).collect();
    let interval_cluster: Vec<Option<usize>> = model
        .intervals
        .iter()
        .map(|iv| {
            model
                .landscape
                .interval_inversion_indices(iv.left, iv.right)
                .into_iter()
                .next()
        })
        .collect();

    let mut fb = FisherDiagnosticBuilder::new(interval_ids, interval_cluster.clone(), n_clusters);
    let dim = fb.dim();

    for (t, iv) in model.intervals.iter().enumerate() {
        fb.prior_diag[t] = input.source4_prior.prior_precision_dm0(iv);
    }

    // Source 1 Fisher
    for obs in input.source1_maps {
        let mut j = vec![0.0; dim];
        let mut total_cm = 0.0;
        let inv_sd = 1.0 / obs.var_cm.max(1e-12).sqrt();
        for &(iv_idx, wt) in &obs.interval_weights {
            let kappa = if obs.is_heterokaryotypic {
                if let Some(cidx) = obs.inversion_cluster_idx {
                    model.interval_kappa(iv_idx, &PairKaryotypeState::InversionHet { cluster_idx: cidx })
                } else {
                    1.0
                }
            } else {
                1.0
            };
            let eta_eff = if obs.eta_is_confounded {
                obs.cross_eta * model.scaling.eta_global
            } else {
                obs.cross_eta
            };
            let term = 100.0 * wt * eta_eff * kappa * model.intervals[iv_idx].delta_m0;
            total_cm += term;
            j[iv_idx] += term * inv_sd;
            if obs.is_heterokaryotypic {
                if let Some(cidx) = obs.inversion_cluster_idx {
                    j[fb.idx_cluster(cidx)] += term * inv_sd;
                    fb.kappa_het_info[iv_idx] += (term * inv_sd).powi(2);
                }
            } else if interval_cluster[iv_idx].is_some() {
                fb.kappa_hom_info[iv_idx] += (term * inv_sd).powi(2);
            }
        }
        if obs.eta_is_confounded {
            j[fb.idx_eta()] = total_cm * inv_sd;
        }
        fb.f_s1.add_rank1(1.0, &j);
    }

    // Source 2 Fisher (Poisson exposure, confounded with ν_Ne)
    for obs in input.source2_exposures {
        let kappa = kappa_for_arg_class(model, obs.interval_idx, obs.class_kind);
        if kappa <= 0.0 {
            continue;
        }
        let lam = (ne_scale
            * model.scaling.eta_global
            * kappa
            * model.intervals[obs.interval_idx].delta_m0
            * obs.expected_branch_len)
            .max(0.0);
        let info = lam.max(obs.expected_n_rec);
        if info <= 0.0 {
            continue;
        }
        let mut j = vec![0.0; dim];
        j[obs.interval_idx] = 1.0;
        j[fb.idx_ne()] = 1.0;
        match obs.class_kind {
            ArgClassKind::Heterokaryotype { cluster_idx } => {
                j[fb.idx_cluster(cluster_idx)] = 1.0;
                fb.kappa_het_info[obs.interval_idx] += info;
            }
            ArgClassKind::Homokaryotype => {
                if interval_cluster[obs.interval_idx].is_some() {
                    fb.kappa_hom_info[obs.interval_idx] += info;
                }
            }
            ArgClassKind::HemizygousPav => {}
        }
        fb.f_s2.add_rank1(info, &j);
    }

    // Source 3 Fisher (Poisson admixture switches, confounded with ν_adm)
    for obs in input.source3_admixture {
        let kappa = kappa_for_arg_class(model, obs.interval_idx, obs.class_kind);
        let coef = obs.pulse_coefficient();
        if kappa <= 0.0 || coef <= 0.0 {
            continue;
        }
        let mu = (adm_scale
            * coef
            * model.scaling.eta_global
            * kappa
            * model.intervals[obs.interval_idx].delta_m0)
            .max(0.0);
        let info = mu.max(obs.observed_switches);
        if info <= 0.0 {
            continue;
        }
        let mut j = vec![0.0; dim];
        j[obs.interval_idx] = 1.0;
        j[fb.idx_adm()] = 1.0;
        match obs.class_kind {
            ArgClassKind::Heterokaryotype { cluster_idx } => {
                j[fb.idx_cluster(cluster_idx)] = 1.0;
                fb.kappa_het_info[obs.interval_idx] += info;
            }
            ArgClassKind::Homokaryotype => {
                if interval_cluster[obs.interval_idx].is_some() {
                    fb.kappa_hom_info[obs.interval_idx] += info;
                }
            }
            ArgClassKind::HemizygousPav => {}
        }
        fb.f_s3.add_rank1(info, &j);
    }

    // Source 5 Fisher: step-level expected Bernoulli/binomial Fisher information
    // weighted by posterior certainty (so missing/uninformative markers contribute 0,
    // while informative markers flanking or inside an interval anchor absolute Morgans directly).
    for (c_idx, cross) in input.source5_pedigrees.crosses.iter().enumerate() {
        let m = cross.observations.len();
        if m < 2 {
            continue;
        }
        let res = &meiosis_results[c_idx];
        let eta = model.scaling.eta_for_class(cross.meiotic_class.as_deref());
        let is_non_ref = input
            .source5_pedigrees
            .reference_meiotic_class
            .as_deref()
            .is_some()
            && cross.meiotic_class.as_deref()
                != input.source5_pedigrees.reference_meiotic_class.as_deref();

        for step in 0..(m - 1) {
            let p0 = cross.observations[step].pos_bp;
            let p1 = cross.observations[step + 1].pos_bp;
            let sw = crate::meiosis_hmm::step_interval_weights(&model.intervals, p0, p1, step + 2 == m);
            let mut dm_eff = 0.0;
            for &(iv_idx, wt) in &sw {
                let kappa = model.interval_kappa(iv_idx, &cross.parent_karyotype);
                dm_eff += wt * eta * kappa * model.intervals[iv_idx].delta_m0;
            }
            let th = haldane_theta(dm_eff).clamp(1e-9, 0.5 - 1e-9);
            let dth_ddm = haldane_dtheta_dmorgan(dm_eff);
            // Certainty of flanking states (1 - normalized entropy)
            let p_l = res.state_posteriors[step];
            let p_r = res.state_posteriors[step + 1];
            let max_l = (p_l[0] + p_l[2]).max(p_l[1] + p_l[3]);
            let max_r = (p_r[0] + p_r[2]).max(p_r[1] + p_r[3]);
            let certainty = ((2.0 * max_l - 1.0) * (2.0 * max_r - 1.0)).clamp(0.0, 1.0);
            let step_info = certainty * (dth_ddm * dm_eff).powi(2) / (th * (1.0 - th));
            if step_info <= 0.0 {
                continue;
            }

            let mut j = vec![0.0; dim];
            for &(iv_idx, wt) in &sw {
                let kappa = model.interval_kappa(iv_idx, &cross.parent_karyotype);
                let frac = (wt * eta * kappa * model.intervals[iv_idx].delta_m0) / dm_eff.max(1e-18);
                j[iv_idx] += frac;
                match cross.parent_karyotype {
                    PairKaryotypeState::InversionHet { cluster_idx } => {
                        j[fb.idx_cluster(cluster_idx)] += frac;
                        fb.kappa_het_info[iv_idx] += step_info * frac * frac;
                    }
                    PairKaryotypeState::Colinear => {
                        if interval_cluster[iv_idx].is_some() {
                            fb.kappa_hom_info[iv_idx] += step_info * frac * frac;
                        }
                    }
                    _ => {}
                }
            }
            if is_non_ref {
                j[fb.idx_eta()] = 1.0;
            }
            fb.f_s5.add_rank1(step_info, &j);
        }
    }

    for line in &input.source5_pedigrees.selfing_lines {
        let m = line.marker_gls.len();
        if m < 2 {
            continue;
        }
        let eta = model.scaling.eta_for_class(line.meiotic_class.as_deref());
        for step in 0..(m - 1) {
            let p0 = line.marker_gls[step].0;
            let p1 = line.marker_gls[step + 1].0;
            let sw = crate::meiosis_hmm::step_interval_weights(&model.intervals, p0, p1, step + 2 == m);
            let mut dm_eff = 0.0;
            for &(iv_idx, wt) in &sw {
                let kappa = model.interval_kappa(iv_idx, &line.karyotype);
                dm_eff += wt * eta * kappa * model.intervals[iv_idx].delta_m0;
            }
            let th = haldane_theta(dm_eff).clamp(1e-9, 0.5 - 1e-9);
            let dth_ddm = haldane_dtheta_dmorgan(dm_eff);
            // Selfed RIL/F2 carries >= 1 effective meiosis of crossover info per step
            let step_info = (dth_ddm * dm_eff).powi(2) / (th * (1.0 - th));
            if step_info <= 0.0 {
                continue;
            }
            let mut j = vec![0.0; dim];
            for &(iv_idx, wt) in &sw {
                let kappa = model.interval_kappa(iv_idx, &line.karyotype);
                let frac = (wt * eta * kappa * model.intervals[iv_idx].delta_m0) / dm_eff.max(1e-18);
                j[iv_idx] += frac;
                if let PairKaryotypeState::InversionHet { cluster_idx } = line.karyotype {
                    j[fb.idx_cluster(cluster_idx)] += frac;
                    fb.kappa_het_info[iv_idx] += step_info * frac * frac;
                } else if interval_cluster[iv_idx].is_some() {
                    fb.kappa_hom_info[iv_idx] += step_info * frac * frac;
                }
            }
            fb.f_s5.add_rank1(step_info, &j);
        }
    }

    let _ = n_iv;
    fb.analyze()
}

/// Solves the joint 5-source MAP recombination map via BFGS with Armijo line search,
/// computes the Laplace Hessian posterior covariance, TRD statistics, and 5-source
/// parameter-identifiability diagnostics, and emits `RateMapRecord`s.
pub fn solve_rmap(input: &JointRmapInput<'_>) -> Result<RmapSolution> {
    let layout = ParamLayout::new(input);
    let mut z = vec![0.0_f64; layout.dim];

    // Initialize log ΔM_0 from prior mean or provided intervals
    for (t, iv) in input.intervals.iter().enumerate() {
        z[t] = if iv.delta_m0 > 0.0 {
            iv.delta_m0.ln()
        } else {
            input.source4_prior.prior_mean_log_dm0(iv)
        };
    }
    if let Some(idx) = layout.eta_off {
        z[idx] = input.scaling.eta_global.max(1e-6).ln();
    }
    if let Some(idx) = layout.ne_off {
        z[idx] = input.config.init_ne_scale.max(1e-9).ln();
    }
    if let Some(idx) = layout.adm_off {
        z[idx] = input.config.init_adm_scale.max(1e-9).ln();
    }
    if let Some(base) = layout.inv_off {
        for (c, inv) in input.landscape.inversions.iter().enumerate() {
            let u = inv.params.to_unconstrained();
            z[base + 4 * c..base + 4 * c + 4].copy_from_slice(&u);
        }
    }

    let mut cur = eval_objective_and_grad(input, &layout, &z);
    let n = layout.dim;
    // Inverse Hessian approximation H_inv initialized to identity
    let mut h_inv = vec![0.0_f64; n * n];
    for i in 0..n {
        h_inv[i * n + i] = 1.0;
    }

    let mut converged = false;
    let mut iterations = 0;

    for iter in 0..input.config.max_iters {
        iterations = iter + 1;
        let g_norm = dot(&cur.grad, &cur.grad).sqrt();
        if g_norm <= input.config.grad_tol {
            converged = true;
            break;
        }

        // Direction p = -H_inv * g
        let mut p = vec![0.0_f64; n];
        for i in 0..n {
            let mut s = 0.0;
            for j in 0..n {
                s -= h_inv[i * n + j] * cur.grad[j];
            }
            p[i] = s;
        }
        if dot(&p, &cur.grad) >= 0.0 {
            // Reset to steepest descent if numerical drift broke positive-definiteness
            for i in 0..n {
                p[i] = -cur.grad[i];
                for j in 0..n {
                    h_inv[i * n + j] = if i == j { 1.0 } else { 0.0 };
                }
            }
        }

        // Cap max step size per coordinate for stability
        let max_step = p.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if max_step > 2.0 {
            let scale = 2.0 / max_step;
            for v in &mut p {
                *v *= scale;
            }
        }

        // Backtracking Armijo line search
        let slope = dot(&cur.grad, &p);
        let mut step = 1.0_f64;
        let mut accepted = None;
        for _ in 0..24 {
            let mut z_next = vec![0.0_f64; n];
            for i in 0..n {
                z_next[i] = z[i] + step * p[i];
            }
            // Clamp interval log ΔM_0 to finite bounds
            for v in z_next.iter_mut().take(layout.n_iv) {
                *v = v.clamp(-22.0, 4.0);
            }
            let next_eval = eval_objective_and_grad(input, &layout, &z_next);
            if next_eval.neg_log_post <= cur.neg_log_post + 1e-4 * step * slope {
                accepted = Some((z_next, next_eval));
                break;
            }
            step *= 0.5;
        }

        let Some((z_next, next_eval)) = accepted else {
            // Line search stalled at tolerance -> check if gradient is already small
            if g_norm < 1e-3 {
                converged = true;
            }
            break;
        };

        let mut s_vec = vec![0.0_f64; n];
        let mut y_vec = vec![0.0_f64; n];
        for i in 0..n {
            s_vec[i] = z_next[i] - z[i];
            y_vec[i] = next_eval.grad[i] - cur.grad[i];
        }
        let ys = dot(&y_vec, &s_vec);
        if ys > 1e-12 * dot(&s_vec, &s_vec).sqrt() * dot(&y_vec, &y_vec).sqrt() {
            // Standard BFGS inverse-Hessian update
            let rho = 1.0 / ys;
            let mut hy = vec![0.0_f64; n];
            for i in 0..n {
                let mut acc = 0.0;
                for j in 0..n {
                    acc += h_inv[i * n + j] * y_vec[j];
                }
                hy[i] = acc;
            }
            let yhy = dot(&y_vec, &hy);
            for i in 0..n {
                for j in 0..n {
                    h_inv[i * n + j] = h_inv[i * n + j]
                        - rho * (s_vec[i] * hy[j] + hy[i] * s_vec[j])
                        + rho * (1.0 + rho * yhy) * s_vec[i] * s_vec[j];
                }
            }
        }

        z = z_next;
        cur = next_eval;
        if dot(&s_vec, &s_vec).sqrt() < 1e-8 {
            converged = true;
            break;
        }
    }

    // Compute exact Laplace negative Hessian at MAP via central finite differences of analytical grad
    let mut hess = DenseSymMatrix::zeros(n);
    let h_eps = 1e-4_f64;
    let mut z_work = z.clone();
    for j in 0..n {
        let orig = z_work[j];
        z_work[j] = orig + h_eps;
        let g_hi = eval_objective_and_grad(input, &layout, &z_work).grad;
        z_work[j] = orig - h_eps;
        let g_lo = eval_objective_and_grad(input, &layout, &z_work).grad;
        z_work[j] = orig;
        for i in 0..n {
            let hij = (g_hi[i] - g_lo[i]) / (2.0 * h_eps);
            hess.add_to(i, j, 0.5 * hij);
            hess.add_to(j, i, 0.5 * hij);
        }
    }

    // Invert Hessian with adaptive ridge fallback for Laplace posterior uncertainty
    let laplace_cov = hess
        .invert_spd(1e-6)
        .or_else(|| hess.invert_spd(1e-3))
        .unwrap_or_else(|| {
            let mut fallback = DenseSymMatrix::zeros(n);
            for i in 0..n {
                fallback.add_to(i, i, 1.0 / hess.get(i, i).max(1e-3));
            }
            fallback
        });

    let (model, ne_scale, adm_scale) = layout.unpack_model(
        &z,
        input.intervals,
        input.landscape,
        input.scaling,
        input.config.init_ne_scale,
        input.config.init_adm_scale,
    );

    let r0_log_sd: Vec<f64> = (0..layout.n_iv)
        .map(|t| laplace_cov.get(t, t).max(0.0).sqrt())
        .collect();

    let mut inversion_posteriors = Vec::with_capacity(model.landscape.inversions.len());
    for (c, inv) in model.landscape.inversions.iter().enumerate() {
        let sd = if let Some(base) = layout.inv_off {
            [
                laplace_cov.get(base + 4 * c, base + 4 * c).max(0.0).sqrt(),
                laplace_cov.get(base + 4 * c + 1, base + 4 * c + 1).max(0.0).sqrt(),
                laplace_cov.get(base + 4 * c + 2, base + 4 * c + 2).max(0.0).sqrt(),
                laplace_cov.get(base + 4 * c + 3, base + 4 * c + 3).max(0.0).sqrt(),
            ]
        } else {
            [0.0; 4]
        };
        inversion_posteriors.push(InversionPosterior {
            bp_cluster_id: inv.bp_cluster_id.clone(),
            params: inv.params,
            unconstrained_sd: sd,
        });
    }

    let identifiability = build_identifiability_report(
        input,
        &model,
        ne_scale,
        adm_scale,
        &cur.meiosis_results,
    );

    let trd_pairs: Vec<_> = input
        .source5_pedigrees
        .crosses
        .iter()
        .zip(cur.meiosis_results.iter())
        .collect();
    let trd_stats = compute_trd_stats(&model.intervals, &trd_pairs);

    // Emit RateMapRecords
    let mut rate_map_records = Vec::with_capacity(model.intervals.len());
    for (t, iv) in model.intervals.iter().enumerate() {
        let r0_cm_mb = iv.r0_cm_mb();
        let r0_sd = r0_cm_mb * r0_log_sd[t];
        let inv_indices = model
            .landscape
            .interval_inversion_indices(iv.left, iv.right);
        let kappa_het = if inv_indices.is_empty() {
            1.0
        } else {
            let mut k = 1.0;
            for cidx in inv_indices {
                k *= model.interval_kappa(t, &PairKaryotypeState::InversionHet { cluster_idx: cidx });
            }
            k
        };
        let bd = &identifiability.per_interval[t];
        rate_map_records.push(RateMapRecord {
            interval_id: iv.interval_id.clone(),
            left: iv.left,
            right: iv.right,
            interval_kind: iv.kind.as_str().to_string(),
            r0_cm_mb,
            r0_sd,
            delta_m0: iv.delta_m0,
            kappa_het,
            eta_scale: model.scaling.eta_global,
            identifiability_r0_scale: bd.identifiability_r0_scale,
            identifiability_kappa: bd.identifiability_kappa,
        });
    }

    Ok(RmapSolution {
        model,
        rate_map_records,
        identifiability,
        trd_stats,
        source_log_likelihoods: cur.ll,
        estimated_eta: z
            .get(layout.eta_off.unwrap_or(usize::MAX))
            .map(|v| v.exp())
            .unwrap_or(input.scaling.eta_global),
        estimated_ne_scale: ne_scale,
        estimated_adm_scale: adm_scale,
        r0_log_sd,
        inversion_posteriors,
        converged,
        iterations,
    })
}

/// Writes `rate_map.parquet`, `rate_map.hapmap.tsv`, and `rate_map.bedgraph` inside `out_dir`.
pub fn emit_rate_map_outputs(
    out_dir: impl AsRef<Path>,
    chrom: &str,
    records: &[RateMapRecord],
) -> Result<()> {
    let dir = out_dir.as_ref();
    arrg_store::write_rate_map(arrg_store::rate_map_path(dir), records)?;
    arrg_store::write_rate_map_flat(dir, chrom, records)?;
    Ok(())
}

/// Convenience summary of interval status counts from `RateMapRecord`s.
pub fn summarize_identifiability(records: &[RateMapRecord]) -> (usize, usize, usize, usize) {
    let mut anchored = 0;
    let mut conf_ne = 0;
    let mut conf_adm = 0;
    let mut prior_only = 0;
    for r in records {
        match r.identifiability_r0_scale {
            IdentifiabilityStatus::Anchored => anchored += 1,
            IdentifiabilityStatus::ConfoundedNe => conf_ne += 1,
            IdentifiabilityStatus::ConfoundedAdmTime => conf_adm += 1,
            IdentifiabilityStatus::PriorOnly => prior_only += 1,
        }
    }
    (anchored, conf_ne, conf_adm, prior_only)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meiosis_hmm::{MeiosisMarkerObservation, OrderedPhaseWeights};
    use crate::model::{GenomicCovariates, InversionRegion};
    use arrg_core::StableUid;

    fn build_synthetic_intervals() -> Vec<HomologyMapInterval> {
        // 8 intervals spanning 0..800 kb, including a DARK_SPAN knot at index 4 (400..400 kb)
        // and an inversion across [150_000, 480_000].
        let specs = [
            ("seg_0", 0.0, 100_000.0, IntervalKind::Segment, None),
            ("seg_1", 100_000.0, 200_000.0, IntervalKind::Segment, None),
            ("seg_2", 200_000.0, 300_000.0, IntervalKind::Segment, None),
            ("seg_3", 300_000.0, 400_000.0, IntervalKind::Segment, None),
            ("dark_4", 400_000.0, 400_000.0, IntervalKind::DarkSpan, Some(KnotClass::LtrTe)),
            ("seg_5", 400_000.0, 500_000.0, IntervalKind::Segment, None),
            ("seg_6", 500_000.0, 650_000.0, IntervalKind::Segment, None),
            (
                "seg_7_cent",
                650_000.0,
                800_000.0,
                IntervalKind::Segment,
                Some(KnotClass::CentromereSat),
            ),
        ];
        specs
            .iter()
            .map(|(id, l, r, kind, kc)| HomologyMapInterval {
                interval_id: (*id).to_string(),
                stable_uid: Some(StableUid::new(*id)),
                left: *l,
                right: *r,
                kind: *kind,
                delta_m0: 0.002, // flat inaccurate starting guess
                covariates: GenomicCovariates {
                    gene_density: if matches!(kc, Some(KnotClass::CentromereSat)) {
                        0.0
                    } else {
                        0.5
                    },
                    telomere_proximity: if *l == 0.0 { 0.8 } else { 0.0 },
                    centromere_proximity: if matches!(kc, Some(KnotClass::CentromereSat)) {
                        1.0
                    } else {
                        0.0
                    },
                    methylation: 0.1,
                    knot_class: *kc,
                    repeat_risk: if *kind == IntervalKind::DarkSpan { 0.9 } else { 0.1 },
                    dark_span_len_bp: if *kind == IntervalKind::DarkSpan {
                        500_000
                    } else {
                        0
                    },
                },
                bp_cluster_id: None,
            })
            .collect()
    }

    #[test]
    fn test_joint_5_source_recovery_across_inversion_and_dark_span() {
        let intervals = build_synthetic_intervals();
        // True rates: heterogeneous r_0 across intervals + suppressed centromere & dark span
        let true_dm0 = [
            0.0040, // 4.0 cM/Mb
            0.0025, // 2.5 cM/Mb
            0.0035, // 3.5 cM/Mb
            0.0030, // 3.0 cM/Mb
            0.0012, // 0.0012 Morgans across DARK_SPAN
            0.0022, // 2.2 cM/Mb
            0.0038, // 2.53 cM/Mb
            0.0005, // 0.33 cM/Mb (centromere)
        ];
        let true_inv = InversionParams {
            kappa_min: 0.04,
            kappa_max: 0.55,
            ell_in: 45_000.0,
            ell_out: 20_000.0,
        };
        let true_landscape = StructuralLandscape {
            inversions: vec![InversionRegion {
                bp_cluster_id: "inv_main".into(),
                left: 150_000.0,
                right: 480_000.0,
                params: true_inv,
            }],
            pavs: vec![],
        };
        let mut true_ivs = intervals.clone();
        for (iv, &dm) in true_ivs.iter_mut().zip(true_dm0.iter()) {
            iv.delta_m0 = dm;
        }
        let true_model =
            RecombinationModel::new(true_ivs, true_landscape.clone(), BiologicalScaling::default());
        let true_ne = 25_000.0;
        let true_adm_t = 15.0;
        let m_adm = 0.3;

        // Source 1: two coarse external F2 bins covering [0..400kb] and [400kb..800kb]
        let s1 = vec![
            ExternalMapObservation {
                interval_weights: vec![(0, 1.0), (1, 1.0), (2, 1.0), (3, 1.0)],
                observed_cm: 100.0 * (true_dm0[0] + true_dm0[1] + true_dm0[2] + true_dm0[3]),
                var_cm: 0.0025,
                is_heterokaryotypic: false,
                inversion_cluster_idx: None,
                cross_eta: 1.0,
                eta_is_confounded: false,
            },
            ExternalMapObservation {
                interval_weights: vec![(4, 1.0), (5, 1.0), (6, 1.0), (7, 1.0)],
                observed_cm: 100.0 * (true_dm0[4] + true_dm0[5] + true_dm0[6] + true_dm0[7]),
                var_cm: 0.0025,
                is_heterokaryotypic: false,
                inversion_cluster_idx: None,
                cross_eta: 1.0,
                eta_is_confounded: false,
            },
        ];

        // Source 2: high-resolution ARG exposure (hom and het) on intervals 0..6 (leave 7 unmapped in S2)
        let mut s2 = Vec::new();
        for t in 0..7 {
            let branch_hom = 1.8;
            let branch_het = 1.2;
            let n_rec_hom = true_ne * true_dm0[t] * branch_hom;
            let k_het = true_model
                .interval_kappa(t, &PairKaryotypeState::InversionHet { cluster_idx: 0 });
            let n_rec_het = true_ne * k_het * true_dm0[t] * branch_het;
            s2.push(ArgExposureObservation {
                interval_idx: t,
                class_kind: ArgClassKind::Homokaryotype,
                expected_n_rec: n_rec_hom,
                expected_branch_len: branch_hom,
            });
            s2.push(ArgExposureObservation {
                interval_idx: t,
                class_kind: ArgClassKind::Heterokaryotype { cluster_idx: 0 },
                expected_n_rec: n_rec_het,
                expected_branch_len: branch_het,
            });
        }

        // Source 3: Admixture switches on intervals 0..7
        let mut s3 = Vec::new();
        for t in 0..7 {
            let n_hap = 500.0;
            let coef = n_hap * 2.0 * m_adm * (1.0 - m_adm) * true_adm_t;
            let k_het = true_model
                .interval_kappa(t, &PairKaryotypeState::InversionHet { cluster_idx: 0 });
            s3.push(AdmixtureSwitchObservation {
                interval_idx: t,
                class_kind: ArgClassKind::Homokaryotype,
                observed_switches: coef * true_dm0[t],
                n_haplotypes: n_hap,
                m_adm,
                t_adm: true_adm_t,
            });
            s3.push(AdmixtureSwitchObservation {
                interval_idx: t,
                class_kind: ArgClassKind::Heterokaryotype { cluster_idx: 0 },
                observed_switches: coef * k_het * true_dm0[t],
                n_haplotypes: n_hap,
                m_adm,
                t_adm: true_adm_t,
            });
        }

        // Source 5: Direct pedigree crosses flanking the DARK_SPAN (390_000 -> 410_000)
        // Wait: generate 200 synthetic meioses with exact expected crossover rate across DARK_SPAN
        // (189 non-recombinant, 1 recombinant? 0.0012 + fraction of seg3 & seg5 ~ 0.0017 -> use 2000 progeny or deterministic counts)
        // Here 1000 progeny across [395_000 -> 405_000] where true ΔM = 0.05*0.003 + 0.0012 + 0.05*0.0022 = 0.00146:
        let mut crosses = Vec::new();
        let make_m = |pos: f64, hap: u8| MeiosisMarkerObservation {
            marker_id: None,
            pos_bp: pos,
            parent_phase: OrderedPhaseWeights::normalized([0.0, 1.0, 0.0, 0.0]),
            offspring_gl: if hap == 0 {
                [0.0, -30.0, -60.0]
            } else {
                [-30.0, 0.0, -30.0]
            },
            other_parent_alt_freq: 0.0,
        };
        for i in 0..300 {
            let recomb = i < 4; // 4/300 ~ 0.0133
            crosses.push(MeiosisCrossSpec {
                family_id: format!("dark_fam_{}", i),
                parent_id: IndividualId::new("P"),
                offspring_id: IndividualId::new(format!("O_{}", i)),
                meiotic_class: None,
                parent_karyotype: PairKaryotypeState::Colinear,
                observations: vec![
                    make_m(300_000.0, 0),
                    make_m(400_000.0, 0),
                    make_m(500_000.0, if recomb { 1 } else { 0 }),
                ],
            });
        }

        // Start inversion parameters significantly perturbed from truth!
        let init_landscape = StructuralLandscape {
            inversions: vec![InversionRegion {
                bp_cluster_id: "inv_main".into(),
                left: 150_000.0,
                right: 480_000.0,
                params: InversionParams {
                    kappa_min: 0.20,
                    kappa_max: 0.85,
                    ell_in: 80_000.0,
                    ell_out: 40_000.0,
                },
            }],
            pavs: vec![],
        };
        let config = JointSolverConfig {
            init_ne_scale: 10_000.0, // perturbed 2.5x away from 25_000!
            init_adm_scale: 1.0,
            ..Default::default()
        };
        let prior = CovariatePriorConfig::default();
        let s5 = PedigreeSource5Input {
            crosses,
            selfing_lines: vec![],
            nco_params: NcoParams::default(),
            reference_meiotic_class: None,
        };
        let scaling = BiologicalScaling::default();

        let input = JointRmapInput {
            intervals: &intervals,
            landscape: &init_landscape,
            scaling: &scaling,
            source1_maps: &s1,
            source2_exposures: &s2,
            source3_admixture: &s3,
            source4_prior: &prior,
            source5_pedigrees: &s5,
            config: &config,
        };

        let sol = solve_rmap(&input).expect("solver succeeded");

        // Verify recovery of ΔM_0 across intervals 0..7
        for t in 0..7 {
            let rel_err = (sol.model.intervals[t].delta_m0 - true_dm0[t]).abs() / true_dm0[t];
            assert!(
                rel_err < 0.25,
                "interval {} recovered {} vs true {} (rel_err={})",
                t,
                sol.model.intervals[t].delta_m0,
                true_dm0[t],
                rel_err
            );
        }
        // Centromere interval 7 has Source 1 + Source 4 suppression
        assert!(sol.model.intervals[7].delta_m0 < 0.0015);

        // Verify recovery of inversion κ(x) profile
        for t in 1..6 {
            let k_est = sol.model.interval_kappa(
                t,
                &PairKaryotypeState::InversionHet { cluster_idx: 0 },
            );
            let k_true = true_model.interval_kappa(
                t,
                &PairKaryotypeState::InversionHet { cluster_idx: 0 },
            );
            assert!(
                (k_est - k_true).abs() < 0.12,
                "kappa at interval {}: est {} vs true {}",
                t,
                k_est,
                k_true
            );
        }

        // Verify N_e scale recovered near 25,000
        assert!(
            (sol.estimated_ne_scale - true_ne).abs() / true_ne < 0.2,
            "Ne scale {} vs {}",
            sol.estimated_ne_scale,
            true_ne
        );

        // Verify identifiability: all 8 intervals anchored when S1 & S5 present
        assert_eq!(sol.identifiability.n_anchored_r0, 8);
        assert_eq!(
            sol.identifiability.per_interval[2].identifiability_kappa,
            IdentifiabilityStatus::Anchored
        );

        // Now test identifiability flagging when Sources 1 & 5 are ABSENT:
        let empty_s5 = PedigreeSource5Input::default();
        let input_no_anchor = JointRmapInput {
            intervals: &intervals,
            landscape: &init_landscape,
            scaling: &scaling,
            source1_maps: &[],
            source2_exposures: &s2,
            source3_admixture: &[],
            source4_prior: &prior,
            source5_pedigrees: &empty_s5,
            config: &config,
        };
        let sol_no_anchor = solve_rmap(&input_no_anchor).expect("unanchored solve");
        // Intervals 0..7 in Source 2 only -> CONFOUNDED_NE for r0 scale
        for t in 0..7 {
            assert_eq!(
                sol_no_anchor.identifiability.per_interval[t].identifiability_r0_scale,
                IdentifiabilityStatus::ConfoundedNe,
                "interval {} should be CONFOUNDED_NE",
                t
            );
        }
        // Interval 7 had no Source 2 exposure -> PRIOR_ONLY
        assert_eq!(
            sol_no_anchor.identifiability.per_interval[7].identifiability_r0_scale,
            IdentifiabilityStatus::PriorOnly
        );
        // Meanwhile, inversion κ on interval 2 is STILL Anchored by hom vs het ARG contrast!
        assert_eq!(
            sol_no_anchor.identifiability.per_interval[2].identifiability_kappa,
            IdentifiabilityStatus::Anchored
        );

        // Test Source 3 alone -> CONFOUNDED_ADM_TIME
        let input_adm_only = JointRmapInput {
            intervals: &intervals,
            landscape: &init_landscape,
            scaling: &scaling,
            source1_maps: &[],
            source2_exposures: &[],
            source3_admixture: &s3,
            source4_prior: &prior,
            source5_pedigrees: &empty_s5,
            config: &config,
        };
        let sol_adm_only = solve_rmap(&input_adm_only).expect("adm-only solve");
        assert_eq!(
            sol_adm_only.identifiability.per_interval[0].identifiability_r0_scale,
            IdentifiabilityStatus::ConfoundedAdmTime
        );
        assert_eq!(
            sol_adm_only.identifiability.per_interval[7].identifiability_r0_scale,
            IdentifiabilityStatus::PriorOnly
        );
    }

    #[test]
    fn test_paf_lift_and_relative_exclusion_and_file_emission() {
        let intervals = build_synthetic_intervals();
        let bins = vec![ExternalGeneticBin {
            ref_chrom: "chr1".into(),
            ref_start: 0,
            ref_end: 100_000,
            observed_cm: 0.4,
            se_cm: 0.05,
            is_heterokaryotypic: false,
            inversion_cluster_idx: None,
            cross_eta: 1.0,
            eta_is_confounded: false,
        }];
        let pafs = vec![CrosswalkPafRecord {
            qname: StableUid::new("seg_0"),
            qlen: 100_000,
            qstart: 0,
            qend: 100_000,
            strand: '+',
            tname: "chr1".into(),
            tlen: 800_000,
            tstart: 0,
            tend: 100_000,
            nmatch: 99_000,
            alen: 100_000,
            mapq: 60,
            identity: 0.99,
            alignment_role: 'P',
            sa_tag: None,
        }];
        let lifted = lift_external_map_via_paf(&bins, &pafs, &intervals);
        assert_eq!(lifted.len(), 1);
        assert_eq!(lifted[0].interval_weights, vec![(0, 1.0)]);

        // Relative exclusion H_{-fam(i)}
        let focal = IndividualId::new("child");
        let parent = IndividualId::new("parent");
        let cousin = IndividualId::new("cousin_2nd_deg");
        let unrelated = IndividualId::new("unrelated");
        let ped = vec![PedigreeEdgeRecord {
            offspring_id: focal.clone(),
            parent_id: parent.clone(),
            role: PedigreeRole::Maternal,
            selfing_generations: 0,
            prior_confidence: 1.0,
            source: "cross".into(),
        }];
        let rel = vec![RelatednessRecord {
            ind_a: focal.clone(),
            ind_b: cousin.clone(),
            kinship_phi: 0.125,
            k0: 0.5,
            k1: 0.5,
            k2: 0.0,
            ibd_source: "kin".into(),
        }];
        let raw = vec![
            HaplotypeClassExposure {
                individual_id: parent,
                exposure: ClassBranchExposure {
                    interval_idx: 0,
                    class_id: 0,
                    expected_n_rec: 10.0,
                    expected_branch_len: 1.0,
                },
                class_kind: ArgClassKind::Homokaryotype,
            },
            HaplotypeClassExposure {
                individual_id: cousin,
                exposure: ClassBranchExposure {
                    interval_idx: 0,
                    class_id: 0,
                    expected_n_rec: 10.0,
                    expected_branch_len: 1.0,
                },
                class_kind: ArgClassKind::Homokaryotype,
            },
            HaplotypeClassExposure {
                individual_id: unrelated,
                exposure: ClassBranchExposure {
                    interval_idx: 0,
                    class_id: 0,
                    expected_n_rec: 3.0,
                    expected_branch_len: 1.0,
                },
                class_kind: ArgClassKind::Homokaryotype,
            },
        ];
        let filtered = filter_exposures_excluding_relatives(&[focal], &raw, &ped, &rel);
        assert_eq!(filtered.len(), 1);
        assert!((filtered[0].expected_n_rec - 3.0).abs() < 1e-12);

        // RateMapRecord emission to Parquet, HapMap TSV, and BedGraph
        let empty_landscape = StructuralLandscape::default();
        let empty_s5 = PedigreeSource5Input::default();
        let prior = CovariatePriorConfig::default();
        let cfg = JointSolverConfig::default();
        let scaling = BiologicalScaling::default();
        let sol = solve_rmap(&JointRmapInput {
            intervals: &intervals,
            landscape: &empty_landscape,
            scaling: &scaling,
            source1_maps: &lifted,
            source2_exposures: &filtered,
            source3_admixture: &[],
            source4_prior: &prior,
            source5_pedigrees: &empty_s5,
            config: &cfg,
        })
        .expect("solve");

        let tmp = tempfile::tempdir().expect("tempdir");
        emit_rate_map_outputs(tmp.path(), "chr1", &sol.rate_map_records).expect("emit");
        assert!(tmp.path().join("rate_map.parquet").exists());
        assert!(tmp.path().join("rate_map.hapmap.tsv").exists());
        assert!(tmp.path().join("rate_map.bedgraph").exists());

        let roundtrip =
            arrg_store::read_rate_map(tmp.path().join("rate_map.parquet")).expect("read parquet");
        assert_eq!(roundtrip.len(), intervals.len());
    }

    #[test]
    fn test_ril_selfing_map_expansion_recovery() {
        // Single 100 kb interval with true single-meiosis ΔM_0 = 0.05 (c ≈ 0.04758).
        // Under RIL infinite selfing, expected recombinant fraction is R_RIL = 2c/(1+2c) ≈ 0.0869.
        // Verify solver recovers single-meiosis ΔM_0 ≈ 0.05 rather than the expanded 0.0869!
        let iv = HomologyMapInterval {
            interval_id: "ril_seg".into(),
            stable_uid: None,
            left: 0.0,
            right: 100_000.0,
            kind: IntervalKind::Segment,
            delta_m0: 0.01,
            covariates: GenomicCovariates::default(),
            bp_cluster_id: None,
        };
        let true_dm = 0.05;
        let c = crate::model::haldane_theta(true_dm);
        let r_ril = (2.0 * c) / (1.0 + 2.0 * c);
        let n_lines = 1_000;
        let n_recomb = (n_lines as f64 * r_ril).round() as usize;

        let mut selfing_lines = Vec::with_capacity(n_lines);
        for i in 0..n_lines {
            let right_gl = if i < n_recomb {
                [-30.0, -30.0, 0.0] // recombinant aa
            } else {
                [0.0, -30.0, -30.0] // parental AA
            };
            selfing_lines.push(SelfingLineObs {
                line_id: IndividualId::new(format!("RIL_{}", i)),
                selfing_gen: crate::meiosis_hmm::SelfingGenerationSpec::RilLimit,
                meiotic_class: None,
                karyotype: PairKaryotypeState::Colinear,
                marker_gls: vec![(0.0, [0.0, -30.0, -30.0]), (100_000.0, right_gl)],
            });
        }

        let sol = solve_rmap(&JointRmapInput {
            intervals: &[iv],
            landscape: &StructuralLandscape::default(),
            scaling: &BiologicalScaling::default(),
            source1_maps: &[],
            source2_exposures: &[],
            source3_admixture: &[],
            source4_prior: &CovariatePriorConfig::default(),
            source5_pedigrees: &PedigreeSource5Input {
                crosses: vec![],
                selfing_lines,
                nco_params: NcoParams::default(),
                reference_meiotic_class: None,
            },
            config: &JointSolverConfig::default(),
        })
        .expect("ril solve");

        assert!(
            (sol.model.intervals[0].delta_m0 - true_dm).abs() < 0.005,
            "recovered {} vs true single-meiosis {}",
            sol.model.intervals[0].delta_m0,
            true_dm
        );
        assert_eq!(
            sol.identifiability.per_interval[0].identifiability_r0_scale,
            IdentifiabilityStatus::Anchored
        );
    }
}
