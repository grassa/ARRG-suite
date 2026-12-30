//! Strictly prior-free, evidence-only genotype log-likelihood (GL) models
//! supporting arbitrary ploidy $p_i \ge 1$:
//! (a) Molecule-count Beta-Binomial model (Tier 1/2 and deep Tier 4)
//! (b) Decorrelated signature-block detection model (low-coverage Tier 3 & fragmented reads)
//! (c) Ploidy / Aneuploidy diagnostic across $p \in \{1, 2, 3, 4\}$.

use anyhow::{bail, Result};
use arrg_core::{
    ln_choose, ln_gamma, log_beta_binomial_pmf, logsumexp, DamageProfileRecord, IndividualId,
    LibraryEvidenceRecord, LibraryId, MarkerId, MarkerRecord, StableUid,
};
use arrg_kmer::{encode_base, DamageEstimate};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// $4 \times 4$ row-stochastic base substitution / post-mortem damage matrix $E_l$
/// indexed by 2-bit bases (`A=0, C=1, G=2, T=3`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DamageMatrix {
    /// `probs[true_base][observed_base]`
    pub probs: [[f64; 4]; 4],
}

impl DamageMatrix {
    /// Construct an isotropic sequencing-error matrix with baseline rate `e_l`.
    pub fn isotropic(error_rate: f64) -> Self {
        let e = error_rate.clamp(0.0, 0.75);
        let off = e / 3.0;
        let diag = 1.0 - e;
        let mut probs = [[off; 4]; 4];
        for i in 0..4 {
            probs[i][i] = diag;
        }
        Self { probs }
    }

    /// Construct a Tier 3 damage-aware matrix combining baseline error `e_l` with
    /// effective C->T (`delta_ct`) and G->A (`delta_ga`) deamination probabilities.
    pub fn with_deamination(error_rate: f64, delta_ct: f64, delta_ga: f64) -> Self {
        let mut m = Self::isotropic(error_rate);
        let e = error_rate.clamp(0.0, 0.75);
        let off = e / 3.0;

        // C (1) -> T (3)
        let ct = (off + delta_ct.max(0.0)).min(0.98);
        let rem_c = (1.0 - ct - 2.0 * off).max(1e-6);
        m.probs[1] = [off, rem_c, off, ct];
        normalize_row(&mut m.probs[1]);

        // G (2) -> A (0)
        let ga = (off + delta_ga.max(0.0)).min(0.98);
        let rem_g = (1.0 - ga - 2.0 * off).max(1e-6);
        m.probs[2] = [ga, off, rem_g, off];
        normalize_row(&mut m.probs[2]);

        m
    }

    /// Derive an effective library damage matrix from `arrg_kmer::DamageEstimate`,
    /// averaging overhang rates over the first `effective_window` terminal bases (or `pos0`).
    pub fn from_damage_estimate(est: &DamageEstimate, effective_window: usize) -> Self {
        let w = effective_window.max(1);
        let mean_ct = if est.c_to_t_5p_rates.is_empty() {
            0.0
        } else {
            let take = w.min(est.c_to_t_5p_rates.len());
            est.c_to_t_5p_rates[..take].iter().sum::<f64>() / take as f64
        };
        let mean_ga = if est.g_to_a_3p_rates.is_empty() {
            0.0
        } else {
            let take = w.min(est.g_to_a_3p_rates.len());
            est.g_to_a_3p_rates[..take].iter().sum::<f64>() / take as f64
        };
        let bg = est.baseline_error_rate / 3.0;
        Self::with_deamination(
            est.baseline_error_rate,
            (mean_ct - bg).max(0.0),
            (mean_ga - bg).max(0.0),
        )
    }

    /// Derive from a persisted `DamageProfileRecord` + baseline `error_rate`.
    pub fn from_damage_record(
        rec: &DamageProfileRecord,
        error_rate: f64,
        effective_window: usize,
    ) -> Self {
        let c5: Vec<f64> = serde_json::from_str(&rec.c_to_t_5p_json).unwrap_or_default();
        let g3: Vec<f64> = serde_json::from_str(&rec.g_to_a_3p_json).unwrap_or_default();
        let w = effective_window.max(1);
        let bg = error_rate / 3.0;
        let mean_ct = if c5.is_empty() {
            0.0
        } else {
            let take = w.min(c5.len());
            c5[..take].iter().sum::<f64>() / take as f64
        };
        let mean_ga = if g3.is_empty() {
            0.0
        } else {
            let take = w.min(g3.len());
            g3[..take].iter().sum::<f64>() / take as f64
        };
        Self::with_deamination(error_rate, (mean_ct - bg).max(0.0), (mean_ga - bg).max(0.0))
    }

    /// Returns `(P(obs B | true A), P(obs B | true B))` restricted to `{A, B}` for SNP bases,
    /// or `(error_rate, 1 - error_rate)` for multi-base indels/structural alleles.
    pub fn biallelic_emission_probs(
        &self,
        allele_a: &str,
        allele_b: &str,
        fallback_error_rate: f64,
    ) -> (f64, f64) {
        let ba = allele_a.as_bytes();
        let bb = allele_b.as_bytes();
        if ba.len() == 1 && bb.len() == 1 {
            if let (Some(ia), Some(ib)) = (encode_base(ba[0]), encode_base(bb[0])) {
                if ia != ib {
                    let a_to_a = self.probs[ia as usize][ia as usize];
                    let a_to_b = self.probs[ia as usize][ib as usize];
                    let b_to_a = self.probs[ib as usize][ia as usize];
                    let b_to_b = self.probs[ib as usize][ib as usize];
                    let p_b_given_a = (a_to_b / (a_to_a + a_to_b).max(1e-12)).clamp(1e-9, 1.0 - 1e-9);
                    let p_b_given_b = (b_to_b / (b_to_a + b_to_b).max(1e-12)).clamp(1e-9, 1.0 - 1e-9);
                    return (p_b_given_a, p_b_given_b);
                }
            }
        }
        let e = fallback_error_rate.clamp(1e-9, 0.49);
        (e, 1.0 - e)
    }
}

fn normalize_row(row: &mut [f64; 4]) {
    let s: f64 = row.iter().sum();
    if s > 0.0 {
        for x in row.iter_mut() {
            *x /= s;
        }
    }
}

/// Returns `true` when biallelic alleles `(a, b)` form a `C<->T` or `G<->A` transition,
/// which is confounded with post-mortem cytosine deamination in Tier 3 libraries.
pub fn is_damage_confounded_alleles(allele_a: &str, allele_b: &str) -> bool {
    let ba = allele_a.as_bytes();
    let bb = allele_b.as_bytes();
    if ba.len() != 1 || bb.len() != 1 {
        return false;
    }
    matches!(
        (ba[0].to_ascii_uppercase(), bb[0].to_ascii_uppercase()),
        (b'C', b'T') | (b'T', b'C') | (b'G', b'A') | (b'A', b'G')
    )
}

/// Evaluate whether a `MarkerRecord` + alleles is damage-confounded, updating or verifying flag.
pub fn check_marker_damage_confounded(marker: &MarkerRecord, allele_a: &str, allele_b: &str) -> bool {
    marker.damage_confounded || is_damage_confounded_alleles(allele_a, allele_b)
}

/// Per-library nuisance, bias, contamination, and damage parameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LibraryGlParams {
    pub mu_depth: f64,
    pub error_rate: f64,
    pub overdispersion_phi: f64,
    /// Allelic reference mapping/capture bias $b \in (0, 1)$ ($0.5$ = unbiased; $>0.5$ favors ref $A$).
    pub allelic_bias: f64,
    pub contam_rate: f64,
    pub contam_alt_freq: f64,
    pub damage_matrix: DamageMatrix,
}

impl Default for LibraryGlParams {
    fn default() -> Self {
        let error_rate = 0.002;
        Self {
            mu_depth: 15.0,
            error_rate,
            overdispersion_phi: 0.01,
            allelic_bias: 0.5,
            contam_rate: 0.0,
            contam_alt_freq: 0.0,
            damage_matrix: DamageMatrix::isotropic(error_rate),
        }
    }
}

/// Compute expected alternate-allele observation probability $f_l(g)$ for dosage $g \in \{0, \dots, p_i\}$.
///
/// Combines:
/// 1) endogenous alt dosage $w = g / p_i$,
/// 2) contamination mixture $(1 - c_l) w + c_l q_l$,
/// 3) allelic capture/mapping bias $b$, and
/// 4) library substitution/damage matrix $E_l$.
#[inline]
pub fn expected_alt_prob_f(
    dosage: u8,
    ploidy: u8,
    allele_a: &str,
    allele_b: &str,
    params: &LibraryGlParams,
) -> f64 {
    let p = ploidy.max(1) as f64;
    let g = (dosage.min(ploidy.max(1))) as f64;
    let w_endog = g / p;

    let c_l = params.contam_rate.clamp(0.0, 1.0);
    let q_l = params.contam_alt_freq.clamp(0.0, 1.0);
    let w_mix = (1.0 - c_l) * w_endog + c_l * q_l;

    let b = params.allelic_bias.clamp(1e-6, 1.0 - 1e-6);
    let denom = b * (1.0 - w_mix) + (1.0 - b) * w_mix;
    let w_biased = if denom > 0.0 {
        ((1.0 - b) * w_mix) / denom
    } else {
        w_mix
    };

    let (p_b_given_a, p_b_given_b) =
        params
            .damage_matrix
            .biallelic_emission_probs(allele_a, allele_b, params.error_rate);

    let f = (1.0 - w_biased) * p_b_given_a + w_biased * p_b_given_b;
    f.clamp(1e-9, 1.0 - 1e-9)
}

/// (a) Molecule-count Beta-Binomial log-likelihood vector over $g = 0..=p_i$.
pub fn beta_binomial_gl_vector(
    count_a: u64,
    count_b: u64,
    ploidy: u8,
    allele_a: &str,
    allele_b: &str,
    params: &LibraryGlParams,
) -> Result<Vec<f64>> {
    if ploidy == 0 {
        bail!("ploidy must be >= 1");
    }
    let n = count_a + count_b;
    let mut out = Vec::with_capacity(ploidy as usize + 1);
    if n == 0 {
        out.resize(ploidy as usize + 1, 0.0);
        return Ok(out);
    }

    let phi = params.overdispersion_phi.max(0.0);
    let binom_const = ln_choose(n, count_b);

    for g in 0..=ploidy {
        let f = expected_alt_prob_f(g, ploidy, allele_a, allele_b, params);
        let ll = if phi <= 1e-9 {
            binom_const + (count_b as f64) * f.ln() + (count_a as f64) * (1.0 - f).ln()
        } else {
            let conc = 1.0 / phi;
            let alpha = (f * conc).max(1e-9);
            let beta = ((1.0 - f) * conc).max(1e-9);
            log_beta_binomial_pmf(count_b, n, alpha, beta)
        };
        out.push(ll);
    }
    Ok(out)
}

/// Emit strictly prior-free `LibraryEvidenceRecord`s from the Beta-Binomial molecule-count model.
#[allow(clippy::too_many_arguments)]
pub fn compute_beta_binomial_evidence(
    library_id: &LibraryId,
    individual_id: &IndividualId,
    stable_uid: &StableUid,
    marker_id: &MarkerId,
    ploidy: u8,
    allele_a: &str,
    allele_b: &str,
    count_a: u64,
    count_b: u64,
    params: &LibraryGlParams,
) -> Result<Vec<LibraryEvidenceRecord>> {
    let gls = beta_binomial_gl_vector(count_a, count_b, ploidy, allele_a, allele_b, params)?;
    Ok(gls
        .into_iter()
        .enumerate()
        .map(|(g, log_likelihood)| LibraryEvidenceRecord {
            library_id: library_id.clone(),
            individual_id: individual_id.clone(),
            stable_uid: stable_uid.clone(),
            marker_id: marker_id.clone(),
            dosage: g as u8,
            log_likelihood,
        })
        .collect())
}

/// Presence/absence observation $Y_{u,l} \in \{A, B, AB, 0\}$ in a fragment-decorrelated block $u$.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BlockObservation {
    Neither,
    OnlyA,
    OnlyB,
    BothAB,
}

impl BlockObservation {
    pub fn from_counts(count_a: u64, count_b: u64) -> Self {
        match (count_a > 0, count_b > 0) {
            (false, false) => Self::Neither,
            (true, false) => Self::OnlyA,
            (false, true) => Self::OnlyB,
            (true, true) => Self::BothAB,
        }
    }
}

/// Observation at one fragment-decorrelated block $u$ with relative sensitivity $r_u > 0$.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SignatureBlockObs {
    pub block_index: u16,
    pub relative_weight_r_u: f64,
    pub obs: BlockObservation,
}

/// (b) Decorrelated signature-block detection log-likelihood vector over $g = 0..=p_i$
/// (low-coverage Tier 3 and fragmented libraries):
/// $\ell_{i,l}(g) = \sum_{u=1}^U \ln P(Y_{u,l} \mid g; \mu_l, r_u, e_l, E_l, c_l, q_l)$.
pub fn decorrelated_block_gl_vector(
    blocks: &[SignatureBlockObs],
    ploidy: u8,
    allele_a: &str,
    allele_b: &str,
    params: &LibraryGlParams,
) -> Result<Vec<f64>> {
    if ploidy == 0 {
        bail!("ploidy must be >= 1");
    }
    let mut out = vec![0.0f64; ploidy as usize + 1];
    if blocks.is_empty() || params.mu_depth <= 0.0 {
        return Ok(out);
    }

    for g in 0..=ploidy {
        let f = expected_alt_prob_f(g, ploidy, allele_a, allele_b, params);
        let mut total_ll = 0.0f64;

        for blk in blocks {
            let lambda_u = (params.mu_depth * blk.relative_weight_r_u.max(0.0)).max(1e-12);
            let p_a = (1.0 - (-lambda_u * (1.0 - f)).exp()).clamp(1e-12, 1.0 - 1e-12);
            let p_b = (1.0 - (-lambda_u * f).exp()).clamp(1e-12, 1.0 - 1e-12);

            let log_p = match blk.obs {
                BlockObservation::OnlyA => p_a.ln() + (1.0 - p_b).ln(),
                BlockObservation::OnlyB => (1.0 - p_a).ln() + p_b.ln(),
                BlockObservation::BothAB => p_a.ln() + p_b.ln(),
                BlockObservation::Neither => (1.0 - p_a).ln() + (1.0 - p_b).ln(),
            };
            total_ll += log_p;
        }
        out[g as usize] = total_ll;
    }

    Ok(out)
}

/// Emit strictly prior-free `LibraryEvidenceRecord`s from the decorrelated signature-block model.
#[allow(clippy::too_many_arguments)]
pub fn compute_decorrelated_block_evidence(
    library_id: &LibraryId,
    individual_id: &IndividualId,
    stable_uid: &StableUid,
    marker_id: &MarkerId,
    ploidy: u8,
    allele_a: &str,
    allele_b: &str,
    blocks: &[SignatureBlockObs],
    params: &LibraryGlParams,
) -> Result<Vec<LibraryEvidenceRecord>> {
    let gls = decorrelated_block_gl_vector(blocks, ploidy, allele_a, allele_b, params)?;
    Ok(gls
        .into_iter()
        .enumerate()
        .map(|(g, log_likelihood)| LibraryEvidenceRecord {
            library_id: library_id.clone(),
            individual_id: individual_id.clone(),
            stable_uid: stable_uid.clone(),
            marker_id: marker_id.clone(),
            dosage: g as u8,
            log_likelihood,
        })
        .collect())
}

/// Partition per-signature hit counts `(block_index, allele_idx, count)` into $U$ decorrelated
/// block observations with normalized relative sensitivity weights $r_u$ (mean $= 1.0$).
pub fn aggregate_signature_blocks(
    sig_hits: &[(u16, u16, u64)],
    all_block_indices: &[u16],
) -> Vec<SignatureBlockObs> {
    let mut by_block: BTreeMap<u16, (u64, u64, usize)> = BTreeMap::new();
    for &b in all_block_indices {
        by_block.entry(b).or_insert((0, 0, 0)).2 += 1;
    }
    for &(b, allele_idx, cnt) in sig_hits {
        let e = by_block.entry(b).or_insert((0, 0, 1));
        if allele_idx == 0 {
            e.0 += cnt;
        } else if allele_idx == 1 {
            e.1 += cnt;
        }
    }
    if by_block.is_empty() {
        return Vec::new();
    }
    let total_sigs: usize = by_block.values().map(|v| v.2.max(1)).sum();
    let mean_sigs = (total_sigs as f64) / (by_block.len() as f64);

    by_block
        .into_iter()
        .map(|(block_index, (ca, cb, n_sigs))| SignatureBlockObs {
            block_index,
            relative_weight_r_u: (n_sigs.max(1) as f64) / mean_sigs.max(1e-9),
            obs: BlockObservation::from_counts(ca, cb),
        })
        .collect()
}

/// Per-marker molecule counts used by the ploidy / aneuploidy diagnostic.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MarkerAlleleCounts {
    pub allele_a: String,
    pub allele_b: String,
    pub count_a: u64,
    pub count_b: u64,
}

/// Block-level input for candidate ploidy evaluation across $p \in \{1, 2, 3, 4\}$.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockPloidyInput {
    pub stable_uid: StableUid,
    pub chrom: String,
    /// Observed block read/molecule depth (in same units as `expected_haploid_depth`).
    pub observed_depth: f64,
    /// Cohort-calibrated expected depth per 1x haploid chromosome copy ($\mu_{\mathrm{hap}}$).
    pub expected_haploid_depth: f64,
    /// Effective number of independent depth windows in this block (default `1.0`).
    pub effective_depth_bins: f64,
    /// Depth negative-binomial overdispersion $\phi_{\mathrm{depth}} \ge 0$.
    pub depth_overdispersion: f64,
    /// Allelic counts at polymorphic markers inside this block.
    pub marker_counts: Vec<MarkerAlleleCounts>,
}

/// Block-level ploidy / segmental dosage diagnostic output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockPloidyDiagnostic {
    pub stable_uid: StableUid,
    pub chrom: String,
    /// Total log-likelihood for each candidate ploidy $(p, \ell(p))$ for $p \in \{1,2,3,4\}$.
    pub log_likelihoods: [(u8, f64); 4],
    /// Log-likelihood ratio $\ell(p) - \ell(2)$ relative to diploid baseline for $p \in \{1,2,3,4\}$.
    pub llr_by_ploidy: [(u8, f64); 4],
    pub best_ploidy: u8,
    pub llr_best_vs_diploid: f64,
    pub depth_llr_vs_diploid: f64,
    pub balance_llr_vs_diploid: f64,
}

/// Chromosome-level ploidy / aneuploidy diagnostic output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChromosomePloidyDiagnostic {
    pub chrom: String,
    pub block_diagnostics: Vec<BlockPloidyDiagnostic>,
    pub log_likelihoods: [(u8, f64); 4],
    pub llr_by_ploidy: [(u8, f64); 4],
    pub best_ploidy: u8,
    pub llr_best_vs_diploid: f64,
    pub is_aneuploid_or_polyploid: bool,
}

pub const CANDIDATE_PLOIDIES: [u8; 4] = [1, 2, 3, 4];

#[inline]
pub fn nb_or_poisson_depth_log_pmf(k: f64, mu: f64, phi: f64) -> f64 {
    let k = k.max(0.0);
    let mu = mu.max(1e-9);
    let phi = phi.max(0.0);
    if phi <= 1e-9 {
        k * mu.ln() - mu - ln_gamma(k + 1.0)
    } else {
        let r = (1.0 / phi).max(1e-9);
        let p_r = r / (r + mu);
        let p_mu = mu / (r + mu);
        ln_gamma(k + r) - ln_gamma(r) - ln_gamma(k + 1.0) + r * p_r.ln() + k * p_mu.ln()
    }
}

/// (c) Evaluate candidate ploidies $p \in \{1, 2, 3, 4\}$ at a single colinear block
/// combining normalized block depth and Beta-Binomial allelic balance across markers.
pub fn diagnose_block_ploidy(
    input: &BlockPloidyInput,
    params: &LibraryGlParams,
) -> Result<BlockPloidyDiagnostic> {
    if input.expected_haploid_depth <= 0.0 {
        bail!("expected_haploid_depth must be > 0");
    }

    let bins = input.effective_depth_bins.max(0.0);
    let mut depth_lls = [0.0f64; 4];
    let mut balance_lls = [0.0f64; 4];
    let mut total_lls = [0.0f64; 4];

    for (idx, &p) in CANDIDATE_PLOIDIES.iter().enumerate() {
        let mu_p = (p as f64) * input.expected_haploid_depth;
        let d_ll = bins * nb_or_poisson_depth_log_pmf(input.observed_depth, mu_p, input.depth_overdispersion);

        let mut bal_ll = 0.0f64;
        let occam = ((p as f64) + 1.0).ln();
        for mc in &input.marker_counts {
            if mc.count_a + mc.count_b == 0 {
                continue;
            }
            let gls = beta_binomial_gl_vector(
                mc.count_a,
                mc.count_b,
                p,
                &mc.allele_a,
                &mc.allele_b,
                params,
            )?;
            bal_ll += logsumexp(&gls) - occam;
        }

        depth_lls[idx] = d_ll;
        balance_lls[idx] = bal_ll;
        total_lls[idx] = d_ll + bal_ll;
    }

    let ll_dip = total_lls[1]; // index 1 == ploidy 2
    let mut best_idx = 1usize;
    for i in 0..4 {
        if total_lls[i] > total_lls[best_idx] {
            best_idx = i;
        }
    }

    Ok(BlockPloidyDiagnostic {
        stable_uid: input.stable_uid.clone(),
        chrom: input.chrom.clone(),
        log_likelihoods: [
            (1, total_lls[0]),
            (2, total_lls[1]),
            (3, total_lls[2]),
            (4, total_lls[3]),
        ],
        llr_by_ploidy: [
            (1, total_lls[0] - ll_dip),
            (2, 0.0),
            (3, total_lls[2] - ll_dip),
            (4, total_lls[3] - ll_dip),
        ],
        best_ploidy: CANDIDATE_PLOIDIES[best_idx],
        llr_best_vs_diploid: total_lls[best_idx] - ll_dip,
        depth_llr_vs_diploid: depth_lls[best_idx] - depth_lls[1],
        balance_llr_vs_diploid: balance_lls[best_idx] - balance_lls[1],
    })
}

/// Evaluate chromosome-level ploidy / aneuploidy across all blocks grouped by `chrom`.
pub fn diagnose_chromosome_ploidies(
    blocks: &[BlockPloidyInput],
    params: &LibraryGlParams,
    aneuploidy_llr_threshold: f64,
) -> Result<Vec<ChromosomePloidyDiagnostic>> {
    let mut by_chrom: BTreeMap<String, Vec<&BlockPloidyInput>> = BTreeMap::new();
    for b in blocks {
        by_chrom.entry(b.chrom.clone()).or_default().push(b);
    }

    let mut out = Vec::with_capacity(by_chrom.len());
    for (chrom, blk_list) in by_chrom {
        let mut blk_diags = Vec::with_capacity(blk_list.len());
        let mut sum_lls = [0.0f64; 4];

        for blk in blk_list {
            let d = diagnose_block_ploidy(blk, params)?;
            for i in 0..4 {
                sum_lls[i] += d.log_likelihoods[i].1;
            }
            blk_diags.push(d);
        }

        let ll_dip = sum_lls[1];
        let mut best_idx = 1usize;
        for i in 0..4 {
            if sum_lls[i] > sum_lls[best_idx] {
                best_idx = i;
            }
        }
        let best_ploidy = CANDIDATE_PLOIDIES[best_idx];
        let llr_best = sum_lls[best_idx] - ll_dip;

        out.push(ChromosomePloidyDiagnostic {
            chrom,
            block_diagnostics: blk_diags,
            log_likelihoods: [
                (1, sum_lls[0]),
                (2, sum_lls[1]),
                (3, sum_lls[2]),
                (4, sum_lls[3]),
            ],
            llr_by_ploidy: [
                (1, sum_lls[0] - ll_dip),
                (2, 0.0),
                (3, sum_lls[2] - ll_dip),
                (4, sum_lls[3] - ll_dip),
            ],
            best_ploidy,
            llr_best_vs_diploid: llr_best,
            is_aneuploid_or_polyploid: best_ploidy != 2 && llr_best >= aneuploidy_llr_threshold,
        });
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_beta_binomial_arbitrary_ploidy_and_reference_bias() {
        let params = LibraryGlParams {
            mu_depth: 30.0,
            error_rate: 0.002,
            overdispersion_phi: 0.01,
            allelic_bias: 0.5,
            contam_rate: 0.0,
            contam_alt_freq: 0.0,
            damage_matrix: DamageMatrix::isotropic(0.002),
        };

        // Tetraploid (ploidy = 4), true dosage g = 1 (25% alt): 75 ref, 25 alt
        let ev = compute_beta_binomial_evidence(
            &LibraryId::new("lib1"),
            &IndividualId::new("ind1"),
            &StableUid::new("uid_1"),
            &MarkerId::new("m1"),
            4,
            "A",
            "G",
            75,
            25,
            &params,
        )
        .unwrap();
        assert_eq!(ev.len(), 5);
        let best = ev
            .iter()
            .max_by(|a, b| a.log_likelihood.total_cmp(&b.log_likelihood))
            .unwrap();
        assert_eq!(best.dosage, 1);

        // Zero counts -> strictly flat 0.0
        let flat = beta_binomial_gl_vector(0, 0, 2, "A", "G", &params).unwrap();
        assert_eq!(flat, vec![0.0, 0.0, 0.0]);
    }

    #[test]
    fn test_damage_matrix_protects_ancient_c_to_t_homozygotes() {
        assert!(is_damage_confounded_alleles("C", "T"));
        assert!(is_damage_confounded_alleles("G", "A"));
        assert!(!is_damage_confounded_alleles("A", "C"));

        // Heavily damaged Tier 3 library (30% C->T deamination)
        let dmg = DamageMatrix::with_deamination(0.002, 0.30, 0.30);
        let params_dmg = LibraryGlParams {
            mu_depth: 10.0,
            error_rate: 0.002,
            overdispersion_phi: 0.005,
            allelic_bias: 0.5,
            contam_rate: 0.0,
            contam_alt_freq: 0.0,
            damage_matrix: dmg,
        };
        let params_nodmg = LibraryGlParams::default();

        // Observed 8 C, 2 T at C/T marker: without damage model g=1 wins; with 30% C->T damage g=0 is competitive/favored!
        let gl_nodmg = beta_binomial_gl_vector(8, 2, 2, "C", "T", &params_nodmg).unwrap();
        let gl_dmg = beta_binomial_gl_vector(8, 2, 2, "C", "T", &params_dmg).unwrap();
        assert!(gl_nodmg[1] > gl_nodmg[0]);
        assert!(
            gl_dmg[0] > gl_nodmg[0] + 3.0,
            "damage-aware likelihood for g=0 must rise dramatically under C->T damage"
        );
        assert!(gl_dmg[0] > gl_dmg[1]);
    }

    #[test]
    fn test_decorrelated_signature_block_model_tier3() {
        let params = LibraryGlParams {
            mu_depth: 0.8, // ultra-low Tier 3 coverage
            error_rate: 0.002,
            overdispersion_phi: 0.0,
            allelic_bias: 0.5,
            contam_rate: 0.0,
            contam_alt_freq: 0.0,
            damage_matrix: DamageMatrix::isotropic(0.002),
        };

        // 4 decorrelated blocks: 2 OnlyA, 2 OnlyB -> strongly heterozygous (g=1 in diploid)
        let blocks = vec![
            SignatureBlockObs {
                block_index: 0,
                relative_weight_r_u: 1.0,
                obs: BlockObservation::OnlyA,
            },
            SignatureBlockObs {
                block_index: 1,
                relative_weight_r_u: 1.0,
                obs: BlockObservation::OnlyB,
            },
            SignatureBlockObs {
                block_index: 2,
                relative_weight_r_u: 1.0,
                obs: BlockObservation::OnlyA,
            },
            SignatureBlockObs {
                block_index: 3,
                relative_weight_r_u: 1.0,
                obs: BlockObservation::OnlyB,
            },
        ];

        let gl = decorrelated_block_gl_vector(&blocks, 2, "A", "C", &params).unwrap();
        assert!(gl[1] > gl[0] + 5.0);
        assert!(gl[1] > gl[2] + 5.0);

        // 4 OnlyA -> strongly hom-ref (g=0)
        let blocks_a = vec![
            SignatureBlockObs {
                block_index: 0,
                relative_weight_r_u: 1.0,
                obs: BlockObservation::OnlyA,
            };
            4
        ];
        let gl_a = decorrelated_block_gl_vector(&blocks_a, 2, "A", "C", &params).unwrap();
        assert!(gl_a[0] > gl_a[1]);
        assert!(gl_a[0] > gl_a[2]);
    }

    #[test]
    fn test_ploidy_aneuploidy_diagnostic_detects_triploid_and_hemizygous_del() {
        let params = LibraryGlParams::default();

        // Triploid chromosome: 3x haploid depth + 1/3 and 2/3 allelic balance
        let triploid_blocks: Vec<BlockPloidyInput> = (0..3)
            .map(|i| BlockPloidyInput {
                stable_uid: StableUid::new(format!("seg_tri_{}", i)),
                chrom: "chr3".into(),
                observed_depth: 45.0,
                expected_haploid_depth: 15.0,
                effective_depth_bins: 2.0,
                depth_overdispersion: 0.02,
                marker_counts: vec![
                    MarkerAlleleCounts {
                        allele_a: "A".into(),
                        allele_b: "G".into(),
                        count_a: 30,
                        count_b: 15,
                    },
                    MarkerAlleleCounts {
                        allele_a: "C".into(),
                        allele_b: "A".into(),
                        count_a: 15,
                        count_b: 30,
                    },
                ],
            })
            .collect();

        // Normal diploid chromosome: 2x haploid depth + 1/2 allelic balance
        let diploid_blocks = vec![BlockPloidyInput {
            stable_uid: StableUid::new("seg_dip_0"),
            chrom: "chr1".into(),
            observed_depth: 30.0,
            expected_haploid_depth: 15.0,
            effective_depth_bins: 2.0,
            depth_overdispersion: 0.02,
            marker_counts: vec![MarkerAlleleCounts {
                allele_a: "A".into(),
                allele_b: "G".into(),
                count_a: 15,
                count_b: 15,
            }],
        }];

        // Hemizygous segmental deletion (p = 1)
        let del_block = BlockPloidyInput {
            stable_uid: StableUid::new("seg_del"),
            chrom: "chr2".into(),
            observed_depth: 15.0,
            expected_haploid_depth: 15.0,
            effective_depth_bins: 2.0,
            depth_overdispersion: 0.02,
            marker_counts: vec![MarkerAlleleCounts {
                allele_a: "A".into(),
                allele_b: "G".into(),
                count_a: 15,
                count_b: 0,
            }],
        };

        let mut all = triploid_blocks;
        all.extend(diploid_blocks);
        all.push(del_block);

        let diags = diagnose_chromosome_ploidies(&all, &params, 3.0).unwrap();
        let chr1 = diags.iter().find(|d| d.chrom == "chr1").unwrap();
        let chr2 = diags.iter().find(|d| d.chrom == "chr2").unwrap();
        let chr3 = diags.iter().find(|d| d.chrom == "chr3").unwrap();

        assert_eq!(chr1.best_ploidy, 2);
        assert!(!chr1.is_aneuploid_or_polyploid);

        assert_eq!(chr2.best_ploidy, 1);
        assert!(chr2.is_aneuploid_or_polyploid);
        assert!(chr2.llr_best_vs_diploid > 3.0);

        assert_eq!(chr3.best_ploidy, 3);
        assert!(chr3.is_aneuploid_or_polyploid);
        assert!(chr3.llr_best_vs_diploid > 5.0);
    }
}
