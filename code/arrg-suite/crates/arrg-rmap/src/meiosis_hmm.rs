use crate::model::{
    haldane_dtheta_dmorgan, haldane_theta, HomologyMapInterval, PairKaryotypeState, RecombinationModel,
};
use arrg_core::math::{logaddexp, logsumexp};
use arrg_core::{GenotypeGlRecord, GenotypePosteriorRecord, IndividualId, MarkerId};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Parameters controlling the transient non-crossover gene-conversion (NCO) state
/// and the pedigree-error escape hatch in the 4-state meiosis HMM.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct NcoParams {
    /// NCO tract initiation rate per bp (typical ~1e-6 to 1e-5 / bp).
    pub nco_init_rate_per_bp: f64,
    /// Mean NCO conversion tract stay-length ℓ_NCO in bp (typical ~500 - 2000 bp).
    pub ell_nco_bp: f64,
    /// Background copying leakage / genotyping-error escape hatch ε_ped > 0.
    pub pedigree_leakage_eps: f64,
}

impl Default for NcoParams {
    fn default() -> Self {
        Self {
            nco_init_rate_per_bp: 5e-6,
            ell_nco_bp: 1_000.0,
            pedigree_leakage_eps: 1e-3,
        }
    }
}

/// Posterior probability weights over ordered parental haplotypes `(hap0_allele, hap1_allele)`
/// for a biallelic marker: `[(0,0), (0,1), (1,0), (1,1)]`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct OrderedPhaseWeights {
    pub probs: [f64; 4],
}

impl OrderedPhaseWeights {
    pub fn normalized(probs: [f64; 4]) -> Self {
        let sum: f64 = probs.iter().map(|&p| p.max(0.0)).sum();
        if sum <= 0.0 {
            Self { probs: [0.25; 4] }
        } else {
            Self {
                probs: [
                    probs[0].max(0.0) / sum,
                    probs[1].max(0.0) / sum,
                    probs[2].max(0.0) / sum,
                    probs[3].max(0.0) / sum,
                ],
            }
        }
    }

    /// Constructs ordered phase weights directly from immutable parental `GL` (log-likelihoods
    /// for dosages 0, 1, 2) and optional phasing posterior `(hap1_allele, phase_prob)`.
    pub fn from_parent_gl_and_phase(
        parent_gl: [f64; 3],
        hap1_allele_hint: Option<u16>,
        phase_prob: f64,
    ) -> Self {
        let lse = logsumexp(&parent_gl);
        let p_dos = if lse.is_finite() {
            [
                (parent_gl[0] - lse).exp(),
                (parent_gl[1] - lse).exp(),
                (parent_gl[2] - lse).exp(),
            ]
        } else {
            [1.0 / 3.0; 3]
        };

        let p_ph = phase_prob.clamp(0.5, 1.0);
        let (w01, w10) = match hap1_allele_hint {
            Some(0) => (p_dos[1] * p_ph, p_dos[1] * (1.0 - p_ph)),
            Some(1) => (p_dos[1] * (1.0 - p_ph), p_dos[1] * p_ph),
            _ => (0.5 * p_dos[1], 0.5 * p_dos[1]),
        };
        Self::normalized([p_dos[0], w01, w10, p_dos[2]])
    }
}

/// Marker observation in a single parent->offspring meiosis along the homology axis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeiosisMarkerObservation {
    pub marker_id: Option<MarkerId>,
    pub pos_bp: f64,
    pub parent_phase: OrderedPhaseWeights,
    /// Offspring immutable genotype log-likelihoods `[gl(0), gl(1), gl(2)]`.
    pub offspring_gl: [f64; 3],
    /// Probability that the *other* parental gamete carries the alt allele (1).
    /// E.g., `0.0` for homozygous-ref backcross tester, `1.0` for homozygous-alt, `0.5` for F1/outcross.
    pub other_parent_alt_freq: f64,
}

/// Specification of one parent->offspring meiosis for Source 5 likelihood evaluation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeiosisCrossSpec {
    pub family_id: String,
    pub parent_id: IndividualId,
    pub offspring_id: IndividualId,
    pub meiotic_class: Option<String>,
    pub parent_karyotype: PairKaryotypeState,
    pub observations: Vec<MeiosisMarkerObservation>,
}

/// Helper to build `MeiosisMarkerObservation`s from `GenotypeGlRecord` + `GenotypePosteriorRecord` tables.
pub fn build_meiosis_observations_from_records(
    parent_id: &IndividualId,
    offspring_id: &IndividualId,
    marker_positions: &[(MarkerId, f64)],
    gls: &[GenotypeGlRecord],
    parent_posteriors: &[GenotypePosteriorRecord],
    other_parent_alt_freq: f64,
) -> Vec<MeiosisMarkerObservation> {
    let mut parent_gl_map: HashMap<&MarkerId, [f64; 3]> = HashMap::new();
    let mut off_gl_map: HashMap<&MarkerId, [f64; 3]> = HashMap::new();
    for g in gls {
        if &g.individual_id == parent_id && g.dosage <= 2 {
            let entry = parent_gl_map
                .entry(&g.marker_id)
                .or_insert([f64::NEG_INFINITY; 3]);
            entry[g.dosage as usize] = g.log_likelihood;
        } else if &g.individual_id == offspring_id && g.dosage <= 2 {
            let entry = off_gl_map
                .entry(&g.marker_id)
                .or_insert([f64::NEG_INFINITY; 3]);
            entry[g.dosage as usize] = g.log_likelihood;
        }
    }

    let mut phase_map: HashMap<&MarkerId, (Option<u16>, f64)> = HashMap::new();
    for p in parent_posteriors {
        if &p.individual_id == parent_id && p.dosage == 1 {
            phase_map.insert(&p.marker_id, (p.hap1_allele, p.phase_prob));
        }
    }

    let mut obs = Vec::new();
    let mut sorted_markers: Vec<(&MarkerId, f64)> =
        marker_positions.iter().map(|(m, pos)| (m, *pos)).collect();
    sorted_markers.sort_by(|a, b| a.1.total_cmp(&b.1));

    for (mid, pos_bp) in sorted_markers {
        if let (Some(&p_gl), Some(&o_gl)) = (parent_gl_map.get(mid), off_gl_map.get(mid)) {
            let (h1, ph_prob) = phase_map.get(mid).copied().unwrap_or((None, 0.5));
            obs.push(MeiosisMarkerObservation {
                marker_id: Some(mid.clone()),
                pos_bp,
                parent_phase: OrderedPhaseWeights::from_parent_gl_and_phase(p_gl, h1, ph_prob),
                offspring_gl: o_gl,
                other_parent_alt_freq,
            });
        }
    }
    obs
}

/// Interval-to-step overlap weights `(interval_idx, weight)` for a marker step `[pos_prev, pos_next]`.
/// Ensures zero-width homology junctions (`TIGHT` / `DARK_SPAN`) between `pos_prev` and `pos_next`
/// receive full weight `1.0` without distorting coordinates.
pub fn step_interval_weights(
    intervals: &[HomologyMapInterval],
    pos_prev: f64,
    pos_next: f64,
    is_last_step: bool,
) -> Vec<(usize, f64)> {
    let mut weights = Vec::new();
    if pos_next < pos_prev {
        return weights;
    }
    for (idx, iv) in intervals.iter().enumerate() {
        let len = iv.right - iv.left;
        if len <= 0.0 {
            let x = iv.left;
            let in_step = if is_last_step {
                x >= pos_prev && x <= pos_next
            } else {
                x >= pos_prev && x < pos_next
            };
            if in_step {
                weights.push((idx, 1.0));
            }
        } else {
            let lo = pos_prev.max(iv.left);
            let hi = pos_next.min(iv.right);
            if hi > lo {
                weights.push((idx, (hi - lo) / len));
            }
        }
    }
    weights
}

/// Output of the 4-state (2-homolog + transient NCO) meiosis HMM forward-backward pass.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeiosisHmmResult {
    pub log_likelihood: f64,
    /// Per-marker state posterior `[P(h0,norm), P(h1,norm), P(h0,nco), P(h1,nco)]`.
    pub state_posteriors: Vec<[f64; 4]>,
    pub expected_crossovers: f64,
    pub expected_ncos: f64,
    /// Per-step posterior expected background crossover switch probability (length `M - 1`).
    pub step_expected_co: Vec<f64>,
    /// Per-step exact derivative `∂ log L / ∂ theta_m` (length `M - 1`).
    pub d_log_lik_d_theta: Vec<f64>,
    /// Exact gradient `∂ log L / ∂ log(ΔM_{0,t})` per interval `t`.
    pub grad_log_dm0: Vec<f64>,
    /// Exact gradient `∂ log L / ∂ log(η)` for the meiosis's biological scaling factor.
    pub grad_log_eta: f64,
    /// Log-likelihood ratio vs unlinked / mislabeled-pedigree null (`θ = 0.5`).
    pub pedigree_conflict_llr: f64,
}

/// Computes log emission `log P(D_P, D_off | transmitted_homolog v ∈ {0, 1})`
/// integrating over parental ordered phase posteriors, offspring GLs, and leakage `eps`.
fn meiosis_log_emissions(obs: &MeiosisMarkerObservation, leakage_eps: f64) -> [f64; 2] {
    let q_alt = obs.other_parent_alt_freq.clamp(0.0, 1.0);
    let q_ref = 1.0 - q_alt;

    let max_gl = obs
        .offspring_gl
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let off_l = if max_gl.is_finite() {
        [
            (obs.offspring_gl[0] - max_gl).exp(),
            (obs.offspring_gl[1] - max_gl).exp(),
            (obs.offspring_gl[2] - max_gl).exp(),
        ]
    } else {
        [1.0, 1.0, 1.0]
    };

    // Likelihood given transmitted parental gamete allele a_tx ∈ {0, 1}:
    let lik_tx0 = q_ref * off_l[0] + q_alt * off_l[1];
    let lik_tx1 = q_ref * off_l[1] + q_alt * off_l[2];
    let lik_unif = 0.5 * (lik_tx0 + lik_tx1);

    let w = &obs.parent_phase.probs; // [(0,0), (0,1), (1,0), (1,1)]
    let raw_v0 = (w[0] + w[1]) * lik_tx0 + (w[2] + w[3]) * lik_tx1;
    let raw_v1 = (w[0] + w[2]) * lik_tx0 + (w[1] + w[3]) * lik_tx1;

    let eps = leakage_eps.clamp(1e-9, 0.25);
    let e0 = ((1.0 - eps) * raw_v0 + eps * lik_unif).max(1e-300);
    let e1 = ((1.0 - eps) * raw_v1 + eps * lik_unif).max(1e-300);

    let offset = if max_gl.is_finite() { max_gl } else { 0.0 };
    [e0.ln() + offset, e1.ln() + offset]
}

/// Builds the 4x4 transition matrix for the 2-homolog + transient NCO meiosis HMM.
/// Uses the exact continuous-time Markov chain (CTMC) transition probabilities for
/// NCO tract initiation rate `ρ_NCO` and termination rate `1 / ℓ_NCO` over distance `dx_bp`.
/// State indexing:
///   0: background 0, normal (expresses hap 0)
///   1: background 1, normal (expresses hap 1)
///   2: background 0, transient NCO (expresses hap 1)
///   3: background 1, transient NCO (expresses hap 0)
fn build_nco_transition_matrix(
    theta: f64,
    dx_bp: f64,
    nco: &NcoParams,
) -> [[f64; 4]; 4] {
    let th = theta.clamp(1e-12, 0.5);
    let stay_bg = (1.0 - th).max(1e-12);
    let dx = dx_bp.max(0.0);

    let rho = nco.nco_init_rate_per_bp.max(0.0);
    let mu = if nco.ell_nco_bp > 0.0 {
        1.0 / nco.ell_nco_bp
    } else {
        1.0
    };
    let rate_sum = rho + mu;
    let pi_nco = if rate_sum > 0.0 {
        (rho / rate_sum).clamp(1e-12, 0.25)
    } else {
        1e-12
    };
    let exp_decay = (-rate_sum * dx).exp();

    // Exact 2-state CTMC transitions for the NCO tract process:
    let p_norm_to_nco = (pi_nco * (1.0 - exp_decay)).clamp(1e-12, 0.25);
    let p_norm_to_norm = (1.0 - p_norm_to_nco).max(1e-12);
    let p_nco_to_nco = (pi_nco + (1.0 - pi_nco) * exp_decay).clamp(1e-12, 1.0 - 1e-12);
    let p_nco_to_norm = (1.0 - p_nco_to_nco).max(1e-12);

    [
        // From (0, norm):
        [
            stay_bg * p_norm_to_norm,
            th * p_norm_to_norm,
            stay_bg * p_norm_to_nco,
            th * p_norm_to_nco,
        ],
        // From (1, norm):
        [
            th * p_norm_to_norm,
            stay_bg * p_norm_to_norm,
            th * p_norm_to_nco,
            stay_bg * p_norm_to_nco,
        ],
        // From (0, nco):
        [
            stay_bg * p_nco_to_norm,
            th * p_norm_to_norm,
            stay_bg * p_nco_to_nco,
            th * p_norm_to_nco,
        ],
        // From (1, nco):
        [
            th * p_norm_to_norm,
            stay_bg * p_nco_to_norm,
            th * p_norm_to_nco,
            stay_bg * p_nco_to_nco,
        ],
    ]
}

fn state_bg(s: usize) -> usize {
    match s {
        0 | 2 => 0,
        _ => 1,
    }
}

/// Evaluates the exact 4-state (2-homolog + transient NCO) meiosis HMM forward-backward pass.
pub fn evaluate_meiosis_hmm(
    model: &RecombinationModel,
    cross: &MeiosisCrossSpec,
    nco: &NcoParams,
) -> MeiosisHmmResult {
    let n_iv = model.intervals.len();
    let m = cross.observations.len();
    if m == 0 {
        return MeiosisHmmResult {
            log_likelihood: 0.0,
            state_posteriors: Vec::new(),
            expected_crossovers: 0.0,
            expected_ncos: 0.0,
            step_expected_co: Vec::new(),
            d_log_lik_d_theta: Vec::new(),
            grad_log_dm0: vec![0.0; n_iv],
            grad_log_eta: 0.0,
            pedigree_conflict_llr: 0.0,
        };
    }

    let pi_nco_eq = ((nco.nco_init_rate_per_bp * nco.ell_nco_bp)
        / (1.0 + nco.nco_init_rate_per_bp * nco.ell_nco_bp))
        .clamp(1e-9, 0.25);
    let log_init = [
        (0.5 * (1.0 - pi_nco_eq)).ln(),
        (0.5 * (1.0 - pi_nco_eq)).ln(),
        (0.5 * pi_nco_eq).ln(),
        (0.5 * pi_nco_eq).ln(),
    ];

    // Map HMM state -> transmitted haplotype allele source:
    // states 0, 3 express hap 0; states 1, 2 express hap 1.
    let mut emit = Vec::with_capacity(m);
    for obs in &cross.observations {
        let [e0, e1] = meiosis_log_emissions(obs, nco.pedigree_leakage_eps);
        emit.push([e0, e1, e1, e0]);
    }

    let eta = model.scaling.eta_for_class(cross.meiotic_class.as_deref());
    let mut step_weights = Vec::with_capacity(m.saturating_sub(1));
    let mut step_dm_eff = Vec::with_capacity(m.saturating_sub(1));
    let mut step_thetas = Vec::with_capacity(m.saturating_sub(1));
    let mut log_trans = Vec::with_capacity(m.saturating_sub(1));

    for idx in 0..m.saturating_sub(1) {
        let p0 = cross.observations[idx].pos_bp;
        let p1 = cross.observations[idx + 1].pos_bp;
        let sw = step_interval_weights(&model.intervals, p0, p1, idx + 2 == m);
        let mut dm_eff = 0.0;
        for &(iv_idx, wt) in &sw {
            let kappa = model.interval_kappa(iv_idx, &cross.parent_karyotype);
            dm_eff += wt * eta * kappa * model.intervals[iv_idx].delta_m0;
        }
        let theta = haldane_theta(dm_eff);
        let trans = build_nco_transition_matrix(theta, (p1 - p0).max(0.0), nco);
        let mut ltrans = [[0.0_f64; 4]; 4];
        for r in 0..4 {
            for c in 0..4 {
                ltrans[r][c] = trans[r][c].max(1e-300).ln();
            }
        }
        step_weights.push(sw);
        step_dm_eff.push(dm_eff);
        step_thetas.push(theta);
        log_trans.push(ltrans);
    }

    // Forward pass
    let mut alpha = vec![[f64::NEG_INFINITY; 4]; m];
    for s in 0..4 {
        alpha[0][s] = log_init[s] + emit[0][s];
    }
    for t in 1..m {
        for s_next in 0..4 {
            let mut terms = [0.0; 4];
            for s_prev in 0..4 {
                terms[s_prev] = alpha[t - 1][s_prev] + log_trans[t - 1][s_prev][s_next];
            }
            alpha[t][s_next] = logsumexp(&terms) + emit[t][s_next];
        }
    }
    let log_lik = logsumexp(&alpha[m - 1]);

    // Backward pass
    let mut beta = vec![[0.0; 4]; m];
    for t in (0..m.saturating_sub(1)).rev() {
        for s_prev in 0..4 {
            let mut terms = [0.0; 4];
            for s_next in 0..4 {
                terms[s_next] = log_trans[t][s_prev][s_next] + emit[t + 1][s_next] + beta[t + 1][s_next];
            }
            beta[t][s_prev] = logsumexp(&terms);
        }
    }

    // State posteriors
    let mut state_posteriors = Vec::with_capacity(m);
    for t in 0..m {
        let mut p = [0.0; 4];
        for s in 0..4 {
            p[s] = (alpha[t][s] + beta[t][s] - log_lik).exp();
        }
        let sum: f64 = p.iter().sum();
        if sum > 0.0 {
            for v in &mut p {
                *v /= sum;
            }
        }
        state_posteriors.push(p);
    }

    // Step expected crossovers & NCO entries, plus exact Baum gradient w.r.t. θ_t
    let mut expected_crossovers = 0.0;
    let mut expected_ncos = 0.0;
    let mut step_expected_co = Vec::with_capacity(m.saturating_sub(1));
    let mut d_log_lik_d_theta = Vec::with_capacity(m.saturating_sub(1));
    let mut grad_log_dm0 = vec![0.0; n_iv];
    let mut grad_log_eta = 0.0;

    for t in 0..m.saturating_sub(1) {
        let mut p_switch = 0.0;
        let mut p_nco_entry = 0.0;
        for s_prev in 0..4 {
            for s_next in 0..4 {
                let xi = (alpha[t][s_prev]
                    + log_trans[t][s_prev][s_next]
                    + emit[t + 1][s_next]
                    + beta[t + 1][s_next]
                    - log_lik)
                    .exp();
                if state_bg(s_prev) != state_bg(s_next) {
                    p_switch += xi;
                }
                if s_prev < 2 && s_next >= 2 {
                    p_nco_entry += xi;
                }
            }
        }
        expected_crossovers += p_switch;
        expected_ncos += p_nco_entry;
        step_expected_co.push(p_switch);

        let th = step_thetas[t].clamp(1e-12, 0.5 - 1e-12);
        let d_theta = p_switch / th - (1.0 - p_switch) / (1.0 - th);
        d_log_lik_d_theta.push(d_theta);

        let dtheta_ddm = haldane_dtheta_dmorgan(step_dm_eff[t]);
        let d_dm_step = d_theta * dtheta_ddm;
        grad_log_eta += d_dm_step * step_dm_eff[t];

        for &(iv_idx, wt) in &step_weights[t] {
            let kappa = model.interval_kappa(iv_idx, &cross.parent_karyotype);
            let iv_contrib = wt * eta * kappa * model.intervals[iv_idx].delta_m0;
            grad_log_dm0[iv_idx] += d_dm_step * iv_contrib;
        }
    }

    // Unlinked / mislabeled-pedigree null log-likelihood (θ = 0.5 everywhere)
    let mut null_ll = 0.0;
    for t in 0..m {
        null_ll += logaddexp(emit[t][0], emit[t][1]) - std::f64::consts::LN_2;
    }

    MeiosisHmmResult {
        log_likelihood: log_lik,
        state_posteriors,
        expected_crossovers,
        expected_ncos,
        step_expected_co,
        d_log_lik_d_theta,
        grad_log_dm0,
        grad_log_eta,
        pedigree_conflict_llr: log_lik - null_ll,
    }
}

/// Complementary error function `erfc(x)` for exact 1-df chi-squared p-values.
/// Uses standard Abramowitz & Stegun 7.1.26 rational approximation (max error < 1.5e-7).
fn erfc_approx(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc_approx(-x);
    }
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    (poly * (-x * x).exp()).clamp(0.0, 1.0)
}

/// Per-locus Transmission Ratio Distortion (TRD) summary across progeny meioses.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TrdLocusStat {
    pub pos_bp: f64,
    pub interval_idx: usize,
    pub n_homolog_0: f64,
    pub n_homolog_1: f64,
    pub transmission_frac_0: f64,
    pub chi2_stat: f64,
    pub p_value: f64,
}

/// Computes per-locus Transmission Ratio Distortion (TRD) statistics across progeny meioses
/// by aggregating background homolog posterior probabilities `P(h = 0)` vs `P(h = 1)`.
pub fn compute_trd_stats(
    intervals: &[HomologyMapInterval],
    progeny_results: &[(&MeiosisCrossSpec, &MeiosisHmmResult)],
) -> Vec<TrdLocusStat> {
    if progeny_results.is_empty() {
        return Vec::new();
    }
    let n_obs = progeny_results[0].0.observations.len();
    let mut stats = Vec::with_capacity(n_obs);

    for m in 0..n_obs {
        let pos_bp = progeny_results[0].0.observations[m].pos_bp;
        let iv_idx = intervals
            .iter()
            .position(|iv| pos_bp >= iv.left && pos_bp <= iv.right)
            .unwrap_or(0);

        let mut n0 = 0.0;
        let mut n1 = 0.0;
        for (cross, res) in progeny_results {
            if m < cross.observations.len() && m < res.state_posteriors.len() {
                let p = res.state_posteriors[m];
                n0 += p[0] + p[2];
                n1 += p[1] + p[3];
            }
        }
        let tot = (n0 + n1).max(1e-12);
        let frac0 = n0 / tot;
        let chi2 = ((n0 - n1) * (n0 - n1)) / tot;
        let p_value = erfc_approx((0.5 * chi2).sqrt());
        stats.push(TrdLocusStat {
            pos_bp,
            interval_idx: iv_idx,
            n_homolog_0: n0,
            n_homolog_1: n1,
            transmission_frac_0: frac0,
            chi2_stat: chi2,
            p_value,
        });
    }
    stats
}

// =========================================================================
// Exact Haldane–Waddington g-Generation Selfing Markov Transition Matrix
// =========================================================================

/// Selfing generation specification starting from a doubly heterozygous F1 (`AB/ab`):
/// - `Finite(1)` = F2 (1 generation of selfing from F1)
/// - `Finite(g)` = F_{g+1} / S_g (g generations of selfing from F1)
/// - `RilLimit` = infinite-generation RIL limit (`g -> infinity`)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SelfingGenerationSpec {
    Finite(u16),
    RilLimit,
}

/// Computes exact single-locus marginal probabilities `[P(AA), P(Aa), P(aa)]`
/// after `gen` generations of selfing from an F1 heterozygote `Aa`.
pub fn haldane_waddington_marginal(gen: SelfingGenerationSpec) -> [f64; 3] {
    match gen {
        SelfingGenerationSpec::Finite(g) => {
            let p_het = 0.5_f64.powi(i32::from(g));
            let p_hom = 0.5 * (1.0 - p_het);
            [p_hom, p_het, p_hom]
        }
        SelfingGenerationSpec::RilLimit => [0.5, 0.0, 0.5],
    }
}

/// Computes the exact Haldane–Waddington two-locus joint genotype distribution
/// `P_g(G_1, G_2)` over `{AA, Aa, aa} x {AA, Aa, aa}` after `gen` selfing generations
/// from an F1 coupling heterozygote `AB/ab` with single-meiosis recombination fraction `c`.
pub fn haldane_waddington_joint(c: f64, gen: SelfingGenerationSpec) -> [[f64; 3]; 3] {
    let c = c.clamp(0.0, 0.5);
    let (p_par, q_rec, s_het, cr_sum) = match gen {
        SelfingGenerationSpec::Finite(0) => (0.0, 0.0, 0.0, 1.0),
        SelfingGenerationSpec::Finite(g) => {
            let gi = i32::from(g);
            let lam_plus = 0.5 * (1.0 - 2.0 * c + 2.0 * c * c);
            let lam_minus = 0.5 * (1.0 - 2.0 * c);

            let lp_g = lam_plus.powi(gi);
            let lm_g = lam_minus.powi(gi);
            let half_g = 0.5_f64.powi(gi);

            let cr = lp_g;
            let s = 2.0 * (half_g - lp_g);
            let pq_sum = 1.0 - cr - s;
            let q_minus_p = -((1.0 - 2.0 * c) / (1.0 + 2.0 * c)) * (1.0 - lm_g);
            let p = 0.5 * (pq_sum - q_minus_p);
            let q = 0.5 * (pq_sum + q_minus_p);
            (p.max(0.0), q.max(0.0), s.max(0.0), cr.max(0.0))
        }
        SelfingGenerationSpec::RilLimit => {
            let q = (2.0 * c) / (1.0 + 2.0 * c);
            let p = 1.0 / (1.0 + 2.0 * c);
            (p, q, 0.0, 0.0)
        }
    };

    [
        [0.5 * p_par, 0.25 * s_het, 0.5 * q_rec],
        [0.25 * s_het, cr_sum, 0.25 * s_het],
        [0.5 * q_rec, 0.25 * s_het, 0.5 * p_par],
    ]
}

/// Computes the exact Haldane–Waddington `g`-generation selfing Markov transition matrix
/// `T_{i,j} = P(G_t = j | G_{t-1} = i)` over `{AA, Aa, aa}` (indices `0=AA, 1=Aa, 2=aa`).
pub fn haldane_waddington_transition(c: f64, gen: SelfingGenerationSpec) -> [[f64; 3]; 3] {
    let joint = haldane_waddington_joint(c, gen);
    let mut trans = [[0.0; 3]; 3];
    for i in 0..3 {
        let row_sum: f64 = joint[i].iter().sum();
        if row_sum > 1e-15 {
            for j in 0..3 {
                trans[i][j] = (joint[i][j] / row_sum).clamp(0.0, 1.0);
            }
        } else {
            // At g = 0 (F1) or g -> inf (RIL), zero-probability states (hom at g=0, het at RIL)
            // fall back cleanly to self-retaining identity row.
            trans[i][i] = 1.0;
        }
    }
    trans
}

/// Observation for a selfed F2 / S_g / RIL progeny line along ordered loci.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SelfingLineObs {
    pub line_id: IndividualId,
    pub selfing_gen: SelfingGenerationSpec,
    pub meiotic_class: Option<String>,
    pub karyotype: PairKaryotypeState,
    /// Ordered markers `(pos_bp, [gl_AA, gl_Aa, gl_aa])`.
    /// Note: `gl_AA` corresponds to parental haplotype 0 homozygote, `gl_Aa` to het, `gl_aa` to hap 1 homozygote.
    pub marker_gls: Vec<(f64, [f64; 3])>,
}

/// Output of the 3-state Haldane–Waddington selfing HMM.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SelfingHmmResult {
    pub log_likelihood: f64,
    pub state_posteriors: Vec<[f64; 3]>,
    pub grad_log_dm0: Vec<f64>,
    pub grad_log_eta: f64,
}

/// Evaluates the exact 3-state `{AA, Aa, aa}` Haldane–Waddington forward-backward HMM
/// on a selfed F2/S_g/RIL line with analytical Baum gradients w.r.t. `log(ΔM_{0,t})` and `log(η)`.
pub fn evaluate_selfing_hmm(
    model: &RecombinationModel,
    line: &SelfingLineObs,
) -> SelfingHmmResult {
    let n_iv = model.intervals.len();
    let m = line.marker_gls.len();
    if m == 0 {
        return SelfingHmmResult {
            log_likelihood: 0.0,
            state_posteriors: Vec::new(),
            grad_log_dm0: vec![0.0; n_iv],
            grad_log_eta: 0.0,
        };
    }

    let marg = haldane_waddington_marginal(line.selfing_gen);
    let log_init = [
        marg[0].max(1e-300).ln(),
        marg[1].max(1e-300).ln(),
        marg[2].max(1e-300).ln(),
    ];

    let eta = model.scaling.eta_for_class(line.meiotic_class.as_deref());
    let mut step_weights = Vec::with_capacity(m.saturating_sub(1));
    let mut step_dm_eff = Vec::with_capacity(m.saturating_sub(1));
    let mut step_c = Vec::with_capacity(m.saturating_sub(1));
    let mut log_trans = Vec::with_capacity(m.saturating_sub(1));
    let mut dlog_trans_dc = Vec::with_capacity(m.saturating_sub(1));

    for idx in 0..m.saturating_sub(1) {
        let p0 = line.marker_gls[idx].0;
        let p1 = line.marker_gls[idx + 1].0;
        let sw = step_interval_weights(&model.intervals, p0, p1, idx + 2 == m);
        let mut dm_eff = 0.0;
        for &(iv_idx, wt) in &sw {
            let kappa = model.interval_kappa(iv_idx, &line.karyotype);
            dm_eff += wt * eta * kappa * model.intervals[iv_idx].delta_m0;
        }
        let c = haldane_theta(dm_eff).clamp(1e-9, 0.5 - 1e-9);
        let tmat = haldane_waddington_transition(c, line.selfing_gen);
        let eps_c = 1e-6_f64.min(0.25 * c).min(0.25 * (0.5 - c));
        let t_hi = haldane_waddington_transition((c + eps_c).min(0.5), line.selfing_gen);
        let t_lo = haldane_waddington_transition((c - eps_c).max(0.0), line.selfing_gen);

        let mut lt = [[0.0; 3]; 3];
        let mut dlt = [[0.0; 3]; 3];
        for r in 0..3 {
            for col in 0..3 {
                let val = tmat[r][col];
                lt[r][col] = if val > 0.0 {
                    val.ln()
                } else {
                    f64::NEG_INFINITY
                };
                if val > 1e-15 && eps_c > 0.0 {
                    let dt_dc = (t_hi[r][col] - t_lo[r][col]) / (2.0 * eps_c);
                    dlt[r][col] = dt_dc / val;
                }
            }
        }
        step_weights.push(sw);
        step_dm_eff.push(dm_eff);
        step_c.push(c);
        log_trans.push(lt);
        dlog_trans_dc.push(dlt);
    }

    let mut alpha = vec![[f64::NEG_INFINITY; 3]; m];
    for s in 0..3 {
        alpha[0][s] = log_init[s] + line.marker_gls[0].1[s];
    }
    for t in 1..m {
        for s_next in 0..3 {
            let mut terms = [0.0; 3];
            for s_prev in 0..3 {
                terms[s_prev] = alpha[t - 1][s_prev] + log_trans[t - 1][s_prev][s_next];
            }
            alpha[t][s_next] = logsumexp(&terms) + line.marker_gls[t].1[s_next];
        }
    }
    let log_lik = logsumexp(&alpha[m - 1]);

    let mut beta = vec![[0.0; 3]; m];
    for t in (0..m.saturating_sub(1)).rev() {
        for s_prev in 0..3 {
            let mut terms = [0.0; 3];
            for s_next in 0..3 {
                terms[s_next] =
                    log_trans[t][s_prev][s_next] + line.marker_gls[t + 1].1[s_next] + beta[t + 1][s_next];
            }
            beta[t][s_prev] = logsumexp(&terms);
        }
    }

    let mut state_posteriors = Vec::with_capacity(m);
    for t in 0..m {
        let mut p = [0.0; 3];
        for s in 0..3 {
            p[s] = (alpha[t][s] + beta[t][s] - log_lik).exp();
        }
        let sum: f64 = p.iter().sum();
        if sum > 0.0 {
            for v in &mut p {
                *v /= sum;
            }
        }
        state_posteriors.push(p);
    }

    let mut grad_log_dm0 = vec![0.0; n_iv];
    let mut grad_log_eta = 0.0;

    for t in 0..m.saturating_sub(1) {
        let mut d_c = 0.0;
        for s_prev in 0..3 {
            for s_next in 0..3 {
                if log_trans[t][s_prev][s_next].is_finite() {
                    let xi = (alpha[t][s_prev]
                        + log_trans[t][s_prev][s_next]
                        + line.marker_gls[t + 1].1[s_next]
                        + beta[t + 1][s_next]
                        - log_lik)
                        .exp();
                    d_c += xi * dlog_trans_dc[t][s_prev][s_next];
                }
            }
        }
        let dc_ddm = haldane_dtheta_dmorgan(step_dm_eff[t]);
        let d_dm_step = d_c * dc_ddm;
        grad_log_eta += d_dm_step * step_dm_eff[t];

        for &(iv_idx, wt) in &step_weights[t] {
            let kappa = model.interval_kappa(iv_idx, &line.karyotype);
            let iv_contrib = wt * eta * kappa * model.intervals[iv_idx].delta_m0;
            grad_log_dm0[iv_idx] += d_dm_step * iv_contrib;
        }
    }

    SelfingHmmResult {
        log_likelihood: log_lik,
        state_posteriors,
        grad_log_dm0,
        grad_log_eta,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{
        BiologicalScaling, GenomicCovariates, IntervalKind, InversionParams, InversionRegion,
        StructuralLandscape,
    };

    fn make_test_model(in_inv: bool) -> RecombinationModel {
        let iv = HomologyMapInterval {
            interval_id: "seg_1".into(),
            stable_uid: None,
            left: 0.0,
            right: 500_000.0,
            kind: IntervalKind::Segment,
            delta_m0: 0.05, // 5 cM across 500 kb -> 10 cM/Mb
            covariates: GenomicCovariates::default(),
            bp_cluster_id: None,
        };
        let mut landscape = StructuralLandscape::default();
        if in_inv {
            landscape.inversions.push(InversionRegion {
                bp_cluster_id: "inv_1".into(),
                left: 50_000.0,
                right: 450_000.0,
                params: InversionParams {
                    kappa_min: 0.01,
                    kappa_max: 0.05,
                    ell_in: 50_000.0,
                    ell_out: 10_000.0,
                },
            });
        }
        RecombinationModel::new(vec![iv], landscape, BiologicalScaling::default())
    }

    #[test]
    fn test_nco_vs_double_crossover_separation_inside_inversion() {
        // Inside a strongly suppressed heterokaryotypic inversion (κ ~ 0.01..0.05),
        // a single 500 bp flipped marker should be absorbed by the transient NCO state
        // with near-zero expected true crossovers, whereas a 150 kb flipped block requires
        // a true double crossover (2 expected crossovers).
        let model = make_test_model(true);
        let nco = NcoParams {
            nco_init_rate_per_bp: 5e-5,
            ell_nco_bp: 800.0,
            pedigree_leakage_eps: 1e-4,
        };

        let make_obs = |pos: f64, hap: u8| -> MeiosisMarkerObservation {
            // Parent is phased (0|1). Tester is 0/0 (other_parent_alt_freq = 0.0).
            // If offspring receives hap 0 -> dosage 0; if hap 1 -> dosage 1.
            let off_gl = if hap == 0 {
                [0.0, -30.0, -60.0]
            } else {
                [-30.0, 0.0, -30.0]
            };
            MeiosisMarkerObservation {
                marker_id: None,
                pos_bp: pos,
                parent_phase: OrderedPhaseWeights::normalized([0.0, 1.0, 0.0, 0.0]),
                offspring_gl: off_gl,
                other_parent_alt_freq: 0.0,
            }
        };

        // Case A: Short 400 bp NCO blip at 250_000..250_400 surrounded by hap 0
        let nco_cross = MeiosisCrossSpec {
            family_id: "fam_nco".into(),
            parent_id: IndividualId::new("P1"),
            offspring_id: IndividualId::new("F1_nco"),
            meiotic_class: None,
            parent_karyotype: PairKaryotypeState::InversionHet { cluster_idx: 0 },
            observations: vec![
                make_obs(100_000.0, 0),
                make_obs(249_000.0, 0),
                make_obs(250_000.0, 1),
                make_obs(250_400.0, 1),
                make_obs(252_000.0, 0),
                make_obs(400_000.0, 0),
            ],
        };
        let res_nco = evaluate_meiosis_hmm(&model, &nco_cross, &nco);
        // Transient NCO states (2, 3) absorb the 400 bp tract, keeping true CO < 0.1
        assert!(
            res_nco.expected_crossovers < 0.1,
            "expected < 0.1 COs for 400bp NCO, got {}",
            res_nco.expected_crossovers
        );
        assert!(
            res_nco.expected_ncos > 0.8,
            "expected ~1 NCO tract, got {}",
            res_nco.expected_ncos
        );
        assert!(res_nco.state_posteriors[2][2] > 0.8);

        // Case B: Wide 150 kb switched segment inside [150_000..300_000] flanked by multi-marker
        // hap-0 blocks on both sides (far >> ℓ_NCO = 800 bp). Requires true double crossover.
        let dco_cross = MeiosisCrossSpec {
            family_id: "fam_dco".into(),
            parent_id: IndividualId::new("P1"),
            offspring_id: IndividualId::new("F1_dco"),
            meiotic_class: None,
            parent_karyotype: PairKaryotypeState::InversionHet { cluster_idx: 0 },
            observations: vec![
                make_obs(20_000.0, 0),
                make_obs(50_000.0, 0),
                make_obs(80_000.0, 0),
                make_obs(150_000.0, 1),
                make_obs(180_000.0, 1),
                make_obs(210_000.0, 1),
                make_obs(240_000.0, 1),
                make_obs(270_000.0, 1),
                make_obs(300_000.0, 1),
                make_obs(370_000.0, 0),
                make_obs(400_000.0, 0),
                make_obs(430_000.0, 0),
            ],
        };
        let res_dco = evaluate_meiosis_hmm(&model, &dco_cross, &nco);
        assert!(
            res_dco.expected_crossovers > 1.8,
            "expected ~2 COs for 150kb switched tract, got {}",
            res_dco.expected_crossovers
        );
    }

    #[test]
    fn test_meiosis_hmm_gradient_matches_finite_difference() {
        let model = make_test_model(false);
        let nco = NcoParams::default();
        let make_obs = |pos: f64, hap: u8| -> MeiosisMarkerObservation {
            let off_gl = if hap == 0 {
                [-0.1, -6.0, -20.0]
            } else {
                [-6.0, -0.1, -6.0]
            };
            MeiosisMarkerObservation {
                marker_id: None,
                pos_bp: pos,
                parent_phase: OrderedPhaseWeights::normalized([0.0, 0.98, 0.02, 0.0]),
                offspring_gl: off_gl,
                other_parent_alt_freq: 0.0,
            }
        };
        let cross = MeiosisCrossSpec {
            family_id: "f1".into(),
            parent_id: IndividualId::new("P"),
            offspring_id: IndividualId::new("O"),
            meiotic_class: None,
            parent_karyotype: PairKaryotypeState::Colinear,
            observations: vec![
                make_obs(50_000.0, 0),
                make_obs(250_000.0, 1),
                make_obs(450_000.0, 1),
            ],
        };

        let res = evaluate_meiosis_hmm(&model, &cross, &nco);
        let eps = 1e-6_f64;
        let mut m_hi = model.clone();
        m_hi.intervals[0].delta_m0 *= eps.exp();
        let mut m_lo = model.clone();
        m_lo.intervals[0].delta_m0 *= (-eps).exp();
        let fd = (evaluate_meiosis_hmm(&m_hi, &cross, &nco).log_likelihood
            - evaluate_meiosis_hmm(&m_lo, &cross, &nco).log_likelihood)
            / (2.0 * eps);
        assert!(
            (res.grad_log_dm0[0] - fd).abs() < 1e-5,
            "analytic {} vs fd {}",
            res.grad_log_dm0[0],
            fd
        );
    }

    #[test]
    fn test_haldane_waddington_f2_and_ril_transitions() {
        let c = 0.1;
        // 1. F2 (g = 1): exact row stochasticity and Mendelian expectation
        let f2 = haldane_waddington_transition(c, SelfingGenerationSpec::Finite(1));
        assert!((f2[0][0] - (1.0 - c) * (1.0 - c)).abs() < 1e-12);
        assert!((f2[0][1] - 2.0 * c * (1.0 - c)).abs() < 1e-12);
        assert!((f2[0][2] - c * c).abs() < 1e-12);
        assert!((f2[1][1] - ((1.0 - c) * (1.0 - c) + c * c)).abs() < 1e-12);

        // 2. RIL limit (g -> inf): exact Haldane-Waddington formula R = 2c / (1 + 2c)
        let r_expected = (2.0 * c) / (1.0 + 2.0 * c);
        let ril = haldane_waddington_transition(c, SelfingGenerationSpec::RilLimit);
        assert!((ril[0][2] - r_expected).abs() < 1e-12);
        assert!((ril[0][0] - (1.0 - r_expected)).abs() < 1e-12);
        assert_eq!(ril[0][1], 0.0);

        // 3. Convergence of Finite(g) at g = 50 to RilLimit
        let s50 = haldane_waddington_transition(c, SelfingGenerationSpec::Finite(50));
        assert!((s50[0][2] - ril[0][2]).abs() < 1e-12);
        assert!(s50[0][1] < 1e-12);

        // 4. Verify Finite(g) matches direct 5-state Markov matrix step-by-step up to g = 10
        let mut state = [1.0, 0.0, 0.0, 0.0, 0.0]; // [C, R, S, P, Q]
        for g in 1..=10 {
            let [cc, rr, ss, pp, qq] = state;
            let c_next = 0.5 * (1.0 - c).powi(2) * cc + 0.5 * c * c * rr;
            let r_next = 0.5 * c * c * cc + 0.5 * (1.0 - c).powi(2) * rr;
            let s_next = 2.0 * c * (1.0 - c) * (cc + rr) + 0.5 * ss;
            let p_next = 0.5 * (1.0 - c).powi(2) * cc + 0.5 * c * c * rr + 0.25 * ss + pp;
            let q_next = 0.5 * c * c * cc + 0.5 * (1.0 - c).powi(2) * rr + 0.25 * ss + qq;
            state = [c_next, r_next, s_next, p_next, q_next];

            let j = haldane_waddington_joint(c, SelfingGenerationSpec::Finite(g));
            assert!((j[0][0] - 0.5 * state[3]).abs() < 1e-12);
            assert!((j[0][2] - 0.5 * state[4]).abs() < 1e-12);
            assert!((j[0][1] - 0.25 * state[2]).abs() < 1e-12);
            assert!((j[1][1] - (state[0] + state[1])).abs() < 1e-12);
        }
    }

    #[test]
    fn test_trd_detection() {
        let model = make_test_model(false);
        let nco = NcoParams::default();
        let make_obs = |pos: f64, hap: u8| -> MeiosisMarkerObservation {
            let off_gl = if hap == 0 {
                [0.0, -30.0, -60.0]
            } else {
                [-30.0, 0.0, -30.0]
            };
            MeiosisMarkerObservation {
                marker_id: None,
                pos_bp: pos,
                parent_phase: OrderedPhaseWeights::normalized([0.0, 1.0, 0.0, 0.0]),
                offspring_gl: off_gl,
                other_parent_alt_freq: 0.0,
            }
        };

        // 20 progeny, 18 transmit hap 0 and 2 transmit hap 1 -> strong TRD
        let mut crosses = Vec::new();
        let mut results = Vec::new();
        for i in 0..20 {
            let hap = if i < 18 { 0 } else { 1 };
            let c = MeiosisCrossSpec {
                family_id: format!("fam_{}", i),
                parent_id: IndividualId::new("P"),
                offspring_id: IndividualId::new(format!("O_{}", i)),
                meiotic_class: None,
                parent_karyotype: PairKaryotypeState::Colinear,
                observations: vec![make_obs(100_000.0, hap), make_obs(300_000.0, hap)],
            };
            let r = evaluate_meiosis_hmm(&model, &c, &nco);
            crosses.push(c);
            results.push(r);
        }
        let pairs: Vec<_> = crosses.iter().zip(results.iter()).collect();
        let trd = compute_trd_stats(&model.intervals, &pairs);
        assert_eq!(trd.len(), 2);
        assert!((trd[0].transmission_frac_0 - 0.9).abs() < 0.02);
        assert!(trd[0].chi2_stat > 12.0);
        assert!(trd[0].p_value < 0.001);
    }

    #[test]
    fn test_selfing_hmm_gradient_and_record_builder() {
        let model = make_test_model(false);
        let line = SelfingLineObs {
            line_id: IndividualId::new("RIL_1"),
            selfing_gen: SelfingGenerationSpec::RilLimit,
            meiotic_class: None,
            karyotype: PairKaryotypeState::Colinear,
            marker_gls: vec![
                (50_000.0, [0.0, -20.0, -30.0]),
                (250_000.0, [-30.0, -20.0, 0.0]),
                (450_000.0, [-30.0, -20.0, 0.0]),
            ],
        };
        let res = evaluate_selfing_hmm(&model, &line);
        let eps = 1e-6_f64;
        let mut m_hi = model.clone();
        m_hi.intervals[0].delta_m0 *= eps.exp();
        let mut m_lo = model.clone();
        m_lo.intervals[0].delta_m0 *= (-eps).exp();
        let fd = (evaluate_selfing_hmm(&m_hi, &line).log_likelihood
            - evaluate_selfing_hmm(&m_lo, &line).log_likelihood)
            / (2.0 * eps);
        assert!(
            (res.grad_log_dm0[0] - fd).abs() < 1e-4,
            "selfing analytic {} vs fd {}",
            res.grad_log_dm0[0],
            fd
        );

        let p_id = IndividualId::new("P");
        let o_id = IndividualId::new("O");
        let m_id = MarkerId::new("m1");
        let uid = arrg_core::StableUid::new("seg1");
        let gls = vec![
            GenotypeGlRecord {
                stable_uid: uid.clone(),
                marker_id: m_id.clone(),
                individual_id: p_id.clone(),
                dosage: 1,
                log_likelihood: 0.0,
            },
            GenotypeGlRecord {
                stable_uid: uid.clone(),
                marker_id: m_id.clone(),
                individual_id: o_id.clone(),
                dosage: 0,
                log_likelihood: 0.0,
            },
        ];
        let posts = vec![GenotypePosteriorRecord {
            stable_uid: uid,
            marker_id: m_id.clone(),
            individual_id: p_id.clone(),
            prior_family: arrg_core::PriorFamily::ArrgLs,
            dosage: 1,
            gp: 0.99,
            excl_prior: 0.5,
            dosage_ds: 1.0,
            gq: 30.0,
            hap1_allele: Some(0),
            hap2_allele: Some(1),
            phase_prob: 0.99,
            phase_set_id: Some("ps1".into()),
        }];
        let built = build_meiosis_observations_from_records(
            &p_id,
            &o_id,
            &[(m_id, 100_000.0)],
            &gls,
            &posts,
            0.0,
        );
        assert_eq!(built.len(), 1);
        assert!(built[0].parent_phase.probs[1] > 0.95);
    }
}
