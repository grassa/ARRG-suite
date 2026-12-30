use crate::adjacency_dp::EventAgePosterior;
use anyhow::{ensure, Result};
use arrg_core::{ln_choose, AdjacencyClass, IndividualId};
use serde::{Deserialize, Serialize};

/// Computes Shannon entropy `H(P) = -sum_k p_k log2(p_k)` in bits.
pub fn shannon_entropy_bits(probs: &[f64]) -> f64 {
    let sum: f64 = probs.iter().map(|&p| p.max(0.0)).sum();
    if sum <= 0.0 {
        return 0.0;
    }
    let mut h = 0.0;
    for &raw in probs {
        let p = raw.max(0.0) / sum;
        if p > 1e-15 {
            h -= p * p.log2();
        }
    }
    h.max(0.0)
}

/// Computes total structural Shannon entropy `H(Theta_struct | D)` in bits
/// summed across independent posterior factors.
pub fn total_structural_entropy_bits(posteriors: &[Vec<f64>]) -> f64 {
    posteriors.iter().map(|p| shannon_entropy_bits(p)).sum()
}

/// Computes exact Expected Information Gain (mutual information `I(Theta; Y)`) in bits
/// given `prior[theta]` and conditional observation likelihoods `likelihood[theta][y] = P(Y=y | Theta=theta)`.
pub fn expected_information_gain_bits(prior: &[f64], likelihood: &[Vec<f64>]) -> f64 {
    let n_theta = prior.len();
    if n_theta <= 1 || likelihood.len() != n_theta {
        return 0.0;
    }
    let n_y = likelihood.first().map(|r| r.len()).unwrap_or(0);
    if n_y <= 1 {
        return 0.0;
    }

    let p_sum: f64 = prior.iter().map(|&p| p.max(0.0)).sum();
    if p_sum <= 0.0 {
        return 0.0;
    }

    let mut marg_y = vec![0.0; n_y];
    let mut norm_lik: Vec<Vec<f64>> = Vec::with_capacity(n_theta);
    for t in 0..n_theta {
        let row = &likelihood[t];
        let r_sum: f64 = row.iter().map(|&v| v.max(0.0)).sum();
        let norm_row: Vec<f64> = if r_sum > 0.0 {
            row.iter().map(|&v| v.max(0.0) / r_sum).collect()
        } else {
            vec![1.0 / n_y as f64; n_y]
        };
        let pt = prior[t].max(0.0) / p_sum;
        for y in 0..n_y {
            marg_y[y] += pt * norm_row[y];
        }
        norm_lik.push(norm_row);
    }

    let mut eig = 0.0;
    for t in 0..n_theta {
        let pt = prior[t].max(0.0) / p_sum;
        if pt <= 1e-15 {
            continue;
        }
        for y in 0..n_y {
            let py_t = norm_lik[t][y];
            let py = marg_y[y];
            if py_t > 1e-15 && py > 1e-15 {
                eig += pt * py_t * (py_t / py).log2();
            }
        }
    }
    eig.max(0.0)
}

/// Assay modality for candidate `(individual, assay)` sequencing design.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AssayKind {
    SkimWgs,
    PavCapture,
    LongReads,
    HiC,
    DeepAssembly,
}

impl AssayKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::SkimWgs => "skim_wgs",
            Self::PavCapture => "pav_capture",
            Self::LongReads => "long_reads",
            Self::HiC => "hi_c",
            Self::DeepAssembly => "deep_assembly",
        }
    }
}

/// Assay cost and structural resolving power specification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssaySpec {
    pub kind: AssayKind,
    pub cost_usd: f64,
    /// Power in `[0, 1]` to resolve PAV/CNV copy-number state.
    pub depth_cnv_power: f64,
    /// Power in `[0, 1]` to resolve `TIGHT` junction adjacencies / karyotypes.
    pub tight_junction_power: f64,
    /// Power in `[0, 1]` to span `DARK_SPAN` repeat gaps and phase haplotypes.
    pub dark_span_power: f64,
    /// Power in `[0, 1]` to resolve long-range / chromosome-scale rearrangements & knots.
    pub long_range_knot_power: f64,
}

impl AssaySpec {
    pub fn default_for(kind: AssayKind) -> Self {
        match kind {
            AssayKind::SkimWgs => Self {
                kind,
                cost_usd: 45.0,
                depth_cnv_power: 0.72,
                tight_junction_power: 0.35,
                dark_span_power: 0.08,
                long_range_knot_power: 0.10,
            },
            AssayKind::PavCapture => Self {
                kind,
                cost_usd: 90.0,
                depth_cnv_power: 0.94,
                tight_junction_power: 0.85,
                dark_span_power: 0.25,
                long_range_knot_power: 0.20,
            },
            AssayKind::LongReads => Self {
                kind,
                cost_usd: 350.0,
                depth_cnv_power: 0.96,
                tight_junction_power: 0.97,
                dark_span_power: 0.92,
                long_range_knot_power: 0.78,
            },
            AssayKind::HiC => Self {
                kind,
                cost_usd: 220.0,
                depth_cnv_power: 0.30,
                tight_junction_power: 0.75,
                dark_span_power: 0.70,
                long_range_knot_power: 0.95,
            },
            AssayKind::DeepAssembly => Self {
                kind,
                cost_usd: 950.0,
                depth_cnv_power: 0.99,
                tight_junction_power: 0.99,
                dark_span_power: 0.98,
                long_range_knot_power: 0.98,
            },
        }
    }

    pub fn standard_catalog() -> Vec<Self> {
        vec![
            Self::default_for(AssayKind::SkimWgs),
            Self::default_for(AssayKind::PavCapture),
            Self::default_for(AssayKind::LongReads),
            Self::default_for(AssayKind::HiC),
            Self::default_for(AssayKind::DeepAssembly),
        ]
    }
}

/// Uncertain structural posteriors for one candidate individual.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IndividualStructuralUncertainty {
    pub individual_id: IndividualId,
    /// Per uncertain segment, posterior distribution over copy state `C in {0..=C_max}`.
    pub pav_cnv_posteriors: Vec<Vec<f64>>,
    /// Per uncertain breakpoint adjacency/karyotype `(AdjacencyClass, state_posterior)`.
    pub adjacency_posteriors: Vec<(AdjacencyClass, Vec<f64>)>,
    /// Per uncertain knot/long-range state posterior.
    pub knot_posteriors: Vec<Vec<f64>>,
}

impl IndividualStructuralUncertainty {
    pub fn current_entropy_bits(&self) -> f64 {
        let mut h = total_structural_entropy_bits(&self.pav_cnv_posteriors);
        for (_, p) in &self.adjacency_posteriors {
            h += shannon_entropy_bits(p);
        }
        h += total_structural_entropy_bits(&self.knot_posteriors);
        h
    }
}

/// EIG evaluation for a candidate `(individual, assay)` pair.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssayDesignScore {
    pub individual_id: IndividualId,
    pub assay_kind: AssayKind,
    pub cost_usd: f64,
    pub current_entropy_bits: f64,
    pub eig_bits: f64,
    pub utility_per_usd: f64,
}

/// Symmetric K-ary confusion observation channel with resolving power `power in [0, 1]`.
fn symmetric_channel_likelihood(n_states: usize, power: f64) -> Vec<Vec<f64>> {
    let p = power.clamp(0.0, 1.0);
    // power = 0 => uniform noise (1/K); power = 1 => noiseless identity
    let diag = (1.0 / n_states as f64) + p * (1.0 - 1.0 / n_states as f64);
    let off = (1.0 - diag) / (n_states.saturating_sub(1).max(1) as f64);
    (0..n_states)
        .map(|s| {
            (0..n_states)
                .map(|y| if s == y { diag } else { off })
                .collect()
        })
        .collect()
}

/// Evaluates Expected Information Gain and `U(i, a) = EIG(i, a) / c_a` across all
/// `(individual, assay)` pairs, sorted descending by `utility_per_usd`.
pub fn evaluate_assay_designs(
    individuals: &[IndividualStructuralUncertainty],
    assays: &[AssaySpec],
) -> Result<Vec<AssayDesignScore>> {
    let mut scores = Vec::with_capacity(individuals.len() * assays.len());
    for ind in individuals {
        let h_cur = ind.current_entropy_bits();
        for assay in assays {
            ensure!(
                assay.cost_usd.is_finite() && assay.cost_usd > 0.0,
                "assay {:?} cost_usd must be finite and > 0",
                assay.kind
            );
            let mut eig = 0.0;
            for p in &ind.pav_cnv_posteriors {
                if p.len() >= 2 {
                    let lik = symmetric_channel_likelihood(p.len(), assay.depth_cnv_power);
                    eig += expected_information_gain_bits(p, &lik);
                }
            }
            for (adj_cls, p) in &ind.adjacency_posteriors {
                if p.len() >= 2 {
                    let power = match adj_cls {
                        AdjacencyClass::Tight => assay.tight_junction_power,
                        AdjacencyClass::DarkSpan => assay.dark_span_power,
                    };
                    let lik = symmetric_channel_likelihood(p.len(), power);
                    eig += expected_information_gain_bits(p, &lik);
                }
            }
            for p in &ind.knot_posteriors {
                if p.len() >= 2 {
                    let lik = symmetric_channel_likelihood(p.len(), assay.long_range_knot_power);
                    eig += expected_information_gain_bits(p, &lik);
                }
            }

            scores.push(AssayDesignScore {
                individual_id: ind.individual_id.clone(),
                assay_kind: assay.kind,
                cost_usd: assay.cost_usd,
                current_entropy_bits: h_cur,
                eig_bits: eig,
                utility_per_usd: eig / assay.cost_usd,
            });
        }
    }

    scores.sort_by(|a, b| {
        b.utility_per_usd
            .total_cmp(&a.utility_per_usd)
            .then_with(|| b.eig_bits.total_cmp(&a.eig_bits))
    });
    Ok(scores)
}

/// Discretized posterior over heterokaryotype recombination suppression multiplier `kappa(x)`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KappaPosteriorGrid {
    pub kappa_values: Vec<f64>,
    pub kappa_probs: Vec<f64>,
    /// Background colinear recombination probability per meiosis in the target interval.
    pub colinear_recomb_prob: f64,
}

/// Candidate controlled cross `(i x j)` to resolve `kappa(x)`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrossCandidate {
    pub parent_a: IndividualId,
    pub parent_b: IndividualId,
    /// Probability that the cross yields informative heterokaryotypic F1/progeny meioses.
    pub informative_heterokaryotype_prob: f64,
    /// Number of progeny meioses genotyped/phased from the cross.
    pub n_meioses: usize,
    pub cost_usd: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrossDesignScore {
    pub parent_a: IndividualId,
    pub parent_b: IndividualId,
    pub cost_usd: f64,
    pub current_kappa_entropy_bits: f64,
    pub eig_bits: f64,
    pub utility_per_usd: f64,
}

/// Evaluates candidate crosses `(i x j)` for resolving `kappa(x)` via Binomial recombination counts.
pub fn evaluate_cross_designs(
    kappa_grid: &KappaPosteriorGrid,
    crosses: &[CrossCandidate],
) -> Result<Vec<CrossDesignScore>> {
    ensure!(
        kappa_grid.kappa_values.len() == kappa_grid.kappa_probs.len(),
        "kappa_values and kappa_probs length mismatch"
    );
    let h_kappa = shannon_entropy_bits(&kappa_grid.kappa_probs);
    let r0 = kappa_grid.colinear_recomb_prob.clamp(1e-6, 0.49);
    let n_k = kappa_grid.kappa_values.len();

    let mut scores = Vec::with_capacity(crosses.len());
    for cross in crosses {
        ensure!(
            cross.cost_usd.is_finite() && cross.cost_usd > 0.0,
            "cross cost_usd must be finite and > 0"
        );
        let m = cross.n_meioses;
        let info_p = cross.informative_heterokaryotype_prob.clamp(0.0, 1.0);
        let eig = if m == 0 || n_k <= 1 || info_p <= 0.0 {
            0.0
        } else {
            // Outcomes k in 0..=m under informative cross, scaled by informative_heterokaryotype_prob
            // (uninformative cross gives a separate outcome `m + 1` independent of kappa).
            let mut lik = vec![vec![0.0; m + 2]; n_k];
            for (ki, &kap) in kappa_grid.kappa_values.iter().enumerate() {
                let r = (r0 * kap.max(0.0)).clamp(1e-6, 0.5);
                for k in 0..=m {
                    let log_p = ln_choose(m as u64, k as u64)
                        + (k as f64) * r.ln()
                        + ((m - k) as f64) * (1.0 - r).ln();
                    lik[ki][k] = info_p * log_p.exp();
                }
                lik[ki][m + 1] = 1.0 - info_p;
            }
            expected_information_gain_bits(&kappa_grid.kappa_probs, &lik)
        };

        scores.push(CrossDesignScore {
            parent_a: cross.parent_a.clone(),
            parent_b: cross.parent_b.clone(),
            cost_usd: cross.cost_usd,
            current_kappa_entropy_bits: h_kappa,
            eig_bits: eig,
            utility_per_usd: eig / cross.cost_usd,
        });
    }

    scores.sort_by(|a, b| {
        b.utility_per_usd
            .total_cmp(&a.utility_per_usd)
            .then_with(|| b.eig_bits.total_cmp(&a.eig_bits))
    });
    Ok(scores)
}

/// Candidate unsequenced dated herbarium voucher to resolve event age `t_E`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HerbariumVoucherCandidate {
    pub voucher_id: String,
    pub sample_age_gen: f64,
    pub age_sd_gen: f64,
    /// Prior probability voucher carries the derived rearrangement given `t_E >= sample_age_gen`.
    pub prior_carrier_prob: f64,
    pub cost_usd: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HerbariumDesignScore {
    pub voucher_id: String,
    pub sample_age_gen: f64,
    pub cost_usd: f64,
    pub current_age_entropy_bits: f64,
    pub eig_bits: f64,
    pub utility_per_usd: f64,
}

/// Evaluates unsequenced dated herbarium vouchers for resolving event age `t_E`
/// using the strict truncation likelihood `P(Y_v = 1 | t_E) = p_carry * P(t_E >= a_v)`.
pub fn evaluate_herbarium_designs(
    age_post: &EventAgePosterior,
    vouchers: &[HerbariumVoucherCandidate],
) -> Result<Vec<HerbariumDesignScore>> {
    ensure!(
        age_post.grid_times.len() == age_post.grid_densities.len()
            && !age_post.grid_times.is_empty(),
        "invalid EventAgePosterior grid"
    );

    // Convert density on grid into discrete bin probabilities
    let n_bins = age_post.grid_times.len();
    let mut bin_probs = vec![0.0; n_bins];
    for i in 0..n_bins {
        let w = if i + 1 < n_bins {
            (age_post.grid_times[i + 1] - age_post.grid_times[i]).max(1e-9)
        } else if i > 0 {
            (age_post.grid_times[i] - age_post.grid_times[i - 1]).max(1e-9)
        } else {
            1.0
        };
        bin_probs[i] = age_post.grid_densities[i].max(0.0) * w;
    }
    let p_sum: f64 = bin_probs.iter().sum();
    if p_sum > 0.0 {
        for p in &mut bin_probs {
            *p /= p_sum;
        }
    }
    let h_age = shannon_entropy_bits(&bin_probs);

    let mut scores = Vec::with_capacity(vouchers.len());
    for v in vouchers {
        ensure!(
            v.cost_usd.is_finite() && v.cost_usd > 0.0,
            "voucher '{}' cost_usd must be finite and > 0",
            v.voucher_id
        );
        let p_carry = v.prior_carrier_prob.clamp(0.0, 1.0);
        let lik: Vec<Vec<f64>> = age_post
            .grid_times
            .iter()
            .map(|&t_e| {
                let p_older = if v.age_sd_gen <= 1e-9 {
                    if t_e >= v.sample_age_gen {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    // Normal CDF Phi((t_e - a_v) / sd)
                    normal_cdf((t_e - v.sample_age_gen) / v.age_sd_gen)
                };
                let p_pos = (p_carry * p_older).clamp(0.0, 1.0);
                vec![1.0 - p_pos, p_pos]
            })
            .collect();

        let eig = expected_information_gain_bits(&bin_probs, &lik);
        scores.push(HerbariumDesignScore {
            voucher_id: v.voucher_id.clone(),
            sample_age_gen: v.sample_age_gen,
            cost_usd: v.cost_usd,
            current_age_entropy_bits: h_age,
            eig_bits: eig,
            utility_per_usd: eig / v.cost_usd,
        });
    }

    scores.sort_by(|a, b| {
        b.utility_per_usd
            .total_cmp(&a.utility_per_usd)
            .then_with(|| b.eig_bits.total_cmp(&a.eig_bits))
    });
    Ok(scores)
}

/// Unified ranked EIG design action across assay, cross, and herbarium modalities.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RankedDesignAction {
    pub modality: String,
    pub target_label: String,
    pub cost_usd: f64,
    pub eig_bits: f64,
    pub utility_per_usd: f64,
}

/// Combines and ranks candidate `(individual, assay)`, `(i x j)` crosses, and dated herbarium vouchers
/// by Expected Information Gain per USD `U = EIG / cost_usd`.
pub fn rank_all_eig_designs(
    assay_scores: &[AssayDesignScore],
    cross_scores: &[CrossDesignScore],
    herbarium_scores: &[HerbariumDesignScore],
) -> Vec<RankedDesignAction> {
    let mut all = Vec::with_capacity(
        assay_scores.len() + cross_scores.len() + herbarium_scores.len(),
    );
    for a in assay_scores {
        all.push(RankedDesignAction {
            modality: format!("assay:{}", a.assay_kind.as_str()),
            target_label: a.individual_id.as_str().to_string(),
            cost_usd: a.cost_usd,
            eig_bits: a.eig_bits,
            utility_per_usd: a.utility_per_usd,
        });
    }
    for c in cross_scores {
        all.push(RankedDesignAction {
            modality: "cross_kappa".to_string(),
            target_label: format!("{} x {}", c.parent_a, c.parent_b),
            cost_usd: c.cost_usd,
            eig_bits: c.eig_bits,
            utility_per_usd: c.utility_per_usd,
        });
    }
    for h in herbarium_scores {
        all.push(RankedDesignAction {
            modality: "herbarium_age".to_string(),
            target_label: format!("{} (age={} gen)", h.voucher_id, h.sample_age_gen),
            cost_usd: h.cost_usd,
            eig_bits: h.eig_bits,
            utility_per_usd: h.utility_per_usd,
        });
    }
    all.sort_by(|a, b| {
        b.utility_per_usd
            .total_cmp(&a.utility_per_usd)
            .then_with(|| b.eig_bits.total_cmp(&a.eig_bits))
    });
    all
}

fn normal_cdf(z: f64) -> f64 {
    0.5 * (1.0 + erf_approx(z / std::f64::consts::SQRT_2))
}

fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.3275911 * ax);
    let y = 1.0
        - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t
            + 0.254829592)
            * t
            * (-ax * ax).exp();
    sign * y
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adjacency_dp::{compute_truncated_event_age_posterior, AdjacencyDpConfig};
    use approx::assert_abs_diff_eq;

    #[test]
    fn test_shannon_entropy_and_eig_identities() {
        assert_abs_diff_eq!(shannon_entropy_bits(&[0.5, 0.5]), 1.0, epsilon = 1e-12);
        assert_abs_diff_eq!(shannon_entropy_bits(&[1.0, 0.0]), 0.0, epsilon = 1e-12);

        // Noiseless observation of fair coin -> EIG = 1.0 bit
        let eig_full = expected_information_gain_bits(&[0.5, 0.5], &[vec![1.0, 0.0], vec![0.0, 1.0]]);
        assert_abs_diff_eq!(eig_full, 1.0, epsilon = 1e-12);

        // Completely uninformative observation -> EIG = 0.0
        let eig_zero = expected_information_gain_bits(&[0.5, 0.5], &[vec![0.5, 0.5], vec![0.5, 0.5]]);
        assert_abs_diff_eq!(eig_zero, 0.0, epsilon = 1e-12);
    }

    #[test]
    fn test_assay_cross_and_herbarium_eig_ranking() {
        let ind_uncertain = IndividualStructuralUncertainty {
            individual_id: "ind_uncertain".into(),
            pav_cnv_posteriors: vec![vec![0.5, 0.5], vec![0.4, 0.6]],
            adjacency_posteriors: vec![(AdjacencyClass::DarkSpan, vec![0.5, 0.5])],
            knot_posteriors: vec![vec![0.5, 0.5]],
        };
        let ind_certain = IndividualStructuralUncertainty {
            individual_id: "ind_certain".into(),
            pav_cnv_posteriors: vec![vec![0.999, 0.001]],
            adjacency_posteriors: vec![],
            knot_posteriors: vec![],
        };

        let assays = AssaySpec::standard_catalog();
        let assay_scores = evaluate_assay_designs(&[ind_uncertain, ind_certain], &assays).unwrap();
        assert_eq!(assay_scores.len(), 10);
        // Uncertain individual must dominate certain individual on EIG per USD
        assert_eq!(assay_scores[0].individual_id.as_str(), "ind_uncertain");
        assert!(assay_scores[0].utility_per_usd > assay_scores.last().unwrap().utility_per_usd);

        // Cross EIG for kappa(x)
        let kappa_grid = KappaPosteriorGrid {
            kappa_values: vec![0.01, 0.5, 1.0],
            kappa_probs: vec![0.34, 0.33, 0.33],
            colinear_recomb_prob: 0.25,
        };
        let crosses = vec![
            CrossCandidate {
                parent_a: "p1".into(),
                parent_b: "p2".into(),
                informative_heterokaryotype_prob: 0.95,
                n_meioses: 120,
                cost_usd: 400.0,
            },
            CrossCandidate {
                parent_a: "p3".into(),
                parent_b: "p4".into(),
                informative_heterokaryotype_prob: 0.0,
                n_meioses: 120,
                cost_usd: 400.0,
            },
        ];
        let cross_scores = evaluate_cross_designs(&kappa_grid, &crosses).unwrap();
        assert_eq!(cross_scores[0].parent_a.as_str(), "p1");
        assert!(cross_scores[0].eig_bits > 0.5);
        assert_abs_diff_eq!(cross_scores[1].eig_bits, 0.0, epsilon = 1e-12);

        // Herbarium voucher EIG for t_E
        let age_post = compute_truncated_event_age_posterior(
            "evt_1",
            6,
            4,
            20.0,
            200.0,
            20.0,
            0.0,
            0.0,
            &AdjacencyDpConfig::default(),
        );
        let vouchers = vec![
            HerbariumVoucherCandidate {
                voucher_id: "herb_mid".to_string(),
                sample_age_gen: 110.0,
                age_sd_gen: 0.0,
                prior_carrier_prob: 0.8,
                cost_usd: 150.0,
            },
            HerbariumVoucherCandidate {
                voucher_id: "herb_too_young".to_string(),
                sample_age_gen: 10.0,
                age_sd_gen: 0.0,
                prior_carrier_prob: 0.8,
                cost_usd: 150.0,
            },
        ];
        let herb_scores = evaluate_herbarium_designs(&age_post, &vouchers).unwrap();
        assert_eq!(herb_scores[0].voucher_id, "herb_mid");
        assert!(herb_scores[0].eig_bits > 0.1);
        assert_abs_diff_eq!(herb_scores[1].eig_bits, 0.0, epsilon = 1e-12);

        let ranked = rank_all_eig_designs(&assay_scores, &cross_scores, &herb_scores);
        assert_eq!(ranked.len(), 14);
        assert!(ranked[0].utility_per_usd >= ranked.last().unwrap().utility_per_usd);
    }
}
