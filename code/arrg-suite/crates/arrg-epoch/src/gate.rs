use anyhow::{ensure, Result};
use arrg_core::{AssayTier, IndividualId, LibraryId, LibraryRecord};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

/// Reference LOO panel observation of post-scrubbing nuclear novelty mass `nu`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PanelNoveltyPoint {
    pub library_id: LibraryId,
    pub individual_id: IndividualId,
    pub nu: f64,
    pub mu_depth: f64,
    pub damage_rate: f64,
}

/// Configuration for the boundary-reflected KDE novelty & junction admission gate.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdmissionConfig {
    /// Upper-tail cutoff alpha (default `0.035`, i.e. 3.5% upper tail / 96.5th percentile).
    pub tail_alpha: f64,
    /// Log-depth matching tolerance `|ln(1 + d_l) - ln(1 + d_j)| <= depth_log_tol`.
    pub depth_log_tol: f64,
    /// Terminal damage rate matching tolerance `|dmg_l - dmg_j| <= damage_tol`.
    pub damage_tol: f64,
    /// Minimum number of matched LOO panel libraries before falling back to smooth kernel weights.
    pub min_matched_points: usize,
    /// Minimum Gaussian KDE bandwidth `h`.
    pub min_bandwidth: f64,
    /// Optional explicit bandwidth override (`None` = Silverman's rule of thumb).
    pub bandwidth_override: Option<f64>,
    /// Fallback `tau_nu` threshold when the LOO panel has zero valid reference libraries.
    pub fallback_tau_nu: f64,
    /// Threshold on discordant junction read fraction to trigger `junction_contradiction`.
    pub junction_discordant_frac_threshold: f64,
}

impl Default for AdmissionConfig {
    fn default() -> Self {
        Self {
            tail_alpha: 0.035,
            depth_log_tol: 0.75,
            damage_tol: 0.05,
            min_matched_points: 5,
            min_bandwidth: 1e-4,
            bandwidth_override: None,
            fallback_tau_nu: 0.05,
            junction_discordant_frac_threshold: 0.02,
        }
    }
}

/// Admission lane assigned to an incoming library.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdmissionLane {
    FastLane,
    SlowLane,
}

/// Detailed audit record emitted by [`classify_library_admission`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LibraryAdmissionDecision {
    pub library_id: LibraryId,
    pub individual_id: IndividualId,
    pub assay_tier: AssayTier,
    pub lane: AdmissionLane,
    pub nu_l: f64,
    pub tau_nu: f64,
    pub kde_upper_tail_p: f64,
    pub junction_contradiction: bool,
    pub tier5_slow_lane_banned: bool,
    pub matched_panel_count: usize,
    pub effective_panel_size: f64,
    pub bandwidth: f64,
    pub reason: String,
}

/// Boundary-reflected Gaussian KDE on `[0, inf)` over matched LOO panel nuclear novelty masses.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BoundaryReflectedKde {
    pub centers: Vec<f64>,
    pub weights: Vec<f64>,
    pub bandwidth: f64,
    pub matched_count: usize,
    pub effective_n: f64,
}

/// Standard normal PDF.
#[inline]
fn norm_pdf(z: f64) -> f64 {
    const INV_SQRT_2PI: f64 = 0.3989422804014327;
    INV_SQRT_2PI * (-0.5 * z * z).exp()
}

/// High-accuracy `erf(x)` via Abramowitz & Stegun 7.1.26 (`|err| < 1.5e-7`).
#[inline]
fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.3275911 * ax);
    let poly = t
        * (0.254829592
            + t * (-0.284496736
                + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    sign * (1.0 - poly * (-ax * ax).exp())
}

/// Standard normal CDF `Phi(z)`.
#[inline]
pub fn norm_cdf(z: f64) -> f64 {
    0.5 * (1.0 + erf_approx(z * std::f64::consts::FRAC_1_SQRT_2))
}

impl BoundaryReflectedKde {
    /// Fits a boundary-reflected Gaussian KDE at `x >= 0` over depth- and damage-matched
    /// LOO panel points (excluding `excluded_individuals`).
    pub fn fit_matched_loo(
        panel: &[PanelNoveltyPoint],
        excluded_individuals: &HashSet<IndividualId>,
        target_depth: f64,
        target_damage: f64,
        config: &AdmissionConfig,
    ) -> Result<Option<Self>> {
        ensure!(
            config.tail_alpha > 0.0 && config.tail_alpha < 1.0,
            "tail_alpha must lie in (0, 1), got {}",
            config.tail_alpha
        );
        ensure!(
            config.min_bandwidth > 0.0,
            "min_bandwidth must be > 0, got {}",
            config.min_bandwidth
        );

        let loo_points: Vec<&PanelNoveltyPoint> = panel
            .iter()
            .filter(|p| !excluded_individuals.contains(&p.individual_id) && p.nu.is_finite())
            .collect();

        if loo_points.is_empty() {
            return Ok(None);
        }

        let target_log_d = (target_depth.max(0.0)).ln_1p();
        let d_tol = config.depth_log_tol.max(1e-3);
        let dmg_tol = config.damage_tol.max(1e-4);

        let mut hard_matched: Vec<(f64, f64)> = Vec::new();
        let mut soft_weighted: Vec<(f64, f64)> = Vec::new();

        for p in &loo_points {
            let nu = p.nu.max(0.0);
            let dd = ((p.mu_depth.max(0.0)).ln_1p() - target_log_d).abs() / d_tol;
            let dg = (p.damage_rate.max(0.0) - target_damage.max(0.0)).abs() / dmg_tol;
            let dist2 = dd * dd + dg * dg;
            let w = (-0.5 * dist2).exp().max(1e-6);
            soft_weighted.push((nu, w));
            if dd <= 1.0 && dg <= 1.0 {
                hard_matched.push((nu, 1.0));
            }
        }

        let (matched_count, raw_pairs) = if hard_matched.len() >= config.min_matched_points {
            (hard_matched.len(), hard_matched)
        } else {
            (hard_matched.len(), soft_weighted)
        };

        let w_sum: f64 = raw_pairs.iter().map(|(_, w)| *w).sum();
        let mut centers = Vec::with_capacity(raw_pairs.len());
        let mut weights = Vec::with_capacity(raw_pairs.len());
        let mut w_sq_sum = 0.0;
        for (nu, w) in raw_pairs {
            let wn = w / w_sum;
            centers.push(nu);
            weights.push(wn);
            w_sq_sum += wn * wn;
        }
        let effective_n = (1.0 / w_sq_sum.max(1e-12)).max(1.0);

        let bandwidth = if let Some(bw) = config.bandwidth_override {
            bw.max(config.min_bandwidth)
        } else {
            let mean: f64 = centers.iter().zip(weights.iter()).map(|(x, w)| x * w).sum();
            let var: f64 = centers
                .iter()
                .zip(weights.iter())
                .map(|(x, w)| {
                    let r = x - mean;
                    w * r * r
                })
                .sum();
            let sd = var.sqrt();
            (1.06 * sd * effective_n.powf(-0.2)).max(config.min_bandwidth)
        };

        Ok(Some(Self {
            centers,
            weights,
            bandwidth,
            matched_count,
            effective_n,
        }))
    }

    /// Boundary-reflected density on `[0, inf)`:
    /// `f_hat(x) = sum_j w_j / h * [phi((x - nu_j)/h) + phi((x + nu_j)/h)]`.
    pub fn density(&self, x: f64) -> f64 {
        if x < 0.0 {
            return 0.0;
        }
        let inv_h = 1.0 / self.bandwidth;
        self.centers
            .iter()
            .zip(self.weights.iter())
            .map(|(&nu, &w)| {
                let z1 = (x - nu) * inv_h;
                let z2 = (x + nu) * inv_h;
                w * inv_h * (norm_pdf(z1) + norm_pdf(z2))
            })
            .sum()
    }

    /// Analytic CDF on `[0, inf)` corresponding to the boundary-reflected Gaussian KDE:
    /// `F_hat(x) = sum_j w_j * [Phi((x - nu_j)/h) + Phi((x + nu_j)/h) - 1]`.
    pub fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            return 0.0;
        }
        let inv_h = 1.0 / self.bandwidth;
        let val: f64 = self
            .centers
            .iter()
            .zip(self.weights.iter())
            .map(|(&nu, &w)| {
                let c1 = norm_cdf((x - nu) * inv_h);
                let c2 = norm_cdf((x + nu) * inv_h);
                w * (c1 + c2 - 1.0)
            })
            .sum();
        val.clamp(0.0, 1.0)
    }

    /// Upper-tail probability `1 - F_hat(x)`.
    pub fn upper_tail_p_value(&self, x: f64) -> f64 {
        (1.0 - self.cdf(x)).clamp(0.0, 1.0)
    }

    /// Computes quantile `F_hat^{-1}(q)` by monotone bisection on `[0, upper]`.
    pub fn quantile(&self, q: f64) -> f64 {
        if q <= 0.0 {
            return 0.0;
        }
        let q = q.min(1.0 - 1e-12);
        let max_center = self.centers.iter().copied().fold(0.0_f64, f64::max);
        let mut lo = 0.0_f64;
        let mut hi = (max_center + 8.0 * self.bandwidth).max(1e-3);
        while self.cdf(hi) < q && hi < 1e6 {
            hi *= 2.0;
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.cdf(mid) < q {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// Upper-tail cutoff `tau_nu` at tail probability `tail_alpha` (e.g., `0.035` -> 96.5th pct).
    pub fn upper_tail_threshold(&self, tail_alpha: f64) -> f64 {
        self.quantile(1.0 - tail_alpha)
    }
}

/// Evaluates the boundary-reflected KDE novelty + junction admission gate and routes
/// an incoming library to `FastLane` or `SlowLane`.
///
/// Strict policy:
/// - `SlowLane` is triggered iff `assay_tier != AssayTier::T5RefVcf` AND
///   (`nu_l > tau_nu` OR `junction_contradiction`).
/// - `AssayTier::T5RefVcf` (and `is_tier5_external`) is **strictly barred** from `SlowLane`.
pub fn classify_library_admission(
    library: &LibraryRecord,
    individual_id: &IndividualId,
    nu_l: f64,
    damage_rate: f64,
    junction_contradiction: bool,
    loo_panel: &[PanelNoveltyPoint],
    family_excluded: &HashSet<IndividualId>,
    config: &AdmissionConfig,
) -> Result<LibraryAdmissionDecision> {
    let mut excluded = family_excluded.clone();
    excluded.insert(individual_id.clone());

    let kde_opt = BoundaryReflectedKde::fit_matched_loo(
        loo_panel,
        &excluded,
        library.mu_depth,
        damage_rate,
        config,
    )?;

    let (tau_nu, kde_upper_tail_p, matched_panel_count, effective_panel_size, bandwidth) =
        match kde_opt {
            Some(kde) => {
                let tau = kde.upper_tail_threshold(config.tail_alpha);
                let p = kde.upper_tail_p_value(nu_l);
                (
                    tau,
                    p,
                    kde.matched_count,
                    kde.effective_n,
                    kde.bandwidth,
                )
            }
            None => (
                config.fallback_tau_nu,
                if nu_l > config.fallback_tau_nu { 0.0 } else { 1.0 },
                0,
                0.0,
                config.min_bandwidth,
            ),
        };

    let is_tier5 = library.assay_tier == AssayTier::T5RefVcf || library.is_tier5_external;
    let trigger_novelty = nu_l > tau_nu;

    let (lane, tier5_slow_lane_banned, reason) = if is_tier5 {
        (
            AdmissionLane::FastLane,
            true,
            if trigger_novelty || junction_contradiction {
                "tier5_ref_vcf strictly barred from slow_lane despite novelty/junction flags"
                    .to_string()
            } else {
                "tier5_ref_vcf routed to fast_lane".to_string()
            },
        )
    } else if trigger_novelty && junction_contradiction {
        (
            AdmissionLane::SlowLane,
            false,
            format!(
                "slow_lane triggered: nu_l={:.6} > tau_nu={:.6} and junction_contradiction",
                nu_l, tau_nu
            ),
        )
    } else if trigger_novelty {
        (
            AdmissionLane::SlowLane,
            false,
            format!(
                "slow_lane triggered: nu_l={:.6} > tau_nu={:.6}",
                nu_l, tau_nu
            ),
        )
    } else if junction_contradiction {
        (
            AdmissionLane::SlowLane,
            false,
            "slow_lane triggered: junction_contradiction".to_string(),
        )
    } else {
        (
            AdmissionLane::FastLane,
            false,
            format!(
                "fast_lane admitted: nu_l={:.6} <= tau_nu={:.6}, no junction_contradiction",
                nu_l, tau_nu
            ),
        )
    };

    Ok(LibraryAdmissionDecision {
        library_id: library.library_id.clone(),
        individual_id: individual_id.clone(),
        assay_tier: library.assay_tier,
        lane,
        nu_l,
        tau_nu,
        kde_upper_tail_p,
        junction_contradiction,
        tier5_slow_lane_banned,
        matched_panel_count,
        effective_panel_size,
        bandwidth,
        reason,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::SampleId;

    fn make_lib(id: &str, tier: AssayTier, mu_depth: f64) -> LibraryRecord {
        LibraryRecord {
            library_id: LibraryId::new(id),
            sample_id: SampleId::new(format!("s_{id}")),
            assay_tier: tier,
            data_path: String::new(),
            prep_type: "wgs".into(),
            mu_depth,
            error_rate: 0.002,
            overdispersion_phi: 0.01,
            contam_rate: 0.0,
            is_tier5_external: tier == AssayTier::T5RefVcf,
        }
    }

    fn make_panel() -> Vec<PanelNoveltyPoint> {
        // 30 depth~20x, low-damage panel points with nu clustered near 0.002..0.008
        // plus 20 depth~3x, high-damage points with higher baseline nu ~ 0.02..0.03.
        let mut pts = Vec::new();
        for i in 0..30 {
            pts.push(PanelNoveltyPoint {
                library_id: LibraryId::new(format!("p_mod_{i}")),
                individual_id: IndividualId::new(format!("ind_mod_{i}")),
                nu: 0.002 + 0.0002 * (i as f64),
                mu_depth: 20.0,
                damage_rate: 0.002,
            });
        }
        for i in 0..20 {
            pts.push(PanelNoveltyPoint {
                library_id: LibraryId::new(format!("p_her_{i}")),
                individual_id: IndividualId::new(format!("ind_her_{i}")),
                nu: 0.020 + 0.0005 * (i as f64),
                mu_depth: 3.0,
                damage_rate: 0.25,
            });
        }
        pts
    }

    #[test]
    fn test_boundary_reflected_kde_integrates_to_one_and_matches_quantiles() {
        let panel = make_panel();
        let cfg = AdmissionConfig::default();
        let kde = BoundaryReflectedKde::fit_matched_loo(
            &panel,
            &HashSet::new(),
            20.0,
            0.002,
            &cfg,
        )
        .unwrap()
        .unwrap();

        assert_eq!(kde.matched_count, 30);
        // Numerical integration of density on [0, 0.2] should be ~1.0
        let n_steps = 2000;
        let dx = 0.2 / (n_steps as f64);
        let integral: f64 = (0..n_steps)
            .map(|i| kde.density((i as f64 + 0.5) * dx) * dx)
            .sum();
        assert!((integral - 1.0).abs() < 1e-4, "integral={integral}");
        assert!((kde.cdf(0.0)).abs() < 1e-12);

        let tau = kde.upper_tail_threshold(0.035);
        assert!(tau > 0.007 && tau < 0.015, "tau={tau}");
        assert!((kde.upper_tail_p_value(tau) - 0.035).abs() < 1e-5);
    }

    #[test]
    fn test_admission_gate_fast_slow_and_tier5_strict_ban() {
        let panel = make_panel();
        let cfg = AdmissionConfig::default();
        let excl = HashSet::new();

        // Modern WGS within normal range -> FastLane
        let lib_ok = make_lib("lib_ok", AssayTier::T2ModernWgs, 20.0);
        let d_ok = classify_library_admission(
            &lib_ok,
            &IndividualId::new("ind_new1"),
            0.004,
            0.002,
            false,
            &panel,
            &excl,
            &cfg,
        )
        .unwrap();
        assert_eq!(d_ok.lane, AdmissionLane::FastLane);
        assert!(!d_ok.tier5_slow_lane_banned);

        // Modern WGS exceeding tau_nu -> SlowLane
        let lib_nov = make_lib("lib_nov", AssayTier::T2ModernWgs, 20.0);
        let d_nov = classify_library_admission(
            &lib_nov,
            &IndividualId::new("ind_new2"),
            0.05,
            0.002,
            false,
            &panel,
            &excl,
            &cfg,
        )
        .unwrap();
        assert_eq!(d_nov.lane, AdmissionLane::SlowLane);

        // Modern WGS with low nu_l but junction contradiction -> SlowLane
        let lib_junc = make_lib("lib_junc", AssayTier::T2ModernWgs, 20.0);
        let d_junc = classify_library_admission(
            &lib_junc,
            &IndividualId::new("ind_new3"),
            0.003,
            0.002,
            true,
            &panel,
            &excl,
            &cfg,
        )
        .unwrap();
        assert_eq!(d_junc.lane, AdmissionLane::SlowLane);
        assert!(d_junc.junction_contradiction);

        // Tier 5 Reference VCF with BOTH huge novelty AND junction contradiction -> STRICTLY FastLane!
        let lib_t5 = make_lib("lib_t5", AssayTier::T5RefVcf, 20.0);
        let d_t5 = classify_library_admission(
            &lib_t5,
            &IndividualId::new("ind_new4"),
            0.80,
            0.002,
            true,
            &panel,
            &excl,
            &cfg,
        )
        .unwrap();
        assert_eq!(d_t5.lane, AdmissionLane::FastLane);
        assert!(d_t5.tier5_slow_lane_banned);
    }
}
