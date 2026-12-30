//! Tier 3 ancient/historic DNA post-mortem deamination estimation (`DamageProfileRecord`)
//! and baseline error calibration from `IS_CORE_ANCHOR` flanking mismatches.

use arrg_core::{DamageProfileRecord, LibraryId};
use serde::{Deserialize, Serialize};

/// Accumulates positional `5' C->T` and `3' G->A` substitution counts and non-deamination
/// background mismatch rates from core-anchor flanks.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DamageAccumulator {
    pub max_pos: usize,
    pub interior_cutoff: usize,
    pub c_total_5p: Vec<u64>,
    pub c_to_t_5p: Vec<u64>,
    pub g_total_3p: Vec<u64>,
    pub g_to_a_3p: Vec<u64>,
    pub interior_bases: u64,
    pub interior_mismatches: u64,
    pub non_deam_bases: u64,
    pub non_deam_mismatches: u64,
    pub total_anchor_bases: u64,
    pub total_anchor_mismatches: u64,
}

impl Default for DamageAccumulator {
    fn default() -> Self {
        Self::new(25)
    }
}

impl DamageAccumulator {
    pub fn new(max_pos: usize) -> Self {
        let max_pos = max_pos.max(5);
        Self {
            max_pos,
            interior_cutoff: (max_pos / 2).max(10).min(max_pos),
            c_total_5p: vec![0; max_pos],
            c_to_t_5p: vec![0; max_pos],
            g_total_3p: vec![0; max_pos],
            g_to_a_3p: vec![0; max_pos],
            interior_bases: 0,
            interior_mismatches: 0,
            non_deam_bases: 0,
            non_deam_mismatches: 0,
            total_anchor_bases: 0,
            total_anchor_mismatches: 0,
        }
    }

    /// Record a resolved anchor base comparison in read `5' -> 3'` coordinates.
    ///
    /// Base codes use 2-bit encoding (`A=0, C=1, G=2, T=3`).
    #[inline]
    pub fn record_anchor_base(
        &mut self,
        read_pos: usize,
        read_len: usize,
        ref_base: u8,
        obs_base: u8,
    ) {
        if read_pos >= read_len || ref_base >= 4 || obs_base >= 4 {
            return;
        }
        let d5 = read_pos;
        let d3 = read_len - 1 - read_pos;
        let is_mismatch = ref_base != obs_base;

        self.total_anchor_bases += 1;
        if is_mismatch {
            self.total_anchor_mismatches += 1;
        }

        if d5 < self.max_pos && ref_base == 1 {
            // Reference C near 5' end
            self.c_total_5p[d5] += 1;
            if obs_base == 3 {
                self.c_to_t_5p[d5] += 1;
            }
        }
        if d3 < self.max_pos && ref_base == 2 {
            // Reference G near 3' end
            self.g_total_3p[d3] += 1;
            if obs_base == 0 {
                self.g_to_a_3p[d3] += 1;
            }
        }

        if d5 >= self.interior_cutoff && d3 >= self.interior_cutoff {
            self.interior_bases += 1;
            if is_mismatch {
                self.interior_mismatches += 1;
            }
        }

        let potential_deam = (d5 < self.interior_cutoff && ref_base == 1 && obs_base == 3)
            || (d3 < self.interior_cutoff && ref_base == 2 && obs_base == 0);
        if !potential_deam {
            self.non_deam_bases += 1;
            if is_mismatch {
                self.non_deam_mismatches += 1;
            }
        }
    }

    /// Merge another accumulator (e.g. from parallel chunk workers) into `self`.
    pub fn merge(&mut self, other: &Self) {
        let len = self.max_pos.min(other.max_pos);
        for i in 0..len {
            self.c_total_5p[i] += other.c_total_5p[i];
            self.c_to_t_5p[i] += other.c_to_t_5p[i];
            self.g_total_3p[i] += other.g_total_3p[i];
            self.g_to_a_3p[i] += other.g_to_a_3p[i];
        }
        self.interior_bases += other.interior_bases;
        self.interior_mismatches += other.interior_mismatches;
        self.non_deam_bases += other.non_deam_bases;
        self.non_deam_mismatches += other.non_deam_mismatches;
        self.total_anchor_bases += other.total_anchor_bases;
        self.total_anchor_mismatches += other.total_anchor_mismatches;
    }

    /// Baseline non-deamination per-base error rate `e_l`.
    pub fn baseline_error_rate(&self) -> f64 {
        if self.interior_bases >= 100 {
            self.interior_mismatches as f64 / self.interior_bases as f64
        } else if self.non_deam_bases > 0 {
            self.non_deam_mismatches as f64 / self.non_deam_bases as f64
        } else {
            0.0
        }
    }

    /// Positional `5' C->T` rates for distances `0..max_pos`.
    pub fn c_to_t_5p_rates(&self) -> Vec<f64> {
        self.c_total_5p
            .iter()
            .zip(self.c_to_t_5p.iter())
            .map(|(&tot, &muts)| if tot > 0 { muts as f64 / tot as f64 } else { 0.0 })
            .collect()
    }

    /// Positional `3' G->A` rates for distances `0..max_pos`.
    pub fn g_to_a_3p_rates(&self) -> Vec<f64> {
        self.g_total_3p
            .iter()
            .zip(self.g_to_a_3p.iter())
            .map(|(&tot, &muts)| if tot > 0 { muts as f64 / tot as f64 } else { 0.0 })
            .collect()
    }

    /// Estimate baseline single-channel transition background (per-base C->T / G->A far from ends).
    fn tail_baseline_transition_rate(&self) -> f64 {
        let mut tot = 0u64;
        let mut muts = 0u64;
        for d in self.interior_cutoff..self.max_pos {
            tot += self.c_total_5p[d] + self.g_total_3p[d];
            muts += self.c_to_t_5p[d] + self.g_to_a_3p[d];
        }
        if tot >= 20 {
            muts as f64 / tot as f64
        } else {
            self.baseline_error_rate() / 3.0
        }
    }

    /// Fit exponential overhang decay rate `lambda` in `p(d) = A * exp(-lambda * d) + b`
    /// via weighted log-linear regression over positions `0..interior_cutoff`.
    pub fn fit_decay_lambda(&self) -> f64 {
        let b = self.tail_baseline_transition_rate();
        let r5 = self.c_to_t_5p_rates();
        let r3 = self.g_to_a_3p_rates();

        let mut pts: Vec<(f64, f64, f64)> = Vec::new(); // (d, ln(excess), weight)
        let fit_limit = self.interior_cutoff.min(15);
        for d in 0..fit_limit {
            let n5 = self.c_total_5p[d];
            let n3 = self.g_total_3p[d];
            let tot = n5 + n3;
            if tot < 5 {
                continue;
            }
            let obs_rate = (self.c_to_t_5p[d] + self.g_to_a_3p[d]) as f64 / tot as f64;
            let _ = (&r5, &r3);
            let excess = obs_rate - b;
            if excess > 0.005 {
                pts.push((d as f64, excess.ln(), tot as f64));
            }
        }

        if pts.len() < 2 {
            return 0.0;
        }

        let sum_w: f64 = pts.iter().map(|p| p.2).sum();
        let mean_d: f64 = pts.iter().map(|p| p.2 * p.0).sum::<f64>() / sum_w;
        let mean_y: f64 = pts.iter().map(|p| p.2 * p.1).sum::<f64>() / sum_w;

        let mut num = 0.0f64;
        let mut den = 0.0f64;
        for &(d, y, w) in &pts {
            let dd = d - mean_d;
            num += w * dd * (y - mean_y);
            den += w * dd * dd;
        }
        if den <= 1e-12 {
            return 0.0;
        }
        let slope = num / den;
        (-slope).max(0.0)
    }

    pub fn estimate(&self) -> DamageEstimate {
        let c5 = self.c_to_t_5p_rates();
        let g3 = self.g_to_a_3p_rates();
        let lambda = self.fit_decay_lambda();
        let baseline = self.baseline_error_rate();
        let tail_b = self.tail_baseline_transition_rate();
        let c0 = c5.first().copied().unwrap_or(0.0);
        let g0 = g3.first().copied().unwrap_or(0.0);
        let is_ancient_damaged = (c0 - tail_b > 0.03 || g0 - tail_b > 0.03) && lambda > 0.05;
        DamageEstimate {
            c_to_t_5p_rates: c5,
            g_to_a_3p_rates: g3,
            decay_lambda: lambda,
            baseline_error_rate: baseline,
            c_to_t_5p_pos0: c0,
            g_to_a_3p_pos0: g0,
            is_ancient_damaged,
        }
    }

    pub fn to_record(&self, library_id: LibraryId) -> DamageProfileRecord {
        let est = self.estimate();
        DamageProfileRecord {
            library_id,
            c_to_t_5p_json: serde_json::to_string(&est.c_to_t_5p_rates)
                .unwrap_or_else(|_| "[]".to_string()),
            g_to_a_3p_json: serde_json::to_string(&est.g_to_a_3p_rates)
                .unwrap_or_else(|_| "[]".to_string()),
            decay_lambda: est.decay_lambda,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DamageEstimate {
    pub c_to_t_5p_rates: Vec<f64>,
    pub g_to_a_3p_rates: Vec<f64>,
    pub decay_lambda: f64,
    pub baseline_error_rate: f64,
    pub c_to_t_5p_pos0: f64,
    pub g_to_a_3p_pos0: f64,
    pub is_ancient_damaged: bool,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_damage_exponential_decay_recovery() {
        let mut acc = DamageAccumulator::new(25);
        let true_lambda = 0.35f64;
        let amplitude = 0.40f64;
        let bg = 0.002f64;
        let read_len = 60usize;

        for pos in 0..read_len {
            let d5 = pos;
            let d3 = read_len - 1 - pos;
            let n_obs = 1000u64;
            let p_ct = if d5 < 25 {
                amplitude * (-true_lambda * d5 as f64).exp() + bg
            } else {
                bg
            };
            let n_ct = (p_ct * n_obs as f64).round() as u64;
            for i in 0..n_obs {
                acc.record_anchor_base(pos, read_len, 1, if i < n_ct { 3 } else { 1 });
            }

            let p_ga = if d3 < 25 {
                amplitude * (-true_lambda * d3 as f64).exp() + bg
            } else {
                bg
            };
            let n_ga = (p_ga * n_obs as f64).round() as u64;
            for i in 0..n_obs {
                acc.record_anchor_base(pos, read_len, 2, if i < n_ga { 0 } else { 2 });
            }
        }

        let est = acc.estimate();
        assert!(est.is_ancient_damaged);
        assert!(
            (est.decay_lambda - true_lambda).abs() < 0.04,
            "expected lambda ~ {}, got {}",
            true_lambda,
            est.decay_lambda
        );
        assert!(est.c_to_t_5p_pos0 > 0.35);
        assert!(est.g_to_a_3p_pos0 > 0.35);
    }
}
