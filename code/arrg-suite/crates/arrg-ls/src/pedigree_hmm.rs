//! Fast `O(L)` 2x2 Lander-Green meiosis-indicator HMM for phased-parent nuclear families
//! and selfing crosses, with background panel leakage `eps_ped = 1e-3` (Extensions Part 2.2).

use anyhow::{bail, ensure};
use arrg_core::{logsumexp, AlleleId, ColorPhaseOverlayRecord, IndividualId, StableUid};

/// Configuration for `lander_green_trio_hmm`.
#[derive(Debug, Clone)]
pub struct LanderGreenConfig {
    /// Background panel leakage probability `eps_ped` (default `1e-3`).
    pub epsilon_ped: f64,
    /// Probability of returning from the `BackgroundPanel` state back to Mendelian copying.
    pub background_return_prob: f64,
    /// Number of selfing generations after F1 (`0` = outbred nuclear trio, `1` = F2, `>= 2` = S_g / RIL).
    pub selfing_generations: u16,
    /// Pedigree LLR (`total_ll - bg_only_ll`) below which `pedigree_conflict` is flagged.
    pub conflict_llr_threshold: f64,
}

impl Default for LanderGreenConfig {
    fn default() -> Self {
        Self {
            epsilon_ped: 1e-3,
            background_return_prob: 0.05,
            selfing_generations: 0,
            conflict_llr_threshold: -10.0,
        }
    }
}

/// Site-level input to the Lander-Green trio / selfing HMM.
#[derive(Debug, Clone)]
pub struct LanderGreenSite {
    /// Phased maternal parent (or selfing parent) alleles `(h0, h1)`.
    pub p1_alleles: (u16, u16),
    /// Phased paternal parent alleles `(h0, h1)` (equal to `p1_alleles` for selfing).
    pub p2_alleles: (u16, u16),
    /// Number of alleles `m_t` at this site.
    pub num_alleles: usize,
    /// Offspring log-likelihoods indexed by ordered allele pair `a_mat * m_t + a_pat` (length `m_t^2`).
    pub offspring_ordered_log_gl: Vec<f64>,
    /// Background panel marginal log-likelihood `log P_bg(D_{O,t})` at this site.
    pub bg_log_emission: f64,
}

impl LanderGreenSite {
    /// Convenience constructor for biallelic sites from offspring dosage log-GLs `[ll_0, ll_1, ll_2]`.
    pub fn from_biallelic_dosage_gl(
        p1_alleles: (u16, u16),
        p2_alleles: (u16, u16),
        dosage_log_gl: [f64; 3],
        bg_log_emission: f64,
    ) -> Self {
        // Ordered pairs: (0,0)->d0, (0,1)->d1, (1,0)->d1, (1,1)->d2
        let offspring_ordered_log_gl = vec![
            dosage_log_gl[0],
            dosage_log_gl[1],
            dosage_log_gl[1],
            dosage_log_gl[2],
        ];
        Self {
            p1_alleles,
            p2_alleles,
            num_alleles: 2,
            offspring_ordered_log_gl,
            bg_log_emission,
        }
    }
}

/// Per-interval recombination parameters for the Lander-Green HMM.
#[derive(Debug, Clone, Copy)]
pub struct LanderGreenInterval {
    /// Baseline genetic distance increment `Delta M_{0,t}` (in Morgans).
    pub delta_m0: f64,
    /// Structure-conditioned suppression modifier `kappa_t in [0, 1]`.
    pub kappa: f64,
    /// Maternal biological scaling factor `eta_mat > 0`.
    pub eta_mat: f64,
    /// Paternal biological scaling factor `eta_pat > 0`.
    pub eta_pat: f64,
}

/// Output of `lander_green_trio_hmm`.
#[derive(Debug, Clone)]
pub struct LanderGreenOutput {
    /// Per-site posterior probabilities over `[(0,0), (0,1), (1,0), (1,1), BackgroundPanel]`.
    pub meiosis_posteriors: Vec<[f64; 5]>,
    /// Viterbi state path (`0..4` = meiosis indicator, `4` = background leakage).
    pub viterbi_states: Vec<u8>,
    /// Phased offspring ordered allele pairs `(mat_allele, pat_allele)` from marginal/Viterbi decoding.
    pub phased_offspring_alleles: Vec<(u16, u16)>,
    /// Posterior probability assigned to the phased allele ordering at each site.
    pub phase_confidences: Vec<f64>,
    /// Expected number of maternal crossovers across the chromosome.
    pub expected_crossovers_mat: f64,
    /// Expected number of paternal crossovers across the chromosome.
    pub expected_crossovers_pat: f64,
    /// Total marginal log-likelihood under the pedigree + leakage HMM.
    pub total_ll: f64,
    /// Total marginal log-likelihood under the background-only null.
    pub bg_only_ll: f64,
    /// Pedigree log-likelihood ratio `total_ll - bg_only_ll`.
    pub pedigree_llr: f64,
    /// True if `pedigree_llr < conflict_llr_threshold` or majority of sites prefer background leakage.
    pub pedigree_conflict: bool,
}

impl LanderGreenOutput {
    /// Exports soft phase posteriors as `ColorPhaseOverlayRecord`s.
    pub fn to_phase_overlays(
        &self,
        individual_id: &IndividualId,
        sites: &[LanderGreenSite],
        stable_uids: Option<&[StableUid]>,
        allele_ids: Option<&[Vec<AlleleId>]>,
        phase_block_id: &str,
    ) -> Vec<ColorPhaseOverlayRecord> {
        let mut out = Vec::with_capacity(sites.len() * 2);
        for (t, (&(a1, a2), &conf)) in self
            .phased_offspring_alleles
            .iter()
            .zip(self.phase_confidences.iter())
            .enumerate()
        {
            let uid = stable_uids
                .map(|u| u[t].clone())
                .unwrap_or_else(|| StableUid::new(format!("uid_site_{t}")));
            let aid = |allele: u16| -> AlleleId {
                allele_ids
                    .and_then(|v| v.get(t))
                    .and_then(|v| v.get(allele as usize))
                    .cloned()
                    .unwrap_or_else(|| AlleleId::new(format!("m{t}_a{allele}")))
            };
            let p = if a1 == a2 { 1.0 } else { conf };
            out.push(ColorPhaseOverlayRecord {
                stable_uid: uid.clone(),
                allele_id: aid(a1),
                individual_id: individual_id.clone(),
                hap_slot: 1,
                posterior_prob: p,
                phase_block_id: phase_block_id.to_string(),
                source: "arrg_ls_lander_green".to_string(),
            });
            out.push(ColorPhaseOverlayRecord {
                stable_uid: uid,
                allele_id: aid(a2),
                individual_id: individual_id.clone(),
                hap_slot: 2,
                posterior_prob: p,
                phase_block_id: phase_block_id.to_string(),
                source: "arrg_ls_lander_green".to_string(),
            });
        }
        out
    }
}

/// Haldane recombination fraction `theta = 0.5 * (1 - exp(-2 * eta * kappa * delta_m0))`.
#[inline]
fn haldane_theta(delta_m0: f64, kappa: f64, eta: f64) -> f64 {
    let d = (delta_m0.max(0.0)) * (kappa.clamp(0.0, 1.0)) * (eta.max(0.0));
    0.5 * (-(-2.0 * d).exp_m1())
}

/// Exact 4x4 finite-generation Haldane-Waddington conditional transition `P_g((b1,b2) | (a1,a2))`
/// over 2-locus founder states after `g` generations of selfing from an F1 heterozygote.
fn exact_selfing_transition(r: f64, g: u16) -> [[f64; 4]; 4] {
    if g <= 1 {
        let mut mat = [[0.0; 4]; 4];
        for s1 in 0..4 {
            let a1 = s1 >> 1;
            let a2 = s1 & 1;
            for s2 in 0..4 {
                let b1 = s2 >> 1;
                let b2 = s2 & 1;
                let p1 = if a1 == b1 { 1.0 - r } else { r };
                let p2 = if a2 == b2 { 1.0 - r } else { r };
                mat[s1][s2] = p1 * p2;
            }
        }
        return mat;
    }

    // 16 states: ((a1, b1), (a2, b2)) indexed by (a1<<3) | (b1<<2) | (a2<<1) | b2
    // F1 state: (0,0), (1,1) -> index (0<<3)|(0<<2)|(1<<1)|1 = 3
    let mut dist = [0.0f64; 16];
    dist[3] = 1.0;

    for _gen in 0..g {
        let mut next = [0.0f64; 16];
        for (state, &prob) in dist.iter().enumerate() {
            if prob == 0.0 {
                continue;
            }
            let a1 = (state >> 3) & 1;
            let b1 = (state >> 2) & 1;
            let a2 = (state >> 1) & 1;
            let b2 = state & 1;

            // Gamete allele pairs and their probabilities
            let g_probs = [
                ((a1, b1), 0.5 * (1.0 - r)),
                ((a2, b2), 0.5 * (1.0 - r)),
                ((a1, b2), 0.5 * r),
                ((a2, b1), 0.5 * r),
            ];
            for &((ga1, gb1), p1) in &g_probs {
                for &((ga2, gb2), p2) in &g_probs {
                    let ns = (ga1 << 3) | (gb1 << 2) | (ga2 << 1) | gb2;
                    next[ns] += prob * p1 * p2;
                }
            }
        }
        dist = next;
    }

    let mut cond = [[0.0; 4]; 4];
    for s1 in 0..4 {
        let a1 = s1 >> 1;
        let a2 = s1 & 1;
        let mut row_sum = 0.0;
        for s2 in 0..4 {
            let b1 = s2 >> 1;
            let b2 = s2 & 1;
            let idx = (a1 << 3) | (b1 << 2) | (a2 << 1) | b2;
            cond[s1][s2] = dist[idx];
            row_sum += dist[idx];
        }
        if row_sum > 0.0 {
            for s2 in 0..4 {
                cond[s1][s2] /= row_sum;
            }
        } else {
            cond[s1].fill(0.25);
        }
    }
    cond
}

fn build_5state_transition(iv: &LanderGreenInterval, cfg: &LanderGreenConfig) -> [[f64; 5]; 5] {
    let eps = cfg.epsilon_ped.clamp(0.0, 0.5);
    let ret = cfg.background_return_prob.clamp(0.0, 1.0);
    let t_lg = if cfg.selfing_generations >= 2 {
        let r = haldane_theta(iv.delta_m0, iv.kappa, 0.5 * (iv.eta_mat + iv.eta_pat));
        exact_selfing_transition(r, cfg.selfing_generations)
    } else {
        let tm = haldane_theta(iv.delta_m0, iv.kappa, iv.eta_mat);
        let tp = haldane_theta(iv.delta_m0, iv.kappa, iv.eta_pat);
        let mut mat = [[0.0; 4]; 4];
        for s1 in 0..4 {
            let m1 = s1 >> 1;
            let p1 = s1 & 1;
            for s2 in 0..4 {
                let m2 = s2 >> 1;
                let p2 = s2 & 1;
                let pm = if m1 == m2 { 1.0 - tm } else { tm };
                let pp = if p1 == p2 { 1.0 - tp } else { tp };
                mat[s1][s2] = pm * pp;
            }
        }
        mat
    };

    let mut t5 = [[0.0; 5]; 5];
    for s1 in 0..4 {
        for s2 in 0..4 {
            t5[s1][s2] = (1.0 - eps) * t_lg[s1][s2];
        }
        t5[s1][4] = eps;
    }
    for s2 in 0..4 {
        t5[4][s2] = 0.25 * ret;
    }
    t5[4][4] = 1.0 - ret;
    t5
}

/// Fast `O(L)` 2x2 Lander-Green meiosis-indicator HMM `(m_mat, m_pat) in {0, 1}^2`
/// with background panel leakage `eps_ped = 1e-3` (Extensions Part 2.2).
pub fn lander_green_trio_hmm(
    sites: &[LanderGreenSite],
    intervals: &[LanderGreenInterval],
    config: &LanderGreenConfig,
) -> anyhow::Result<LanderGreenOutput> {
    let l = sites.len();
    ensure!(l > 0, "sites must be non-empty");
    ensure!(
        intervals.len() == l - 1,
        "intervals len {} != L-1={}",
        intervals.len(),
        l - 1
    );

    let eps = config.epsilon_ped.clamp(0.0, 0.5);
    // Compute scaled linear emissions and per-site log-scale factors
    let mut emit = Vec::with_capacity(l);
    let mut log_scales = Vec::with_capacity(l);
    let mut bg_only_ll = 0.0;

    for (t, s) in sites.iter().enumerate() {
        ensure!(
            s.bg_log_emission.is_finite(),
            "site {t} bg_log_emission must be finite"
        );
        ensure!(
            s.offspring_ordered_log_gl.len() == s.num_alleles * s.num_alleles,
            "site {t} offspring_ordered_log_gl len mismatch"
        );
        let m = s.num_alleles;
        let p1 = [s.p1_alleles.0 as usize, s.p1_alleles.1 as usize];
        let p2 = [s.p2_alleles.0 as usize, s.p2_alleles.1 as usize];
        ensure!(p1[0] < m && p1[1] < m && p2[0] < m && p2[1] < m, "parent allele out of range");

        let mut logs = [0.0f64; 5];
        for state in 0..4 {
            let m_ind = state >> 1;
            let p_ind = state & 1;
            let ll_mendel = s.offspring_ordered_log_gl[p1[m_ind] * m + p2[p_ind]];
            // Point-level leakage mixture: (1 - eps) P_mendel + eps P_bg
            let t1 = if ll_mendel.is_finite() {
                (1.0 - eps).ln() + ll_mendel
            } else {
                f64::NEG_INFINITY
            };
            let t2 = if eps > 0.0 && s.bg_log_emission.is_finite() {
                eps.ln() + s.bg_log_emission
            } else {
                f64::NEG_INFINITY
            };
            logs[state] = logsumexp(&[t1, t2]);
        }
        logs[4] = s.bg_log_emission;
        bg_only_ll += s.bg_log_emission;

        let max_l = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        ensure!(max_l.is_finite(), "all emissions -inf at site {t}");
        log_scales.push(max_l);
        emit.push([
            (logs[0] - max_l).exp(),
            (logs[1] - max_l).exp(),
            (logs[2] - max_l).exp(),
            (logs[3] - max_l).exp(),
            (logs[4] - max_l).exp(),
        ]);
    }

    let trans: Vec<[[f64; 5]; 5]> = intervals
        .iter()
        .map(|iv| build_5state_transition(iv, config))
        .collect();

    // Initial prior: (1 - eps)/4 on Mendelian states, eps on BackgroundPanel
    let init_p = [
        0.25 * (1.0 - eps),
        0.25 * (1.0 - eps),
        0.25 * (1.0 - eps),
        0.25 * (1.0 - eps),
        eps,
    ];

    // Forward pass (5 states -> O(L))
    let mut alpha = vec![[0.0f64; 5]; l];
    let mut zs = vec![0.0f64; l];
    let mut total_ll = 0.0;
    for t in 0..l {
        let mut z = 0.0;
        if t == 0 {
            for s in 0..5 {
                alpha[0][s] = init_p[s] * emit[0][s];
                z += alpha[0][s];
            }
        } else {
            let tm = &trans[t - 1];
            for s_next in 0..5 {
                let mut pred = 0.0;
                for s_prev in 0..5 {
                    pred += alpha[t - 1][s_prev] * tm[s_prev][s_next];
                }
                alpha[t][s_next] = pred * emit[t][s_next];
                z += alpha[t][s_next];
            }
        }
        if z <= 0.0 || !z.is_finite() {
            bail!("zero normalizer at site {t} in Lander-Green HMM");
        }
        zs[t] = z;
        total_ll += z.ln() + log_scales[t];
        for s in 0..5 {
            alpha[t][s] /= z;
        }
    }

    // Backward pass + expected crossover counting
    let mut beta = vec![[1.0f64; 5]; l];
    let mut meiosis_posteriors = vec![[0.0f64; 5]; l];
    let mut expected_crossovers_mat = 0.0;
    let mut expected_crossovers_pat = 0.0;

    for t in (0..l).rev() {
        let mut z_p = 0.0;
        for s in 0..5 {
            let v = alpha[t][s] * beta[t][s];
            meiosis_posteriors[t][s] = v;
            z_p += v;
        }
        for s in 0..5 {
            meiosis_posteriors[t][s] /= z_p;
        }
        if t > 0 {
            let tm = &trans[t - 1];
            let inv_zt = 1.0 / zs[t];
            for s_prev in 0..5 {
                let mut sum = 0.0;
                for s_next in 0..5 {
                    let b_term = emit[t][s_next] * beta[t][s_next];
                    sum += tm[s_prev][s_next] * b_term;
                    if s_prev < 4 && s_next < 4 {
                        let xi = alpha[t - 1][s_prev] * tm[s_prev][s_next] * b_term * inv_zt;
                        if (s_prev >> 1) != (s_next >> 1) {
                            expected_crossovers_mat += xi;
                        }
                        if (s_prev & 1) != (s_next & 1) {
                            expected_crossovers_pat += xi;
                        }
                    }
                }
                beta[t - 1][s_prev] = sum * inv_zt;
            }
        }
    }

    // Viterbi pass (5 states -> O(L))
    let mut v_score = [0.0f64; 5];
    for s in 0..5 {
        v_score[s] = init_p[s].ln() + emit[0][s].max(1e-300).ln();
    }
    let mut bp = vec![[0u8; 5]; l];
    for t in 1..l {
        let tm = &trans[t - 1];
        let mut next_v = [f64::NEG_INFINITY; 5];
        for s_next in 0..5 {
            let le = emit[t][s_next].max(1e-300).ln();
            let mut best = f64::NEG_INFINITY;
            let mut best_prev = 0u8;
            for s_prev in 0..5 {
                let lt = if tm[s_prev][s_next] > 0.0 {
                    tm[s_prev][s_next].ln()
                } else {
                    f64::NEG_INFINITY
                };
                let cand = v_score[s_prev] + lt + le;
                if cand > best {
                    best = cand;
                    best_prev = s_prev as u8;
                }
            }
            next_v[s_next] = best;
            bp[t][s_next] = best_prev;
        }
        v_score = next_v;
    }
    let mut cur_s = 0u8;
    let mut best_term = f64::NEG_INFINITY;
    for s in 0..5 {
        if v_score[s] > best_term {
            best_term = v_score[s];
            cur_s = s as u8;
        }
    }
    let mut viterbi_states = vec![0u8; l];
    for t in (0..l).rev() {
        viterbi_states[t] = cur_s;
        if t > 0 {
            cur_s = bp[t][cur_s as usize];
        }
    }

    // Decode ordered offspring alleles & confidence per site
    let mut phased_offspring_alleles = Vec::with_capacity(l);
    let mut phase_confidences = Vec::with_capacity(l);
    let mut bg_dom_sites = 0usize;
    for t in 0..l {
        let post = &meiosis_posteriors[t];
        if post[4] > 0.5 {
            bg_dom_sites += 1;
        }
        // Pick best Mendelian indicator state (or Viterbi state if Mendelian)
        let mut best_m = 0usize;
        let mut best_p = -1.0;
        for s in 0..4 {
            if post[s] > best_p {
                best_p = post[s];
                best_m = s;
            }
        }
        let m_ind = best_m >> 1;
        let p_ind = best_m & 1;
        let a_mat = if m_ind == 0 {
            sites[t].p1_alleles.0
        } else {
            sites[t].p1_alleles.1
        };
        let a_pat = if p_ind == 0 {
            sites[t].p2_alleles.0
        } else {
            sites[t].p2_alleles.1
        };
        // Sum posterior mass supporting this exact ordered allele pair (a_mat, a_pat)
        let mut pair_prob = 0.0;
        for s in 0..4 {
            let am = if (s >> 1) == 0 {
                sites[t].p1_alleles.0
            } else {
                sites[t].p1_alleles.1
            };
            let ap = if (s & 1) == 0 {
                sites[t].p2_alleles.0
            } else {
                sites[t].p2_alleles.1
            };
            if am == a_mat && ap == a_pat {
                pair_prob += post[s];
            }
        }
        phased_offspring_alleles.push((a_mat, a_pat));
        phase_confidences.push(pair_prob.clamp(0.0, 1.0));
    }

    let pedigree_llr = total_ll - bg_only_ll;
    let pedigree_conflict = pedigree_llr < config.conflict_llr_threshold || bg_dom_sites * 2 > l;

    Ok(LanderGreenOutput {
        meiosis_posteriors,
        viterbi_states,
        phased_offspring_alleles,
        phase_confidences,
        expected_crossovers_mat,
        expected_crossovers_pat,
        total_ll,
        bg_only_ll,
        pedigree_llr,
        pedigree_conflict,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lander_green_phased_trio_with_recombination_and_single_site_leakage() {
        // Phased parents P1=(0..0 | 1..1) and P2=(0..0 | 1..1) across 20 sites.
        // Offspring inherits mat=0, pat=0 on sites 0..10, then recombines on mat to mat=1 on sites 10..20!
        // Plus site 5 has a de novo / genotyping error (offspring is 1/1 while mat=0, pat=0 would give 0/0),
        // testing that eps_ped = 1e-3 absorbs the single outlier without breaking phase!
        let l = 20;
        let bg_ll = -(2.0_f64).ln(); // flat background log(0.5) ~ -0.693
        let mut sites = Vec::with_capacity(l);
        for t in 0..l {
            let p1 = (0, 1);
            let p2 = (0, 1);
            // Expected offspring alleles: (0,0) for t < 10, (1,0) for t >= 10
            let dosage_gl = if t == 5 {
                // Genotyping error / de novo at site 5
                [-12.0, -5.0, 0.0]
            } else if t < 10 {
                [0.0, -6.0, -12.0]
            } else {
                [-6.0, 0.0, -6.0]
            };
            sites.push(LanderGreenSite::from_biallelic_dosage_gl(
                p1,
                p2,
                dosage_gl,
                bg_ll,
            ));
        }
        // Make site 15 informative homozygous (1/1 -> only mat=1, pat=1, wait: let's keep pat=0 by making P2=(0,0) at t>=12!)
        for t in 12..l {
            sites[t].p2_alleles = (0, 0);
        }
        let intervals = vec![
            LanderGreenInterval {
                delta_m0: 0.02,
                kappa: 1.0,
                eta_mat: 1.0,
                eta_pat: 1.0,
            };
            l - 1
        ];

        let out = lander_green_trio_hmm(&sites, &intervals, &LanderGreenConfig::default()).unwrap();
        assert!(!out.pedigree_conflict, "pedigree_llr={}", out.pedigree_llr);
        assert!(out.pedigree_llr > 0.0);
        // Sites 0..9 should be state 0 (0,0), sites 12..19 should be state 2 (1,0)
        assert_eq!(out.viterbi_states[2], 0);
        assert_eq!(out.viterbi_states[5], 0); // single error absorbed by eps_ped!
        assert_eq!(out.viterbi_states[15], 2);
        assert_eq!(out.phased_offspring_alleles[15], (1, 0));
        assert!(out.expected_crossovers_mat > 0.7 && out.expected_crossovers_mat < 1.5);
    }

    #[test]
    fn test_lander_green_selfing_and_mislabeled_conflict_detection() {
        // Selfing F2 cross: P1 = P2 = (0, 1) across 15 sites, offspring homozygous 1/1 everywhere -> state (1,1)
        let l = 15;
        let bg_ll = (0.25_f64).ln();
        let sites: Vec<LanderGreenSite> = (0..l)
            .map(|_| {
                LanderGreenSite::from_biallelic_dosage_gl(
                    (0, 1),
                    (0, 1),
                    [-12.0, -6.0, 0.0],
                    bg_ll,
                )
            })
            .collect();
        let intervals = vec![
            LanderGreenInterval {
                delta_m0: 0.01,
                kappa: 1.0,
                eta_mat: 1.0,
                eta_pat: 1.0,
            };
            l - 1
        ];

        let out_self = lander_green_trio_hmm(
            &sites,
            &intervals,
            &LanderGreenConfig {
                selfing_generations: 2,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(!out_self.pedigree_conflict);
        assert_eq!(out_self.viterbi_states[7], 3); // (1,1)

        // Mislabeled cross: P1=(0,0), P2=(0,0) everywhere, offspring is 1/1 everywhere!
        let bad_sites: Vec<LanderGreenSite> = (0..l)
            .map(|_| {
                LanderGreenSite::from_biallelic_dosage_gl(
                    (0, 0),
                    (0, 0),
                    [-20.0, -10.0, 0.0],
                    bg_ll,
                )
            })
            .collect();
        let out_bad =
            lander_green_trio_hmm(&bad_sites, &intervals, &LanderGreenConfig::default()).unwrap();
        assert!(out_bad.pedigree_conflict);
        assert_eq!(out_bad.viterbi_states[7], 4); // BackgroundPanel state
    }
}
