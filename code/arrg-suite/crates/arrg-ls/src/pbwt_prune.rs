//! Block-level Positional Burrows-Wheeler Transform (PBWT) donor pruning
//! with per-arrangement-class representation guarantees and kinship prior tilting.

use anyhow::ensure;

/// Configuration for PBWT active donor selection.
#[derive(Debug, Clone)]
pub struct PbwtConfig {
    /// Target number of active donors `N_act` to retain.
    pub n_active: usize,
    /// Minimum number of representatives guaranteed per populated arrangement class `C_a` (default 2).
    pub min_per_class: usize,
    /// Multiplicative weight tilting factor for kinship `phi`: `pi_k * (1 + kinship_tilt * phi_k)`.
    pub kinship_tilt: f64,
    /// Half-width of local PBWT neighbor window when scoring near virtual insertion cursor.
    pub neighbor_window: usize,
}

impl Default for PbwtConfig {
    fn default() -> Self {
        Self {
            n_active: 32,
            min_per_class: 2,
            kinship_tilt: 4.0,
            neighbor_window: 4,
        }
    }
}

/// Positional prefix and divergence arrays at the end of a block PBWT pass.
#[derive(Debug, Clone)]
pub struct BlockPbwt {
    pub num_sites: usize,
    pub num_haps: usize,
    /// Final positional prefix array `ppa[0..N]`.
    pub ppa: Vec<usize>,
    /// Final divergence array `div[0..N]` (match start site index with predecessor).
    pub div: Vec<usize>,
}

/// Builds a forward `m`-allelic PBWT over `site_alleles` (`L_b x N`) in `O(L_b N)` time.
pub fn build_block_pbwt(site_alleles: &[Vec<u16>]) -> anyhow::Result<BlockPbwt> {
    let l = site_alleles.len();
    ensure!(l > 0, "site_alleles must be non-empty");
    let n = site_alleles[0].len();
    ensure!(n > 0, "panel must have >= 1 haplotype");

    let mut ppa: Vec<usize> = (0..n).collect();
    let mut div: Vec<usize> = vec![0; n];

    for (t, alleles_t) in site_alleles.iter().enumerate() {
        ensure!(alleles_t.len() == n, "site {t} allele count != N={n}");
        let m_t = alleles_t.iter().copied().max().unwrap_or(0) as usize + 1;
        let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); m_t];
        let mut div_buckets: Vec<Vec<usize>> = vec![Vec::new(); m_t];
        let mut p = vec![t + 1; m_t];

        for i in 0..n {
            let h = ppa[i];
            let d = div[i];
            for pa in &mut p {
                if d > *pa {
                    *pa = d;
                }
            }
            let x = alleles_t[h] as usize;
            buckets[x].push(h);
            div_buckets[x].push(p[x]);
            p[x] = 0;
        }

        let mut pos = 0;
        for x in 0..m_t {
            let len = buckets[x].len();
            ppa[pos..pos + len].copy_from_slice(&buckets[x]);
            div[pos..pos + len].copy_from_slice(&div_buckets[x]);
            pos += len;
        }
    }

    Ok(BlockPbwt {
        num_sites: l,
        num_haps: n,
        ppa,
        div,
    })
}

/// Output of `pbwt_select_active_donors`.
#[derive(Debug, Clone)]
pub struct PbwtSelectionResult {
    /// Sorted indices of selected donors in `0..N`.
    pub selected_indices: Vec<usize>,
    /// Renormalized copying weights `pi_k` for the selected donors (sums to 1.0).
    pub selected_pi: Vec<f64>,
    /// Local PBWT + kinship match score for all `N` panel haplotypes.
    pub donor_scores: Vec<f64>,
    /// Number of selected donors per arrangement class `0..num_classes`.
    pub class_counts: Vec<usize>,
}

/// Scores all `N` reference haplotypes against a single target allele query via forward + reverse PBWT
/// sweep in `O(L_b N)` time.
fn score_pbwt_query(site_alleles: &[Vec<u16>], query: &[Option<u16>], window: usize) -> Vec<f64> {
    let l = site_alleles.len();
    let n = site_alleles[0].len();
    let mut scores = vec![0.0; n];

    // Run both forward and reverse sweeps so matches on both ends of the block are captured.
    for reverse in [false, true] {
        let mut ppa: Vec<usize> = (0..n).collect();
        let mut div: Vec<usize> = vec![0; n];
        let mut f: usize = 0;
        let mut g: usize = n;
        let mut match_len: usize = 0;

        for step in 0..l {
            let t = if reverse { l - 1 - step } else { step };
            let alleles_t = &site_alleles[t];
            let m_t = alleles_t.iter().copied().max().unwrap_or(0) as usize + 1;

            let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); m_t];
            let mut div_buckets: Vec<Vec<usize>> = vec![Vec::new(); m_t];
            let mut p = vec![step + 1; m_t];
            // Prefix counts of each allele before f and g
            let mut count_before_f = vec![0usize; m_t];
            let mut count_before_g = vec![0usize; m_t];

            for i in 0..n {
                let h = ppa[i];
                let d = div[i];
                for pa in &mut p {
                    if d > *pa {
                        *pa = d;
                    }
                }
                let x = alleles_t[h] as usize;
                if i < f {
                    count_before_f[x] += 1;
                }
                if i < g {
                    count_before_g[x] += 1;
                }
                buckets[x].push(h);
                div_buckets[x].push(p[x]);
                p[x] = 0;
            }

            let mut offsets = vec![0usize; m_t];
            let mut pos = 0;
            for x in 0..m_t {
                offsets[x] = pos;
                let len = buckets[x].len();
                ppa[pos..pos + len].copy_from_slice(&buckets[x]);
                div[pos..pos + len].copy_from_slice(&div_buckets[x]);
                pos += len;
            }

            match query[t] {
                Some(qx) if (qx as usize) < m_t => {
                    let qx = qx as usize;
                    let f_next = offsets[qx] + count_before_f[qx];
                    let g_next = offsets[qx] + count_before_g[qx];
                    if f_next < g_next {
                        match_len += 1;
                        let w_bonus = match_len as f64;
                        for &h in &ppa[f_next..g_next] {
                            scores[h] += w_bonus;
                        }
                        // Also credit immediate flanking PBWT neighbors
                        let lo = f_next.saturating_sub(window);
                        let hi = (g_next + window).min(n);
                        for i in lo..f_next {
                            scores[ppa[i]] += 0.25 * w_bonus;
                        }
                        for i in g_next..hi {
                            scores[ppa[i]] += 0.25 * w_bonus;
                        }
                        f = f_next;
                        g = g_next;
                    } else {
                        // Match broke; restart tracking from the matching allele bucket around cursor
                        let b_start = offsets[qx];
                        let b_end = b_start + buckets[qx].len();
                        let lo = f_next.saturating_sub(window).max(b_start);
                        let hi = (f_next + window).min(b_end);
                        for i in lo..hi {
                            scores[ppa[i]] += 0.5;
                        }
                        if b_start < b_end {
                            f = b_start;
                            g = b_end;
                            match_len = 1;
                        } else {
                            f = 0;
                            g = n;
                            match_len = 0;
                        }
                    }
                }
                _ => {
                    // Uninformative / missing / het mask: keep tracking without resetting
                    for &h in &ppa[f..g] {
                        scores[h] += 0.1;
                    }
                }
            }
        }
    }

    scores
}

/// Builds a block PBWT over reference haplotypes and selects the top-`N_act` locally matching
/// donors while guaranteeing `>= min_per_class` (default 2) representatives per populated
/// arrangement class `C_a` and tilting copying weights `pi_k` for known/inferred relatives.
pub fn pbwt_select_active_donors(
    site_alleles: &[Vec<u16>],
    target_alleles: &[Option<u16>],
    class_map: &[usize],
    num_classes: usize,
    base_pi: &[f64],
    kinship_phi: Option<&[f64]>,
    config: &PbwtConfig,
) -> anyhow::Result<PbwtSelectionResult> {
    pbwt_select_active_donors_multi(
        site_alleles,
        &[target_alleles.to_vec()],
        class_map,
        num_classes,
        base_pi,
        kinship_phi,
        config,
    )
}

/// Multi-query variant (e.g., passing 2 complementary pseudo-haplotype queries for a diploid target)
/// guaranteeing `>= min_per_class` representatives per populated arrangement class and tilting `pi_k`.
pub fn pbwt_select_active_donors_multi(
    site_alleles: &[Vec<u16>],
    target_queries: &[Vec<Option<u16>>],
    class_map: &[usize],
    num_classes: usize,
    base_pi: &[f64],
    kinship_phi: Option<&[f64]>,
    config: &PbwtConfig,
) -> anyhow::Result<PbwtSelectionResult> {
    let l = site_alleles.len();
    ensure!(l > 0, "site_alleles must be non-empty");
    let n = site_alleles[0].len();
    ensure!(n > 0, "panel must have >= 1 haplotype");
    ensure!(class_map.len() == n, "class_map length != N");
    ensure!(base_pi.len() == n, "base_pi length != N");
    ensure!(num_classes > 0, "num_classes must be > 0");
    ensure!(!target_queries.is_empty(), "target_queries must be non-empty");
    for (t, row) in site_alleles.iter().enumerate() {
        ensure!(row.len() == n, "site_alleles[{t}] len != N");
    }
    for (q_idx, q) in target_queries.iter().enumerate() {
        ensure!(q.len() == l, "target_queries[{q_idx}] len != L");
    }
    for (k, &c) in class_map.iter().enumerate() {
        ensure!(c < num_classes, "hap {k} class {c} >= num_classes={num_classes}");
    }
    if let Some(phi) = kinship_phi {
        ensure!(phi.len() == n, "kinship_phi length != N");
    }

    // Score each donor via max across target queries (e.g. both homolog proxies) + kinship bonus
    let mut donor_scores = vec![0.0_f64; n];
    for q in target_queries {
        let q_scores = score_pbwt_query(site_alleles, q, config.neighbor_window);
        for k in 0..n {
            if q_scores[k] > donor_scores[k] {
                donor_scores[k] = q_scores[k];
            }
        }
    }
    if let Some(phi) = kinship_phi {
        let max_pbwt = donor_scores.iter().copied().fold(1.0_f64, f64::max);
        for k in 0..n {
            if phi[k] > 0.0 {
                donor_scores[k] += phi[k] * config.kinship_tilt * 0.25 * max_pbwt;
            }
        }
    }

    // Group panel haplotypes by arrangement class
    let mut by_class: Vec<Vec<usize>> = vec![Vec::new(); num_classes];
    for (k, &c) in class_map.iter().enumerate() {
        by_class[c].push(k);
    }
    for members in &mut by_class {
        members.sort_by(|&a, &b| {
            donor_scores[b]
                .partial_cmp(&donor_scores[a])
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.cmp(&b))
        });
    }

    // 1. Guarantee >= min_per_class (e.g. 2) per populated class
    let mut selected_flag = vec![false; n];
    let mut selected = Vec::new();
    for members in &by_class {
        let take = members.len().min(config.min_per_class);
        for &k in &members[..take] {
            if !selected_flag[k] {
                selected_flag[k] = true;
                selected.push(k);
            }
        }
    }

    // 2. Fill remaining slots up to n_active by descending score
    let mut ranked: Vec<usize> = (0..n).collect();
    ranked.sort_by(|&a, &b| {
        donor_scores[b]
            .partial_cmp(&donor_scores[a])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.cmp(&b))
    });
    for k in ranked {
        if selected.len() >= config.n_active {
            break;
        }
        if !selected_flag[k] {
            selected_flag[k] = true;
            selected.push(k);
        }
    }

    selected.sort_unstable();

    // 3. Tilt pi_k for relatives and renormalize over selected donors
    let mut selected_pi = Vec::with_capacity(selected.len());
    let mut pi_sum = 0.0;
    let mut class_counts = vec![0usize; num_classes];
    for &k in &selected {
        class_counts[class_map[k]] += 1;
        let tilt = match kinship_phi {
            Some(phi) if phi[k] > 0.0 => 1.0 + config.kinship_tilt * phi[k],
            _ => 1.0,
        };
        let w = base_pi[k].max(1e-15) * tilt;
        selected_pi.push(w);
        pi_sum += w;
    }
    if pi_sum > 0.0 {
        for w in &mut selected_pi {
            *w /= pi_sum;
        }
    }

    Ok(PbwtSelectionResult {
        selected_indices: selected,
        selected_pi,
        donor_scores,
        class_counts,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pbwt_selects_matching_donors_class_floor_and_kinship_tilt() {
        let l = 20;
        let n = 12;
        // Donors 0..8 are class 0, donors 8..10 are class 1, donors 10..12 are class 2
        let class_map = vec![0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 2, 2];
        let mut site_alleles = vec![vec![0u16; n]; l];
        let mut target = vec![Some(0u16); l];

        // Donors 2 and 5 match target closely; others diverge
        for t in 0..l {
            let t_allele = (t % 2) as u16;
            target[t] = Some(t_allele);
            for k in 0..n {
                site_alleles[t][k] = if k == 2 || k == 5 {
                    t_allele
                } else if k == 8 {
                    if t < 10 { t_allele } else { 1 - t_allele }
                } else {
                    1 - t_allele
                };
            }
        }

        let base_pi = vec![1.0 / (n as f64); n];
        let mut kinship = vec![0.0; n];
        kinship[5] = 0.25; // donor 5 is a 1st-degree relative

        let res = pbwt_select_active_donors(
            &site_alleles,
            &target,
            &class_map,
            3,
            &base_pi,
            Some(&kinship),
            &PbwtConfig {
                n_active: 7,
                min_per_class: 2,
                kinship_tilt: 4.0,
                neighbor_window: 3,
            },
        )
        .unwrap();

        assert_eq!(res.selected_indices.len(), 7);
        assert!(res.selected_indices.contains(&2));
        assert!(res.selected_indices.contains(&5));
        // Guaranteed >= 2 per populated class
        assert!(res.class_counts[0] >= 2);
        assert_eq!(res.class_counts[1], 2);
        assert_eq!(res.class_counts[2], 2);
        // Kinship tilting gives donor 5 higher pi than donor 2
        let pos2 = res.selected_indices.iter().position(|&x| x == 2).unwrap();
        let pos5 = res.selected_indices.iter().position(|&x| x == 5).unwrap();
        assert!(res.selected_pi[pos5] > res.selected_pi[pos2]);
        assert!((res.selected_pi.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    }
}
