//! Anti-circularity reliability gate under strict family-excluded LOO (`H_{-fam(i)}`)
//! with smooth sigmoid shrinkage `alpha_i` and spatial block-wise anomaly scanning
//! (`Delta_gate(i, beta)` for ghost introgression and chimera detection).

use crate::fb::{
    exclusive_haploid_allele_priors, lumpable_forward_backward_diploid,
    lumpable_forward_backward_haploid_log, DiploidFbConfig, IntervalSpec,
};
use anyhow::ensure;
use arrg_core::{
    logsumexp, sigmoid, IndividualId, PedigreeEdgeRecord, RelatednessRecord, ReliabilityGateRecord,
    StableUid,
};
use std::collections::{HashMap, HashSet, VecDeque};

/// Configuration for the family-excluded LOO reliability gate.
#[derive(Debug, Clone)]
pub struct GateConfig {
    /// Gate threshold `tau_gate` (default `0.6`, Eq. 2.8 / Fig. 6B).
    pub tau_gate: f64,
    /// Sigmoid steepness `slope` (default `1.65`).
    pub slope: f64,
    /// Minimum standard-error denominator floor preventing division by zero.
    pub sigma_floor: f64,
    /// Kinship `phi` threshold at or above which panel relatives are excluded (`H_{-fam(i)}`).
    pub min_kinship_exclude: f64,
    /// Maximum pedigree graph hop distance to exclude (default `2`: 1st and 2nd degree relatives).
    pub exclude_pedigree_hops: usize,
    /// Minimum drop `Delta_gate(i) - Delta_gate(i, beta)` (when `alpha_beta < 0.5`) to flag a spatial dip.
    pub block_dip_z_threshold: f64,
    /// Alpha threshold below which a target or block is flagged as anomalous.
    pub anomaly_alpha_threshold: f64,
    pub eps: f64,
}

impl Default for GateConfig {
    fn default() -> Self {
        Self {
            tau_gate: 0.6,
            slope: 1.65,
            sigma_floor: 0.05,
            min_kinship_exclude: 0.0625,
            exclude_pedigree_hops: 2,
            block_dip_z_threshold: 1.5,
            anomaly_alpha_threshold: 0.25,
            eps: 1e-15,
        }
    }
}

/// Colinear block span `[start_site, end_site)` for spatial `Delta_gate(i, beta)` scanning.
#[derive(Debug, Clone)]
pub struct GateBlockInput {
    pub stable_uid: StableUid,
    pub start_site: usize,
    pub end_site: usize,
}

/// Output of `compute_reliability_gate`.
#[derive(Debug, Clone)]
pub struct GateOutput {
    /// Global individual-level reliability gate record (`stable_uid: None`).
    pub global_record: ReliabilityGateRecord,
    /// Per-block spatial reliability gate records (`stable_uid: Some(...)`).
    pub block_records: Vec<ReliabilityGateRecord>,
    /// Gated mixture priors `tilde_pi_i(g) = alpha_i * pi^{ARRG}_i(g) + (1 - alpha_i) * pi_flat(g)`
    /// across all `L` sites.
    pub gated_priors: Vec<Vec<f64>>,
    /// Raw emission-exclusive ARRG priors `pi^{ARRG}_i(g)` computed under `H_{-fam(i)}`.
    pub arrg_priors: Vec<Vec<f64>>,
    /// Individual IDs excluded from the panel (`fam(i)` including `i` itself).
    pub excluded_individuals: Vec<IndividualId>,
    /// Indices of active panel haplotypes retained in `H_{-fam(i)}`.
    pub active_panel_indices: Vec<usize>,
}

/// Collects the family-exclusion set `fam(i)` containing `target_id`, all individuals within
/// `max_hops` undirected edges in `pedigree_edges`, and any individuals with
/// `kinship_phi >= min_kinship_exclude` in `relatedness`.
pub fn family_excluded_individuals(
    target_id: &IndividualId,
    pedigree_edges: &[PedigreeEdgeRecord],
    relatedness: &[RelatednessRecord],
    min_kinship_exclude: f64,
    max_hops: usize,
) -> HashSet<IndividualId> {
    let mut adj: HashMap<&IndividualId, Vec<&IndividualId>> = HashMap::new();
    for edge in pedigree_edges {
        adj.entry(&edge.offspring_id)
            .or_default()
            .push(&edge.parent_id);
        adj.entry(&edge.parent_id)
            .or_default()
            .push(&edge.offspring_id);
    }

    let mut excluded = HashSet::new();
    excluded.insert(target_id.clone());

    let mut queue = VecDeque::new();
    queue.push_back((target_id, 0usize));
    while let Some((cur, depth)) = queue.pop_front() {
        if depth >= max_hops {
            continue;
        }
        if let Some(nbrs) = adj.get(cur) {
            for &nbr in nbrs {
                if excluded.insert(nbr.clone()) {
                    queue.push_back((nbr, depth + 1));
                }
            }
        }
    }

    for rel in relatedness {
        if rel.kinship_phi >= min_kinship_exclude {
            if &rel.ind_a == target_id {
                excluded.insert(rel.ind_b.clone());
            } else if &rel.ind_b == target_id {
                excluded.insert(rel.ind_a.clone());
            }
        }
    }

    excluded
}

fn standardized_delta_and_alpha(
    diffs: &[f64],
    config: &GateConfig,
) -> (f64, f64, f64) {
    let m = diffs.len();
    if m == 0 {
        let delta = 0.0;
        let alpha = sigmoid(config.slope * (delta - config.tau_gate));
        return (0.0, delta, alpha);
    }
    let mean = diffs.iter().sum::<f64>() / (m as f64);
    let var = if m > 1 {
        diffs
            .iter()
            .map(|&d| {
                let r = d - mean;
                r * r
            })
            .sum::<f64>()
            / ((m - 1) as f64)
    } else {
        0.0
    };
    let se = (var / (m as f64)).sqrt().max(config.sigma_floor);
    let delta = mean / se;
    let alpha = sigmoid(config.slope * (delta - config.tau_gate));
    (mean, delta, alpha)
}

/// Computes the quantitative reliability gate strictly under family-excluded LOO (`H_{-fam(i)}`),
/// returning global + spatial block-wise `ReliabilityGateRecord`s and gated mixture priors
/// `tilde_pi_i = alpha_i * pi^{ARRG}_i + (1 - alpha_i) * pi_flat`.
#[allow(clippy::too_many_arguments)]
pub fn compute_reliability_gate(
    target_id: &IndividualId,
    panel_individual_ids: &[IndividualId],
    pedigree_edges: &[PedigreeEdgeRecord],
    relatedness: &[RelatednessRecord],
    target_log_gls: &[Vec<f64>],
    panel_alleles: &[Vec<u16>],
    pi_full: &[f64],
    intervals_full: &[IntervalSpec],
    ploidy: u8,
    blocks: &[GateBlockInput],
    null_prior: Option<&[f64]>,
    config: &GateConfig,
) -> anyhow::Result<GateOutput> {
    let l = target_log_gls.len();
    let n_full = panel_individual_ids.len();
    ensure!(l > 0, "target_log_gls must be non-empty");
    ensure!(ploidy == 1 || ploidy == 2, "gate supports ploidy 1 or 2");
    ensure!(panel_alleles.len() == l, "panel_alleles length != L");
    ensure!(pi_full.len() == n_full, "pi_full length != N_full");
    ensure!(
        intervals_full.len() == l - 1,
        "intervals_full length != L-1"
    );
    let num_states = target_log_gls[0].len();
    ensure!(num_states >= 2, "genotype state space must have >= 2 states");
    for (t, gl) in target_log_gls.iter().enumerate() {
        ensure!(gl.len() == num_states, "target_log_gls[{t}] len mismatch");
        ensure!(panel_alleles[t].len() == n_full, "panel_alleles[{t}] len != N_full");
    }

    // Determine null/flat prior
    let flat_prior = vec![1.0 / (num_states as f64); num_states];
    let null_p: &[f64] = match null_prior {
        Some(p) => {
            ensure!(p.len() == num_states, "null_prior length mismatch");
            p
        }
        None => &flat_prior,
    };
    let log_null_p: Vec<f64> = null_p
        .iter()
        .map(|&p| if p > 0.0 { p.ln() } else { f64::NEG_INFINITY })
        .collect();

    let mut loo_ll_null = Vec::with_capacity(l);
    for gl in target_log_gls {
        let terms: Vec<f64> = (0..num_states).map(|g| gl[g] + log_null_p[g]).collect();
        loo_ll_null.push(logsumexp(&terms));
    }

    // Enforce H_{-fam(i)} strictly
    let excluded_set = family_excluded_individuals(
        target_id,
        pedigree_edges,
        relatedness,
        config.min_kinship_exclude,
        config.exclude_pedigree_hops,
    );
    let active_indices: Vec<usize> = (0..n_full)
        .filter(|&k| !excluded_set.contains(&panel_individual_ids[k]))
        .collect();
    let mut excluded_individuals: Vec<IndividualId> = excluded_set.into_iter().collect();
    excluded_individuals.sort();

    // Empty panel after family exclusion -> fallback alpha = 0 (pure flat prior)
    if active_indices.is_empty() {
        let mean_null = loo_ll_null.iter().sum::<f64>() / (l as f64);
        let global_record = ReliabilityGateRecord {
            individual_id: target_id.clone(),
            stable_uid: None,
            delta_gate: -10.0,
            alpha_weight: 0.0,
            loo_ll_arrg: mean_null,
            loo_ll_null: mean_null,
            flagged_anomaly: true,
        };
        let block_records = blocks
            .iter()
            .map(|b| {
                let s = b.start_site.min(l);
                let e = b.end_site.min(l).max(s);
                let m_null = if e > s {
                    loo_ll_null[s..e].iter().sum::<f64>() / ((e - s) as f64)
                } else {
                    mean_null
                };
                ReliabilityGateRecord {
                    individual_id: target_id.clone(),
                    stable_uid: Some(b.stable_uid.clone()),
                    delta_gate: -10.0,
                    alpha_weight: 0.0,
                    loo_ll_arrg: m_null,
                    loo_ll_null: m_null,
                    flagged_anomaly: true,
                }
            })
            .collect();
        let arrg_priors = vec![flat_prior.clone(); l];
        let gated_priors = vec![flat_prior; l];
        return Ok(GateOutput {
            global_record,
            block_records,
            gated_priors,
            arrg_priors,
            excluded_individuals,
            active_panel_indices: active_indices,
        });
    }

    // Build renormalized pi and filtered intervals over H_{-fam(i)}
    let n_act = active_indices.len();
    let mut pi_act: Vec<f64> = active_indices.iter().map(|&k| pi_full[k].max(0.0)).collect();
    let pi_sum: f64 = pi_act.iter().sum();
    ensure!(pi_sum > 0.0, "active panel weights sum to zero");
    for p in &mut pi_act {
        *p /= pi_sum;
    }

    let mut alleles_act: Vec<Vec<u16>> = Vec::with_capacity(l);
    for row in panel_alleles {
        alleles_act.push(active_indices.iter().map(|&k| row[k]).collect());
    }

    let mut intervals_act: Vec<IntervalSpec> = Vec::with_capacity(l - 1);
    for iv in intervals_full {
        // Retain only populated classes in H_{-fam(i)}
        let mut old_to_new: HashMap<usize, usize> = HashMap::new();
        let mut new_to_old: Vec<usize> = Vec::new();
        let mut class_map_act = Vec::with_capacity(n_act);
        for &k in &active_indices {
            let old_c = iv.class_map[k];
            let new_c = match old_to_new.get(&old_c) {
                Some(&c) => c,
                None => {
                    let c = new_to_old.len();
                    old_to_new.insert(old_c, c);
                    new_to_old.push(old_c);
                    c
                }
            };
            class_map_act.push(new_c);
        }
        let k_new = new_to_old.len();
        let mut omega_new = vec![0.0; k_new * k_new];
        for (a_new, &a_old) in new_to_old.iter().enumerate() {
            for (b_new, &b_old) in new_to_old.iter().enumerate() {
                omega_new[a_new * k_new + b_new] = iv.omega[a_old * iv.k + b_old];
            }
        }
        intervals_act.push(IntervalSpec {
            k: k_new,
            class_map: class_map_act,
            omega: omega_new,
        });
    }

    // Run LOO Forward-Backward strictly on H_{-fam(i)}
    let (loo_ll_arrg, arrg_priors) = if ploidy == 1 {
        let mut log_emit = Vec::with_capacity(l);
        for t in 0..l {
            let gl = &target_log_gls[t];
            let al = &alleles_act[t];
            log_emit.push(
                al.iter()
                    .map(|&a| gl.get(a as usize).copied().unwrap_or(f64::NEG_INFINITY))
                    .collect(),
            );
        }
        let fb = lumpable_forward_backward_haploid_log(&log_emit, &pi_act, &intervals_act, config.eps)?;
        let mut priors = Vec::with_capacity(l);
        for t in 0..l {
            let g_slice = &fb.gamma_excl[t * n_act..(t + 1) * n_act];
            priors.push(exclusive_haploid_allele_priors(
                g_slice,
                &alleles_act[t],
                num_states,
            ));
        }
        (fb.loo_ll, priors)
    } else {
        let mut scaled_emit = Vec::with_capacity(l);
        let mut max_logs = Vec::with_capacity(l);
        for t in 0..l {
            let gl = &target_log_gls[t];
            let al = &alleles_act[t];
            let m = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            max_logs.push(m);
            let mut em = vec![0.0; n_act * n_act];
            for k1 in 0..n_act {
                let a1 = al[k1] as usize;
                for k2 in 0..n_act {
                    let g = a1 + al[k2] as usize;
                    let lv = gl.get(g).copied().unwrap_or(f64::NEG_INFINITY);
                    em[k1 * n_act + k2] = if lv.is_finite() { (lv - m).exp() } else { 0.0 };
                }
            }
            scaled_emit.push(em);
        }
        let mut fb = lumpable_forward_backward_diploid(
            &scaled_emit,
            &pi_act,
            &intervals_act,
            Some(&alleles_act),
            &DiploidFbConfig {
                eps: config.eps,
                ..Default::default()
            },
        )?;
        for t in 0..l {
            fb.loo_ll[t] += max_logs[t];
        }
        let priors = fb.pi_arrg_dosage.unwrap();
        (fb.loo_ll, priors)
    };

    let diffs: Vec<f64> = loo_ll_arrg
        .iter()
        .zip(loo_ll_null.iter())
        .map(|(&a, &n)| a - n)
        .collect();

    let mean_arrg = loo_ll_arrg.iter().sum::<f64>() / (l as f64);
    let mean_null = loo_ll_null.iter().sum::<f64>() / (l as f64);
    let (_, global_delta, global_alpha) = standardized_delta_and_alpha(&diffs, config);
    let global_record = ReliabilityGateRecord {
        individual_id: target_id.clone(),
        stable_uid: None,
        delta_gate: global_delta,
        alpha_weight: global_alpha,
        loo_ll_arrg: mean_arrg,
        loo_ll_null: mean_null,
        flagged_anomaly: global_alpha < config.anomaly_alpha_threshold,
    };

    // Spatial block-wise Delta_gate(i, beta) outlier scan
    let mut block_records = Vec::with_capacity(blocks.len());
    for blk in blocks {
        let s = blk.start_site;
        let e = blk.end_site;
        ensure!(
            s < e && e <= l,
            "invalid block range [{s}, {e}) for L={l}"
        );
        let b_mean_arrg = loo_ll_arrg[s..e].iter().sum::<f64>() / ((e - s) as f64);
        let b_mean_null = loo_ll_null[s..e].iter().sum::<f64>() / ((e - s) as f64);
        let (_, b_delta, b_alpha) = standardized_delta_and_alpha(&diffs[s..e], config);
        let localized_dip = global_alpha >= 0.5
            && b_alpha < 0.5
            && (global_delta - b_delta) >= config.block_dip_z_threshold;
        let flagged = b_alpha < config.anomaly_alpha_threshold || localized_dip;
        block_records.push(ReliabilityGateRecord {
            individual_id: target_id.clone(),
            stable_uid: Some(blk.stable_uid.clone()),
            delta_gate: b_delta,
            alpha_weight: b_alpha,
            loo_ll_arrg: b_mean_arrg,
            loo_ll_null: b_mean_null,
            flagged_anomaly: flagged,
        });
    }

    // Gated mixture prior: tilde_pi_i(g) = alpha_i * pi^{ARRG}_i(g) + (1 - alpha_i) * pi_flat(g)
    let mut gated_priors = Vec::with_capacity(l);
    for arrg_p in &arrg_priors {
        let mixed: Vec<f64> = arrg_p
            .iter()
            .zip(flat_prior.iter())
            .map(|(&pa, &pf)| global_alpha * pa + (1.0 - global_alpha) * pf)
            .collect();
        gated_priors.push(mixed);
    }

    Ok(GateOutput {
        global_record,
        block_records,
        gated_priors,
        arrg_priors,
        excluded_individuals,
        active_panel_indices: active_indices,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::{PedigreeRole, Sha256Digest};

    #[test]
    fn test_family_loo_gate_in_panel_vs_out_of_panel_and_ghost_introgression() {
        let l = 40;
        let n_haps = 10;
        // 5 panel individuals (2 haps each): ind_0..ind_4
        let panel_ids: Vec<IndividualId> = (0..n_haps)
            .map(|k| IndividualId::new(format!("ind_{}", k / 2)))
            .collect();
        let pi_full = vec![1.0 / (n_haps as f64); n_haps];

        // Panel haplotypes carry strong LD structure:
        // ind_0..ind_2 (clade A): alternating (0,1,0,1...) or (1,0,1,0...)
        // ind_3..ind_4 (clade B): block pattern (0,0,1,1...)
        let mut panel_alleles = vec![vec![0u16; n_haps]; l];
        for t in 0..l {
            for k in 0..n_haps {
                panel_alleles[t][k] = if k < 6 {
                    ((t + k) % 2) as u16
                } else {
                    (((t / 2) + k) % 2) as u16
                };
            }
        }
        let intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|_| IntervalSpec {
                k: 2,
                class_map: vec![0, 0, 0, 0, 0, 0, 1, 1, 1, 1],
                omega: vec![0.05, 0.005, 0.005, 0.05],
            })
            .collect();

        // Target 1: in-panel target (matches ind_0, and has a sibling ind_1 in panel that MUST be excluded!)
        // Wait: ind_2 also carries the same clade-A LD pattern, so even with ind_0 and ind_1 excluded
        // via family LOO, clade A in H_{-fam} still predicts Target 1 accurately!
        let pedigree = vec![PedigreeEdgeRecord {
            offspring_id: IndividualId::new("target_in"),
            parent_id: IndividualId::new("ind_0"),
            role: PedigreeRole::Maternal,
            selfing_generations: 0,
            prior_confidence: 1.0,
            source: "recorded".to_string(),
        }];
        let relatedness = vec![RelatednessRecord {
            ind_a: IndividualId::new("target_in"),
            ind_b: IndividualId::new("ind_1"),
            kinship_phi: 0.25,
            k0: 0.25,
            k1: 0.5,
            k2: 0.25,
            ibd_source: "gl".to_string(),
        }];

        // Target 1 haploid: copies hap 4 (ind_2, not in fam) with strong GLs (3.0 vs -3.0)
        let target_in_gls: Vec<Vec<f64>> = (0..l)
            .map(|t| {
                let true_a = panel_alleles[t][4];
                if true_a == 0 {
                    vec![0.0, -4.0]
                } else {
                    vec![-4.0, 0.0]
                }
            })
            .collect();

        let blocks = vec![
            GateBlockInput {
                stable_uid: StableUid::from_content("blk", b"b0"),
                start_site: 0,
                end_site: 20,
            },
            GateBlockInput {
                stable_uid: StableUid::from_content("blk", b"b1"),
                start_site: 20,
                end_site: 40,
            },
        ];

        let res_in = compute_reliability_gate(
            &IndividualId::new("target_in"),
            &panel_ids,
            &pedigree,
            &relatedness,
            &target_in_gls,
            &panel_alleles,
            &pi_full,
            &intervals,
            1,
            &blocks,
            None,
            &GateConfig::default(),
        )
        .unwrap();

        // Confirm ind_0 and ind_1 were strictly excluded under H_{-fam(i)}
        assert!(res_in
            .excluded_individuals
            .contains(&IndividualId::new("ind_0")));
        assert!(res_in
            .excluded_individuals
            .contains(&IndividualId::new("ind_1")));
        assert_eq!(res_in.active_panel_indices, vec![4, 5, 6, 7, 8, 9]);
        assert!(
            res_in.global_record.alpha_weight > 0.85,
            "expected in-panel alpha > 0.85, got {} (delta={})",
            res_in.global_record.alpha_weight,
            res_in.global_record.delta_gate
        );
        assert!(!res_in.global_record.flagged_anomaly);

        // Target 2: genuinely out-of-panel divergent individual whose LD phase is orthogonal/anti-correlated
        // with every panel haplotype (panel clades have period 2 and 4; target_out flips faster/antiphase)
        let mut panel_alleles_ld = vec![vec![0u16; n_haps]; l];
        for t in 0..l {
            for k in 0..n_haps {
                let blk = t / 5;
                panel_alleles_ld[t][k] = ((blk + k) % 2) as u16;
            }
        }
        let target_out_gls: Vec<Vec<f64>> = (0..l)
            .map(|t| {
                // Alternates every site (period 1) whereas all panel haplotypes are constant within 5-site blocks!
                let a = (t % 2) as u16;
                if a == 0 {
                    vec![0.0, -4.0]
                } else {
                    vec![-4.0, 0.0]
                }
            })
            .collect();
        let stiff_intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|_| IntervalSpec {
                k: 2,
                class_map: vec![0, 0, 0, 0, 0, 0, 1, 1, 1, 1],
                omega: vec![0.005, 0.0005, 0.0005, 0.005],
            })
            .collect();

        let res_out = compute_reliability_gate(
            &IndividualId::new("target_out"),
            &panel_ids,
            &[],
            &[],
            &target_out_gls,
            &panel_alleles_ld,
            &pi_full,
            &stiff_intervals,
            1,
            &blocks,
            None,
            &GateConfig::default(),
        )
        .unwrap();

        assert!(
            res_out.global_record.alpha_weight < 0.15,
            "expected out-of-panel alpha < 0.15, got {} (delta={})",
            res_out.global_record.alpha_weight,
            res_out.global_record.delta_gate
        );
        assert!(res_out.global_record.flagged_anomaly);

        // Spatial block-wise ghost introgression test:
        // Block 0 [0,20) matches hap 4 cleanly; Block 1 [20,40) has divergent ghost introgression!
        let mut ghost_panel = panel_alleles.clone();
        for t in 20..40 {
            ghost_panel[t] = panel_alleles_ld[t].clone();
        }
        let mut ghost_gls = target_in_gls.clone();
        for t in 20..40 {
            let a = (t % 2) as u16;
            ghost_gls[t] = if a == 0 { vec![0.0, -4.0] } else { vec![-4.0, 0.0] };
        }
        let res_ghost = compute_reliability_gate(
            &IndividualId::new("target_ghost"),
            &panel_ids,
            &[],
            &[],
            &ghost_gls,
            &ghost_panel,
            &pi_full,
            &stiff_intervals,
            1,
            &blocks,
            None,
            &GateConfig::default(),
        )
        .unwrap();
        assert!(!res_ghost.block_records[0].flagged_anomaly);
        assert!(res_ghost.block_records[1].flagged_anomaly);
        let _ = Sha256Digest::from_bytes(b"unused");
    }
}
