use crate::common::{
    configure_threads, default_rate_map_for_segments, index_gls_by_block, normalize_simplex,
    open_registry, read_opt_parquet,
};
use anyhow::{ensure, Result};
use arrg_core::{
    ln_choose, logsumexp, AlleleId, ColorPhaseOverlayRecord, GenotypePosteriorRecord,
    IndividualId, IndividualRecord, MarkerId, PedigreeRole, PriorFamily, ReliabilityGateRecord,
};
use arrg_ls::{
    compute_reliability_gate, dual_decomposition_diploid_phasing, family_excluded_individuals,
    lander_green_trio_hmm, lumpable_forward_backward_diploid, lumpable_forward_backward_haploid,
    pbwt_select_active_donors, DiploidFbConfig, DualDecompConfig, DualDecompIndividualInput,
    GateBlockInput, GateConfig, IntervalSpec, LanderGreenConfig, LanderGreenInterval,
    LanderGreenSite, PbwtConfig,
};
use arrg_store::{
    alleles_path, color_phase_overlay_path, genotypes_gl_path, markers_path, posteriors_path,
    rate_map_path, read_alleles, read_genotypes_gl, read_markers, read_rate_map, read_segments,
    reliability_gates_path, segments_path, write_color_phase_overlay, write_posteriors,
    write_reliability_gates,
};
use clap::Args;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashMap;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct LsArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,

    /// Maximum active panel donors selected per block via PBWT pruning.
    #[arg(long, default_value_t = 32)]
    pub max_active_donors: usize,
}

#[derive(Debug, Serialize)]
struct LsSummary {
    workspace: String,
    blocks_processed: usize,
    posteriors_written: usize,
    phase_overlays_written: usize,
    reliability_gates_written: usize,
}

pub fn run(args: LsArgs) -> Result<()> {
    configure_threads(args.threads);
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let individuals: Vec<IndividualRecord> = db
        .list_individuals()?
        .into_iter()
        .filter(|i| !i.is_outgroup)
        .collect();
    ensure!(!individuals.is_empty(), "no focal individuals in RegistryDb");
    let pedigree = db.list_pedigree_edges()?;
    let relatedness = db.list_relatedness()?;

    let segments = read_opt_parquet(segments_path(ws), read_segments)?;
    ensure!(!segments.is_empty(), "segments.parquet is empty or missing");
    let markers = read_opt_parquet(markers_path(ws), read_markers)?;
    let alleles = read_opt_parquet(alleles_path(ws), read_alleles)?;
    let gls = read_opt_parquet(genotypes_gl_path(ws), read_genotypes_gl)?;
    let mut rate_map = read_opt_parquet(rate_map_path(ws), read_rate_map)?;
    if rate_map.is_empty() {
        rate_map = default_rate_map_for_segments(&segments);
    }

    let gl_map = index_gls_by_block(&gls);

    let mut hap_alleles: HashMap<(MarkerId, String), u16> = HashMap::new();
    for m in &markers {
        let block_gls = gl_map.get(&m.stable_uid);
        for ind in &individuals {
            let p = ind.ploidy.max(1) as usize;
            let best_dos = block_gls
                .and_then(|bm| bm.get(&(m.marker_id.clone(), ind.individual_id.clone())))
                .and_then(|v| {
                    v.iter()
                        .enumerate()
                        .max_by(|a, b| a.1.total_cmp(b.1))
                        .map(|(i, _)| i)
                })
                .unwrap_or(0);
            for h in 1..=p {
                let a = if (h - 1) < best_dos { 1u16 } else { 0u16 };
                hap_alleles.insert((m.marker_id.clone(), format!("{}:H{}", ind.individual_id, h)), a);
            }
        }
    }

    let mut allele_ids_by_m: HashMap<&MarkerId, Vec<AlleleId>> = HashMap::new();
    for a in &alleles {
        allele_ids_by_m
            .entry(&a.marker_id)
            .or_default()
            .push(a.allele_id.clone());
    }

    let ind_refs: Vec<&IndividualRecord> = individuals.iter().collect();
    let gate_cfg = GateConfig::default();

    let per_block: Vec<(
        Vec<GenotypePosteriorRecord>,
        Vec<ColorPhaseOverlayRecord>,
        Vec<ReliabilityGateRecord>,
    )> = segments
        .par_iter()
        .map(|seg| {
            let mut b_markers: Vec<&arrg_core::MarkerRecord> = markers
                .iter()
                .filter(|m| m.stable_uid == seg.stable_uid)
                .collect();
            b_markers.sort_by(|a, b| a.tskit_pos.total_cmp(&b.tskit_pos));
            if b_markers.is_empty() {
                return (Vec::new(), Vec::new(), Vec::new());
            }

            let r_cm_mb = rate_map
                .iter()
                .find(|r| r.left < seg.tskit_right && seg.tskit_left < r.right)
                .map(|r| r.r0_cm_mb)
                .unwrap_or(1.0);

            let mut panel_inds = Vec::new();
            let mut panel_haps = Vec::new();
            for ind in &ind_refs {
                for h in 1..=ind.ploidy.max(1) {
                    panel_inds.push(ind.individual_id.clone());
                    panel_haps.push(format!("{}:H{}", ind.individual_id, h));
                }
            }
            let n_panel = panel_inds.len();
            let pi_full = vec![1.0 / (n_panel.max(1) as f64); n_panel];
            let l = b_markers.len();

            let panel_alleles: Vec<Vec<u16>> = b_markers
                .iter()
                .map(|m| {
                    panel_haps
                        .iter()
                        .map(|hn| hap_alleles.get(&(m.marker_id.clone(), hn.clone())).copied().unwrap_or(0))
                        .collect()
                })
                .collect();

            let intervals_full: Vec<IntervalSpec> = b_markers
                .windows(2)
                .map(|w| {
                    let dist = (w[1].tskit_pos - w[0].tskit_pos).abs().max(1.0);
                    let rho = (r_cm_mb * 1e-8 * dist * 4000.0).max(1e-5);
                    IntervalSpec {
                        k: 1,
                        class_map: vec![0; n_panel],
                        omega: vec![rho],
                    }
                })
                .collect();

            let b_gls = gl_map.get(&seg.stable_uid);
            let mut posts = Vec::new();
            let mut overlays = Vec::new();
            let mut gates = Vec::new();

            for ind in &ind_refs {
                let ploidy = ind.ploidy.max(1);
                let num_states = (ploidy as usize) + 1;
                let target_gls: Vec<Vec<f64>> = b_markers
                    .iter()
                    .map(|m| {
                        let mut v = b_gls
                            .and_then(|bm| bm.get(&(m.marker_id.clone(), ind.individual_id.clone())))
                            .cloned()
                            .unwrap_or_else(|| vec![0.0; num_states]);
                        v.resize(num_states, -50.0);
                        v
                    })
                    .collect();

                let gate_ploidy = if ploidy == 1 { 1 } else { 2 };
                let gate_gls: Vec<Vec<f64>> = if ploidy <= 2 {
                    target_gls.clone()
                } else {
                    target_gls
                        .iter()
                        .map(|v| vec![v[0], logsumexp(&v[1..v.len() - 1]), *v.last().unwrap_or(&0.0)])
                        .collect()
                };

                let gate_out = compute_reliability_gate(
                    &ind.individual_id,
                    &panel_inds,
                    &pedigree,
                    &relatedness,
                    &gate_gls,
                    &panel_alleles,
                    &pi_full,
                    &intervals_full,
                    gate_ploidy,
                    &[GateBlockInput {
                        stable_uid: seg.stable_uid.clone(),
                        start_site: 0,
                        end_site: l,
                    }],
                    None,
                    &gate_cfg,
                )
                .ok();

                let alpha = gate_out
                    .as_ref()
                    .map(|g| g.global_record.alpha_weight)
                    .unwrap_or(0.0);
                if let Some(ref g) = gate_out {
                    gates.extend(g.block_records.clone());
                }

                let fam_excl = family_excluded_individuals(
                    &ind.individual_id,
                    &pedigree,
                    &relatedness,
                    gate_cfg.min_kinship_exclude,
                    gate_cfg.exclude_pedigree_hops,
                );
                let loo_idx: Vec<usize> = (0..n_panel)
                    .filter(|&k| !fam_excl.contains(&panel_inds[k]))
                    .collect();

                let max_dos = (num_states - 1) as u8;
                let mut priors_by_site = vec![vec![1.0 / (num_states as f64); num_states]; l];

                if !loo_idx.is_empty() {
                    let target_approx: Vec<Option<u16>> = target_gls
                        .iter()
                        .map(|v| {
                            v.iter()
                                .enumerate()
                                .max_by(|a, b| a.1.total_cmp(b.1))
                                .map(|(i, _)| if i > 0 { 1 } else { 0 })
                        })
                        .collect();
                    let loo_alleles: Vec<Vec<u16>> = panel_alleles
                        .iter()
                        .map(|row| loo_idx.iter().map(|&k| row[k]).collect())
                        .collect();
                    let pbwt_cfg = PbwtConfig {
                        n_active: args.max_active_donors.min(loo_idx.len()).max(2),
                        ..Default::default()
                    };
                    let Ok(sel) = pbwt_select_active_donors(
                        &loo_alleles,
                        &target_approx,
                        &vec![0; loo_idx.len()],
                        1,
                        &vec![1.0 / (loo_idx.len() as f64); loo_idx.len()],
                        None,
                        &pbwt_cfg,
                    ) else {
                        continue;
                    };
                    let act_indices: Vec<usize> =
                        sel.selected_indices.into_iter().map(|j| loo_idx[j]).collect();
                    let n_act = act_indices.len();
                    let act_alleles: Vec<Vec<u16>> = panel_alleles
                        .iter()
                        .map(|row| act_indices.iter().map(|&k| row[k]).collect())
                        .collect();
                    let act_intervals: Vec<IntervalSpec> = intervals_full
                        .iter()
                        .map(|iv| IntervalSpec {
                            k: 1,
                            class_map: vec![0; n_act],
                            omega: iv.omega.clone(),
                        })
                        .collect();
                    let pi_act = normalize_simplex(&sel.selected_pi);

                    if ploidy == 1 && n_act >= 1 && l >= 2 {
                        let em: Vec<Vec<f64>> = (0..l)
                            .map(|t| {
                                let p0 = target_gls[t][0].exp();
                                let p1 = target_gls[t][1].exp();
                                act_alleles[t]
                                    .iter()
                                    .map(|&a| if a == 0 { p0 } else { p1 }.max(1e-12))
                                    .collect()
                            })
                            .collect();
                        if let Ok(fb) =
                            lumpable_forward_backward_haploid(&em, &pi_act, &act_intervals, 1e-15)
                        {
                            for t in 0..l {
                                let mut p0 = 0.0;
                                let mut p1 = 0.0;
                                for k in 0..n_act {
                                    let w = fb.gamma_excl[t * n_act + k];
                                    if act_alleles[t][k] == 0 {
                                        p0 += w;
                                    } else {
                                        p1 += w;
                                    }
                                }
                                let p_arrg = normalize_simplex(&[p0, p1]);
                                priors_by_site[t] = vec![
                                    alpha * p_arrg[0] + (1.0 - alpha) * 0.5,
                                    alpha * p_arrg[1] + (1.0 - alpha) * 0.5,
                                ];
                            }
                        }
                    } else if ploidy == 2 && n_act >= 2 && l >= 2 {
                        let em_mat: Vec<Vec<f64>> = (0..l)
                            .map(|t| {
                                let g0 = target_gls[t][0].exp();
                                let g1 = target_gls[t][1].exp();
                                let g2 = target_gls[t][2].exp();
                                let mut mat = Vec::with_capacity(n_act * n_act);
                                for &a1 in &act_alleles[t] {
                                    for &a2 in &act_alleles[t] {
                                        let val = match a1 + a2 {
                                            0 => g0,
                                            1 => g1,
                                            _ => g2,
                                        };
                                        mat.push(val.max(1e-12));
                                    }
                                }
                                mat
                            })
                            .collect();
                        if let Ok(fb) = lumpable_forward_backward_diploid(
                            &em_mat,
                            &pi_act,
                            &act_intervals,
                            Some(&act_alleles),
                            &DiploidFbConfig::default(),
                        ) {
                            if let Some(ref dos_priors) = fb.pi_arrg_dosage {
                                for t in 0..l {
                                    let pa = normalize_simplex(&dos_priors[t]);
                                    priors_by_site[t] = vec![
                                        alpha * pa[0] + (1.0 - alpha) * (1.0 / 3.0),
                                        alpha * pa[1] + (1.0 - alpha) * (1.0 / 3.0),
                                        alpha * pa[2] + (1.0 - alpha) * (1.0 / 3.0),
                                    ];
                                }
                            }
                        }

                        let mat_p = pedigree.iter().find(|e| {
                            e.offspring_id == ind.individual_id && e.role == PedigreeRole::Maternal
                        });
                        let pat_p = pedigree.iter().find(|e| {
                            e.offspring_id == ind.individual_id && e.role == PedigreeRole::Paternal
                        });
                        let self_p = pedigree.iter().find(|e| {
                            e.offspring_id == ind.individual_id && e.role == PedigreeRole::SelfParent
                        });
                        if self_p.is_some() || (mat_p.is_some() && pat_p.is_some()) {
                            let (p1_id, p2_id, self_gen) = if let Some(sp) = self_p {
                                (&sp.parent_id, &sp.parent_id, sp.selfing_generations.max(1))
                            } else {
                                (&mat_p.unwrap().parent_id, &pat_p.unwrap().parent_id, 0u16)
                            };
                            let lg_sites: Vec<LanderGreenSite> = (0..l)
                                .map(|t| {
                                    let mid = &b_markers[t].marker_id;
                                    let p1h1 = hap_alleles
                                        .get(&(mid.clone(), format!("{}:H1", p1_id)))
                                        .copied()
                                        .unwrap_or(0);
                                    let p1h2 = hap_alleles
                                        .get(&(mid.clone(), format!("{}:H2", p1_id)))
                                        .copied()
                                        .unwrap_or(0);
                                    let p2h1 = hap_alleles
                                        .get(&(mid.clone(), format!("{}:H1", p2_id)))
                                        .copied()
                                        .unwrap_or(0);
                                    let p2h2 = hap_alleles
                                        .get(&(mid.clone(), format!("{}:H2", p2_id)))
                                        .copied()
                                        .unwrap_or(0);
                                    let bg_ll = logsumexp(&[
                                        target_gls[t][0] + priors_by_site[t][0].max(1e-12).ln(),
                                        target_gls[t][1] + priors_by_site[t][1].max(1e-12).ln(),
                                        target_gls[t][2] + priors_by_site[t][2].max(1e-12).ln(),
                                    ]);
                                    LanderGreenSite::from_biallelic_dosage_gl(
                                        (p1h1, p1h2),
                                        (p2h1, p2h2),
                                        [target_gls[t][0], target_gls[t][1], target_gls[t][2]],
                                        bg_ll,
                                    )
                                })
                                .collect();
                            let lg_ivs: Vec<LanderGreenInterval> = b_markers
                                .windows(2)
                                .map(|w| {
                                    let dm0 = ((w[1].tskit_pos - w[0].tskit_pos).abs()
                                        * r_cm_mb
                                        * 1e-8)
                                        .max(1e-6);
                                    LanderGreenInterval {
                                        delta_m0: dm0,
                                        kappa: 1.0,
                                        eta_mat: 1.0,
                                        eta_pat: 1.0,
                                    }
                                })
                                .collect();
                            let mut lg_cfg = LanderGreenConfig::default();
                            lg_cfg.selfing_generations = self_gen;
                            if let Ok(lg) = lander_green_trio_hmm(&lg_sites, &lg_ivs, &lg_cfg) {
                                let uids = vec![seg.stable_uid.clone(); l];
                                let aids: Vec<Vec<AlleleId>> = b_markers
                                    .iter()
                                    .map(|m| {
                                        allele_ids_by_m
                                            .get(&m.marker_id)
                                            .cloned()
                                            .unwrap_or_default()
                                    })
                                    .collect();
                                overlays.extend(lg.to_phase_overlays(
                                    &ind.individual_id,
                                    &lg_sites,
                                    Some(&uids),
                                    Some(&aids),
                                    seg.stable_uid.as_str(),
                                ));
                            }
                        } else {
                            let dd_input = DualDecompIndividualInput {
                                individual_id: ind.individual_id.clone(),
                                stable_uids: Some(vec![seg.stable_uid.clone(); l]),
                                allele_ids: Some(
                                    b_markers
                                        .iter()
                                        .map(|m| {
                                            allele_ids_by_m
                                                .get(&m.marker_id)
                                                .cloned()
                                                .unwrap_or_default()
                                        })
                                        .collect(),
                                ),
                                phase_block_id: seg.stable_uid.as_str().to_string(),
                                log_emissions: (0..l)
                                    .map(|t| {
                                        let mut m = Vec::with_capacity(n_act * n_act);
                                        for &a1 in &act_alleles[t] {
                                            for &a2 in &act_alleles[t] {
                                                m.push(target_gls[t][(a1 + a2) as usize]);
                                            }
                                        }
                                        m
                                    })
                                    .collect(),
                                log_pi: pi_act.iter().map(|&p| p.max(1e-12).ln()).collect(),
                                intervals: act_intervals,
                                site_alleles: act_alleles,
                                num_alleles: vec![2; l],
                                adj_factors: vec![None; l.saturating_sub(1)],
                            };
                            if let Ok(dd) = dual_decomposition_diploid_phasing(
                                &[dd_input],
                                &[],
                                &[],
                                &DualDecompConfig {
                                    max_iters: 15,
                                    ..Default::default()
                                },
                            ) {
                                overlays.extend(dd.phase_overlays);
                            }
                        }
                    } else if ploidy > 2 {
                        for row in &mut priors_by_site {
                            let p_alt = (0.5 * row[1] + row[2]).clamp(1e-6, 1.0 - 1e-6);
                            let raw: Vec<f64> = (0..=ploidy)
                                .map(|g| {
                                    let c = ln_choose(ploidy as u64, g as u64).exp();
                                    c * p_alt.powi(g as i32)
                                        * (1.0 - p_alt).powi((ploidy - g) as i32)
                                })
                                .collect();
                            *row = normalize_simplex(&raw);
                        }
                    }
                }

                for (t, m) in b_markers.iter().enumerate() {
                    let log_posts: Vec<f64> = (0..num_states)
                        .map(|d| target_gls[t][d] + priors_by_site[t][d].max(1e-12).ln())
                        .collect();
                    let lse = logsumexp(&log_posts);
                    let probs: Vec<f64> = log_posts.iter().map(|&lp| (lp - lse).exp()).collect();
                    let ds: f64 = probs.iter().enumerate().map(|(d, &p)| (d as f64) * p).sum();
                    let max_p = probs.iter().copied().fold(0.0_f64, f64::max);
                    let gq = (-10.0 * (1.0 - max_p).max(1e-12).log10()).clamp(0.0, 99.0);
                    for (d, &gp) in probs.iter().enumerate() {
                        posts.push(GenotypePosteriorRecord {
                            stable_uid: seg.stable_uid.clone(),
                            marker_id: m.marker_id.clone(),
                            individual_id: ind.individual_id.clone(),
                            prior_family: PriorFamily::ArrgLs,
                            dosage: (d as u8).min(max_dos),
                            gp,
                            excl_prior: priors_by_site[t][d],
                            dosage_ds: ds,
                            gq,
                            hap1_allele: None,
                            hap2_allele: None,
                            phase_prob: max_p,
                            phase_set_id: Some(format!("ps_{}", seg.stable_uid)),
                        });
                    }
                }
            }

            (posts, overlays, gates)
        })
        .collect();

    let mut all_posts = Vec::new();
    let mut all_overlays = Vec::new();
    let mut block_gates = Vec::new();
    for (p, o, g) in per_block {
        all_posts.extend(p);
        all_overlays.extend(o);
        block_gates.extend(g);
    }

    let mut by_ind: HashMap<IndividualId, Vec<&ReliabilityGateRecord>> = HashMap::new();
    for g in &block_gates {
        by_ind.entry(g.individual_id.clone()).or_default().push(g);
    }
    let mut all_gates = Vec::with_capacity(block_gates.len() + by_ind.len());
    for (iid, list) in by_ind {
        let n = list.len() as f64;
        let mean_delta = list.iter().map(|g| g.delta_gate).sum::<f64>() / n;
        let mean_alpha = list.iter().map(|g| g.alpha_weight).sum::<f64>() / n;
        let mean_arrg = list.iter().map(|g| g.loo_ll_arrg).sum::<f64>() / n;
        let mean_null = list.iter().map(|g| g.loo_ll_null).sum::<f64>() / n;
        all_gates.push(ReliabilityGateRecord {
            individual_id: iid,
            stable_uid: None,
            delta_gate: mean_delta,
            alpha_weight: mean_alpha,
            loo_ll_arrg: mean_arrg,
            loo_ll_null: mean_null,
            flagged_anomaly: mean_alpha < 0.25,
        });
    }
    all_gates.extend(block_gates);

    write_posteriors(posteriors_path(ws, PriorFamily::ArrgLs), &all_posts)?;
    write_color_phase_overlay(color_phase_overlay_path(ws), &all_overlays)?;
    write_reliability_gates(reliability_gates_path(ws), &all_gates)?;

    let summary = LsSummary {
        workspace: ws.display().to_string(),
        blocks_processed: segments.len(),
        posteriors_written: all_posts.len(),
        phase_overlays_written: all_overlays.len(),
        reliability_gates_written: all_gates.len(),
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}
