use crate::common::{open_registry, read_opt_parquet};
use anyhow::{bail, Result};
use arrg_core::{AdjacencyClass, IndividualId};
use arrg_graphmark::{
    select_signatures_celf, AssayScoringProfile, CandidateSignature, CelfConfig,
};
use arrg_reconcile::{
    compute_truncated_event_age_posterior, evaluate_assay_designs, evaluate_cross_designs,
    evaluate_herbarium_designs, AdjacencyDpConfig, AssaySpec, CrossCandidate,
    HerbariumVoucherCandidate, IndividualStructuralUncertainty, KappaPosteriorGrid,
};
use arrg_store::{
    adjacencies_path, markers_path, read_adjacencies, read_markers, read_rearrangements,
    read_segment_states, read_signatures, rearrangements_path, segment_states_path,
    signatures_path,
};
use clap::{Args, Subcommand};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Debug, Args)]
pub struct DesignArgs {
    #[command(subcommand)]
    pub command: Option<DesignSubcommand>,

    /// Workspace directory.
    #[arg(long)]
    pub workspace: Option<PathBuf>,

    /// Design mode when called without subcommand (sequencing, crosses, herbarium, assay).
    #[arg(long, default_value = "sequencing")]
    pub mode: String,

    /// Optional budget constraint (USD for EIG modes, or max signatures for assay mode).
    #[arg(long)]
    pub budget: Option<f64>,

    /// Optional JSON output path.
    #[arg(long)]
    pub output: Option<PathBuf>,

    /// Optional JSON input file with candidate specifications.
    #[arg(long)]
    pub input: Option<PathBuf>,

    /// Maximum signatures for assay CELF design.
    #[arg(long, default_value_t = 8)]
    pub max_signatures: usize,
}

#[derive(Debug, Subcommand)]
pub enum DesignSubcommand {
    /// Rank (individual, assay) sequencing actions by EIG per USD.
    Sequencing(DesignModeArgs),
    /// Rank controlled (i x j) crosses by EIG per USD on kappa(x).
    Crosses(DesignModeArgs),
    /// Rank unsequenced dated herbarium vouchers by EIG per USD on event age.
    Herbarium(DesignModeArgs),
    /// Select minimal informative signature panel via two-stage CELF.
    Assay(DesignModeArgs),
}

#[derive(Debug, Args)]
pub struct DesignModeArgs {
    #[arg(long)]
    pub workspace: PathBuf,
    #[arg(long)]
    pub budget: Option<f64>,
    #[arg(long)]
    pub output: Option<PathBuf>,
    #[arg(long)]
    pub input: Option<PathBuf>,
    #[arg(long, default_value_t = 8)]
    pub max_signatures: usize,
}

#[derive(Debug, Deserialize)]
struct CrossesInputJson {
    kappa_grid: KappaPosteriorGrid,
    crosses: Vec<CrossCandidate>,
}

#[derive(Debug, Serialize)]
struct DesignResultEnvelope<T: Serialize> {
    mode: String,
    workspace: String,
    budget: Option<f64>,
    spent_usd: f64,
    selected_count: usize,
    recommendations: Vec<T>,
}

fn write_json_output<T: Serialize>(output_path: Option<&Path>, payload: &T) -> Result<()> {
    let json = serde_json::to_string_pretty(payload)?;
    if let Some(p) = output_path {
        if let Some(parent) = p.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        fs::write(p, &json)?;
    }
    println!("{json}");
    Ok(())
}

fn run_sequencing(ws: &Path, budget: Option<f64>, output: Option<&Path>, input: Option<&Path>) -> Result<()> {
    let uncertainties: Vec<IndividualStructuralUncertainty> = if let Some(in_p) = input {
        serde_json::from_str(&fs::read_to_string(in_p)?)?
    } else {
        let db = open_registry(ws)?;
        let inds = db.list_individuals()?;
        let states = read_opt_parquet(segment_states_path(ws), read_segment_states)?;
        let adjs = read_opt_parquet(adjacencies_path(ws), read_adjacencies)?;

        let mut states_by_ind: HashMap<IndividualId, Vec<Vec<f64>>> = HashMap::new();
        for st in &states {
            let p = st.post_prob.clamp(0.01, 0.99);
            let vec = if st.z_present > 0 {
                vec![1.0 - p, p]
            } else {
                vec![p, 1.0 - p]
            };
            states_by_ind
                .entry(st.individual_id.clone())
                .or_default()
                .push(vec);
        }

        let adj_posts: Vec<(AdjacencyClass, Vec<f64>)> = adjs
            .iter()
            .take(8)
            .map(|a| {
                let p = a.post_support.clamp(0.01, 0.99);
                (a.adjacency_class, vec![1.0 - p, p])
            })
            .collect();

        inds.into_iter()
            .filter(|i| !i.is_outgroup)
            .map(|i| {
                let pav = states_by_ind
                    .remove(&i.individual_id)
                    .filter(|v| !v.is_empty())
                    .unwrap_or_else(|| vec![vec![0.5, 0.5]]);
                IndividualStructuralUncertainty {
                    individual_id: i.individual_id,
                    pav_cnv_posteriors: pav,
                    adjacency_posteriors: if adj_posts.is_empty() {
                        vec![(AdjacencyClass::Tight, vec![0.5, 0.5])]
                    } else {
                        adj_posts.clone()
                    },
                    knot_posteriors: vec![vec![0.5, 0.5]],
                }
            })
            .collect()
    };

    let assays = AssaySpec::standard_catalog();
    let scores = evaluate_assay_designs(&uncertainties, &assays)?;

    let mut chosen = Vec::new();
    let mut spent = 0.0;
    if let Some(b) = budget {
        let mut seen_inds = HashSet::new();
        for s in scores {
            if spent + s.cost_usd <= b + 1e-9 && seen_inds.insert(s.individual_id.clone()) {
                spent += s.cost_usd;
                chosen.push(s);
            }
        }
    } else {
        chosen = scores;
    }

    let env = DesignResultEnvelope {
        mode: "sequencing".to_string(),
        workspace: ws.display().to_string(),
        budget,
        spent_usd: spent,
        selected_count: chosen.len(),
        recommendations: chosen,
    };
    write_json_output(output, &env)
}

fn run_crosses(ws: &Path, budget: Option<f64>, output: Option<&Path>, input: Option<&Path>) -> Result<()> {
    let (kappa_grid, crosses) = if let Some(in_p) = input {
        let parsed: CrossesInputJson = serde_json::from_str(&fs::read_to_string(in_p)?)?;
        (parsed.kappa_grid, parsed.crosses)
    } else {
        let db = open_registry(ws)?;
        let inds: Vec<_> = db
            .list_individuals()?
            .into_iter()
            .filter(|i| !i.is_outgroup)
            .collect();
        let kappa_grid = KappaPosteriorGrid {
            kappa_values: vec![0.05, 0.25, 0.5, 1.0],
            kappa_probs: vec![0.25, 0.25, 0.25, 0.25],
            colinear_recomb_prob: 0.20,
        };
        let mut crosses = Vec::new();
        for i in 0..inds.len() {
            for j in (i + 1)..inds.len() {
                crosses.push(CrossCandidate {
                    parent_a: inds[i].individual_id.clone(),
                    parent_b: inds[j].individual_id.clone(),
                    informative_heterokaryotype_prob: 0.5,
                    n_meioses: 96,
                    cost_usd: 250.0,
                });
            }
        }
        (kappa_grid, crosses)
    };

    let scores = evaluate_cross_designs(&kappa_grid, &crosses)?;
    let mut chosen = Vec::new();
    let mut spent = 0.0;
    if let Some(b) = budget {
        for s in scores {
            if spent + s.cost_usd <= b + 1e-9 {
                spent += s.cost_usd;
                chosen.push(s);
            }
        }
    } else {
        chosen = scores;
    }

    let env = DesignResultEnvelope {
        mode: "crosses".to_string(),
        workspace: ws.display().to_string(),
        budget,
        spent_usd: spent,
        selected_count: chosen.len(),
        recommendations: chosen,
    };
    write_json_output(output, &env)
}

fn run_herbarium(ws: &Path, budget: Option<f64>, output: Option<&Path>, input: Option<&Path>) -> Result<()> {
    let vouchers: Vec<HerbariumVoucherCandidate> = if let Some(in_p) = input {
        serde_json::from_str(&fs::read_to_string(in_p)?)?
    } else {
        let db = open_registry(ws)?;
        let samples = db.list_samples()?;
        let libs = db.list_libraries()?;
        let seq_samples: HashSet<_> = libs.into_iter().map(|l| l.sample_id).collect();
        let mut cand: Vec<HerbariumVoucherCandidate> = samples
            .into_iter()
            .filter(|s| s.collection_age_gen > 0.0 && !seq_samples.contains(&s.sample_id))
            .map(|s| HerbariumVoucherCandidate {
                voucher_id: s.voucher_id.unwrap_or_else(|| s.sample_id.0.clone()),
                sample_age_gen: s.collection_age_gen,
                age_sd_gen: s.age_sd_gen,
                prior_carrier_prob: 0.5,
                cost_usd: 120.0,
            })
            .collect();
        if cand.is_empty() {
            cand.push(HerbariumVoucherCandidate {
                voucher_id: "herb_candidate_1".to_string(),
                sample_age_gen: 50.0,
                age_sd_gen: 5.0,
                prior_carrier_prob: 0.5,
                cost_usd: 120.0,
            });
        }
        cand
    };

    let rearr = read_opt_parquet(rearrangements_path(ws), read_rearrangements)?;
    let min_age = rearr
        .first()
        .map(|r| r.herbarium_min_age_bound.max(10.0))
        .unwrap_or(20.0);
    let max_age = rearr
        .first()
        .map(|r| (r.t_ci_high * 1.5).max(min_age + 50.0))
        .unwrap_or(200.0);

    let age_post = compute_truncated_event_age_posterior(
        "evt_target",
        4,
        2,
        min_age,
        max_age,
        min_age,
        0.0,
        0.0,
        &AdjacencyDpConfig::default(),
    );
    let scores = evaluate_herbarium_designs(&age_post, &vouchers)?;
    let mut chosen = Vec::new();
    let mut spent = 0.0;
    if let Some(b) = budget {
        for s in scores {
            if spent + s.cost_usd <= b + 1e-9 {
                spent += s.cost_usd;
                chosen.push(s);
            }
        }
    } else {
        chosen = scores;
    }

    let env = DesignResultEnvelope {
        mode: "herbarium".to_string(),
        workspace: ws.display().to_string(),
        budget,
        spent_usd: spent,
        selected_count: chosen.len(),
        recommendations: chosen,
    };
    write_json_output(output, &env)
}

fn run_assay(
    ws: &Path,
    budget: Option<f64>,
    max_signatures: usize,
    output: Option<&Path>,
    input: Option<&Path>,
) -> Result<()> {
    let candidates: Vec<CandidateSignature> = if let Some(in_p) = input {
        serde_json::from_str(&fs::read_to_string(in_p)?)?
    } else {
        let sigs = read_opt_parquet(signatures_path(ws), read_signatures)?;
        let markers = read_opt_parquet(markers_path(ws), read_markers)?;
        let pos_by_m: HashMap<_, _> = markers
            .into_iter()
            .map(|m| (m.marker_id, (m.ref_pos, m.is_structural_junction)))
            .collect();
        let profile = AssayScoringProfile::default();
        sigs.into_iter()
            .map(|s| {
                let (pos_bp, is_junc) = pos_by_m
                    .get(&s.marker_id)
                    .copied()
                    .unwrap_or((0, false));
                let score = profile.score(0.95, 0.90, 0.90, is_junc, s.is_core_anchor)
                    .max(s.info_score);
                CandidateSignature {
                    signature_id: s.signature_id,
                    marker_id: s.marker_id,
                    allele_idx: s.allele_idx,
                    kmer_len: s.kmer_len,
                    kmer_seq: s.kmer_seq,
                    block_index: s.block_index,
                    pos_bp,
                    is_core_anchor: s.is_core_anchor,
                    info_score: score,
                    uniqueness: 0.95,
                    detectability: 0.90,
                    discrimination: 0.90,
                }
            })
            .collect()
    };

    let m_max = budget
        .map(|b| (b.round() as usize).max(1))
        .unwrap_or(max_signatures.max(1));
    let mut cfg = CelfConfig::default();
    cfg.m_max = m_max;
    let res = select_signatures_celf(&candidates, &cfg)?;

    let env = DesignResultEnvelope {
        mode: "assay".to_string(),
        workspace: ws.display().to_string(),
        budget,
        spent_usd: res.selected_signatures.len() as f64,
        selected_count: res.selected_signatures.len(),
        recommendations: res.selected_signatures,
    };
    write_json_output(output, &env)
}

pub fn run(args: DesignArgs) -> Result<()> {
    match args.command {
        Some(DesignSubcommand::Sequencing(a)) => {
            run_sequencing(&a.workspace, a.budget, a.output.as_deref(), a.input.as_deref())
        }
        Some(DesignSubcommand::Crosses(a)) => {
            run_crosses(&a.workspace, a.budget, a.output.as_deref(), a.input.as_deref())
        }
        Some(DesignSubcommand::Herbarium(a)) => {
            run_herbarium(&a.workspace, a.budget, a.output.as_deref(), a.input.as_deref())
        }
        Some(DesignSubcommand::Assay(a)) => {
            run_assay(&a.workspace, a.budget, a.max_signatures, a.output.as_deref(), a.input.as_deref())
        }
        None => {
            let ws = args.workspace.ok_or_else(|| {
                anyhow::anyhow!("missing --workspace <dir> for `arrg design`")
            })?;
            match args.mode.trim().to_ascii_lowercase().as_str() {
                "sequencing" | "seq" => {
                    run_sequencing(&ws, args.budget, args.output.as_deref(), args.input.as_deref())
                }
                "crosses" | "cross" => {
                    run_crosses(&ws, args.budget, args.output.as_deref(), args.input.as_deref())
                }
                "herbarium" | "herb" => {
                    run_herbarium(&ws, args.budget, args.output.as_deref(), args.input.as_deref())
                }
                "assay" | "celf" => {
                    run_assay(&ws, args.budget, args.max_signatures, args.output.as_deref(), args.input.as_deref())
                }
                other => bail!(
                    "unknown design mode '{}' (expected sequencing, crosses, herbarium, or assay)",
                    other
                ),
            }
        }
    }
}
