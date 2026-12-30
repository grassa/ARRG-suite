use crate::commands::tree::{run as run_tree, TreeArgs};
use crate::common::{configure_threads, parse_genetic_map_tsv};
use anyhow::Result;
use arrg_core::EpochId;
use arrg_epoch::{run_epoch_update, EpochConfig};
use clap::Args;
use serde::Serialize;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct EpochArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Optional explicit epoch identifier (defaults to auto-incrementing epoch_NNNN).
    #[arg(long)]
    pub epoch_id: Option<String>,

    /// Tree inference engine ('native', 'tsinfer', or 'singer').
    #[arg(long, default_value = "native")]
    pub engine: String,

    /// Number of localized MCMC samples in breakpoint clusters.
    #[arg(long, default_value_t = 16)]
    pub mcmc_samples: usize,

    /// Deterministic PRNG seed.
    #[arg(long, default_value_t = 20261215)]
    pub seed: u64,

    /// Force clean rebuild instead of incremental DAG reuse.
    #[arg(long)]
    pub clean_rebuild: bool,

    /// K-mer size used if initial catalog discovery is triggered.
    #[arg(long, default_value_t = 31)]
    pub k: u8,

    /// Optional external genetic map TSV (chrom, start, end, cm, [se_cm]).
    #[arg(long)]
    pub genetic_map: Option<PathBuf>,

    /// Optional Tier 5 callable BED/BED.GZ mask path.
    #[arg(long)]
    pub callable_bed: Option<PathBuf>,

    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,

    /// Default chromosome name.
    #[arg(long, default_value = "chr1")]
    pub chrom: String,
}

#[derive(Debug, Serialize)]
struct EpochCliOutput {
    epoch_id: String,
    parent_epoch_id: Option<String>,
    fast_lane_libraries: Vec<String>,
    slow_lane_libraries: Vec<String>,
    dirty_blocks: Vec<String>,
    cached_blocks: Vec<String>,
    dirty_bp_clusters: Vec<String>,
    global_rmap_recomputed: bool,
    drift_magnitude: f64,
    em_iterations: usize,
    loo_ll_history: Vec<f64>,
    converged: bool,
    validation_passed: bool,
    manifest_path: String,
}

pub fn run(args: EpochArgs) -> Result<()> {
    configure_threads(args.threads);

    let mut cfg = EpochConfig::default();
    if let Some(ref eid) = args.epoch_id {
        cfg.epoch_id = Some(EpochId::new(eid.clone()));
    }
    cfg.kmer_k = args.k;
    cfg.reprocess_existing_libraries = args.clean_rebuild;
    cfg.callable_bed_path = args.callable_bed.clone();
    cfg.default_chrom = args.chrom.clone();
    if let Some(ref gmap_path) = args.genetic_map {
        cfg.external_genetic_bins = parse_genetic_map_tsv(gmap_path)?;
    }

    let summary = run_epoch_update(&args.workspace, &cfg)?;

    if !args.engine.eq_ignore_ascii_case("native") {
        run_tree(TreeArgs {
            workspace: args.workspace.clone(),
            engine: args.engine.clone(),
            mcmc_samples: args.mcmc_samples,
            seed: args.seed,
            threads: args.threads,
        })?;
    }

    let out = EpochCliOutput {
        epoch_id: summary.epoch_id.as_str().to_string(),
        parent_epoch_id: summary.parent_epoch_id.as_ref().map(|p| p.as_str().to_string()),
        fast_lane_libraries: summary
            .fast_lane_libraries
            .iter()
            .map(|l| l.as_str().to_string())
            .collect(),
        slow_lane_libraries: summary
            .slow_lane_libraries
            .iter()
            .map(|l| l.as_str().to_string())
            .collect(),
        dirty_blocks: summary
            .dirty_blocks
            .iter()
            .map(|u| u.as_str().to_string())
            .collect(),
        cached_blocks: summary
            .cached_blocks
            .iter()
            .map(|u| u.as_str().to_string())
            .collect(),
        dirty_bp_clusters: summary.dirty_bp_clusters.clone(),
        global_rmap_recomputed: summary.global_rmap_recomputed,
        drift_magnitude: summary.drift_magnitude,
        em_iterations: summary.em_iterations,
        loo_ll_history: summary.loo_ll_history.clone(),
        converged: summary.converged,
        validation_passed: summary.validation_report.is_valid(),
        manifest_path: summary.manifest_path.display().to_string(),
    };
    println!("{}", serde_json::to_string_pretty(&out)?);
    Ok(())
}
