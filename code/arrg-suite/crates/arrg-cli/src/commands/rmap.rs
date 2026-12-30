use crate::common::{open_registry, parse_genetic_map_tsv, read_opt_parquet, BlockTreesCache};
use anyhow::{ensure, Result};
use arrg_core::{CrosswalkPafRecord, SegmentClass};
use arrg_graphmark::read_crosswalk_paf;
use arrg_rmap::{
    emit_rate_map_outputs, exposures_from_class_branch, lift_external_map_via_paf, solve_rmap,
    ArgClassKind, ArgExposureObservation, BiologicalScaling, CovariatePriorConfig,
    HomologyMapInterval, IntervalKind, JointRmapInput, JointSolverConfig, NcoParams,
    PedigreeSource5Input, StructuralLandscape,
};
use arrg_store::{read_segments, segments_path};
use clap::Args;
use serde::Serialize;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct RmapArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Optional external genetic map TSV (chrom, start, end, cm, [se_cm]).
    #[arg(long)]
    pub genetic_map: Option<PathBuf>,

    /// Default chromosome name for HapMap/BedGraph output.
    #[arg(long, default_value = "chr1")]
    pub chrom: String,
}

#[derive(Debug, Serialize)]
struct RmapSummary {
    workspace: String,
    intervals: usize,
    source1_bins: usize,
    source2_exposures: usize,
    estimated_ne_scale: f64,
    n_anchored_r0: usize,
}

pub fn run(args: RmapArgs) -> Result<()> {
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let _pedigree = db.list_pedigree_edges()?;
    let _relatedness = db.list_relatedness()?;

    let segments = read_opt_parquet(segments_path(ws), read_segments)?;
    ensure!(!segments.is_empty(), "segments.parquet is empty or missing");

    let intervals: Vec<HomologyMapInterval> = segments
        .iter()
        .map(|s| HomologyMapInterval {
            interval_id: format!("iv_{}", s.stable_uid),
            left: s.tskit_left,
            right: s.tskit_right,
            delta_m0: ((s.tskit_right - s.tskit_left).max(1.0)) * 1e-8,
            kind: if s.segment_class == SegmentClass::Knot {
                IntervalKind::DarkSpan
            } else {
                IntervalKind::Segment
            },
            stable_uid: Some(s.stable_uid.clone()),
            covariates: Default::default(),
            bp_cluster_id: Some(format!("bp_{}", s.stable_uid)),
        })
        .collect();

    let paf_records: Vec<CrosswalkPafRecord> = if ws.join("crosswalk.paf.gz").exists() {
        read_crosswalk_paf(ws.join("crosswalk.paf.gz"))?
    } else {
        Vec::new()
    };

    let ext_bins = match args.genetic_map {
        Some(ref p) => parse_genetic_map_tsv(p)?,
        None => Vec::new(),
    };
    let source1 = if !ext_bins.is_empty() && !paf_records.is_empty() {
        lift_external_map_via_paf(&ext_bins, &paf_records, &intervals)
    } else {
        Vec::new()
    };

    let bt_cache: BlockTreesCache = if ws.join("block_trees_cache.json").exists() {
        serde_json::from_str(&fs::read_to_string(ws.join("block_trees_cache.json"))?)?
    } else {
        BlockTreesCache::default()
    };

    let empty_class_map: HashMap<usize, ArgClassKind> = HashMap::new();
    let mut source2: Vec<ArgExposureObservation> = Vec::new();
    for (idx, seg) in segments.iter().enumerate() {
        if let Some(btr) = bt_cache.trees.get(&seg.stable_uid) {
            let exps = exposures_from_class_branch(&btr.tree.class_exposures, &empty_class_map);
            for mut e in exps {
                e.interval_idx = idx;
                source2.push(e);
            }
        }
    }

    let s5 = PedigreeSource5Input {
        crosses: Vec::new(),
        selfing_lines: Vec::new(),
        nco_params: NcoParams::default(),
        reference_meiotic_class: None,
    };

    let landscape = StructuralLandscape::default();
    let scaling = BiologicalScaling::default();
    let prior = CovariatePriorConfig::default();
    let cfg = JointSolverConfig::default();

    let sol = solve_rmap(&JointRmapInput {
        intervals: &intervals,
        landscape: &landscape,
        scaling: &scaling,
        source1_maps: &source1,
        source2_exposures: &source2,
        source3_admixture: &[],
        source4_prior: &prior,
        source5_pedigrees: &s5,
        config: &cfg,
    })?;

    emit_rate_map_outputs(ws, &args.chrom, &sol.rate_map_records)?;

    let sum = RmapSummary {
        workspace: ws.display().to_string(),
        intervals: sol.rate_map_records.len(),
        source1_bins: source1.len(),
        source2_exposures: source2.len(),
        estimated_ne_scale: sol.estimated_ne_scale,
        n_anchored_r0: sol.identifiability.n_anchored_r0,
    };
    println!("{}", serde_json::to_string_pretty(&sum)?);
    Ok(())
}
