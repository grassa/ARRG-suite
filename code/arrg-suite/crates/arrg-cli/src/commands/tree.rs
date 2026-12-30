use crate::common::{
    build_cohort_haplotype_specs, configure_threads, default_rate_map_for_segments,
    index_gls_by_block, normalize_simplex, open_registry, read_opt_parquet, BlockTreesCache,
};
use anyhow::{bail, ensure, Context, Result};
use arrg_core::{
    AdjacencyClass, BlockTreeInput, BlockTreeOutput, HomologyInterval, IndividualRecord, MarkerId,
    MarkerRecord, PriorFamily, TreeEngine,
};
use arrg_store::{
    adjacencies_path, genotypes_gl_path, markers_path, posteriors_path, rate_map_path,
    read_adjacencies, read_genotypes_gl, read_markers, read_posteriors, read_rate_map,
    read_segment_states, read_segments, segment_states_path, segments_path,
};
use arrg_tree::{
    build_active_block_input, stitch_blocks_to_tskit_tables, write_trees_file, BlockBoundarySpec,
    BlockTreeResult, NativeArrgTreeConfig, NativeArrgTreeEngine, StitchConfig,
};
use clap::Args;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::process::Command;

const DEFAULT_VENV_PYTHON: &str = "/Users/cg/cannabaceae/ARRG/code/arrg_refs/.venv/bin/python";

#[derive(Debug, Args)]
pub struct TreeArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Tree inference engine ('native', 'tsinfer', or 'singer').
    #[arg(long, default_value = "native")]
    pub engine: String,

    /// Localized MCMC rethreading samples inside breakpoint clusters.
    #[arg(long, default_value_t = 16)]
    pub mcmc_samples: usize,

    /// Deterministic PRNG seed.
    #[arg(long, default_value_t = 20261215)]
    pub seed: u64,

    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,
}

#[derive(Debug, Serialize)]
struct TreeSummary {
    workspace: String,
    engine: String,
    blocks_inferred: usize,
    total_sample_nodes: usize,
    total_internal_nodes: usize,
    edges_emitted: usize,
    trees_path: String,
}

fn run_external_python_engine(engine_name: &str, input: &BlockTreeInput) -> Result<BlockTreeOutput> {
    let py_bin = std::env::var("ARRG_PYTHON").unwrap_or_else(|_| {
        if PathBuf::from(DEFAULT_VENV_PYTHON).exists() {
            DEFAULT_VENV_PYTHON.to_string()
        } else {
            "python3".to_string()
        }
    });
    let dir = tempfile::tempdir()?;
    let in_path = dir.path().join("block_in.json");
    let out_path = dir.path().join("block_out.json");
    fs::write(&in_path, serde_json::to_string(input)?)?;

    let py_root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(|p| p.parent())
        .map(|p| p.join("python"))
        .unwrap_or_else(|| PathBuf::from("python"));

    let mut cmd = Command::new(&py_bin);
    cmd.arg("-m")
        .arg("arrg_py.adapters")
        .arg("--engine")
        .arg(engine_name)
        .arg("--input")
        .arg(&in_path)
        .arg("--output")
        .arg(&out_path);
    if py_root.exists() {
        let existing_pp = std::env::var("PYTHONPATH").unwrap_or_default();
        let joined = if existing_pp.is_empty() {
            py_root.display().to_string()
        } else {
            format!("{}:{}", py_root.display(), existing_pp)
        };
        cmd.env("PYTHONPATH", joined);
    }

    let output = cmd.output().with_context(|| {
        format!(
            "failed executing external tree adapter '{}' via '{}'",
            engine_name, py_bin
        )
    })?;
    if !output.status.success() {
        bail!(
            "external tree adapter '{}' exited with {}: {}",
            engine_name,
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        );
    }
    let parsed: BlockTreeOutput = serde_json::from_str(&fs::read_to_string(&out_path)?)?;
    Ok(parsed)
}

pub fn run(args: TreeArgs) -> Result<()> {
    configure_threads(args.threads);
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let individuals: Vec<IndividualRecord> = db
        .list_individuals()?
        .into_iter()
        .filter(|i| !i.is_outgroup)
        .collect();
    let samples = db.list_samples()?;
    let ind_refs: Vec<&IndividualRecord> = individuals.iter().collect();
    let cohort_haps = build_cohort_haplotype_specs(&ind_refs, &samples);

    let segments = read_opt_parquet(segments_path(ws), read_segments)?;
    ensure!(!segments.is_empty(), "segments.parquet is empty or missing");
    let markers = read_opt_parquet(markers_path(ws), read_markers)?;
    let gls = read_opt_parquet(genotypes_gl_path(ws), read_genotypes_gl)?;
    let posteriors = read_opt_parquet(posteriors_path(ws, PriorFamily::ArrgLs), read_posteriors)?;
    let seg_states = read_opt_parquet(segment_states_path(ws), read_segment_states)?;
    let adjacencies = read_opt_parquet(adjacencies_path(ws), read_adjacencies)?;
    let mut rate_map = read_opt_parquet(rate_map_path(ws), read_rate_map)?;
    if rate_map.is_empty() {
        rate_map = default_rate_map_for_segments(&segments);
    }

    let gl_map = index_gls_by_block(&gls);

    let mut post_ds: HashMap<(MarkerId, arrg_core::IndividualId), f64> = HashMap::new();
    for p in &posteriors {
        post_ds.insert((p.marker_id.clone(), p.individual_id.clone()), p.dosage_ds);
    }

    let all_hap_names: Vec<String> = cohort_haps.iter().map(|h| h.haplotype_id.clone()).collect();
    let hap_ages: Vec<f64> = cohort_haps.iter().map(|h| h.sample_age_gen).collect();

    let mut hap_alleles: HashMap<(MarkerId, String), Vec<f64>> = HashMap::new();
    for m in &markers {
        let b_gls = gl_map.get(&m.stable_uid);
        for ind in &individuals {
            let ds = post_ds
                .get(&(m.marker_id.clone(), ind.individual_id.clone()))
                .copied()
                .unwrap_or_else(|| {
                    b_gls
                        .and_then(|bm| bm.get(&(m.marker_id.clone(), ind.individual_id.clone())))
                        .and_then(|v| {
                            v.iter()
                                .enumerate()
                                .max_by(|a, b| a.1.total_cmp(b.1))
                                .map(|(i, _)| i as f64)
                        })
                        .unwrap_or(0.0)
                });
            let p1 = (ds / (ind.ploidy.max(1) as f64)).clamp(0.02, 0.98);
            for h in 1..=ind.ploidy.max(1) {
                hap_alleles.insert(
                    (m.marker_id.clone(), format!("{}:H{}", ind.individual_id, h)),
                    vec![1.0 - p1, p1],
                );
            }
        }
    }

    let native_engine = NativeArrgTreeEngine::new(NativeArrgTreeConfig::default());
    let use_native = args.engine.eq_ignore_ascii_case("native");
    let ext_engine = args.engine.to_ascii_lowercase();
    if !use_native && ext_engine != "tsinfer" && ext_engine != "singer" {
        bail!(
            "unknown tree engine '{}' (expected native, tsinfer, or singer)",
            args.engine
        );
    }

    let results: Vec<(arrg_core::StableUid, BlockTreeResult)> = segments
        .par_iter()
        .enumerate()
        .map(|(idx, seg)| {
            let interval = HomologyInterval::new(seg.tskit_left, seg.tskit_right)?;
            let mut b_markers: Vec<&MarkerRecord> = markers
                .iter()
                .filter(|m| m.stable_uid == seg.stable_uid)
                .collect();
            b_markers.sort_by(|a, b| a.tskit_pos.total_cmp(&b.tskit_pos));

            let m_pos: Vec<f64> = b_markers
                .iter()
                .enumerate()
                .map(|(i, m)| m.tskit_pos.clamp(seg.tskit_left, seg.tskit_right - 1e-6) + (i as f64) * 1e-9)
                .collect();
            let anc_probs: Vec<Vec<f64>> = b_markers
                .iter()
                .map(|m| {
                    m.ancestral_prob_json
                        .as_deref()
                        .and_then(|j| serde_json::from_str::<Vec<f64>>(j).ok())
                        .map(|v| normalize_simplex(&v))
                        .unwrap_or_else(|| vec![0.5, 0.5])
                })
                .collect();

            let full_probs: Vec<Vec<Vec<f64>>> = if b_markers.is_empty() {
                Vec::new()
            } else {
                all_hap_names
                    .iter()
                    .map(|hn| {
                        b_markers
                            .iter()
                            .map(|m| {
                                hap_alleles
                                    .get(&(m.marker_id.clone(), hn.clone()))
                                    .cloned()
                                    .unwrap_or_else(|| vec![0.5, 0.5])
                            })
                            .collect()
                    })
                    .collect()
            };

            let r_cm_mb = rate_map
                .iter()
                .find(|r| r.left < seg.tskit_right && seg.tskit_left < r.right)
                .map(|r| r.r0_cm_mb)
                .unwrap_or(1.0);
            let rec_inc: Vec<f64> = m_pos
                .windows(2)
                .map(|w| ((w[1] - w[0]).abs() * r_cm_mb * 1e-8).max(1e-7))
                .collect();

            let (bt_in, part) = build_active_block_input(
                seg.stable_uid.clone(),
                interval,
                &all_hap_names,
                &hap_ages,
                &[],
                &full_probs,
                &seg_states,
                m_pos,
                anc_probs,
                rec_inc,
                Vec::new(),
                args.mcmc_samples,
                args.seed.wrapping_add(idx as u64),
            )?;

            let tree_out = if use_native {
                native_engine.infer_block_tree(&bt_in)?
            } else {
                run_external_python_engine(&ext_engine, &bt_in)?
            };

            Ok((
                seg.stable_uid.clone(),
                BlockTreeResult {
                    block_uid: seg.stable_uid.clone(),
                    interval,
                    active_haplotypes: part.active_haplotypes,
                    tree: tree_out,
                },
            ))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut bt_cache = BlockTreesCache::default();
    let mut block_results = Vec::with_capacity(results.len());
    for (uid, res) in results {
        bt_cache.trees.insert(uid, res.clone());
        block_results.push(res);
    }
    block_results.sort_by(|a, b| a.interval.left.total_cmp(&b.interval.left));

    fs::write(
        ws.join("block_trees_cache.json"),
        serde_json::to_string_pretty(&bt_cache)?,
    )?;

    let boundaries: Vec<BlockBoundarySpec> = block_results
        .windows(2)
        .map(|w| {
            let matching = adjacencies.iter().find(|a| {
                (a.seg_a == w[0].block_uid && a.seg_b == w[1].block_uid)
                    || (a.seg_a == w[1].block_uid && a.seg_b == w[0].block_uid)
            });
            let (cls, gap) = match matching {
                Some(a) => (a.adjacency_class, a.dark_span_len_bp),
                None => (AdjacencyClass::Tight, 0),
            };
            BlockBoundarySpec {
                left_block_uid: w[0].block_uid.clone(),
                right_block_uid: w[1].block_uid.clone(),
                adjacency_class: cls,
                dark_span_len_bp: gap,
            }
        })
        .collect();

    let (tables, report) = stitch_blocks_to_tskit_tables(
        &cohort_haps,
        &block_results,
        &boundaries,
        &[],
        &StitchConfig::default(),
    )?;
    let trees_path = ws.join("ancestry.trees");
    write_trees_file(&tables, &trees_path)?;

    let summary = TreeSummary {
        workspace: ws.display().to_string(),
        engine: args.engine,
        blocks_inferred: block_results.len(),
        total_sample_nodes: report.total_sample_nodes,
        total_internal_nodes: report.total_internal_nodes,
        edges_emitted: report.edges_emitted,
        trees_path: trees_path.display().to_string(),
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}
