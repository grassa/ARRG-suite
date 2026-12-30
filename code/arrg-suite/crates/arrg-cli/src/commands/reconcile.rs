use crate::common::{open_registry, read_opt_parquet, BlockTreesCache};
use anyhow::{ensure, Result};
use arrg_core::{SegmentAncestryRecord, SegmentStateRecord};
use arrg_reconcile::{
    prune_pav_cnv_on_tree, reconcile_breakpoint_cluster, AdjacencyDpConfig,
    BreakpointClusterInput, DolloParams, PavCnvModel, TipCopyObservation, TreeTopology,
};
use arrg_store::{
    adjacencies_path, read_adjacencies, read_rearrangements, read_segment_ancestry,
    read_segment_states, read_segments, rearrangements_path, segment_ancestry_path,
    segment_states_path, segments_path, write_adjacencies, write_rearrangements,
    write_rearrangements_bedpe, write_segment_ancestry, write_segment_states, TskitTables,
};
use clap::Args;
use serde::Serialize;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct ReconcileArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Default chromosome name for BEDPE export.
    #[arg(long, default_value = "chr1")]
    pub chrom: String,
}

#[derive(Debug, Serialize)]
struct ReconcileSummary {
    workspace: String,
    segments_reconciled: usize,
    segment_states: usize,
    adjacencies: usize,
    rearrangements: usize,
    segment_ancestry: usize,
}

pub fn run(args: ReconcileArgs) -> Result<()> {
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let individuals: Vec<_> = db
        .list_individuals()?
        .into_iter()
        .filter(|i| !i.is_outgroup)
        .collect();
    let samples = db.list_samples()?;
    let mut age_by_ind = HashMap::new();
    for s in &samples {
        age_by_ind
            .entry(s.individual_id.clone())
            .and_modify(|a: &mut f64| *a = a.max(s.collection_age_gen))
            .or_insert(s.collection_age_gen);
    }

    let mut tip_ages_gen = HashMap::new();
    for ind in &individuals {
        let age = age_by_ind.get(&ind.individual_id).copied().unwrap_or(0.0);
        for h in 1..=ind.ploidy.max(1) {
            tip_ages_gen.insert(format!("{}:H{}", ind.individual_id, h), age);
        }
    }

    let segments = read_opt_parquet(segments_path(ws), read_segments)?;
    ensure!(!segments.is_empty(), "segments.parquet is empty or missing");
    let mut segment_states = read_opt_parquet(segment_states_path(ws), read_segment_states)?;
    let mut adjacencies = read_opt_parquet(adjacencies_path(ws), read_adjacencies)?;
    let mut rearrangements = read_opt_parquet(rearrangements_path(ws), read_rearrangements)?;
    let mut segment_ancestry: Vec<SegmentAncestryRecord> =
        read_opt_parquet(segment_ancestry_path(ws), read_segment_ancestry)?;

    let bt_cache: BlockTreesCache = if ws.join("block_trees_cache.json").exists() {
        serde_json::from_str(&fs::read_to_string(ws.join("block_trees_cache.json"))?)?
    } else {
        BlockTreesCache::default()
    };

    let tskit_tables = if bt_cache.trees.is_empty() && ws.join("ancestry.trees").exists() {
        Some(TskitTables::load(ws.join("ancestry.trees"))?)
    } else {
        None
    };

    let dp_cfg = AdjacencyDpConfig::default();
    let mut reconciled_count = 0usize;

    for seg in &segments {
        let mid_pos = 0.5 * (seg.tskit_left + seg.tskit_right);
        let topo_opt = if let Some(btr) = bt_cache.trees.get(&seg.stable_uid) {
            if btr.tree.edges.is_empty() || btr.active_haplotypes.len() < 2 {
                None
            } else {
                Some(TreeTopology::from_block_tree_at(
                    &btr.tree,
                    &btr.active_haplotypes,
                    mid_pos,
                )?)
            }
        } else if let Some(ref tables) = tskit_tables {
            Some(TreeTopology::from_tskit_tables_at(tables, mid_pos)?)
        } else {
            None
        };

        let Some(topo) = topo_opt else {
            continue;
        };
        reconciled_count += 1;

        let mut tip_obs = Vec::new();
        for ind in &individuals {
            for h in 1..=ind.ploidy.max(1) {
                let hid = format!("{}:H{}", ind.individual_id, h);
                let cur_z = segment_states
                    .iter()
                    .find(|s| s.stable_uid == seg.stable_uid && s.haplotype_id == hid)
                    .map(|s| s.z_present)
                    .unwrap_or(1);
                let lls = if cur_z > 0 {
                    vec![-8.0, -0.1]
                } else {
                    vec![-0.1, -8.0]
                };
                tip_obs.push(TipCopyObservation {
                    haplotype_id: hid,
                    individual_id: ind.individual_id.clone(),
                    contig: seg.group_id.clone().unwrap_or_else(|| args.chrom.clone()),
                    order_rank: seg.consensus_order.unwrap_or(0) as i32,
                    orientation: 1,
                    copy_log_likelihoods: lls,
                });
            }
        }

        let pav_res = prune_pav_cnv_on_tree(
            &seg.stable_uid,
            &topo,
            &tip_obs,
            &PavCnvModel::Dollo(DolloParams::default()),
        )?;
        segment_states.retain(|s| s.stable_uid != seg.stable_uid);
        for mut st in pav_res.segment_states {
            if st.z_present == 0 {
                st.copy_number = 0;
            }
            segment_states.push(st);
        }
        segment_ancestry.retain(|a| a.stable_uid != seg.stable_uid);
        segment_ancestry.extend(pav_res.ancestry_records);

        let bp_id = format!("bp_{}", seg.stable_uid);
        let seg_states_here: Vec<SegmentStateRecord> = segment_states
            .iter()
            .filter(|s| s.stable_uid == seg.stable_uid)
            .cloned()
            .collect();
        let cluster_in = BreakpointClusterInput {
            bp_cluster_id: bp_id.clone(),
            tskit_left: seg.tskit_left,
            tskit_right: seg.tskit_right,
            flanking_trees: vec![topo],
            segments: segments.clone(),
            segment_states: seg_states_here,
            explicit_observations: Vec::new(),
            outgroup_adjacencies: None,
            tip_ages_gen: tip_ages_gen.clone(),
            branch_mut_counts: HashMap::new(),
        };
        let adj_res = reconcile_breakpoint_cluster(&cluster_in, &dp_cfg)?;
        adjacencies.retain(|a| a.bp_cluster_id != bp_id);
        adjacencies.extend(adj_res.adjacencies);
        rearrangements.retain(|r| r.bp_cluster_id != bp_id);
        rearrangements.extend(adj_res.rearrangements);
    }

    write_segment_states(segment_states_path(ws), &segment_states)?;
    write_adjacencies(adjacencies_path(ws), &adjacencies)?;
    write_rearrangements(rearrangements_path(ws), &rearrangements)?;
    write_segment_ancestry(segment_ancestry_path(ws), &segment_ancestry)?;
    write_rearrangements_bedpe(ws.join("rearrangements.bedpe"), &args.chrom, &rearrangements)?;

    let sum = ReconcileSummary {
        workspace: ws.display().to_string(),
        segments_reconciled: reconciled_count,
        segment_states: segment_states.len(),
        adjacencies: adjacencies.len(),
        rearrangements: rearrangements.len(),
        segment_ancestry: segment_ancestry.len(),
    };
    println!("{}", serde_json::to_string_pretty(&sum)?);
    Ok(())
}
