use anyhow::{ensure, Result};
use arrg_core::{AdjacencyClass, BlockTreeOutput, HomologyInterval, StableUid};
use arrg_store::{TskitTables, TSK_NODE_IS_SAMPLE, TSK_NULL};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::Path;

/// Cohort haplotype specification for assembling the global `.trees` sample table.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CohortHaplotypeSpec {
    pub haplotype_id: String,
    pub individual_id: Option<String>,
    pub population: Option<String>,
    pub sample_age_gen: f64,
    pub location: Vec<f64>,
}

/// Output of local tree inference for a single colinear block.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockTreeResult {
    pub block_uid: StableUid,
    pub interval: HomologyInterval,
    /// Ordered active haplotype IDs matching local node indices `0..active_haplotypes.len()`
    /// where `node_is_sample[i] == true`.
    pub active_haplotypes: Vec<String>,
    pub tree: BlockTreeOutput,
}

/// Boundary classification between adjacent colinear blocks.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockBoundarySpec {
    pub left_block_uid: StableUid,
    pub right_block_uid: StableUid,
    pub adjacency_class: AdjacencyClass,
    pub dark_span_len_bp: u64,
}

/// Optional site and mutation to record inside `TskitTables`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeSiteMutationSpec {
    pub position: f64,
    pub ancestral_state: String,
    pub mutations: Vec<TreeMutationSpec>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeMutationSpec {
    pub haplotype_id: String,
    pub derived_state: String,
    pub time: Option<f64>,
}

/// Configuration for reconciling shared internal nodes across `TIGHT` / `DARK_SPAN` blocks
/// and assembling `TskitTables`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StitchConfig {
    pub sequence_length: f64,
    pub time_units: String,
    /// Minimum descendant-clade Jaccard similarity to stitch an internal node across a `TIGHT` boundary.
    pub tight_clade_jaccard_threshold: f64,
    /// Maximum relative node-time difference to stitch across a `TIGHT` boundary.
    pub tight_time_rel_tol: f64,
    /// Whether conserved exact clades may be stitched across `DARK_SPAN` boundaries.
    pub stitch_across_dark_span: bool,
    /// Maximum relative node-time difference to stitch an exact clade across a `DARK_SPAN` boundary.
    pub dark_span_time_rel_tol: f64,
    /// Minimum strictly positive edge duration `t_parent - t_child`.
    pub min_branch_gen: f64,
}

impl Default for StitchConfig {
    fn default() -> Self {
        Self {
            sequence_length: 1.0,
            time_units: "generations".to_string(),
            tight_clade_jaccard_threshold: 1.0,
            tight_time_rel_tol: 0.25,
            stitch_across_dark_span: true,
            dark_span_time_rel_tol: 0.10,
            min_branch_gen: 1e-4,
        }
    }
}

/// Summary statistics from tree-sequence stitching.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct StitchReport {
    pub blocks_stitched: usize,
    pub total_sample_nodes: usize,
    pub total_internal_nodes: usize,
    pub internal_nodes_reused_tight: usize,
    pub internal_nodes_reused_dark_span: usize,
    pub edges_emitted: usize,
    pub edges_merged: usize,
}

#[derive(Debug, Clone)]
struct StagedNode {
    flags: u32,
    time: f64,
    population: i32,
    individual: i32,
    metadata: Vec<u8>,
}

#[derive(Debug, Clone)]
struct StagedEdge {
    left: f64,
    right: f64,
    parent: usize,
    child: usize,
}

#[derive(Debug, Clone)]
struct PrevBlockNode {
    global_id: usize,
    time: f64,
    clade: BTreeSet<String>,
}

/// Reconciles shared internal nodes across adjacent `TIGHT` and `DARK_SPAN` blocks and
/// assembles a sorted, indexed, integrity-checked `arrg_store::TskitTables`.
///
/// Sample nodes for `Z = 0` absent haplotypes are preserved in the sample table with their
/// exact `sample_age_gen` and receive zero edges over any block where they are absent.
pub fn stitch_blocks_to_tskit_tables(
    cohort: &[CohortHaplotypeSpec],
    blocks: &[BlockTreeResult],
    boundaries: &[BlockBoundarySpec],
    sites: &[TreeSiteMutationSpec],
    config: &StitchConfig,
) -> Result<(TskitTables, StitchReport)> {
    ensure!(!cohort.is_empty(), "cohort must contain at least one haplotype");
    ensure!(
        config.sequence_length.is_finite() && config.sequence_length > 0.0,
        "sequence_length must be finite and > 0"
    );

    let mut sorted_blocks: Vec<&BlockTreeResult> = blocks.iter().collect();
    sorted_blocks.sort_by(|a, b| a.interval.left.total_cmp(&b.interval.left));

    let mut max_right = config.sequence_length;
    for b in &sorted_blocks {
        ensure!(
            b.interval.right <= config.sequence_length + 1e-9,
            "block '{}' right {} exceeds sequence_length {}",
            b.block_uid,
            b.interval.right,
            config.sequence_length
        );
        if b.interval.right > max_right {
            max_right = b.interval.right;
        }
    }
    for pair in sorted_blocks.windows(2) {
        ensure!(
            pair[0].interval.right <= pair[1].interval.left + 1e-9,
            "blocks '{}' [{}, {}) and '{}' [{}, {}) overlap",
            pair[0].block_uid,
            pair[0].interval.left,
            pair[0].interval.right,
            pair[1].block_uid,
            pair[1].interval.left,
            pair[1].interval.right
        );
    }

    let mut tables = TskitTables::new(max_right)?;
    tables.set_time_units(&config.time_units)?;

    // Register populations and individuals deterministically
    let mut pop_map: BTreeMap<String, i32> = BTreeMap::new();
    let mut ind_map: BTreeMap<String, i32> = BTreeMap::new();

    for spec in cohort {
        if let Some(ref pop_name) = spec.population {
            if !pop_map.contains_key(pop_name) {
                let meta = serde_json::json!({ "name": pop_name }).to_string();
                let pid = tables.add_population(meta.as_bytes())?;
                pop_map.insert(pop_name.clone(), pid);
            }
        }
        if let Some(ref ind_name) = spec.individual_id {
            if !ind_map.contains_key(ind_name) {
                let meta = serde_json::json!({ "individual_id": ind_name }).to_string();
                let iid = tables.add_individual(0, &spec.location, &[], meta.as_bytes())?;
                ind_map.insert(ind_name.clone(), iid);
            }
        }
    }

    // Stage all cohort sample nodes first (preserving exact ages a_u and Z=0 isolated tips)
    let mut staged_nodes: Vec<StagedNode> = Vec::with_capacity(cohort.len() * 2);
    let mut hap_to_global_sample: HashMap<String, usize> = HashMap::with_capacity(cohort.len());

    for spec in cohort {
        ensure!(
            spec.sample_age_gen.is_finite() && spec.sample_age_gen >= 0.0,
            "haplotype '{}' has invalid sample_age_gen {}",
            spec.haplotype_id,
            spec.sample_age_gen
        );
        ensure!(
            !hap_to_global_sample.contains_key(&spec.haplotype_id),
            "duplicate haplotype_id '{}' in cohort",
            spec.haplotype_id
        );
        let pop_id = spec
            .population
            .as_ref()
            .and_then(|p| pop_map.get(p).copied())
            .unwrap_or(TSK_NULL);
        let ind_id = spec
            .individual_id
            .as_ref()
            .and_then(|i| ind_map.get(i).copied())
            .unwrap_or(TSK_NULL);
        let meta = serde_json::json!({ "haplotype_id": spec.haplotype_id }).to_string();
        let gid = staged_nodes.len();
        staged_nodes.push(StagedNode {
            flags: TSK_NODE_IS_SAMPLE,
            time: spec.sample_age_gen,
            population: pop_id,
            individual: ind_id,
            metadata: meta.into_bytes(),
        });
        hap_to_global_sample.insert(spec.haplotype_id.clone(), gid);
    }

    // Build boundary lookup map
    let mut boundary_map: HashMap<(String, String), AdjacencyClass> = HashMap::new();
    for b in boundaries {
        boundary_map.insert(
            (
                b.left_block_uid.as_str().to_string(),
                b.right_block_uid.as_str().to_string(),
            ),
            b.adjacency_class,
        );
    }

    let mut report = StitchReport {
        blocks_stitched: sorted_blocks.len(),
        total_sample_nodes: cohort.len(),
        ..Default::default()
    };

    let mut staged_edges: Vec<StagedEdge> = Vec::new();
    let mut prev_block_uid: Option<String> = None;
    let mut prev_internal_nodes: Vec<PrevBlockNode> = Vec::new();

    for blk in &sorted_blocks {
        let n_local = blk.tree.node_times.len();
        ensure!(
            blk.tree.node_is_sample.len() == n_local,
            "block '{}' node_is_sample len mismatch",
            blk.block_uid
        );

        let adj_class = prev_block_uid
            .as_ref()
            .and_then(|prev| {
                boundary_map
                    .get(&(prev.clone(), blk.block_uid.as_str().to_string()))
                    .copied()
            })
            .unwrap_or(AdjacencyClass::Tight);

        // Compute children and sample clades for each local node in this block
        let mut local_children: Vec<Vec<usize>> = vec![Vec::new(); n_local];
        let mut seen_pc: HashSet<(usize, usize)> = HashSet::new();
        for e in &blk.tree.edges {
            if seen_pc.insert((e.parent_local, e.child_local)) {
                local_children[e.parent_local].push(e.child_local);
            }
        }

        // Map local sample nodes -> global sample IDs
        let mut local_to_global: Vec<Option<usize>> = vec![None; n_local];
        let mut sample_idx = 0usize;
        for local_id in 0..n_local {
            if blk.tree.node_is_sample[local_id] {
                let hap = blk.active_haplotypes.get(sample_idx).ok_or_else(|| {
                    anyhow::anyhow!(
                        "block '{}' active_haplotypes shorter than local sample nodes",
                        blk.block_uid
                    )
                })?;
                let gid = *hap_to_global_sample.get(hap).ok_or_else(|| {
                    anyhow::anyhow!("haplotype '{}' not found in cohort", hap)
                })?;
                local_to_global[local_id] = Some(gid);
                sample_idx += 1;
            }
        }

        // Compute descendant sample clade for each local node bottom-up (ordered by local node time)
        let mut order_by_time: Vec<usize> = (0..n_local).collect();
        order_by_time.sort_by(|&a, &b| blk.tree.node_times[a].total_cmp(&blk.tree.node_times[b]));

        let mut local_clades: Vec<BTreeSet<String>> = vec![BTreeSet::new(); n_local];
        let mut s_cursor = 0usize;
        for local_id in 0..n_local {
            if blk.tree.node_is_sample[local_id] {
                local_clades[local_id].insert(blk.active_haplotypes[s_cursor].clone());
                s_cursor += 1;
            }
        }
        for &u in &order_by_time {
            if !blk.tree.node_is_sample[u] {
                let mut clade = BTreeSet::new();
                for &c in &local_children[u] {
                    for h in &local_clades[c] {
                        clade.insert(h.clone());
                    }
                }
                local_clades[u] = clade;
            }
        }

        // Reconcile/assign global IDs for internal nodes in ascending time order
        let mut used_prev_globals: HashSet<usize> = HashSet::new();
        let mut curr_internal_nodes: Vec<PrevBlockNode> = Vec::new();

        for &u in &order_by_time {
            if blk.tree.node_is_sample[u] {
                continue;
            }
            let t_local = blk.tree.node_times[u];
            let max_child_global_time = local_children[u]
                .iter()
                .filter_map(|&c| local_to_global[c].map(|gid| staged_nodes[gid].time))
                .fold(0.0_f64, f64::max);

            let clade = &local_clades[u];
            let matched_prev = find_matching_prev_node(
                clade,
                t_local,
                max_child_global_time,
                adj_class,
                &prev_internal_nodes,
                &used_prev_globals,
                config,
            );

            let global_id = if let Some(prev_gid) = matched_prev {
                used_prev_globals.insert(prev_gid);
                match adj_class {
                    AdjacencyClass::Tight => report.internal_nodes_reused_tight += 1,
                    AdjacencyClass::DarkSpan => report.internal_nodes_reused_dark_span += 1,
                }
                prev_gid
            } else {
                let gid = staged_nodes.len();
                let safe_time = t_local.max(max_child_global_time + config.min_branch_gen);
                staged_nodes.push(StagedNode {
                    flags: 0,
                    time: safe_time,
                    population: TSK_NULL,
                    individual: TSK_NULL,
                    metadata: Vec::new(),
                });
                report.total_internal_nodes += 1;
                gid
            };

            local_to_global[u] = Some(global_id);
            curr_internal_nodes.push(PrevBlockNode {
                global_id,
                time: staged_nodes[global_id].time,
                clade: clade.clone(),
            });
        }

        // Stage edges for this block, clamping to [block.interval.left, block.interval.right)
        for e in &blk.tree.edges {
            let left = e.left.max(blk.interval.left);
            let right = e.right.min(blk.interval.right).min(max_right);
            if left >= right {
                continue;
            }
            let p_gid = local_to_global[e.parent_local].expect("parent mapped");
            let c_gid = local_to_global[e.child_local].expect("child mapped");
            ensure!(
                staged_nodes[p_gid].time > staged_nodes[c_gid].time,
                "stitched edge invariant violated: parent {} (t={}) <= child {} (t={})",
                p_gid,
                staged_nodes[p_gid].time,
                c_gid,
                staged_nodes[c_gid].time
            );
            staged_edges.push(StagedEdge {
                left,
                right,
                parent: p_gid,
                child: c_gid,
            });
        }

        prev_block_uid = Some(blk.block_uid.as_str().to_string());
        prev_internal_nodes = curr_internal_nodes;
    }

    // Merge contiguous edges sharing (parent, child) across TIGHT boundaries
    staged_edges.sort_by(|a, b| {
        a.parent
            .cmp(&b.parent)
            .then_with(|| a.child.cmp(&b.child))
            .then_with(|| a.left.total_cmp(&b.left))
    });

    let mut merged_edges: Vec<StagedEdge> = Vec::with_capacity(staged_edges.len());
    for e in staged_edges {
        if let Some(last) = merged_edges.last_mut() {
            if last.parent == e.parent
                && last.child == e.child
                && (last.right - e.left).abs() < 1e-9
            {
                last.right = e.right;
                report.edges_merged += 1;
                continue;
            }
        }
        merged_edges.push(e);
    }

    // Emit nodes and edges into TskitTables
    for node in &staged_nodes {
        tables.add_node(
            node.flags,
            node.time,
            node.population,
            node.individual,
            &node.metadata,
        )?;
    }

    for edge in &merged_edges {
        tables.add_edge(edge.left, edge.right, edge.parent as i32, edge.child as i32)?;
        report.edges_emitted += 1;
    }

    // Emit optional sites & mutations
    for s in sites {
        if s.position >= 0.0 && s.position < max_right {
            let sid = tables.add_site(s.position, s.ancestral_state.as_bytes(), &[])?;
            for m in &s.mutations {
                if let Some(&gid) = hap_to_global_sample.get(&m.haplotype_id) {
                    tables.add_mutation(
                        sid,
                        gid as i32,
                        TSK_NULL,
                        m.time,
                        m.derived_state.as_bytes(),
                        &[],
                    )?;
                }
            }
        }
    }

    tables.sort()?;
    if !tables.has_index() {
        tables.build_index()?;
    }
    if !sites.is_empty() {
        tables.compute_mutation_parents()?;
    }
    tables.check_integrity()?;

    Ok((tables, report))
}

fn find_matching_prev_node(
    clade: &BTreeSet<String>,
    t_local: f64,
    max_child_global_time: f64,
    adj_class: AdjacencyClass,
    prev_nodes: &[PrevBlockNode],
    used_prev: &HashSet<usize>,
    config: &StitchConfig,
) -> Option<usize> {
    if clade.is_empty() {
        return None;
    }
    let (jaccard_thresh, time_tol) = match adj_class {
        AdjacencyClass::Tight => (config.tight_clade_jaccard_threshold, config.tight_time_rel_tol),
        AdjacencyClass::DarkSpan => {
            if !config.stitch_across_dark_span {
                return None;
            }
            (1.0, config.dark_span_time_rel_tol)
        }
    };

    let mut best: Option<(f64, usize)> = None;
    for pn in prev_nodes {
        if used_prev.contains(&pn.global_id) {
            continue;
        }
        // Must strictly exceed all child node times in the current block
        if pn.time <= max_child_global_time + config.min_branch_gen * 0.5 {
            continue;
        }
        let jacc = clade_jaccard(clade, &pn.clade);
        if jacc < jaccard_thresh {
            continue;
        }
        let denom = t_local.abs().max(pn.time.abs()).max(1.0);
        let rel_diff = (t_local - pn.time).abs() / denom;
        if rel_diff > time_tol {
            continue;
        }
        let score = (1.0 - jacc) + rel_diff;
        if best.map_or(true, |(bs, _)| score < bs) {
            best = Some((score, pn.global_id));
        }
    }
    best.map(|(_, gid)| gid)
}

fn clade_jaccard(a: &BTreeSet<String>, b: &BTreeSet<String>) -> f64 {
    let inter = a.intersection(b).count();
    let union = a.len() + b.len() - inter;
    if union == 0 {
        0.0
    } else {
        inter as f64 / union as f64
    }
}

/// Dumps an assembled `TskitTables` `.trees` file to disk after integrity check.
pub fn write_trees_file(tables: &TskitTables, path: impl AsRef<Path>) -> Result<()> {
    tables.check_integrity()?;
    tables.dump(path)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::native::{build_active_block_input, NativeArrgTreeEngine};
    use arrg_core::{SegmentStateRecord, TreeEngine};
    use arrg_store::parse_node_haplotype_id;
    use tempfile::tempdir;

    #[test]
    fn test_stitch_tight_and_dark_span_with_z0_and_herbarium_ages() {
        let engine = NativeArrgTreeEngine::default();

        let cohort = vec![
            CohortHaplotypeSpec {
                haplotype_id: "h0".to_string(),
                individual_id: Some("ind0".to_string()),
                population: Some("popA".to_string()),
                sample_age_gen: 0.0,
                location: vec![1.0, 2.0],
            },
            CohortHaplotypeSpec {
                haplotype_id: "h1".to_string(),
                individual_id: Some("ind1".to_string()),
                population: Some("popA".to_string()),
                sample_age_gen: 0.0,
                location: vec![1.1, 2.1],
            },
            CohortHaplotypeSpec {
                haplotype_id: "h2_herb".to_string(),
                individual_id: Some("ind2".to_string()),
                population: Some("popA".to_string()),
                sample_age_gen: 75.0,
                location: vec![1.2, 2.2],
            },
            CohortHaplotypeSpec {
                haplotype_id: "h3_pav".to_string(),
                individual_id: Some("ind3".to_string()),
                population: Some("popB".to_string()),
                sample_age_gen: 10.0,
                location: vec![3.0, 4.0],
            },
        ];

        let all_haps: Vec<String> = cohort.iter().map(|c| c.haplotype_id.clone()).collect();
        let all_ages: Vec<f64> = cohort.iter().map(|c| c.sample_age_gen).collect();
        let all_classes = vec![0, 0, 0, 1];

        let uid0 = StableUid::new("uid_blk0");
        let uid1 = StableUid::new("uid_blk1");
        let uid2 = StableUid::new("uid_blk2");

        // Block 1 has h3_pav Z=0 (absent)! Blocks 0 and 2 have all 4 haplotypes active.
        let seg_states = vec![SegmentStateRecord {
            haplotype_id: "h3_pav".to_string(),
            individual_id: "ind3".into(),
            stable_uid: uid1.clone(),
            copy_number: 0,
            z_present: 0,
            orientation: 0,
            copy_index: 0,
            contig: String::new(),
            order_rank: -1,
            post_prob: 0.99,
        }];

        let probs_all = vec![
            vec![vec![0.02, 0.98], vec![0.02, 0.98], vec![0.98, 0.02]],
            vec![vec![0.02, 0.98], vec![0.02, 0.98], vec![0.98, 0.02]],
            vec![vec![0.98, 0.02], vec![0.02, 0.98], vec![0.98, 0.02]],
            vec![vec![0.98, 0.02], vec![0.98, 0.02], vec![0.02, 0.98]],
        ];

        let (in0, _) = build_active_block_input(
            uid0.clone(),
            HomologyInterval::new(0.0, 1000.0).unwrap(),
            &all_haps,
            &all_ages,
            &all_classes,
            &probs_all,
            &seg_states,
            vec![200.0, 500.0, 800.0],
            vec![vec![0.95, 0.05]; 3],
            vec![1e-5, 1e-5],
            Vec::new(),
            10,
            11,
        )
        .unwrap();

        let (in1, part1) = build_active_block_input(
            uid1.clone(),
            HomologyInterval::new(1000.0, 2000.0).unwrap(),
            &all_haps,
            &all_ages,
            &all_classes,
            &probs_all,
            &seg_states,
            vec![1200.0, 1500.0, 1800.0],
            vec![vec![0.95, 0.05]; 3],
            vec![1e-5, 1e-5],
            Vec::new(),
            10,
            12,
        )
        .unwrap();
        assert_eq!(part1.isolated_haplotypes, vec!["h3_pav"]);

        let (in2, _) = build_active_block_input(
            uid2.clone(),
            HomologyInterval::new(2000.0, 3000.0).unwrap(),
            &all_haps,
            &all_ages,
            &all_classes,
            &probs_all,
            &seg_states,
            vec![2200.0, 2500.0, 2800.0],
            vec![vec![0.95, 0.05]; 3],
            vec![1e-5, 1e-5],
            Vec::new(),
            10,
            13,
        )
        .unwrap();

        let t0 = engine.infer_block_tree(&in0).unwrap();
        let t1 = engine.infer_block_tree(&in1).unwrap();
        let t2 = engine.infer_block_tree(&in2).unwrap();

        let results = vec![
            BlockTreeResult {
                block_uid: uid0.clone(),
                interval: in0.interval,
                active_haplotypes: in0.active_haplotypes.clone(),
                tree: t0,
            },
            BlockTreeResult {
                block_uid: uid1.clone(),
                interval: in1.interval,
                active_haplotypes: in1.active_haplotypes.clone(),
                tree: t1,
            },
            BlockTreeResult {
                block_uid: uid2.clone(),
                interval: in2.interval,
                active_haplotypes: in2.active_haplotypes.clone(),
                tree: t2,
            },
        ];

        let boundaries = vec![
            BlockBoundarySpec {
                left_block_uid: uid0,
                right_block_uid: uid1.clone(),
                adjacency_class: AdjacencyClass::Tight,
                dark_span_len_bp: 0,
            },
            BlockBoundarySpec {
                left_block_uid: uid1,
                right_block_uid: uid2,
                adjacency_class: AdjacencyClass::DarkSpan,
                dark_span_len_bp: 1500,
            },
        ];

        let cfg = StitchConfig {
            sequence_length: 3000.0,
            ..Default::default()
        };

        let (tables, report) = stitch_blocks_to_tskit_tables(&cohort, &results, &boundaries, &[], &cfg).unwrap();
        assert_eq!(report.blocks_stitched, 3);
        assert_eq!(tables.num_samples(), 4);
        assert_eq!(tables.sequence_length(), 3000.0);

        // Verify exact sample ages and Z=0 isolation on [1000, 2000)
        let mut h3_node = None;
        let mut h2_node = None;
        for n in tables.nodes() {
            if let Some(hid) = parse_node_haplotype_id(&n.metadata) {
                if hid == "h3_pav" {
                    h3_node = Some(n.id);
                    assert_eq!(n.time, 10.0);
                } else if hid == "h2_herb" {
                    h2_node = Some(n.id);
                    assert_eq!(n.time, 75.0);
                }
            }
        }
        let h3_id = h3_node.unwrap();
        let _h2_id = h2_node.unwrap();
        assert!(tables.is_node_isolated_on_interval(h3_id, 1000.0, 2000.0).unwrap());
        assert!(!tables.is_node_isolated_on_interval(h3_id, 0.0, 1000.0).unwrap());
        assert!(!tables.is_node_isolated_on_interval(h3_id, 2000.0, 3000.0).unwrap());

        let dir = tempdir().unwrap();
        let out_path = dir.path().join("stitched.trees");
        write_trees_file(&tables, &out_path).unwrap();
        let reloaded = TskitTables::load(&out_path).unwrap();
        reloaded.check_integrity().unwrap();
        assert_eq!(reloaded.num_samples(), 4);
    }
}
