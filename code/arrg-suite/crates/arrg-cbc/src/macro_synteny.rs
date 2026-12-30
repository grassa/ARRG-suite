//! Extension 4: Macro-Synteny Adjacency Projection & Linear Consensus Path (LCP) Solver.
//!
//! - Projects Tier 1 phased walks strictly onto non-knot `cbc` blocks into
//!   `TIGHT` (direct `head`/`tail` join) vs `DARK_SPAN` (bridging contracted knots
//!   with recorded `dark_span_len_bp` and `dominant_knot_class`) [`AdjacencyRecord`]s.
//! - Solves the Linear Consensus Path (LCP): builds a haplotype-frequency-weighted
//!   macro-adjacency graph, finds a maximum-weight linear ordering via greedy heavy-edge
//!   chaining + minimum feedback arc topological sort, inserts polymorphic non-core
//!   `SEG_ins` inline at their highest-weight attachment junctions (`consensus_order`),
//!   and constructs [`ConsensusContig`] sequences exportable via
//!   [`arrg_store::write_consensus_fasta_and_agp`].

use crate::segmenter::SegmentedBlock;
use anyhow::Result;
use arrg_core::{
    AdjacencyClass, AdjacencyRecord, Extremity, IndividualId, KnotClass, SegmentClass,
    SegmentRecord, SegmentStateRecord, StableUid,
};
use arrg_kmer::revcomp_seq;
use arrg_store::{write_consensus_fasta_and_agp, ConsensusContig};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::path::Path;

/// A single step in a Tier 1 phased haplotype walk projected onto segmented blocks.
#[derive(Debug, Clone)]
pub struct Tier1BlockStep {
    pub stable_uid: StableUid,
    pub orientation: i8, // +1 or -1
    pub len_bp: u64,
    pub is_knot: bool,
    pub knot_class: Option<KnotClass>,
}

/// A Tier 1 phased haplotype walk across segmented blocks on a chromosome/contig.
#[derive(Debug, Clone)]
pub struct Tier1BlockWalk {
    pub haplotype_id: String,
    pub individual_id: IndividualId,
    pub contig: String,
    pub steps: Vec<Tier1BlockStep>,
}

/// Configuration for macro-synteny projection and the LCP solver.
#[derive(Debug, Clone)]
pub struct MacroSyntenyConfig {
    /// Minimum fraction of Tier 1 walks supporting a segment for it to be treated as
    /// core backbone (`Colinear`) rather than polymorphic non-core (`SEG_ins`).
    pub core_support_fraction: f64,
    /// Minimum posterior support for emitting an adjacency record.
    pub min_adjacency_support: f64,
}

impl Default for MacroSyntenyConfig {
    fn default() -> Self {
        Self {
            core_support_fraction: 0.5,
            min_adjacency_support: 0.0,
        }
    }
}

/// Output of macro-synteny projection & Linear Consensus Path (LCP) solving.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MacroSyntenyResult {
    pub adjacencies: Vec<AdjacencyRecord>,
    pub segment_states: Vec<SegmentStateRecord>,
    pub ordered_segments: Vec<SegmentRecord>,
    pub consensus_contigs: Vec<ConsensusContigInfo>,
    pub feedback_arcs_reversed: usize,
}

/// Mirror of [`arrg_store::ConsensusContig`] with `Serialize`/`Deserialize` plus ordered UIDs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConsensusContigInfo {
    pub name: String,
    pub sequence: String,
    pub ordered_uids: Vec<StableUid>,
}

impl ConsensusContigInfo {
    pub fn to_store_contig(&self) -> ConsensusContig {
        ConsensusContig {
            name: self.name.clone(),
            sequence: self.sequence.clone(),
        }
    }
}

/// Project Tier 1 phased haplotype walks strictly onto non-knot `cbc` blocks into
/// `TIGHT` vs `DARK_SPAN` [`AdjacencyRecord`]s and [`SegmentStateRecord`]s.
pub fn project_tier1_walks_to_adjacencies(
    walks: &[Tier1BlockWalk],
    cfg: &MacroSyntenyConfig,
) -> (Vec<AdjacencyRecord>, Vec<SegmentStateRecord>) {
    let total_haps = walks
        .iter()
        .map(|w| w.haplotype_id.as_str())
        .collect::<HashSet<_>>()
        .len()
        .max(1);

    // Canonical undirected/bidirected adjacency accumulator
    #[derive(Default)]
    struct AdjAccum {
        hap_ids: BTreeSet<String>,
        dark_spans: Vec<u64>,
        knot_class_bp: BTreeMap<String, (KnotClass, u64)>,
        is_tight_count: usize,
        is_dark_count: usize,
        has_inversion: bool,
    }

    let ext_to_u8 = |e: Extremity| -> u8 {
        match e {
            Extremity::Head => 0,
            Extremity::Tail => 1,
        }
    };
    let u8_to_ext = |v: u8| -> Extremity {
        if v == 0 {
            Extremity::Head
        } else {
            Extremity::Tail
        }
    };

    let mut adj_map: BTreeMap<(StableUid, u8, StableUid, u8), AdjAccum> = BTreeMap::new();
    let mut segment_states = Vec::new();

    for walk in walks {
        // Record SegmentStateRecord for every non-knot block visited
        let mut non_knot_indices: Vec<usize> = Vec::new();
        let mut copy_counts: HashMap<&str, u16> = HashMap::new();

        for (idx, st) in walk.steps.iter().enumerate() {
            if !st.is_knot {
                non_knot_indices.push(idx);
                *copy_counts.entry(st.stable_uid.as_str()).or_insert(0) += 1;
            }
        }

        let mut seen_copy_idx: HashMap<&str, u16> = HashMap::new();
        for (rank, &step_idx) in non_knot_indices.iter().enumerate() {
            let st = &walk.steps[step_idx];
            let cidx = seen_copy_idx.entry(st.stable_uid.as_str()).or_insert(0);
            let copy_index = *cidx;
            *cidx += 1;

            segment_states.push(SegmentStateRecord {
                haplotype_id: walk.haplotype_id.clone(),
                individual_id: walk.individual_id.clone(),
                stable_uid: st.stable_uid.clone(),
                copy_number: copy_counts[st.stable_uid.as_str()],
                z_present: 1,
                orientation: if st.orientation < 0 { -1 } else { 1 },
                copy_index,
                contig: walk.contig.clone(),
                order_rank: rank as i32,
                post_prob: 1.0,
            });
        }

        // Project consecutive non-knot pairs into TIGHT vs DARK_SPAN adjacencies
        for pair in non_knot_indices.windows(2) {
            let i_a = pair[0];
            let i_b = pair[1];
            let a = &walk.steps[i_a];
            let b = &walk.steps[i_b];

            // Convention matching `arrg_store::exporters::export_gfa`:
            // Leaving `+` exits at `Tail`; leaving `-` exits at `Head`.
            // Entering `+` enters at `Head`; entering `-` enters at `Tail`.
            let ext_a = if a.orientation >= 0 {
                Extremity::Tail
            } else {
                Extremity::Head
            };
            let ext_b = if b.orientation >= 0 {
                Extremity::Head
            } else {
                Extremity::Tail
            };

            // Canonicalize bidirected key `(u1, e1, u2, e2)` <= `(u2, e2, u1, e1)`
            let fwd_key = (
                a.stable_uid.clone(),
                ext_to_u8(ext_a),
                b.stable_uid.clone(),
                ext_to_u8(ext_b),
            );
            let rev_key = (
                b.stable_uid.clone(),
                ext_to_u8(ext_b),
                a.stable_uid.clone(),
                ext_to_u8(ext_a),
            );
            let key = if fwd_key <= rev_key { fwd_key } else { rev_key };

            let acc = adj_map.entry(key).or_default();
            acc.hap_ids.insert(walk.haplotype_id.clone());
            if a.orientation != b.orientation {
                acc.has_inversion = true;
            }

            // Inspect any intervening knot steps between i_a and i_b
            if i_b == i_a + 1 {
                acc.is_tight_count += 1;
                acc.dark_spans.push(0);
            } else {
                let mut dark_bp = 0u64;
                for k_step in &walk.steps[i_a + 1..i_b] {
                    dark_bp += k_step.len_bp;
                    if let Some(kc) = k_step.knot_class {
                        let e = acc
                            .knot_class_bp
                            .entry(kc.as_str().to_string())
                            .or_insert((kc, 0));
                        e.1 += k_step.len_bp;
                    }
                }
                acc.is_dark_count += 1;
                acc.dark_spans.push(dark_bp);
            }
        }
    }

    let mut adjacencies = Vec::new();
    for (idx, ((seg_a, ext_a_u8, seg_b, ext_b_u8), mut acc)) in adj_map.into_iter().enumerate() {
        let ext_a = u8_to_ext(ext_a_u8);
        let ext_b = u8_to_ext(ext_b_u8);
        let support = acc.hap_ids.len() as f64 / total_haps as f64;
        if support < cfg.min_adjacency_support {
            continue;
        }
        let adj_class = if acc.is_dark_count > 0 && acc.is_dark_count >= acc.is_tight_count {
            AdjacencyClass::DarkSpan
        } else {
            AdjacencyClass::Tight
        };
        acc.dark_spans.sort_unstable();
        let median_dark = if adj_class == AdjacencyClass::DarkSpan {
            acc.dark_spans[acc.dark_spans.len() / 2]
        } else {
            0
        };
        let dom_knot = if adj_class == AdjacencyClass::DarkSpan {
            acc.knot_class_bp
                .into_values()
                .max_by_key(|&(_, bp)| bp)
                .map(|(kc, _)| kc)
        } else {
            None
        };
        let karyotype_class = if acc.has_inversion {
            "inversion".to_string()
        } else {
            "colinear".to_string()
        };

        let adj_id = format!("adj_{:06}", idx);
        let bp_cluster_id = format!("bp_{}_{}", seg_a.as_str(), seg_b.as_str());
        adjacencies.push(AdjacencyRecord {
            adj_id,
            seg_a,
            ext_a,
            seg_b,
            ext_b,
            adjacency_class: adj_class,
            dark_span_len_bp: median_dark,
            dominant_knot_class: dom_knot,
            bp_cluster_id,
            karyotype_class,
            post_support: support.clamp(0.0, 1.0),
            is_derived_polarized: None,
        });
    }

    (adjacencies, segment_states)
}

/// Solve the Linear Consensus Path (LCP) over non-knot segments using Tier 1 walks:
/// 1. Project walks into `TIGHT` / `DARK_SPAN` adjacencies.
/// 2. Classify core vs polymorphic `SEG_ins` blocks.
/// 3. Build haplotype-frequency-weighted macro-adjacency graph over core blocks,
///    solve maximum-weight linear ordering (greedy heavy-edge chaining + minimum
///    feedback arc topological sort).
/// 4. Insert polymorphic non-core `SEG_ins` inline at highest-weight attachment junctions.
/// 5. Assign `consensus_order` and build `ConsensusContigInfo` sequences.
pub fn solve_linear_consensus_path(
    blocks: &[SegmentedBlock],
    walks: &[Tier1BlockWalk],
    cfg: &MacroSyntenyConfig,
) -> MacroSyntenyResult {
    let (adjacencies, segment_states) = project_tier1_walks_to_adjacencies(walks, cfg);

    // Map StableUid -> SegmentedBlock
    let mut blk_by_uid: BTreeMap<String, &SegmentedBlock> = BTreeMap::new();
    for b in blocks {
        blk_by_uid.insert(b.record.stable_uid.as_str().to_string(), b);
    }

    // Track haplotype support and majority orientation per non-knot segment
    let total_haps = walks
        .iter()
        .map(|w| w.haplotype_id.as_str())
        .collect::<HashSet<_>>()
        .len()
        .max(1);
    let mut hap_support_by_uid: HashMap<String, HashSet<String>> = HashMap::new();
    let mut orient_votes: HashMap<String, i32> = HashMap::new();
    let mut contig_votes: HashMap<String, BTreeMap<String, usize>> = HashMap::new();

    for w in walks {
        for st in &w.steps {
            if st.is_knot {
                continue;
            }
            let uid_s = st.stable_uid.as_str().to_string();
            hap_support_by_uid
                .entry(uid_s.clone())
                .or_default()
                .insert(w.haplotype_id.clone());
            *orient_votes.entry(uid_s.clone()).or_insert(0) +=
                if st.orientation >= 0 { 1 } else { -1 };
            *contig_votes
                .entry(uid_s)
                .or_default()
                .entry(w.contig.clone())
                .or_insert(0) += 1;
        }
    }

    // Partition non-knot segments into Core vs Polymorphic Insertion (`SEG_ins`)
    let mut core_uids: BTreeSet<String> = BTreeSet::new();
    let mut ins_uids: BTreeSet<String> = BTreeSet::new();
    let mut knot_uids: BTreeSet<String> = BTreeSet::new();

    for b in blocks {
        let uid_s = b.record.stable_uid.as_str().to_string();
        if b.record.segment_class == SegmentClass::Knot {
            knot_uids.insert(uid_s);
            continue;
        }
        let hap_cnt = hap_support_by_uid
            .get(&uid_s)
            .map(|s| s.len())
            .unwrap_or(0);
        let frac = hap_cnt as f64 / total_haps as f64;
        let is_core = if !walks.is_empty() {
            b.record.segment_class == SegmentClass::Colinear && frac >= cfg.core_support_fraction
        } else {
            b.record.segment_class == SegmentClass::Colinear
        };
        if is_core {
            core_uids.insert(uid_s);
        } else {
            ins_uids.insert(uid_s);
        }
    }

    // Majority orientation per core segment (+1 or -1)
    let mut canonical_orient: HashMap<String, i8> = HashMap::new();
    for uid in core_uids.iter().chain(ins_uids.iter()) {
        let v = orient_votes.get(uid).copied().unwrap_or(1);
        canonical_orient.insert(uid.clone(), if v < 0 { -1 } else { 1 });
    }

    // Build haplotype-frequency-weighted directed macro-adjacency graph over core segments
    // Directed edge `(u -> v)` weight = number of haplotype transitions supporting `u -> v`
    // in the consensus orientation.
    let mut core_edges: BTreeMap<(String, String), f64> = BTreeMap::new();
    let mut ins_attachments: HashMap<String, Vec<(Option<String>, Option<String>, f64)>> =
        HashMap::new();
    let mut dark_bridge_info: HashMap<(String, String), (u64, Vec<String>)> = HashMap::new();

    for w in walks {
        let non_knot_steps: Vec<(usize, &Tier1BlockStep)> = w
            .steps
            .iter()
            .enumerate()
            .filter(|(_, s)| !s.is_knot)
            .collect();

        // Core-to-core transitions (bridging over knots and SEG_ins for core ordering)
        let core_positions: Vec<usize> = non_knot_steps
            .iter()
            .enumerate()
            .filter(|(_, (_, s))| core_uids.contains(s.stable_uid.as_str()))
            .map(|(pos, _)| pos)
            .collect();

        for pair in core_positions.windows(2) {
            let (orig_ia, sa) = non_knot_steps[pair[0]];
            let (orig_ib, sb) = non_knot_steps[pair[1]];
            let ua = sa.stable_uid.as_str().to_string();
            let ub = sb.stable_uid.as_str().to_string();
            if ua == ub {
                continue;
            }
            // If walk traverses majority inverted relative to canonical_orient, flip direction
            let aligned_a = sa.orientation == canonical_orient[&ua];
            let aligned_b = sb.orientation == canonical_orient[&ub];
            let (from_u, to_u) = if aligned_a && aligned_b {
                (ua, ub)
            } else if !aligned_a && !aligned_b {
                (ub, ua)
            } else {
                // Breakpoint / inversion: keep forward walk order weighted by 0.5
                (ua, ub)
            };
            let weight = if aligned_a == aligned_b { 1.0 } else { 0.5 };
            *core_edges.entry((from_u.clone(), to_u.clone())).or_insert(0.0) += weight;

            // Track any knot steps directly bridging (from_u, to_u)
            if orig_ib > orig_ia + 1 {
                let mut dark_bp = 0u64;
                let mut knot_steps_uids = Vec::new();
                for ks in &w.steps[orig_ia + 1..orig_ib] {
                    if ks.is_knot {
                        dark_bp += ks.len_bp;
                        knot_steps_uids.push(ks.stable_uid.as_str().to_string());
                    }
                }
                if dark_bp > 0 {
                    dark_bridge_info
                        .entry((from_u, to_u))
                        .or_insert((dark_bp, knot_steps_uids));
                }
            }
        }

        // Record attachment junctions for polymorphic non-core SEG_ins
        for (pos, (_, st)) in non_knot_steps.iter().enumerate() {
            let uid_s = st.stable_uid.as_str().to_string();
            if !ins_uids.contains(&uid_s) {
                continue;
            }
            let left_core = (0..pos)
                .rev()
                .find(|&p| core_uids.contains(non_knot_steps[p].1.stable_uid.as_str()))
                .map(|p| non_knot_steps[p].1.stable_uid.as_str().to_string());
            let right_core = ((pos + 1)..non_knot_steps.len())
                .find(|&p| core_uids.contains(non_knot_steps[p].1.stable_uid.as_str()))
                .map(|p| non_knot_steps[p].1.stable_uid.as_str().to_string());
            ins_attachments
                .entry(uid_s)
                .or_default()
                .push((left_core, right_core, 1.0));
        }
    }

    // Fallback edges from `AdjacencyRecord`s when walks are empty
    if walks.is_empty() {
        for adj in &adjacencies {
            let ua = adj.seg_a.as_str().to_string();
            let ub = adj.seg_b.as_str().to_string();
            if core_uids.contains(&ua) && core_uids.contains(&ub) && ua != ub {
                *core_edges.entry((ua, ub)).or_insert(0.0) += adj.post_support.max(0.1);
            }
        }
    }

    // Group core segments into connected components (linkage groups)
    let core_list: Vec<String> = core_uids.iter().cloned().collect();
    let components = connected_core_components(&core_list, &core_edges);

    // Solve maximum-weight linear ordering (greedy heavy-edge + min feedback arc topo sort) per component
    let mut total_feedback_reversed = 0usize;
    let mut ordered_segments = Vec::new();
    let mut consensus_contigs = Vec::new();
    let mut placed_uids: HashSet<String> = HashSet::new();

    // Group assignment for each component
    let mut comp_groups: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    for comp in components {
        let (ordered_core, rev_cnt) = solve_component_lcp(&comp, &core_edges, blocks);
        total_feedback_reversed += rev_cnt;

        // Determine group name from majority contig vote or SegmentRecord.group_id
        let mut g_counts: BTreeMap<String, usize> = BTreeMap::new();
        for u in &ordered_core {
            if let Some(cv) = contig_votes.get(u) {
                for (c, &cnt) in cv {
                    *g_counts.entry(c.clone()).or_insert(0) += cnt;
                }
            } else if let Some(b) = blk_by_uid.get(u) {
                if let Some(ref g) = b.record.group_id {
                    *g_counts.entry(g.clone()).or_insert(0) += 1;
                }
            }
        }
        let group_name = g_counts
            .into_iter()
            .max_by_key(|&(_, c)| c)
            .map(|(g, _)| g)
            .unwrap_or_else(|| "chr1".to_string());
        comp_groups.entry(group_name).or_default().push(ordered_core);
    }

    // Inline insertion of polymorphic non-core SEG_ins at highest-weight attachment junctions
    // Build global core index `(group_name, pos_in_group)`
    let mut group_chains: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (group_name, chains) in comp_groups {
        let mut merged = Vec::new();
        for ch in chains {
            merged.extend(ch);
        }
        group_chains.insert(group_name, merged);
    }

    // If no core segments exist at all (e.g. insertion-only graph), create a single group
    if group_chains.is_empty() && !ins_uids.is_empty() {
        let all_ins: Vec<String> = ins_uids.iter().cloned().collect();
        group_chains.insert("chr1".to_string(), all_ins);
        for u in &ins_uids {
            placed_uids.insert(u.clone());
        }
    }

    // Map core uid -> (group_name, index)
    let mut core_pos_map: HashMap<String, (String, usize)> = HashMap::new();
    for (g, chain) in &group_chains {
        for (i, u) in chain.iter().enumerate() {
            core_pos_map.insert(u.clone(), (g.clone(), i));
        }
    }

    // For each SEG_ins, compute insertion slot `(group_name, insert_after_core_idx_or_0)`
    // using highest cumulative attachment weight across left/right core anchors
    let mut insertions_at: BTreeMap<(String, usize), Vec<String>> = BTreeMap::new();
    for ins_uid in &ins_uids {
        if placed_uids.contains(ins_uid) {
            continue;
        }
        let mut slot_weights: BTreeMap<(String, usize), f64> = BTreeMap::new();
        if let Some(atts) = ins_attachments.get(ins_uid) {
            for (left_opt, right_opt, w) in atts {
                match (left_opt, right_opt) {
                    (Some(l), Some(r)) => {
                        if let (Some((gl, il)), Some((gr, ir))) =
                            (core_pos_map.get(l), core_pos_map.get(r))
                        {
                            if gl == gr {
                                let slot = if *il <= *ir { il + 1 } else { ir + 1 };
                                *slot_weights.entry((gl.clone(), slot)).or_insert(0.0) += *w * 2.0;
                            } else {
                                *slot_weights.entry((gl.clone(), il + 1)).or_insert(0.0) += *w;
                            }
                        }
                    }
                    (Some(l), None) => {
                        if let Some((gl, il)) = core_pos_map.get(l) {
                            *slot_weights.entry((gl.clone(), il + 1)).or_insert(0.0) += *w;
                        }
                    }
                    (None, Some(r)) => {
                        if let Some((gr, ir)) = core_pos_map.get(r) {
                            *slot_weights.entry((gr.clone(), *ir)).or_insert(0.0) += *w;
                        }
                    }
                    (None, None) => {}
                }
            }
        }
        if let Some(((best_g, best_slot), _)) = slot_weights
            .into_iter()
            .max_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)))
        {
            insertions_at
                .entry((best_g, best_slot))
                .or_default()
                .push(ins_uid.clone());
            placed_uids.insert(ins_uid.clone());
        } else if let Some(first_g) = group_chains.keys().next().cloned() {
            let end_slot = group_chains[&first_g].len();
            insertions_at
                .entry((first_g, end_slot))
                .or_default()
                .push(ins_uid.clone());
            placed_uids.insert(ins_uid.clone());
        }
    }

    // Build final ordered segment list + ConsensusContig sequences per group
    let mut tskit_cursor = 0.0f64;
    for (group_name, core_chain) in group_chains {
        let mut final_chain: Vec<String> = Vec::new();
        for i in 0..=core_chain.len() {
            if let Some(ins_list) = insertions_at.get(&(group_name.clone(), i)) {
                for iu in ins_list {
                    final_chain.push(iu.clone());
                }
            }
            if i < core_chain.len() {
                // Check if a DARK_SPAN knot bridges between previous core and current core
                if i > 0 {
                    let prev_u = &core_chain[i - 1];
                    let cur_u = &core_chain[i];
                    if let Some((_, knot_list)) = dark_bridge_info
                        .get(&(prev_u.clone(), cur_u.clone()))
                        .or_else(|| dark_bridge_info.get(&(cur_u.clone(), prev_u.clone())))
                    {
                        for ku in knot_list {
                            if knot_uids.contains(ku) && !placed_uids.contains(ku) {
                                final_chain.push(ku.clone());
                                placed_uids.insert(ku.clone());
                            }
                        }
                    }
                }
                final_chain.push(core_chain[i].clone());
                placed_uids.insert(core_chain[i].clone());
            }
        }

        let mut contig_seq = String::new();
        let mut ordered_uids = Vec::with_capacity(final_chain.len());

        for (order_idx, uid_s) in final_chain.into_iter().enumerate() {
            let Some(blk) = blk_by_uid.get(&uid_s) else {
                continue;
            };
            let mut rec = blk.record.clone();
            let len_bp = ((rec.tskit_right - rec.tskit_left).round() as u64).max(1);
            rec.consensus_order = Some(order_idx as u32);
            rec.group_id = Some(group_name.clone());
            rec.tskit_left = tskit_cursor;
            rec.tskit_right = tskit_cursor + len_bp as f64;
            tskit_cursor = rec.tskit_right;

            if rec.segment_class == SegmentClass::Knot {
                contig_seq.push_str(&"N".repeat(len_bp as usize));
            } else {
                let orient = canonical_orient.get(&uid_s).copied().unwrap_or(1);
                let mut seq_bytes = if orient < 0 {
                    revcomp_seq(&blk.sequence)
                } else {
                    blk.sequence.clone()
                };
                if seq_bytes.len() < len_bp as usize {
                    seq_bytes.resize(len_bp as usize, b'N');
                } else if seq_bytes.len() > len_bp as usize {
                    seq_bytes.truncate(len_bp as usize);
                }
                contig_seq.push_str(&String::from_utf8_lossy(&seq_bytes));
            }

            ordered_uids.push(rec.stable_uid.clone());
            ordered_segments.push(rec);
        }

        consensus_contigs.push(ConsensusContigInfo {
            name: group_name,
            sequence: contig_seq,
            ordered_uids,
        });
    }

    // Any remaining unplaced knot segments get placed in "unplaced" with `consensus_order: None`
    // so `write_consensus_fasta_and_agp` keeps placed contig AGP lengths exact!
    for b in blocks {
        let uid_s = b.record.stable_uid.as_str();
        if !placed_uids.contains(uid_s) {
            let mut rec = b.record.clone();
            let len_bp = ((rec.tskit_right - rec.tskit_left).round() as u64).max(1);
            rec.consensus_order = None;
            rec.group_id = Some("unplaced".to_string());
            rec.tskit_left = tskit_cursor;
            rec.tskit_right = tskit_cursor + len_bp as f64;
            tskit_cursor = rec.tskit_right;
            ordered_segments.push(rec);
        }
    }

    MacroSyntenyResult {
        adjacencies,
        segment_states,
        ordered_segments,
        consensus_contigs,
        feedback_arcs_reversed: total_feedback_reversed,
    }
}

/// Export `consensus.fa.gz`, `consensus.fa.gz.fai`, `consensus.agp`, and `consensus_segments.bed`
/// using [`arrg_store::write_consensus_fasta_and_agp`].
pub fn export_consensus_outputs(
    out_dir: impl AsRef<Path>,
    result: &MacroSyntenyResult,
) -> Result<()> {
    let contigs: Vec<ConsensusContig> = result
        .consensus_contigs
        .iter()
        .map(ConsensusContigInfo::to_store_contig)
        .collect();
    // Filter out "unplaced" if no unplaced ConsensusContig exists so AGP matches FASTA contigs
    let placed_groups: HashSet<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
    let placed_segments: Vec<SegmentRecord> = result
        .ordered_segments
        .iter()
        .filter(|s| {
            s.group_id
                .as_deref()
                .is_some_and(|g| placed_groups.contains(g))
        })
        .cloned()
        .collect();
    write_consensus_fasta_and_agp(out_dir, &contigs, &placed_segments)
}

fn connected_core_components(
    nodes: &[String],
    edges: &BTreeMap<(String, String), f64>,
) -> Vec<Vec<String>> {
    let mut adj: HashMap<&str, Vec<&str>> = HashMap::new();
    for n in nodes {
        adj.entry(n.as_str()).or_default();
    }
    for (u, v) in edges.keys() {
        if adj.contains_key(u.as_str()) && adj.contains_key(v.as_str()) {
            adj.get_mut(u.as_str()).unwrap().push(v.as_str());
            adj.get_mut(v.as_str()).unwrap().push(u.as_str());
        }
    }
    let mut visited: HashSet<&str> = HashSet::new();
    let mut comps = Vec::new();
    for n in nodes {
        if !visited.insert(n.as_str()) {
            continue;
        }
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        q.push_back(n.as_str());
        while let Some(cur) = q.pop_front() {
            comp.push(cur.to_string());
            if let Some(nbrs) = adj.get(cur) {
                for &nx in nbrs {
                    if visited.insert(nx) {
                        q.push_back(nx);
                    }
                }
            }
        }
        comp.sort();
        comps.push(comp);
    }
    comps
}

/// Solve maximum-weight linear ordering on a connected component of core segments:
/// 1. Greedy heavy-edge linear path chaining (resolves unambiguous high-weight spine).
/// 2. Minimum feedback arc set cycle-breaking (Eades-Lin-Smyth weighted heuristic) +
///    weighted topological sort to produce the global linear order.
fn solve_component_lcp(
    nodes: &[String],
    edges: &BTreeMap<(String, String), f64>,
    blocks: &[SegmentedBlock],
) -> (Vec<String>, usize) {
    let n = nodes.len();
    if n <= 1 {
        return (nodes.to_vec(), 0);
    }

    let mut idx_of: HashMap<&str, usize> = HashMap::with_capacity(n);
    for (i, u) in nodes.iter().enumerate() {
        idx_of.insert(u.as_str(), i);
    }

    // Tie-break fallback order by original block tskit_left
    let mut tskit_pos: HashMap<&str, f64> = HashMap::new();
    for b in blocks {
        tskit_pos.insert(b.record.stable_uid.as_str(), b.record.tskit_left);
    }

    let mut weighted_edges: Vec<(usize, usize, f64)> = Vec::new();
    for ((u, v), &w) in edges {
        if let (Some(&iu), Some(&iv)) = (idx_of.get(u.as_str()), idx_of.get(v.as_str())) {
            if iu != iv && w > 0.0 {
                weighted_edges.push((iu, iv, w));
            }
        }
    }

    // Step 1: Greedy heavy-edge path extraction (each node gets <= 1 out and <= 1 in, acyclic)
    weighted_edges.sort_by(|a, b| {
        b.2.total_cmp(&a.2)
            .then_with(|| a.0.cmp(&b.0))
            .then_with(|| a.1.cmp(&b.1))
    });

    let mut greedy_next: Vec<Option<usize>> = vec![None; n];
    let mut greedy_prev: Vec<Option<usize>> = vec![None; n];
    let mut uf_parent: Vec<usize> = (0..n).collect();

    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }

    for &(u, v, _) in &weighted_edges {
        if greedy_next[u].is_none() && greedy_prev[v].is_none() {
            let ru = find(&mut uf_parent, u);
            let rv = find(&mut uf_parent, v);
            if ru != rv {
                greedy_next[u] = Some(v);
                greedy_prev[v] = Some(u);
                uf_parent[rv] = ru;
            }
        }
    }

    // Step 2: Minimum Feedback Arc Set (weighted Eades-Lin-Smyth heuristic) on full directed graph
    // to ensure a DAG even when greedy paths are fragmented or cyclic edges exist.
    let mut adj_out: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    let mut adj_in: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for &(u, v, w) in &weighted_edges {
        adj_out[u].push((v, w));
        adj_in[v].push((u, w));
    }

    let mut active = vec![true; n];
    let mut left_seq = Vec::new();
    let mut right_seq = Vec::new();

    for _ in 0..n {
        // Check sources (in_weight == 0)
        if let Some(src) = (0..n).find(|&u| {
            active[u] && adj_in[u].iter().all(|&(p, _)| !active[p])
        }) {
            active[src] = false;
            left_seq.push(src);
            continue;
        }
        // Check sinks (out_weight == 0)
        if let Some(snk) = (0..n).find(|&u| {
            active[u] && adj_out[u].iter().all(|&(nx, _)| !active[nx])
        }) {
            active[snk] = false;
            right_seq.push(snk);
            continue;
        }
        // Pick active vertex maximizing (out_weight - in_weight), favoring greedy chain starts
        let best_u = (0..n)
            .filter(|&u| active[u])
            .max_by(|&a, &b| {
                let wa: f64 = adj_out[a]
                    .iter()
                    .filter(|&&(v, _)| active[v])
                    .map(|&(_, w)| w)
                    .sum::<f64>()
                    - adj_in[a]
                        .iter()
                        .filter(|&&(p, _)| active[p])
                        .map(|&(_, w)| w)
                        .sum::<f64>();
                let wb: f64 = adj_out[b]
                    .iter()
                    .filter(|&&(v, _)| active[v])
                    .map(|&(_, w)| w)
                    .sum::<f64>()
                    - adj_in[b]
                        .iter()
                        .filter(|&&(p, _)| active[p])
                        .map(|&(_, w)| w)
                        .sum::<f64>();
                wa.total_cmp(&wb)
            })
            .unwrap();
        active[best_u] = false;
        left_seq.push(best_u);
    }
    right_seq.reverse();
    left_seq.extend(right_seq);

    let mut rank = vec![0usize; n];
    for (r, &u) in left_seq.iter().enumerate() {
        rank[u] = r;
    }

    // Build forward-only DAG edges (count feedback arcs reversed/dropped)
    let mut dag_out: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    let mut in_deg = vec![0usize; n];
    let mut feedback_count = 0usize;
    for &(u, v, w) in &weighted_edges {
        if rank[u] < rank[v] {
            dag_out[u].push((v, w));
            in_deg[v] += 1;
        } else {
            feedback_count += 1;
        }
    }

    // Weighted topological sort prioritizing greedy heavy-edge continuations
    let mut ready: BTreeSet<(usize, usize)> = BTreeSet::new();
    for u in 0..n {
        if in_deg[u] == 0 {
            let tie = tskit_pos
                .get(nodes[u].as_str())
                .copied()
                .unwrap_or(u as f64) as usize;
            ready.insert((tie, u));
        }
    }

    let mut topo_order = Vec::with_capacity(n);
    let mut last_u: Option<usize> = None;
    while !ready.is_empty() {
        // Prefer continuing along greedy_next[last_u] if it is ready!
        let chosen = if let Some(lu) = last_u {
            if let Some(gn) = greedy_next[lu] {
                if let Some(&item) = ready.iter().find(|&&(_, u)| u == gn) {
                    item
                } else {
                    *ready.iter().next().unwrap()
                }
            } else {
                *ready.iter().next().unwrap()
            }
        } else {
            *ready.iter().next().unwrap()
        };
        ready.remove(&chosen);
        let u = chosen.1;
        topo_order.push(nodes[u].clone());
        last_u = Some(u);

        for &(v, _) in &dag_out[u] {
            in_deg[v] -= 1;
            if in_deg[v] == 0 {
                let tie = tskit_pos
                    .get(nodes[v].as_str())
                    .copied()
                    .unwrap_or(v as f64) as usize;
                ready.insert((tie, v));
            }
        }
    }

    (topo_order, feedback_count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::segmenter::{BlockQualityTerms, SegmentedBlock};
    use arrg_store::parquet_io::read_adjacencies;
    use tempfile::tempdir;

    fn make_block(uid: &str, seq: &str, class: SegmentClass, knot_class: Option<KnotClass>) -> SegmentedBlock {
        let len = seq.len() as f64;
        SegmentedBlock {
            record: SegmentRecord {
                stable_uid: StableUid::new(uid),
                segment_label: uid.into(),
                tskit_left: 0.0,
                tskit_right: len,
                segment_class: class,
                knot_class,
                repeat_risk: 0.0,
                consensus_order: None,
                group_id: Some("chr1".into()),
                asm_coord_primary: format!("chr1:0-{}", seq.len()),
            },
            sequence: seq.as_bytes().to_vec(),
            unitig_ids: vec![0],
            bubbles: Vec::new(),
            supporting_colors: vec![0, 1],
            is_paralog_quarantined: false,
            quality: BlockQualityTerms {
                c_path: 1.0,
                c_anchor: 1.0,
                c_synteny: 1.0,
                i_graph: 0.5,
                r_complexity: 0.0,
                r_discordance: 0.0,
                composite_q: 3.0,
            },
        }
    }

    #[test]
    fn test_tight_dark_span_and_lcp_with_seg_ins_and_agp_export() {
        let b1 = make_block("uid_seg_1", "AAAAAAAAAA", SegmentClass::Colinear, None);
        let k1 = make_block(
            "uid_knot_1",
            "NNNNNNNNNN",
            SegmentClass::Knot,
            Some(KnotClass::LtrTe),
        );
        let b2 = make_block("uid_seg_2", "CCCCCCCCCC", SegmentClass::Colinear, None);
        let ins = make_block("uid_seg_ins", "GGGGGGGG", SegmentClass::Insertion, None);
        let b3 = make_block("uid_seg_3", "TTTTTTTTTT", SegmentClass::Colinear, None);
        let blocks = vec![b1, k1, b2, ins, b3];

        // 3 haplotypes:
        // - hap1: b1 -> [k1] -> b2 -> b3
        // - hap2: b1 -> [k1] -> b2 -> ins -> b3  (carries SEG_ins between b2 and b3!)
        // - hap3: b1 -> [k1] -> b2 -> b3
        let step = |uid: &str, len: u64, is_knot: bool, kc: Option<KnotClass>| Tier1BlockStep {
            stable_uid: StableUid::new(uid),
            orientation: 1,
            len_bp: len,
            is_knot,
            knot_class: kc,
        };
        let walks = vec![
            Tier1BlockWalk {
                haplotype_id: "ind1:H1".into(),
                individual_id: IndividualId::new("ind1"),
                contig: "chr1".into(),
                steps: vec![
                    step("uid_seg_1", 10, false, None),
                    step("uid_knot_1", 10, true, Some(KnotClass::LtrTe)),
                    step("uid_seg_2", 10, false, None),
                    step("uid_seg_3", 10, false, None),
                ],
            },
            Tier1BlockWalk {
                haplotype_id: "ind1:H2".into(),
                individual_id: IndividualId::new("ind1"),
                contig: "chr1".into(),
                steps: vec![
                    step("uid_seg_1", 10, false, None),
                    step("uid_knot_1", 10, true, Some(KnotClass::LtrTe)),
                    step("uid_seg_2", 10, false, None),
                    step("uid_seg_ins", 8, false, None),
                    step("uid_seg_3", 10, false, None),
                ],
            },
            Tier1BlockWalk {
                haplotype_id: "ind2:H1".into(),
                individual_id: IndividualId::new("ind2"),
                contig: "chr1".into(),
                steps: vec![
                    step("uid_seg_1", 10, false, None),
                    step("uid_knot_1", 10, true, Some(KnotClass::LtrTe)),
                    step("uid_seg_2", 10, false, None),
                    step("uid_seg_3", 10, false, None),
                ],
            },
        ];

        let cfg = MacroSyntenyConfig::default();
        let res = solve_linear_consensus_path(&blocks, &walks, &cfg);

        // Verify DARK_SPAN between b1 and b2, and TIGHT between b2 and b3
        let dark = res
            .adjacencies
            .iter()
            .find(|a| a.adjacency_class == AdjacencyClass::DarkSpan)
            .expect("DARK_SPAN adjacency");
        assert_eq!(dark.dark_span_len_bp, 10);
        assert_eq!(dark.dominant_knot_class, Some(KnotClass::LtrTe));
        assert!((dark.post_support - 1.0).abs() < 1e-6);

        let tight = res
            .adjacencies
            .iter()
            .find(|a| a.adjacency_class == AdjacencyClass::Tight)
            .expect("TIGHT adjacency");
        assert_eq!(tight.dark_span_len_bp, 0);
        assert_eq!(tight.dominant_knot_class, None);

        // Verify LCP ordering places uid_seg_1 -> uid_knot_1 -> uid_seg_2 -> uid_seg_ins -> uid_seg_3
        let chr1 = &res.consensus_contigs[0];
        assert_eq!(chr1.name, "chr1");
        let uids: Vec<&str> = chr1.ordered_uids.iter().map(|u| u.as_str()).collect();
        assert_eq!(
            uids,
            vec![
                "uid_seg_1",
                "uid_knot_1",
                "uid_seg_2",
                "uid_seg_ins",
                "uid_seg_3"
            ]
        );
        assert_eq!(chr1.sequence, "AAAAAAAAAANNNNNNNNNNCCCCCCCCCCGGGGGGGGTTTTTTTTTT");

        // Export via arrg_store and verify files exist and AGP/BED/Parquet match
        let dir = tempdir().unwrap();
        export_consensus_outputs(dir.path(), &res).unwrap();
        assert!(dir.path().join("consensus.fa.gz").exists());
        assert!(dir.path().join("consensus.fa.gz.fai").exists());
        assert!(dir.path().join("consensus.agp").exists());
        assert!(dir.path().join("consensus_segments.bed").exists());

        let agp = std::fs::read_to_string(dir.path().join("consensus.agp")).unwrap();
        assert!(agp.contains("\tN\t10\trepeat\tno\tna"));
        assert!(agp.contains("\tW\tuid_seg_ins\t1\t8\t+"));

        let adj_pq = dir.path().join("adjacencies.parquet");
        arrg_store::parquet_io::write_adjacencies(&adj_pq, &res.adjacencies).unwrap();
        let read_back = read_adjacencies(&adj_pq).unwrap();
        assert_eq!(read_back.len(), res.adjacencies.len());
    }

    #[test]
    fn test_lcp_breaks_feedback_cycle_deterministically() {
        let b1 = make_block("uid_seg_a", "AAAAAAAAAA", SegmentClass::Colinear, None);
        let b2 = make_block("uid_seg_b", "CCCCCCCCCC", SegmentClass::Colinear, None);
        let b3 = make_block("uid_seg_c", "TTTTTTTTTT", SegmentClass::Colinear, None);
        let blocks = vec![b1, b2, b3];

        // 2 haplotypes support a -> b -> c, 1 rare rearranged haplotype supports c -> a
        let step = |uid: &str| Tier1BlockStep {
            stable_uid: StableUid::new(uid),
            orientation: 1,
            len_bp: 10,
            is_knot: false,
            knot_class: None,
        };
        let walks = vec![
            Tier1BlockWalk {
                haplotype_id: "h1".into(),
                individual_id: IndividualId::new("i1"),
                contig: "chr1".into(),
                steps: vec![step("uid_seg_a"), step("uid_seg_b"), step("uid_seg_c")],
            },
            Tier1BlockWalk {
                haplotype_id: "h2".into(),
                individual_id: IndividualId::new("i2"),
                contig: "chr1".into(),
                steps: vec![step("uid_seg_a"), step("uid_seg_b"), step("uid_seg_c")],
            },
            Tier1BlockWalk {
                haplotype_id: "h3".into(),
                individual_id: IndividualId::new("i3"),
                contig: "chr1".into(),
                steps: vec![step("uid_seg_c"), step("uid_seg_a"), step("uid_seg_b")],
            },
        ];

        let res = solve_linear_consensus_path(&blocks, &walks, &MacroSyntenyConfig::default());
        assert_eq!(res.feedback_arcs_reversed, 1);
        let uids: Vec<&str> = res.consensus_contigs[0]
            .ordered_uids
            .iter()
            .map(|u| u.as_str())
            .collect();
        assert_eq!(uids, vec!["uid_seg_a", "uid_seg_b", "uid_seg_c"]);
    }
}
