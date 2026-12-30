use crate::pav_cnv::TreeTopology;
use anyhow::{ensure, Result};
use arrg_core::{
    logaddexp, logsumexp, AdjacencyClass, AdjacencyRecord, Extremity, KnotClass,
    RearrangementRecord, RearrangementType, SegmentRecord, SegmentStateRecord, StableUid,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// Canonical undirected oriented extremity pair `(seg_a:ext_a) -- (seg_b:ext_b)`.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ExtremityPairKey {
    pub seg_a: StableUid,
    pub ext_a: Extremity,
    pub seg_b: StableUid,
    pub ext_b: Extremity,
}

impl PartialOrd for ExtremityPairKey {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for ExtremityPairKey {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        (
            self.seg_a.as_str(),
            self.ext_a.as_str(),
            self.seg_b.as_str(),
            self.ext_b.as_str(),
        )
            .cmp(&(
                other.seg_a.as_str(),
                other.ext_a.as_str(),
                other.seg_b.as_str(),
                other.ext_b.as_str(),
            ))
    }
}

impl ExtremityPairKey {
    pub fn canonical(
        seg_a: StableUid,
        ext_a: Extremity,
        seg_b: StableUid,
        ext_b: Extremity,
    ) -> Self {
        let left = (seg_a.as_str(), ext_a.as_str());
        let right = (seg_b.as_str(), ext_b.as_str());
        if left <= right {
            Self {
                seg_a,
                ext_a,
                seg_b,
                ext_b,
            }
        } else {
            Self {
                seg_a: seg_b,
                ext_a: ext_b,
                seg_b: seg_a,
                ext_b: ext_a,
            }
        }
    }

    pub fn is_same_extremity_inversion_signature(&self) -> bool {
        self.seg_a != self.seg_b && self.ext_a == self.ext_b
    }

    pub fn is_self_tandem(&self) -> bool {
        self.seg_a == self.seg_b
    }
}

/// Optional explicit soft adjacency GL observation per haplotype.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdjacencyTipObservation {
    pub pair: ExtremityPairKey,
    pub haplotype_id: String,
    pub ll_absent: f64,
    pub ll_present: f64,
    pub dark_span_len_bp: u64,
    pub dominant_knot_class: Option<KnotClass>,
}

/// Configuration for DeCoSTAR-inspired extremity DP and event-age posterior estimation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdjacencyDpConfig {
    /// DeCoSTAR parsimony/Boltzmann gain rate per generation.
    pub gain_rate: f64,
    /// DeCoSTAR parsimony/Boltzmann loss rate per generation.
    pub loss_rate: f64,
    /// Boltzmann inverse temperature `beta` for reconciling parsimony cost into probabilities.
    pub boltzmann_beta: f64,
    /// Minimum posterior transition probability to place an extremity gain/loss on a branch.
    pub branch_event_threshold: f64,
    /// Minimum adjacency posterior support to emit an `AdjacencyRecord`.
    pub min_adjacency_support: f64,
    /// Hazard rate `lambda_E` for the branch event-age prior `exp(-lambda_E * t)`.
    pub event_age_rate: f64,
    /// Number of quadrature grid points on `[t_lo, t_hi]` for `P(t_E | T_c, D_c)`.
    pub age_grid_points: usize,
}

impl Default for AdjacencyDpConfig {
    fn default() -> Self {
        Self {
            gain_rate: 1e-3,
            loss_rate: 1e-3,
            boltzmann_beta: 1.0,
            branch_event_threshold: 0.35,
            min_adjacency_support: 0.05,
            event_age_rate: 1e-4,
            age_grid_points: 256,
        }
    }
}

/// Input for reconciling oriented segment extremities in one breakpoint cluster.
#[derive(Debug, Clone)]
pub struct BreakpointClusterInput {
    pub bp_cluster_id: String,
    pub tskit_left: f64,
    pub tskit_right: f64,
    /// Flanking local trees across the breakpoint cluster (at least one).
    pub flanking_trees: Vec<TreeTopology>,
    pub segments: Vec<SegmentRecord>,
    /// Per-haplotype segment states used to derive observed oriented adjacencies on contigs.
    pub segment_states: Vec<SegmentStateRecord>,
    /// Optional explicit soft adjacency GL observations (augments/overrides contig-derived adjacencies).
    pub explicit_observations: Vec<AdjacencyTipObservation>,
    /// Optional outgroup extremity pairs for polarizing ancestral vs derived adjacencies.
    pub outgroup_adjacencies: Option<HashSet<ExtremityPairKey>>,
    /// Exact sample tip ages `a_u` in generations keyed by `haplotype_id`.
    pub tip_ages_gen: HashMap<String, f64>,
    /// Optional flanking mutation counts `(m_below, m_above)` per `(parent_node, child_node)`.
    pub branch_mut_counts: HashMap<(usize, usize), (f64, f64)>,
}

/// Evaluated event-age posterior density `P(t_E | T_c, D_c)` truncated by `herbarium_min_age_bound`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EventAgePosterior {
    pub event_id: String,
    pub branch_parent_node: i32,
    pub branch_child_node: i32,
    pub herbarium_min_age_bound: f64,
    pub t_map_gen: f64,
    pub t_ci_low: f64,
    pub t_ci_high: f64,
    pub grid_times: Vec<f64>,
    pub grid_densities: Vec<f64>,
}

/// Full output of breakpoint-cluster extremity DP and rearrangement placement.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdjacencyReconcileResult {
    pub adjacencies: Vec<AdjacencyRecord>,
    pub rearrangements: Vec<RearrangementRecord>,
    pub event_age_posteriors: Vec<EventAgePosterior>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AdjTransitionKind {
    Gain,
    Loss,
}

#[derive(Debug, Clone)]
struct BranchAdjTransition {
    pair: ExtremityPairKey,
    kind: AdjTransitionKind,
    prob: f64,
    is_derived_polarized: Option<bool>,
}

/// Runs DeCoSTAR-inspired tree-reconciled dynamic programming over oriented segment extremities
/// across flanking trees in `cluster`, placing classified `RearrangementRecord`s and computing
/// herbarium-truncated event-age posteriors.
pub fn reconcile_breakpoint_cluster(
    cluster: &BreakpointClusterInput,
    config: &AdjacencyDpConfig,
) -> Result<AdjacencyReconcileResult> {
    ensure!(
        !cluster.flanking_trees.is_empty(),
        "breakpoint cluster '{}' requires at least one flanking tree",
        cluster.bp_cluster_id
    );
    ensure!(
        cluster.tskit_left.is_finite()
            && cluster.tskit_right.is_finite()
            && cluster.tskit_left < cluster.tskit_right,
        "invalid breakpoint cluster interval [{}, {})",
        cluster.tskit_left,
        cluster.tskit_right
    );

    let seg_by_uid: HashMap<&str, &SegmentRecord> = cluster
        .segments
        .iter()
        .map(|s| (s.stable_uid.as_str(), s))
        .collect();

    // 1. Collect per-haplotype oriented extremity pairs from SegmentStateRecords + explicit observations
    let mut tip_lls: BTreeMap<ExtremityPairKey, HashMap<String, (f64, f64)>> = BTreeMap::new();
    let mut pair_dark_span: HashMap<ExtremityPairKey, (u64, Option<KnotClass>)> = HashMap::new();
    let mut all_haps: BTreeSet<String> = BTreeSet::new();

    // Group segment_states by (haplotype_id, contig) and sort by order_rank
    let mut by_hap_contig: BTreeMap<(&str, &str), Vec<&SegmentStateRecord>> = BTreeMap::new();
    let mut z_by_hap_seg: HashMap<(&str, &str), (u8, u16)> = HashMap::new();
    for st in &cluster.segment_states {
        all_haps.insert(st.haplotype_id.clone());
        z_by_hap_seg.insert(
            (st.haplotype_id.as_str(), st.stable_uid.as_str()),
            (st.z_present, st.copy_number),
        );
        if st.z_present > 0 && st.orientation != 0 {
            by_hap_contig
                .entry((st.haplotype_id.as_str(), st.contig.as_str()))
                .or_default()
                .push(st);
        }
    }

    let mut observed_pairs_by_hap: HashMap<String, HashSet<ExtremityPairKey>> = HashMap::new();
    for ((hap, _contig), mut segs) in by_hap_contig {
        segs.sort_by_key(|s| (s.order_rank, s.copy_index));
        for w in segs.windows(2) {
            let left = w[0];
            let right = w[1];
            let ext_a = if left.orientation > 0 {
                Extremity::Tail
            } else {
                Extremity::Head
            };
            let ext_b = if right.orientation > 0 {
                Extremity::Head
            } else {
                Extremity::Tail
            };
            let key = ExtremityPairKey::canonical(
                left.stable_uid.clone(),
                ext_a,
                right.stable_uid.clone(),
                ext_b,
            );
            observed_pairs_by_hap
                .entry(hap.to_string())
                .or_default()
                .insert(key.clone());
            tip_lls.entry(key.clone()).or_default();
            // Estimate intervening dark-span length if segments are separated in consensus order
            let knot_class = seg_by_uid
                .get(left.stable_uid.as_str())
                .and_then(|s| s.knot_class)
                .or_else(|| seg_by_uid.get(right.stable_uid.as_str()).and_then(|s| s.knot_class));
            let gap_bp = estimate_gap_bp(
                seg_by_uid.get(left.stable_uid.as_str()).copied(),
                seg_by_uid.get(right.stable_uid.as_str()).copied(),
            );
            pair_dark_span.entry(key).or_insert((gap_bp, knot_class));
        }
    }

    // Populate binary GLs from observed contig adjacencies
    for (pair, map) in &mut tip_lls {
        for hap in &all_haps {
            let has_pair = observed_pairs_by_hap
                .get(hap)
                .map(|s| s.contains(pair))
                .unwrap_or(false);
            let (ll0, ll1) = if has_pair {
                (-6.0, -0.0025)
            } else {
                (-0.0025, -6.0)
            };
            map.insert(hap.clone(), (ll0, ll1));
        }
    }

    // Apply explicit soft observations (overriding/augmenting)
    for obs in &cluster.explicit_observations {
        all_haps.insert(obs.haplotype_id.clone());
        let entry = tip_lls.entry(obs.pair.clone()).or_default();
        entry.insert(obs.haplotype_id.clone(), (obs.ll_absent, obs.ll_present));
        pair_dark_span
            .entry(obs.pair.clone())
            .or_insert((obs.dark_span_len_bp, obs.dominant_knot_class));
    }

    // 2. Run DeCoSTAR-inspired DP per candidate extremity pair across flanking trees
    let primary_tree = &cluster.flanking_trees[0];
    let mut adjacencies = Vec::new();
    let mut branch_transitions: HashMap<(usize, usize), Vec<BranchAdjTransition>> = HashMap::new();

    for (idx, (pair, hap_obs)) in tip_lls.iter().enumerate() {
        let outgroup_present = cluster
            .outgroup_adjacencies
            .as_ref()
            .map(|og| og.contains(pair));

        let mut sum_post_support = 0.0;
        let mut branch_probs_accum: HashMap<(usize, usize), (f64, f64)> = HashMap::new();
        let n_flanks = cluster.flanking_trees.len() as f64;

        for tree in &cluster.flanking_trees {
            let dp = run_decostar_two_state_dp(tree, hap_obs, outgroup_present, config);
            sum_post_support += dp.clade_support;
            for ((p, c), (pg, pl)) in dp.branch_probs {
                let ent = branch_probs_accum.entry((p, c)).or_insert((0.0, 0.0));
                ent.0 += pg / n_flanks;
                ent.1 += pl / n_flanks;
            }
        }
        let post_support = (sum_post_support / n_flanks).clamp(0.0, 1.0);

        // Determine if any branch transition exceeds threshold
        let mut best_gain: Option<(usize, usize, f64)> = None;
        let mut best_loss: Option<(usize, usize, f64)> = None;
        for (&(p, c), &(pg, pl)) in &branch_probs_accum {
            if pg >= config.branch_event_threshold
                && best_gain.map_or(true, |(_, _, bg)| pg > bg)
            {
                best_gain = Some((p, c, pg));
            }
            if pl >= config.branch_event_threshold
                && best_loss.map_or(true, |(_, _, bl)| pl > bl)
            {
                best_loss = Some((p, c, pl));
            }
        }

        let is_derived_polarized = outgroup_present.map(|og_has| !og_has);
        if let Some((p, c, pg)) = best_gain {
            branch_transitions
                .entry((p, c))
                .or_default()
                .push(BranchAdjTransition {
                    pair: pair.clone(),
                    kind: AdjTransitionKind::Gain,
                    prob: pg,
                    is_derived_polarized,
                });
        }
        if let Some((p, c, pl)) = best_loss {
            branch_transitions
                .entry((p, c))
                .or_default()
                .push(BranchAdjTransition {
                    pair: pair.clone(),
                    kind: AdjTransitionKind::Loss,
                    prob: pl,
                    is_derived_polarized: outgroup_present,
                });
        }

        if post_support >= config.min_adjacency_support {
            let (dark_len, dom_knot) = pair_dark_span
                .get(pair)
                .cloned()
                .unwrap_or((0, None));
            let adj_class = if dark_len > 0 || dom_knot.is_some() {
                AdjacencyClass::DarkSpan
            } else {
                AdjacencyClass::Tight
            };
            let karyotype_class = if pair.is_same_extremity_inversion_signature() {
                "Inv".to_string()
            } else if pair.is_self_tandem() {
                "Dup".to_string()
            } else {
                "Std".to_string()
            };
            adjacencies.push(AdjacencyRecord {
                adj_id: format!("adj_{}_{}", cluster.bp_cluster_id, idx),
                seg_a: pair.seg_a.clone(),
                ext_a: pair.ext_a,
                seg_b: pair.seg_b.clone(),
                ext_b: pair.ext_b,
                adjacency_class: adj_class,
                dark_span_len_bp: dark_len,
                dominant_knot_class: dom_knot,
                bp_cluster_id: cluster.bp_cluster_id.clone(),
                karyotype_class,
                post_support,
                is_derived_polarized,
            });
        }
    }

    // 3. Classify branch-placed extremity gain/loss signatures into RearrangementRecords + event-age posteriors
    let mut rearrangements = Vec::new();
    let mut event_age_posteriors = Vec::new();
    let mut ev_idx = 0usize;

    let mut sorted_branches: Vec<(usize, usize)> = branch_transitions.keys().copied().collect();
    sorted_branches.sort_unstable();

    for (p, c) in sorted_branches {
        let trans = &branch_transitions[&(p, c)];
        let event_type = classify_branch_rearrangement(trans, &seg_by_uid, primary_tree, &z_by_hap_seg, p, c);
        let post_support = (trans.iter().map(|t| t.prob).sum::<f64>() / trans.len() as f64).clamp(0.0, 1.0);
        let is_derived_polarized = trans.iter().find_map(|t| t.is_derived_polarized);

        // Compute carrier herbarium minimum age bound `max_{u in carriers} a_u`
        let carriers = collect_descendant_haplotypes(primary_tree, c);
        let herbarium_min_age_bound = carriers
            .iter()
            .filter_map(|h| cluster.tip_ages_gen.get(h).copied())
            .fold(0.0_f64, f64::max);

        let t_child = primary_tree.node_times.get(c).copied().unwrap_or(0.0);
        let t_parent = primary_tree
            .node_times
            .get(p)
            .copied()
            .unwrap_or(t_child + 1.0);
        let (m_below, m_above) = cluster
            .branch_mut_counts
            .get(&(p, c))
            .copied()
            .unwrap_or((0.0, 0.0));

        let event_id = format!("evt_{}_{}", cluster.bp_cluster_id, ev_idx);
        ev_idx += 1;

        let age_post = compute_truncated_event_age_posterior(
            &event_id,
            p,
            c,
            t_child,
            t_parent,
            herbarium_min_age_bound,
            m_below,
            m_above,
            config,
        );

        let note = format!(
            "{} gains, {} losses on branch ({}->{})",
            trans
                .iter()
                .filter(|t| t.kind == AdjTransitionKind::Gain)
                .count(),
            trans
                .iter()
                .filter(|t| t.kind == AdjTransitionKind::Loss)
                .count(),
            p,
            c
        );

        rearrangements.push(RearrangementRecord {
            event_id: event_id.clone(),
            event_type,
            bp_cluster_id: cluster.bp_cluster_id.clone(),
            tskit_left: cluster.tskit_left,
            tskit_right: cluster.tskit_right,
            branch_child_node: c as i32,
            branch_parent_node: p as i32,
            t_map_gen: age_post.t_map_gen,
            t_ci_low: age_post.t_ci_low,
            t_ci_high: age_post.t_ci_high,
            herbarium_min_age_bound: age_post.herbarium_min_age_bound,
            post_support,
            is_derived_polarized,
            notes: note,
        });
        event_age_posteriors.push(age_post);
    }

    Ok(AdjacencyReconcileResult {
        adjacencies,
        rearrangements,
        event_age_posteriors,
    })
}

struct TwoStateDpOut {
    clade_support: f64,
    branch_probs: HashMap<(usize, usize), (f64, f64)>,
}

fn run_decostar_two_state_dp(
    tree: &TreeTopology,
    hap_obs: &HashMap<String, (f64, f64)>,
    outgroup_present: Option<bool>,
    config: &AdjacencyDpConfig,
) -> TwoStateDpOut {
    let n_nodes = tree.node_times.len();
    let post = tree.post_order_from(tree.root);
    let pre = tree.pre_order_from(tree.root);
    let beta = config.boltzmann_beta.max(1e-6);

    let mut u_log = vec![[0.0_f64; 2]; n_nodes];
    let mut child_msg = vec![[0.0_f64; 2]; n_nodes];
    let mut edge_trans = vec![[[0.0_f64; 2]; 2]; n_nodes];

    for &c in &pre {
        if let Some(p) = tree.parent[c] {
            let dt = (tree.node_times[p] - tree.node_times[c]).max(1e-4);
            let p_gain = (1.0 - (-config.gain_rate * dt).exp()).clamp(1e-12, 1.0 - 1e-12);
            let p_loss = (1.0 - (-config.loss_rate * dt).exp()).clamp(1e-12, 1.0 - 1e-12);
            edge_trans[c] = [
                [(1.0 - p_gain).ln() * beta, p_gain.ln() * beta],
                [p_loss.ln() * beta, (1.0 - p_loss).ln() * beta],
            ];
        }
    }

    for &u in &post {
        if tree.children[u].is_empty() {
            if let Some(Some(hap)) = tree.sample_haplotype_ids.get(u) {
                if let Some(&(ll0, ll1)) = hap_obs.get(hap) {
                    u_log[u] = [ll0 * beta, ll1 * beta];
                }
            }
        } else {
            let mut acc = [0.0, 0.0];
            for &c in &tree.children[u] {
                let tr = edge_trans[c];
                for sp in 0..2 {
                    let m = logaddexp(tr[sp][0] + u_log[c][0], tr[sp][1] + u_log[c][1]);
                    child_msg[c][sp] = m;
                    acc[sp] += m;
                }
            }
            u_log[u] = acc;
        }
    }

    let root_prior = match outgroup_present {
        Some(true) => [0.02_f64.ln(), 0.98_f64.ln()],
        Some(false) => [0.98_f64.ln(), 0.02_f64.ln()],
        None => [0.5_f64.ln(), 0.5_f64.ln()],
    };

    let mut r_log = vec![[f64::NEG_INFINITY; 2]; n_nodes];
    r_log[tree.root] = root_prior;

    for &u in &pre {
        for &c in &tree.children[u] {
            let mut msg_excl = [0.0, 0.0];
            for sp in 0..2 {
                msg_excl[sp] = r_log[u][sp] + u_log[u][sp] - child_msg[c][sp];
            }
            let tr = edge_trans[c];
            for sc in 0..2 {
                r_log[c][sc] = logaddexp(msg_excl[0] + tr[0][sc], msg_excl[1] + tr[1][sc]);
            }
        }
    }

    // Posterior support that adjacency is present at >= 1 carrier tip or internal clade
    let mut max_p1 = 0.0_f64;
    let mut sum_tip_p1 = 0.0_f64;
    let mut n_present_tips = 0usize;
    for u in 0..n_nodes {
        let j0 = r_log[u][0] + u_log[u][0];
        let j1 = r_log[u][1] + u_log[u][1];
        let norm = logaddexp(j0, j1);
        let p1 = if norm.is_finite() {
            (j1 - norm).exp().clamp(0.0, 1.0)
        } else {
            0.0
        };
        if p1 > max_p1 {
            max_p1 = p1;
        }
        if tree.children[u].is_empty() && p1 >= 0.5 {
            sum_tip_p1 += p1;
            n_present_tips += 1;
        }
    }
    let clade_support = if n_present_tips > 0 {
        (sum_tip_p1 / n_present_tips as f64).max(max_p1)
    } else {
        max_p1
    };

    let mut branch_probs = HashMap::new();
    for &c in &pre {
        let Some(p) = tree.parent[c] else {
            continue;
        };
        let tr = edge_trans[c];
        let mut joint = [0.0; 4];
        for sp in 0..2 {
            let msg_excl = r_log[p][sp] + u_log[p][sp] - child_msg[c][sp];
            for sc in 0..2 {
                joint[sp * 2 + sc] = msg_excl + tr[sp][sc] + u_log[c][sc];
            }
        }
        let norm = logsumexp(&joint);
        if norm.is_finite() {
            let p_gain = (joint[0 * 2 + 1] - norm).exp().clamp(0.0, 1.0);
            let p_loss = (joint[1 * 2 + 0] - norm).exp().clamp(0.0, 1.0);
            branch_probs.insert((p, c), (p_gain, p_loss));
        }
    }

    TwoStateDpOut {
        clade_support,
        branch_probs,
    }
}

fn classify_branch_rearrangement(
    trans: &[BranchAdjTransition],
    seg_by_uid: &HashMap<&str, &SegmentRecord>,
    tree: &TreeTopology,
    z_by_hap_seg: &HashMap<(&str, &str), (u8, u16)>,
    _parent: usize,
    child: usize,
) -> RearrangementType {
    let has_same_ext_inv = trans
        .iter()
        .any(|t| t.pair.is_same_extremity_inversion_signature());
    if has_same_ext_inv {
        return RearrangementType::Inversion;
    }

    let has_self_tandem = trans.iter().any(|t| t.pair.is_self_tandem());
    if has_self_tandem {
        return RearrangementType::Duplication;
    }

    // Check inter-group / large consensus rank jump translocation
    for t in trans {
        if let (Some(sa), Some(sb)) = (
            seg_by_uid.get(t.pair.seg_a.as_str()),
            seg_by_uid.get(t.pair.seg_b.as_str()),
        ) {
            if sa.group_id.is_some() && sb.group_id.is_some() && sa.group_id != sb.group_id {
                return RearrangementType::Translocation;
            }
            if let (Some(ra), Some(rb)) = (sa.consensus_order, sb.consensus_order) {
                if ra.abs_diff(rb) > 3 && t.kind == AdjTransitionKind::Gain {
                    return RearrangementType::Translocation;
                }
            }
        }
    }

    // Compare copy number / presence between clade under `child` and outside `child`
    let child_haps = collect_descendant_haplotypes(tree, child);
    let mut segs_involved: BTreeSet<&str> = BTreeSet::new();
    for t in trans {
        segs_involved.insert(t.pair.seg_a.as_str());
        segs_involved.insert(t.pair.seg_b.as_str());
    }
    let mut child_has_dup = false;
    let mut child_gained_seg = false;
    let mut child_lost_seg = false;

    for seg in segs_involved {
        let mut max_c_in = 0u16;
        let mut any_z1_in = false;
        let mut any_z0_in = false;
        let mut any_z1_out = false;
        let mut any_z0_out = false;
        for (&(h, s), &(z, cn)) in z_by_hap_seg {
            if s != seg {
                continue;
            }
            if child_haps.iter().any(|ch| ch == h) {
                max_c_in = max_c_in.max(cn);
                if z > 0 {
                    any_z1_in = true;
                } else {
                    any_z0_in = true;
                }
            } else if z > 0 {
                any_z1_out = true;
            } else {
                any_z0_out = true;
            }
        }
        if max_c_in > 1 {
            child_has_dup = true;
        }
        if any_z1_in && any_z0_out && !any_z1_out {
            child_gained_seg = true;
        }
        if any_z0_in && any_z1_out && !any_z1_in {
            child_lost_seg = true;
        }
    }

    if child_has_dup {
        return RearrangementType::Duplication;
    }
    if child_gained_seg {
        return RearrangementType::Insertion;
    }
    if child_lost_seg {
        return RearrangementType::Deletion;
    }

    // Fallback based on gain/loss count balance
    let n_gains = trans
        .iter()
        .filter(|t| t.kind == AdjTransitionKind::Gain)
        .count();
    let n_losses = trans
        .iter()
        .filter(|t| t.kind == AdjTransitionKind::Loss)
        .count();
    if n_gains >= 2 && n_losses >= 2 {
        RearrangementType::Inversion
    } else if n_gains > n_losses {
        RearrangementType::Insertion
    } else if n_losses > n_gains {
        RearrangementType::Deletion
    } else {
        RearrangementType::Translocation
    }
}

fn collect_descendant_haplotypes(tree: &TreeTopology, start: usize) -> Vec<String> {
    let mut haps = Vec::new();
    let mut stack = vec![start];
    while let Some(u) = stack.pop() {
        if tree.children[u].is_empty() {
            if let Some(Some(h)) = tree.sample_haplotype_ids.get(u) {
                haps.push(h.clone());
            }
        } else {
            for &c in &tree.children[u] {
                stack.push(c);
            }
        }
    }
    haps
}

fn estimate_gap_bp(a: Option<&SegmentRecord>, b: Option<&SegmentRecord>) -> u64 {
    match (a, b) {
        (Some(sa), Some(sb)) => {
            if sa.tskit_right <= sb.tskit_left {
                (sb.tskit_left - sa.tskit_right).round() as u64
            } else if sb.tskit_right <= sa.tskit_left {
                (sa.tskit_left - sb.tskit_right).round() as u64
            } else {
                0
            }
        }
        _ => 0,
    }
}

/// Evaluates the event-age posterior density `P(t_E | T_c, D_c)` on branch `(parent, child)`
/// truncated strictly below by `herbarium_min_age_bound = max_{u in carriers} a_u`.
pub fn compute_truncated_event_age_posterior(
    event_id: &str,
    branch_parent_node: usize,
    branch_child_node: usize,
    t_child: f64,
    t_parent: f64,
    herbarium_min_age_bound: f64,
    m_below: f64,
    m_above: f64,
    config: &AdjacencyDpConfig,
) -> EventAgePosterior {
    let bound = herbarium_min_age_bound.max(0.0);
    let t_lo = t_child.max(bound);
    let t_hi = t_parent.max(t_lo + 1e-4);
    let n_pts = config.age_grid_points.max(16);
    let span = t_hi - t_lo;
    let dt = span / (n_pts - 1) as f64;
    let eps = (span * 1e-4).max(1e-6);

    let mut grid_times = Vec::with_capacity(n_pts);
    let mut log_vals = Vec::with_capacity(n_pts);
    for i in 0..n_pts {
        let t = t_lo + i as f64 * dt;
        grid_times.push(t);
        let lp = m_below.max(0.0) * (t - t_lo + eps).ln()
            + m_above.max(0.0) * (t_hi - t + eps).ln()
            - config.event_age_rate.max(0.0) * (t - t_lo);
        log_vals.push(lp);
    }

    let max_lp = log_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut weights: Vec<f64> = log_vals.iter().map(|&lv| (lv - max_lp).exp()).collect();
    let area: f64 = weights
        .windows(2)
        .map(|w| 0.5 * (w[0] + w[1]) * dt)
        .sum::<f64>()
        .max(1e-15);
    for w in &mut weights {
        *w /= area;
    }

    let (map_idx, _) = weights
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap_or((0, &1.0));
    let t_map_gen = grid_times[map_idx].max(bound);

    // Compute trapezoidal CDF for 95% credible interval [2.5%, 97.5%]
    let mut cdf = vec![0.0; n_pts];
    for i in 1..n_pts {
        cdf[i] = cdf[i - 1] + 0.5 * (weights[i - 1] + weights[i]) * dt;
    }
    let total_cdf = cdf[n_pts - 1].max(1e-12);
    for v in &mut cdf {
        *v /= total_cdf;
    }

    let ci_low_raw = interp_quantile(&grid_times, &cdf, 0.025);
    let ci_high_raw = interp_quantile(&grid_times, &cdf, 0.975);
    let t_ci_low = ci_low_raw.max(bound).min(t_map_gen);
    let t_ci_high = ci_high_raw.max(t_map_gen);

    EventAgePosterior {
        event_id: event_id.to_string(),
        branch_parent_node: branch_parent_node as i32,
        branch_child_node: branch_child_node as i32,
        herbarium_min_age_bound: bound,
        t_map_gen,
        t_ci_low,
        t_ci_high,
        grid_times,
        grid_densities: weights,
    }
}

fn interp_quantile(times: &[f64], cdf: &[f64], q: f64) -> f64 {
    for i in 1..cdf.len() {
        if cdf[i] >= q {
            let denom = (cdf[i] - cdf[i - 1]).max(1e-12);
            let frac = ((q - cdf[i - 1]) / denom).clamp(0.0, 1.0);
            return times[i - 1] + frac * (times[i] - times[i - 1]);
        }
    }
    *times.last().unwrap_or(&0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::SegmentClass;

    fn make_cluster_tree() -> TreeTopology {
        // 4 tips: h0(0), h1_herb(1, age 60), h2(2), h3(3)
        // 4 = (0, 1) at t=110; 5 = (2, 3) at t=130; root 6 = (4, 5) at t=260
        TreeTopology {
            node_times: vec![0.0, 60.0, 0.0, 0.0, 110.0, 130.0, 260.0],
            node_is_sample: vec![true, true, true, true, false, false, false],
            sample_haplotype_ids: vec![
                Some("h0".to_string()),
                Some("h1_herb".to_string()),
                Some("h2".to_string()),
                Some("h3".to_string()),
                None,
                None,
                None,
            ],
            parent: vec![Some(4), Some(4), Some(5), Some(5), Some(6), Some(6), None],
            children: vec![
                vec![],
                vec![],
                vec![],
                vec![],
                vec![0, 1],
                vec![2, 3],
                vec![4, 5],
            ],
            root: 6,
        }
    }

    fn seg_rec(uid: &str, left: f64, right: f64, order: u32) -> SegmentRecord {
        SegmentRecord {
            stable_uid: StableUid::new(uid),
            segment_label: uid.to_string(),
            tskit_left: left,
            tskit_right: right,
            segment_class: SegmentClass::Colinear,
            knot_class: None,
            repeat_risk: 0.0,
            consensus_order: Some(order),
            group_id: Some("chr1".to_string()),
            asm_coord_primary: format!("chr1:{}-{}", left as u64, right as u64),
        }
    }

    fn state_rec(hap: &str, uid: &str, orient: i8, rank: i32) -> SegmentStateRecord {
        SegmentStateRecord {
            haplotype_id: hap.to_string(),
            individual_id: hap.into(),
            stable_uid: StableUid::new(uid),
            copy_number: 1,
            z_present: 1,
            orientation: orient,
            copy_index: 0,
            contig: "ctg0".to_string(),
            order_rank: rank,
            post_prob: 0.99,
        }
    }

    #[test]
    fn test_decostar_inversion_and_herbarium_age_truncation() {
        let tree = make_cluster_tree();
        let segs = vec![
            seg_rec("uid_L", 0.0, 1000.0, 0),
            seg_rec("uid_M", 1000.0, 2000.0, 1),
            seg_rec("uid_R", 2000.0, 3000.0, 2),
        ];

        // h0 and h1_herb carry inverted M (orientation = -1); h2 and h3 carry ancestral (+1)
        let states = vec![
            state_rec("h0", "uid_L", 1, 0),
            state_rec("h0", "uid_M", -1, 1),
            state_rec("h0", "uid_R", 1, 2),
            state_rec("h1_herb", "uid_L", 1, 0),
            state_rec("h1_herb", "uid_M", -1, 1),
            state_rec("h1_herb", "uid_R", 1, 2),
            state_rec("h2", "uid_L", 1, 0),
            state_rec("h2", "uid_M", 1, 1),
            state_rec("h2", "uid_R", 1, 2),
            state_rec("h3", "uid_L", 1, 0),
            state_rec("h3", "uid_M", 1, 1),
            state_rec("h3", "uid_R", 1, 2),
        ];

        let mut og = HashSet::new();
        og.insert(ExtremityPairKey::canonical(
            StableUid::new("uid_L"),
            Extremity::Tail,
            StableUid::new("uid_M"),
            Extremity::Head,
        ));
        og.insert(ExtremityPairKey::canonical(
            StableUid::new("uid_M"),
            Extremity::Tail,
            StableUid::new("uid_R"),
            Extremity::Head,
        ));

        let mut tip_ages = HashMap::new();
        tip_ages.insert("h0".to_string(), 0.0);
        tip_ages.insert("h1_herb".to_string(), 60.0);
        tip_ages.insert("h2".to_string(), 0.0);
        tip_ages.insert("h3".to_string(), 0.0);

        let mut branch_muts = HashMap::new();
        branch_muts.insert((6, 4), (2.0, 3.0));

        let input = BreakpointClusterInput {
            bp_cluster_id: "bp_inv_1".to_string(),
            tskit_left: 1000.0,
            tskit_right: 2000.0,
            flanking_trees: vec![tree],
            segments: segs,
            segment_states: states,
            explicit_observations: Vec::new(),
            outgroup_adjacencies: Some(og),
            tip_ages_gen: tip_ages,
            branch_mut_counts: branch_muts,
        };

        let cfg = AdjacencyDpConfig::default();
        let res = reconcile_breakpoint_cluster(&input, &cfg).unwrap();

        assert!(!res.adjacencies.is_empty());
        assert!(!res.rearrangements.is_empty());

        let inv = res
            .rearrangements
            .iter()
            .find(|r| r.branch_parent_node == 6 && r.branch_child_node == 4)
            .expect("expected rearrangement on branch 6->4");
        assert_eq!(inv.event_type, RearrangementType::Inversion);
        assert_eq!(inv.herbarium_min_age_bound, 60.0);
        assert!(inv.t_map_gen >= 110.0 && inv.t_map_gen <= 260.0);
        assert!(inv.t_ci_low >= inv.herbarium_min_age_bound);
        assert!(inv.t_ci_low <= inv.t_map_gen && inv.t_map_gen <= inv.t_ci_high);
        assert_eq!(inv.is_derived_polarized, Some(true));
    }

    #[test]
    fn test_herbarium_bound_strict_truncation() {
        let cfg = AdjacencyDpConfig::default();
        // Suppose child node time is 40.0, but carrier herbarium bound is 75.0
        let post = compute_truncated_event_age_posterior(
            "evt_trunc",
            5,
            2,
            40.0,
            150.0,
            75.0,
            1.0,
            2.0,
            &cfg,
        );
        assert_eq!(post.herbarium_min_age_bound, 75.0);
        assert!(post.t_ci_low >= 75.0);
        assert!(post.t_map_gen >= 75.0);
        assert!(post.t_ci_low <= post.t_map_gen && post.t_map_gen <= post.t_ci_high);
    }

    #[test]
    fn test_decostar_deletion_and_translocation_classification() {
        let tree = make_cluster_tree();
        let segs = vec![
            seg_rec("uid_L", 0.0, 1000.0, 0),
            seg_rec("uid_M", 1000.0, 2000.0, 1),
            seg_rec("uid_R", 2000.0, 3000.0, 2),
        ];

        // h0, h1_herb deleted uid_M (z=0) so L.Tail joins R.Head; h2, h3 retain L-M-R
        let mut states = vec![
            state_rec("h0", "uid_L", 1, 0),
            state_rec("h0", "uid_R", 1, 1),
            state_rec("h1_herb", "uid_L", 1, 0),
            state_rec("h1_herb", "uid_R", 1, 1),
            state_rec("h2", "uid_L", 1, 0),
            state_rec("h2", "uid_M", 1, 1),
            state_rec("h2", "uid_R", 1, 2),
            state_rec("h3", "uid_L", 1, 0),
            state_rec("h3", "uid_M", 1, 1),
            state_rec("h3", "uid_R", 1, 2),
        ];
        states.push(SegmentStateRecord {
            haplotype_id: "h0".to_string(),
            individual_id: "h0".into(),
            stable_uid: StableUid::new("uid_M"),
            copy_number: 0,
            z_present: 0,
            orientation: 0,
            copy_index: 0,
            contig: String::new(),
            order_rank: -1,
            post_prob: 0.99,
        });
        states.push(SegmentStateRecord {
            haplotype_id: "h1_herb".to_string(),
            individual_id: "h1_herb".into(),
            stable_uid: StableUid::new("uid_M"),
            copy_number: 0,
            z_present: 0,
            orientation: 0,
            copy_index: 0,
            contig: String::new(),
            order_rank: -1,
            post_prob: 0.99,
        });

        let mut tip_ages = HashMap::new();
        tip_ages.insert("h0".to_string(), 0.0);
        tip_ages.insert("h1_herb".to_string(), 60.0);
        tip_ages.insert("h2".to_string(), 0.0);
        tip_ages.insert("h3".to_string(), 0.0);

        let input = BreakpointClusterInput {
            bp_cluster_id: "bp_del_1".to_string(),
            tskit_left: 1000.0,
            tskit_right: 2000.0,
            flanking_trees: vec![tree],
            segments: segs,
            segment_states: states,
            explicit_observations: Vec::new(),
            outgroup_adjacencies: None,
            tip_ages_gen: tip_ages,
            branch_mut_counts: HashMap::new(),
        };

        let res = reconcile_breakpoint_cluster(&input, &AdjacencyDpConfig::default()).unwrap();
        let del = res
            .rearrangements
            .iter()
            .find(|r| r.branch_parent_node == 6 && r.branch_child_node == 4)
            .expect("expected deletion on branch 6->4");
        assert_eq!(del.event_type, RearrangementType::Deletion);
        assert_eq!(del.herbarium_min_age_bound, 60.0);
    }
}
