use anyhow::{ensure, Result};
use arrg_core::{
    log_beta_binomial_pmf, logsumexp, BlockTreeOutput, IndividualId, SegmentAncestryRecord,
    SegmentStateRecord, StableUid,
};
use arrg_store::{parse_node_haplotype_id, TskitTables, TSK_NODE_IS_SAMPLE};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

/// Local rooted tree representation for Felsenstein upward-downward pruning.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeTopology {
    pub node_times: Vec<f64>,
    pub node_is_sample: Vec<bool>,
    pub sample_haplotype_ids: Vec<Option<String>>,
    pub parent: Vec<Option<usize>>,
    pub children: Vec<Vec<usize>>,
    pub root: usize,
}

impl TreeTopology {
    /// Builds a `TreeTopology` from a `BlockTreeOutput` at genomic position `pos`.
    pub fn from_block_tree_at(
        tree: &BlockTreeOutput,
        active_haplotypes: &[String],
        pos: f64,
    ) -> Result<Self> {
        let n_nodes = tree.node_times.len();
        ensure!(n_nodes > 0, "BlockTreeOutput has zero nodes");
        ensure!(
            tree.node_is_sample.len() == n_nodes,
            "node_is_sample len mismatch"
        );

        let mut sample_haplotype_ids = vec![None; n_nodes];
        let mut s_idx = 0usize;
        for (i, &is_s) in tree.node_is_sample.iter().enumerate() {
            if is_s {
                if let Some(h) = active_haplotypes.get(s_idx) {
                    sample_haplotype_ids[i] = Some(h.clone());
                }
                s_idx += 1;
            }
        }

        let mut parent = vec![None; n_nodes];
        let mut children = vec![Vec::new(); n_nodes];
        let mut active_nodes = HashSet::new();
        for e in &tree.edges {
            if e.left <= pos && pos < e.right {
                if parent[e.child_local].is_none() {
                    parent[e.child_local] = Some(e.parent_local);
                    children[e.parent_local].push(e.child_local);
                    active_nodes.insert(e.parent_local);
                    active_nodes.insert(e.child_local);
                }
            }
        }
        // Fallback: if no edges overlapped exact `pos` (e.g. pos == right), match nearest
        if active_nodes.is_empty() && !tree.edges.is_empty() {
            let mut seen = HashSet::new();
            for e in &tree.edges {
                if seen.insert((e.parent_local, e.child_local)) && parent[e.child_local].is_none() {
                    parent[e.child_local] = Some(e.parent_local);
                    children[e.parent_local].push(e.child_local);
                    active_nodes.insert(e.parent_local);
                    active_nodes.insert(e.child_local);
                }
            }
        }

        let root = active_nodes
            .iter()
            .copied()
            .filter(|&u| parent[u].is_none())
            .max_by(|&a, &b| tree.node_times[a].total_cmp(&tree.node_times[b]))
            .unwrap_or_else(|| {
                tree.node_times
                    .iter()
                    .enumerate()
                    .max_by(|a, b| a.1.total_cmp(b.1))
                    .map(|(i, _)| i)
                    .unwrap_or(0)
            });

        Ok(Self {
            node_times: tree.node_times.clone(),
            node_is_sample: tree.node_is_sample.clone(),
            sample_haplotype_ids,
            parent,
            children,
            root,
        })
    }

    /// Extracts the marginal `TreeTopology` from `TskitTables` at genomic position `pos`.
    pub fn from_tskit_tables_at(tables: &TskitTables, pos: f64) -> Result<Self> {
        let nodes = tables.nodes();
        let n_nodes = nodes.len();
        ensure!(n_nodes > 0, "TskitTables has zero nodes");

        let mut node_times = Vec::with_capacity(n_nodes);
        let mut node_is_sample = Vec::with_capacity(n_nodes);
        let mut sample_haplotype_ids = Vec::with_capacity(n_nodes);
        for n in &nodes {
            node_times.push(n.time);
            let is_s = (n.flags & TSK_NODE_IS_SAMPLE) != 0;
            node_is_sample.push(is_s);
            sample_haplotype_ids.push(if is_s {
                parse_node_haplotype_id(&n.metadata)
            } else {
                None
            });
        }

        let mut parent = vec![None; n_nodes];
        let mut children = vec![Vec::new(); n_nodes];
        let mut active_nodes = HashSet::new();

        for e in tables.edges() {
            if e.left <= pos && pos < e.right {
                let p = e.parent as usize;
                let c = e.child as usize;
                if p < n_nodes && c < n_nodes && parent[c].is_none() {
                    parent[c] = Some(p);
                    children[p].push(c);
                    active_nodes.insert(p);
                    active_nodes.insert(c);
                }
            }
        }

        let root = active_nodes
            .iter()
            .copied()
            .filter(|&u| parent[u].is_none())
            .max_by(|&a, &b| node_times[a].total_cmp(&node_times[b]))
            .unwrap_or(0);

        Ok(Self {
            node_times,
            node_is_sample,
            sample_haplotype_ids,
            parent,
            children,
            root,
        })
    }

    pub fn post_order_from(&self, start: usize) -> Vec<usize> {
        let mut out = Vec::new();
        fn dfs(u: usize, children: &[Vec<usize>], out: &mut Vec<usize>) {
            for &c in &children[u] {
                dfs(c, children, out);
            }
            out.push(u);
        }
        dfs(start, &self.children, &mut out);
        out
    }

    pub fn pre_order_from(&self, start: usize) -> Vec<usize> {
        let mut out = Vec::new();
        fn dfs(u: usize, children: &[Vec<usize>], out: &mut Vec<usize>) {
            out.push(u);
            for &c in &children[u] {
                dfs(c, children, out);
            }
        }
        dfs(start, &self.children, &mut out);
        out
    }
}

/// Tip observation integrating sequencing depth and junction-split read GLs across copy numbers `0..=C_max`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TipCopyObservation {
    pub haplotype_id: String,
    pub individual_id: IndividualId,
    pub contig: String,
    pub order_rank: i32,
    pub orientation: i8,
    /// Log-likelihood `ln P(D_h | C_h = c)` for `c in 0..=c_max`.
    pub copy_log_likelihoods: Vec<f64>,
}

/// Computes tip copy-number log-likelihoods `ln P(D_h | C_h = c)` for `c = 0..=c_max`
/// from observed read depth, expected haploid depth, overdispersion `phi`, and junction evidence.
pub fn compute_depth_junction_gls(
    observed_reads: u64,
    total_background_reads: u64,
    expected_haploid_frac: f64,
    overdispersion_phi: f64,
    junction_present_ll: f64,
    junction_absent_ll: f64,
    c_max: u16,
) -> Vec<f64> {
    let phi = overdispersion_phi.max(1e-4);
    let conc = 1.0 / phi;
    let mut lls = Vec::with_capacity(c_max as usize + 1);
    for c in 0..=c_max {
        let p_mean = if c == 0 {
            1e-4
        } else {
            (c as f64 * expected_haploid_frac).clamp(1e-4, 0.999)
        };
        let alpha = p_mean * conc;
        let beta = (1.0 - p_mean) * conc;
        let depth_ll = log_beta_binomial_pmf(
            observed_reads.min(total_background_reads),
            total_background_reads.max(observed_reads),
            alpha,
            beta,
        );
        let junc_ll = if c == 0 {
            junction_absent_ll
        } else {
            junction_present_ll
        };
        lls.push(depth_ll + junc_ll);
    }
    lls
}

/// Parameters for Dollo single-origin gain + independent loss pruning.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DolloParams {
    /// Per-generation loss rate `delta > 0`.
    pub loss_rate: f64,
    /// Per-generation single-origin gain rate `gamma > 0`.
    pub gain_rate: f64,
    /// Outgroup structural polarity prior `[P(Z_root = 0), P(Z_root = 1)]`.
    pub outgroup_root_prior: [f64; 2],
    /// Minimum posterior transition probability to emit a `SegmentAncestryRecord`.
    pub transition_prob_threshold: f64,
}

impl Default for DolloParams {
    fn default() -> Self {
        Self {
            loss_rate: 1e-3,
            gain_rate: 1e-4,
            outgroup_root_prior: [0.5, 0.5],
            transition_prob_threshold: 0.25,
        }
    }
}

/// Parameters for reversible continuous-time birth-death pruning over `C in {0..=c_max}`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BirthDeathParams {
    pub c_max: u16,
    /// Duplication rate per copy `lambda`.
    pub birth_rate: f64,
    /// Contraction/loss rate per copy `mu`.
    pub death_rate: f64,
    /// De novo / reversible gain rate `0 -> 1`.
    pub base_gain_rate: f64,
    /// Optional explicit root state prior over `0..=c_max` (defaults to stationary distribution).
    pub outgroup_root_prior: Option<Vec<f64>>,
    /// Minimum posterior transition probability to emit a `SegmentAncestryRecord`.
    pub transition_prob_threshold: f64,
}

impl Default for BirthDeathParams {
    fn default() -> Self {
        Self {
            c_max: 4,
            birth_rate: 5e-4,
            death_rate: 1e-3,
            base_gain_rate: 1e-4,
            outgroup_root_prior: None,
            transition_prob_threshold: 0.25,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum PavCnvModel {
    Dollo(DolloParams),
    BirthDeath(BirthDeathParams),
}

/// Result of Felsenstein upward-downward PAV/CNV pruning on local tree `T_s`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PavCnvResult {
    pub stable_uid: StableUid,
    pub segment_states: Vec<SegmentStateRecord>,
    pub ancestry_records: Vec<SegmentAncestryRecord>,
    /// Per-node posterior probabilities (`[P(Z=0), P(Z=1)]` for Dollo; `[P(C=0)..P(C=c_max)]` for BirthDeath).
    pub node_state_posteriors: Vec<Vec<f64>>,
    pub log_marginal_likelihood: f64,
}

/// Runs exact Felsenstein upward-downward pruning on local tree `tree` for segment `stable_uid`.
pub fn prune_pav_cnv_on_tree(
    stable_uid: &StableUid,
    tree: &TreeTopology,
    observations: &[TipCopyObservation],
    model: &PavCnvModel,
) -> Result<PavCnvResult> {
    match model {
        PavCnvModel::Dollo(params) => prune_dollo(stable_uid, tree, observations, params),
        PavCnvModel::BirthDeath(params) => prune_birth_death(stable_uid, tree, observations, params),
    }
}

fn match_tip_observations<'a>(
    tree: &TreeTopology,
    observations: &'a [TipCopyObservation],
) -> HashMap<usize, &'a TipCopyObservation> {
    let by_hap: HashMap<&str, &TipCopyObservation> = observations
        .iter()
        .map(|o| (o.haplotype_id.as_str(), o))
        .collect();
    let mut map = HashMap::new();
    for (u, hap_opt) in tree.sample_haplotype_ids.iter().enumerate() {
        if let Some(hap) = hap_opt {
            if let Some(&obs) = by_hap.get(hap.as_str()) {
                map.insert(u, obs);
            }
        }
    }
    map
}

/// Exact O(V) single-origin Dollo upward-downward pruning with outgroup structural polarity prior.
fn prune_dollo(
    stable_uid: &StableUid,
    tree: &TreeTopology,
    observations: &[TipCopyObservation],
    params: &DolloParams,
) -> Result<PavCnvResult> {
    let n_nodes = tree.node_times.len();
    ensure!(n_nodes > 0, "empty tree");
    ensure!(params.loss_rate > 0.0, "Dollo loss_rate must be > 0");
    ensure!(params.gain_rate > 0.0, "Dollo gain_rate must be > 0");

    let p0_raw = params.outgroup_root_prior[0].max(0.0);
    let p1_raw = params.outgroup_root_prior[1].max(0.0);
    let p_sum = (p0_raw + p1_raw).max(1e-12);
    let pi0 = (p0_raw / p_sum).clamp(1e-12, 1.0 - 1e-12);
    let pi1 = (p1_raw / p_sum).clamp(1e-12, 1.0 - 1e-12);

    let obs_by_node = match_tip_observations(tree, observations);
    let post = tree.post_order_from(tree.root);
    let pre = tree.pre_order_from(tree.root);

    // Leaf log-likelihoods for Z=0 and Z=1 (marginalizing C >= 1 uniformly/weighted)
    let mut leaf_ll0 = vec![0.0; n_nodes];
    let mut leaf_ll1 = vec![0.0; n_nodes];
    for &u in &post {
        if tree.children[u].is_empty() {
            if let Some(obs) = obs_by_node.get(&u) {
                ensure!(
                    obs.copy_log_likelihoods.len() >= 2,
                    "tip '{}' needs at least 2 copy states (0 and >=1)",
                    obs.haplotype_id
                );
                leaf_ll0[u] = obs.copy_log_likelihoods[0];
                leaf_ll1[u] = logsumexp(&obs.copy_log_likelihoods[1..]);
            }
        }
    }

    // Euler tour for exact O(1) outside-subtree zero log-likelihood without subtraction
    let mut leaf_seq = Vec::new();
    let mut tin = vec![0usize; n_nodes];
    let mut tout = vec![0usize; n_nodes];
    fn euler(
        u: usize,
        children: &[Vec<usize>],
        tin: &mut [usize],
        tout: &mut [usize],
        leaf_seq: &mut Vec<usize>,
    ) {
        tin[u] = leaf_seq.len();
        if children[u].is_empty() {
            leaf_seq.push(u);
        } else {
            for &c in &children[u] {
                euler(c, children, tin, tout, leaf_seq);
            }
        }
        tout[u] = leaf_seq.len();
    }
    euler(tree.root, &tree.children, &mut tin, &mut tout, &mut leaf_seq);

    let m_leaves = leaf_seq.len();
    let mut prefix_ll0 = vec![0.0; m_leaves + 1];
    for i in 0..m_leaves {
        prefix_ll0[i + 1] = prefix_ll0[i] + leaf_ll0[leaf_seq[i]];
    }
    let mut suffix_ll0 = vec![0.0; m_leaves + 1];
    for i in (0..m_leaves).rev() {
        suffix_ll0[i] = suffix_ll0[i + 1] + leaf_ll0[leaf_seq[i]];
    }
    let outside_ll0 = |u: usize| -> f64 { prefix_ll0[tin[u]] + suffix_ll0[tout[u]] };

    // Upward pass for pure-loss (U_one) and all-zero (U_zero)
    let mut u_zero = vec![0.0; n_nodes];
    let mut u_one = vec![0.0; n_nodes];
    let mut edge_to_parent_zero = vec![0.0; n_nodes];
    let mut edge_to_parent_one = vec![0.0; n_nodes];

    for &u in &post {
        if tree.children[u].is_empty() {
            u_zero[u] = leaf_ll0[u];
            u_one[u] = leaf_ll1[u];
        } else {
            let mut sum_z = 0.0;
            let mut sum_o = 0.0;
            for &c in &tree.children[u] {
                let dt = (tree.node_times[u] - tree.node_times[c]).max(0.0);
                let p_surv = (-params.loss_rate * dt).exp().clamp(1e-15, 1.0);
                let p_loss = (1.0 - p_surv).max(1e-15);
                edge_to_parent_zero[c] = u_zero[c];
                edge_to_parent_one[c] = (p_surv.ln() + u_one[c]).max(f64::NEG_INFINITY);
                let branch_from_one = arrg_core::logaddexp(
                    p_surv.ln() + u_one[c],
                    p_loss.ln() + u_zero[c],
                );
                sum_z += u_zero[c];
                sum_o += branch_from_one;
            }
            u_zero[u] = sum_z;
            u_one[u] = sum_o;
        }
    }

    // Enumerate single-origin candidates: `None` = origin at/before root (Z_root = 1),
    // `Some(v)` = single gain on branch `(parent[v] -> v)`.
    let mut origin_candidates: Vec<Option<usize>> = Vec::new();
    let mut origin_log_liks: Vec<f64> = Vec::new();

    origin_candidates.push(None);
    origin_log_liks.push(pi1.ln() + u_one[tree.root]);

    for &v in &pre {
        if let Some(p) = tree.parent[v] {
            let dt = (tree.node_times[p] - tree.node_times[v]).max(1e-6);
            // Integrated probability that gain happens on branch (p -> v) and survives to v
            let p_gain_branch = (1.0 - (-params.gain_rate * dt).exp()).max(1e-15);
            let surv_avg = if params.loss_rate * dt < 1e-6 {
                1.0 - 0.5 * params.loss_rate * dt
            } else {
                (1.0 - (-params.loss_rate * dt).exp()) / (params.loss_rate * dt)
            };
            let log_w = pi0.ln() + (p_gain_branch * surv_avg.max(1e-15)).ln();
            let ll = log_w + u_one[v] + outside_ll0(v);
            origin_candidates.push(Some(v));
            origin_log_liks.push(ll);
        }
    }

    // Also include all-zero (never gained) term under Z_root = 0
    let ll_never_gained = pi0.ln() + u_zero[tree.root];
    let log_marginal_likelihood = arrg_core::logaddexp(
        logsumexp(&origin_log_liks),
        ll_never_gained,
    );

    // Aggregate exact node & edge posteriors across origins
    let mut post_z1 = vec![0.0; n_nodes];
    let mut edge_gain_prob = vec![0.0; n_nodes];
    let mut edge_loss_prob = vec![0.0; n_nodes];

    for (idx, &cand) in origin_candidates.iter().enumerate() {
        let w_origin = (origin_log_liks[idx] - log_marginal_likelihood).exp();
        if w_origin < 1e-15 {
            continue;
        }
        let origin_root = cand.unwrap_or(tree.root);
        if let Some(v) = cand {
            edge_gain_prob[v] += w_origin;
        }

        // Exact 2-state downward pass inside subtree `origin_root` conditioned on `Z_{origin_root} = 1`
        let sub_pre = tree.pre_order_from(origin_root);
        let mut r_log = vec![[f64::NEG_INFINITY, f64::NEG_INFINITY]; n_nodes];
        r_log[origin_root] = [f64::NEG_INFINITY, 0.0]; // conditioned on Z=1

        for &u in &sub_pre {
            let lu = [u_zero[u], u_one[u]];
            let joint = [r_log[u][0] + lu[0], r_log[u][1] + lu[1]];
            let norm = arrg_core::logaddexp(joint[0], joint[1]);
            let p_u1 = if norm.is_finite() {
                (joint[1] - norm).exp()
            } else {
                0.0
            };
            post_z1[u] += w_origin * p_u1;

            for &c in &tree.children[u] {
                let dt = (tree.node_times[u] - tree.node_times[c]).max(0.0);
                let p_surv = (-params.loss_rate * dt).exp().clamp(1e-15, 1.0);
                let p_loss = (1.0 - p_surv).max(1e-15);

                // Message from u excluding child c
                let mut msg_u = r_log[u];
                for &sib in &tree.children[u] {
                    if sib != c {
                        let dt_s = (tree.node_times[u] - tree.node_times[sib]).max(0.0);
                        let ps_s = (-params.loss_rate * dt_s).exp().clamp(1e-15, 1.0);
                        let pl_s = (1.0 - ps_s).max(1e-15);
                        msg_u[0] += u_zero[sib];
                        msg_u[1] += arrg_core::logaddexp(
                            ps_s.ln() + u_one[sib],
                            pl_s.ln() + u_zero[sib],
                        );
                    }
                }

                // Transition matrix: 0 -> 0 (1), 1 -> 0 (p_loss), 1 -> 1 (p_surv)
                let rc0 = arrg_core::logaddexp(msg_u[0], msg_u[1] + p_loss.ln());
                let rc1 = msg_u[1] + p_surv.ln();
                r_log[c] = [rc0, rc1];

                // Edge loss probability P(Z_u = 1, Z_c = 0 | origin, D)
                let log_10 = msg_u[1] + p_loss.ln() + u_zero[c];
                let log_11 = msg_u[1] + p_surv.ln() + u_one[c];
                let log_00 = msg_u[0] + u_zero[c];
                let edge_norm = logsumexp(&[log_00, log_10, log_11]);
                if edge_norm.is_finite() {
                    edge_loss_prob[c] += w_origin * (log_10 - edge_norm).exp();
                }
            }
        }
    }

    let node_state_posteriors: Vec<Vec<f64>> = post_z1
        .iter()
        .map(|&p1| {
            let p1c = p1.clamp(0.0, 1.0);
            vec![1.0 - p1c, p1c]
        })
        .collect();

    // Build SegmentStateRecord for each observed tip
    let mut segment_states = Vec::new();
    for (u, obs) in &obs_by_node {
        let p1 = node_state_posteriors[*u][1];
        let z_present = if p1 >= 0.5 { 1 } else { 0 };
        let copy_number = if z_present == 0 {
            0
        } else {
            // MAP copy number among C >= 1
            let mut best_c = 1usize;
            let mut best_ll = f64::NEG_INFINITY;
            for (c, &ll) in obs.copy_log_likelihoods.iter().enumerate().skip(1) {
                if ll > best_ll {
                    best_ll = ll;
                    best_c = c;
                }
            }
            best_c as u16
        };
        let post_prob = if z_present == 1 { p1 } else { 1.0 - p1 };
        segment_states.push(SegmentStateRecord {
            haplotype_id: obs.haplotype_id.clone(),
            individual_id: obs.individual_id.clone(),
            stable_uid: stable_uid.clone(),
            copy_number,
            z_present,
            orientation: if z_present == 0 { 0 } else { obs.orientation },
            copy_index: 0,
            contig: if z_present == 0 {
                String::new()
            } else {
                obs.contig.clone()
            },
            order_rank: if z_present == 0 { -1 } else { obs.order_rank },
            post_prob: post_prob.clamp(0.0, 1.0),
        });
    }
    segment_states.sort_by(|a, b| a.haplotype_id.cmp(&b.haplotype_id));

    // Build SegmentAncestryRecord for significant gain/loss branch transitions
    let mut ancestry_records = Vec::new();
    for &c in &pre {
        if let Some(p) = tree.parent[c] {
            let pg = edge_gain_prob[c];
            let pl = edge_loss_prob[c];
            let t_mid = 0.5 * (tree.node_times[p] + tree.node_times[c]);
            if pg >= params.transition_prob_threshold && pg >= pl {
                ancestry_records.push(SegmentAncestryRecord {
                    stable_uid: stable_uid.clone(),
                    parent_node: p as i32,
                    child_node: c as i32,
                    transition_type: "gain".to_string(),
                    time_gen: t_mid,
                });
            } else if pl >= params.transition_prob_threshold {
                ancestry_records.push(SegmentAncestryRecord {
                    stable_uid: stable_uid.clone(),
                    parent_node: p as i32,
                    child_node: c as i32,
                    transition_type: "loss".to_string(),
                    time_gen: t_mid,
                });
            }
        }
    }

    Ok(PavCnvResult {
        stable_uid: stable_uid.clone(),
        segment_states,
        ancestry_records,
        node_state_posteriors,
        log_marginal_likelihood,
    })
}

/// Exact reversible CTMC birth-death Felsenstein upward-downward pruning over `C in {0..=c_max}`.
fn prune_birth_death(
    stable_uid: &StableUid,
    tree: &TreeTopology,
    observations: &[TipCopyObservation],
    params: &BirthDeathParams,
) -> Result<PavCnvResult> {
    let n_nodes = tree.node_times.len();
    let k_states = params.c_max as usize + 1;
    ensure!(n_nodes > 0, "empty tree");
    ensure!(k_states >= 2, "c_max must be >= 1");

    // Build reversible tridiagonal generator Q of dimension k_states x k_states
    let mut q = vec![0.0; k_states * k_states];
    if params.base_gain_rate > 0.0 {
        q[0 * k_states + 1] = params.base_gain_rate;
        q[0 * k_states + 0] = -params.base_gain_rate;
    }
    for c in 1..k_states {
        let mut out_rate = 0.0;
        if c + 1 < k_states {
            let b = (c as f64) * params.birth_rate.max(0.0);
            q[c * k_states + (c + 1)] = b;
            out_rate += b;
        }
        let d = (c as f64) * params.death_rate.max(0.0);
        q[c * k_states + (c - 1)] = d;
        out_rate += d;
        q[c * k_states + c] = -out_rate;
    }

    // Exact stationary distribution of reversible tridiagonal birth-death chain
    let root_prior = if let Some(ref custom) = params.outgroup_root_prior {
        ensure!(
            custom.len() == k_states,
            "outgroup_root_prior len {} != k_states={}",
            custom.len(),
            k_states
        );
        let s: f64 = custom.iter().map(|&v| v.max(0.0)).sum();
        ensure!(s > 0.0, "outgroup_root_prior sum must be > 0");
        custom.iter().map(|&v| (v.max(0.0) / s).max(1e-12)).collect::<Vec<_>>()
    } else {
        let mut pi = vec![1.0; k_states];
        for c in 0..(k_states - 1) {
            let up = q[c * k_states + (c + 1)].max(1e-12);
            let dn = q[(c + 1) * k_states + c].max(1e-12);
            pi[c + 1] = pi[c] * (up / dn);
        }
        let s: f64 = pi.iter().sum();
        for x in &mut pi {
            *x = (*x / s).max(1e-12);
        }
        pi
    };

    let obs_by_node = match_tip_observations(tree, observations);
    let post = tree.post_order_from(tree.root);
    let pre = tree.pre_order_from(tree.root);

    // Precompute log P(dt) for each node's incoming edge
    let mut edge_log_p: Vec<Vec<f64>> = vec![Vec::new(); n_nodes];
    for &c in &pre {
        if let Some(p) = tree.parent[c] {
            let dt = (tree.node_times[p] - tree.node_times[c]).max(0.0);
            let p_mat = ctmc_transition_matrix(&q, k_states, dt);
            edge_log_p[c] = p_mat
                .into_iter()
                .map(|v| if v > 0.0 { v.ln() } else { f64::NEG_INFINITY })
                .collect();
        }
    }

    // Upward pass in log space
    let mut u_log = vec![vec![0.0; k_states]; n_nodes];
    let mut child_msg_log = vec![vec![0.0; k_states]; n_nodes];

    for &u in &post {
        if tree.children[u].is_empty() {
            if let Some(obs) = obs_by_node.get(&u) {
                for c in 0..k_states {
                    u_log[u][c] = obs
                        .copy_log_likelihoods
                        .get(c)
                        .copied()
                        .unwrap_or(f64::NEG_INFINITY);
                }
            }
        } else {
            let mut acc = vec![0.0; k_states];
            for &c in &tree.children[u] {
                let lp = &edge_log_p[c];
                for state_u in 0..k_states {
                    let row = &lp[state_u * k_states..(state_u + 1) * k_states];
                    let mut terms = vec![f64::NEG_INFINITY; k_states];
                    for state_c in 0..k_states {
                        terms[state_c] = row[state_c] + u_log[c][state_c];
                    }
                    let m_c = logsumexp(&terms);
                    child_msg_log[c][state_u] = m_c;
                    acc[state_u] += m_c;
                }
            }
            u_log[u] = acc;
        }
    }

    let mut root_terms = vec![0.0; k_states];
    for c in 0..k_states {
        root_terms[c] = root_prior[c].ln() + u_log[tree.root][c];
    }
    let log_marginal_likelihood = logsumexp(&root_terms);

    // Downward pass in log space
    let mut r_log = vec![vec![f64::NEG_INFINITY; k_states]; n_nodes];
    for c in 0..k_states {
        r_log[tree.root][c] = root_prior[c].ln();
    }

    for &u in &pre {
        for &c in &tree.children[u] {
            let mut msg_excl = vec![0.0; k_states];
            for state_u in 0..k_states {
                msg_excl[state_u] = r_log[u][state_u] + u_log[u][state_u] - child_msg_log[c][state_u];
            }
            let lp = &edge_log_p[c];
            for state_c in 0..k_states {
                let mut terms = vec![f64::NEG_INFINITY; k_states];
                for state_u in 0..k_states {
                    terms[state_u] = msg_excl[state_u] + lp[state_u * k_states + state_c];
                }
                r_log[c][state_c] = logsumexp(&terms);
            }
        }
    }

    let mut node_state_posteriors = vec![vec![0.0; k_states]; n_nodes];
    for u in 0..n_nodes {
        let mut joint = vec![0.0; k_states];
        for c in 0..k_states {
            joint[c] = r_log[u][c] + u_log[u][c];
        }
        let lse = logsumexp(&joint);
        if lse.is_finite() {
            for c in 0..k_states {
                node_state_posteriors[u][c] = (joint[c] - lse).exp().clamp(0.0, 1.0);
            }
        } else {
            node_state_posteriors[u] = root_prior.clone();
        }
    }

    let mut segment_states = Vec::new();
    for (u, obs) in &obs_by_node {
        let post_u = &node_state_posteriors[*u];
        let (best_c, &best_p) = post_u
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap_or((0, &1.0));
        let z_present = if best_c > 0 { 1 } else { 0 };
        segment_states.push(SegmentStateRecord {
            haplotype_id: obs.haplotype_id.clone(),
            individual_id: obs.individual_id.clone(),
            stable_uid: stable_uid.clone(),
            copy_number: best_c as u16,
            z_present,
            orientation: if z_present == 0 { 0 } else { obs.orientation },
            copy_index: 0,
            contig: if z_present == 0 {
                String::new()
            } else {
                obs.contig.clone()
            },
            order_rank: if z_present == 0 { -1 } else { obs.order_rank },
            post_prob: best_p.clamp(0.0, 1.0),
        });
    }
    segment_states.sort_by(|a, b| a.haplotype_id.cmp(&b.haplotype_id));

    // Exact branch transition probabilities P(C_p != C_c | D) -> SegmentAncestryRecord
    let mut ancestry_records = Vec::new();
    for &c in &pre {
        let Some(p) = tree.parent[c] else {
            continue;
        };
        let lp = &edge_log_p[c];
        let mut edge_joint = vec![f64::NEG_INFINITY; k_states * k_states];
        for sp in 0..k_states {
            let msg_excl_sp = r_log[p][sp] + u_log[p][sp] - child_msg_log[c][sp];
            for sc in 0..k_states {
                edge_joint[sp * k_states + sc] =
                    msg_excl_sp + lp[sp * k_states + sc] + u_log[c][sc];
            }
        }
        let norm = logsumexp(&edge_joint);
        if !norm.is_finite() {
            continue;
        }
        let mut p_gain = 0.0;
        let mut p_loss = 0.0;
        let mut p_dup = 0.0;
        let mut p_con = 0.0;
        for sp in 0..k_states {
            for sc in 0..k_states {
                let prob = (edge_joint[sp * k_states + sc] - norm).exp();
                if sp == 0 && sc > 0 {
                    p_gain += prob;
                } else if sp > 0 && sc == 0 {
                    p_loss += prob;
                } else if sp > 0 && sc > sp {
                    p_dup += prob;
                } else if sp > 0 && sc < sp {
                    p_con += prob;
                }
            }
        }
        let best = [
            ("gain", p_gain),
            ("loss", p_loss),
            ("duplication", p_dup),
            ("contraction", p_con),
        ]
        .into_iter()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap();
        if best.1 >= params.transition_prob_threshold {
            ancestry_records.push(SegmentAncestryRecord {
                stable_uid: stable_uid.clone(),
                parent_node: p as i32,
                child_node: c as i32,
                transition_type: best.0.to_string(),
                time_gen: 0.5 * (tree.node_times[p] + tree.node_times[c]),
            });
        }
    }

    Ok(PavCnvResult {
        stable_uid: stable_uid.clone(),
        segment_states,
        ancestry_records,
        node_state_posteriors,
        log_marginal_likelihood,
    })
}

/// Computes `P(dt) = exp(Q * dt)` for a small CTMC generator `Q` via uniformization + squaring.
fn ctmc_transition_matrix(q: &[f64], k: usize, dt: f64) -> Vec<f64> {
    if dt <= 0.0 || k == 0 {
        let mut id = vec![0.0; k * k];
        for i in 0..k {
            id[i * k + i] = 1.0;
        }
        return id;
    }
    let mut max_diag = 0.0_f64;
    for i in 0..k {
        max_diag = max_diag.max(-q[i * k + i]);
    }
    let rho = max_diag * dt;
    if rho <= 1e-15 {
        let mut id = vec![0.0; k * k];
        for i in 0..k {
            id[i * k + i] = 1.0;
        }
        return id;
    }
    let mut m: u32 = if 2.0 * rho <= 1.0 {
        0
    } else {
        (2.0 * rho).log2().ceil().max(0.0) as u32
    };
    let mut s = 0.5_f64.powi(m as i32);
    while s * rho > 0.5 {
        m += 1;
        s *= 0.5;
    }
    // B = I + (dt * s) * Q (all entries >= 0 since dt * s * (-Q_ii) <= 0.5)
    let step = dt * s;
    let mut b = vec![0.0; k * k];
    for i in 0..k {
        for j in 0..k {
            b[i * k + j] = if i == j {
                (1.0 + step * q[i * k + j]).max(0.0)
            } else {
                (step * q[i * k + j]).max(0.0)
            };
        }
    }
    for _ in 0..m {
        let mut next = vec![0.0; k * k];
        for i in 0..k {
            for r in 0..k {
                let bir = b[i * k + r];
                if bir == 0.0 {
                    continue;
                }
                for j in 0..k {
                    next[i * k + j] += bir * b[r * k + j];
                }
            }
        }
        b = next;
    }
    // Normalize rows cleanly
    for i in 0..k {
        let sum: f64 = b[i * k..(i + 1) * k].iter().sum();
        if sum > 0.0 {
            for j in 0..k {
                b[i * k + j] /= sum;
            }
        }
    }
    b
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_tree() -> TreeTopology {
        // 4 samples: 0, 1 (clade A), 2, 3 (clade B); internal 4 (0,1) at t=50, 5 (2,3) at t=80, root 6 (4,5) at t=200
        TreeTopology {
            node_times: vec![0.0, 0.0, 20.0, 0.0, 50.0, 80.0, 200.0],
            node_is_sample: vec![true, true, true, true, false, false, false],
            sample_haplotype_ids: vec![
                Some("h0".to_string()),
                Some("h1".to_string()),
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

    #[test]
    fn test_dollo_single_origin_gain_and_loss() {
        let tree = sample_tree();
        let uid = StableUid::new("uid_seg_dollo");

        // Clade A (h0, h1) has strong Z=1 depth evidence, Clade B (h2, h3) has Z=0
        let obs = vec![
            TipCopyObservation {
                haplotype_id: "h0".to_string(),
                individual_id: "i0".into(),
                contig: "ctg0".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(15, 1000, 0.015, 0.002, -0.1, -6.0, 3),
            },
            TipCopyObservation {
                haplotype_id: "h1".to_string(),
                individual_id: "i1".into(),
                contig: "ctg1".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(16, 1000, 0.015, 0.002, -0.1, -6.0, 3),
            },
            TipCopyObservation {
                haplotype_id: "h2".to_string(),
                individual_id: "i2".into(),
                contig: "ctg2".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(0, 1000, 0.015, 0.002, -6.0, -0.05, 3),
            },
            TipCopyObservation {
                haplotype_id: "h3".to_string(),
                individual_id: "i3".into(),
                contig: "ctg3".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(0, 1000, 0.015, 0.002, -6.0, -0.05, 3),
            },
        ];

        let params = DolloParams {
            loss_rate: 1e-3,
            gain_rate: 2e-3,
            outgroup_root_prior: [0.9, 0.1],
            transition_prob_threshold: 0.4,
        };
        let res = prune_pav_cnv_on_tree(&uid, &tree, &obs, &PavCnvModel::Dollo(params)).unwrap();
        assert_eq!(res.segment_states.len(), 4);

        let st_h0 = res.segment_states.iter().find(|s| s.haplotype_id == "h0").unwrap();
        let st_h2 = res.segment_states.iter().find(|s| s.haplotype_id == "h2").unwrap();
        assert_eq!(st_h0.z_present, 1);
        assert_eq!(st_h0.copy_number, 1);
        assert_eq!(st_h2.z_present, 0);
        assert_eq!(st_h2.copy_number, 0);

        // Single-origin gain must be placed on branch (6 -> 4)
        assert!(
            res.ancestry_records
                .iter()
                .any(|a| a.parent_node == 6 && a.child_node == 4 && a.transition_type == "gain"),
            "expected gain on branch 6->4, got {:?}",
            res.ancestry_records
        );
    }

    #[test]
    fn test_reversible_birth_death_cnv_pruning() {
        let tree = sample_tree();
        let uid = StableUid::new("uid_seg_cnv");

        // h0, h1 have copy number 2; h2, h3 have copy number 1
        let obs = vec![
            TipCopyObservation {
                haplotype_id: "h0".to_string(),
                individual_id: "i0".into(),
                contig: "ctg0".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(40, 1000, 0.02, 0.02, -0.05, -8.0, 4),
            },
            TipCopyObservation {
                haplotype_id: "h1".to_string(),
                individual_id: "i1".into(),
                contig: "ctg1".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(42, 1000, 0.02, 0.02, -0.05, -8.0, 4),
            },
            TipCopyObservation {
                haplotype_id: "h2".to_string(),
                individual_id: "i2".into(),
                contig: "ctg2".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(20, 1000, 0.02, 0.02, -0.05, -8.0, 4),
            },
            TipCopyObservation {
                haplotype_id: "h3".to_string(),
                individual_id: "i3".into(),
                contig: "ctg3".to_string(),
                order_rank: 1,
                orientation: 1,
                copy_log_likelihoods: compute_depth_junction_gls(19, 1000, 0.02, 0.02, -0.05, -8.0, 4),
            },
        ];

        let params = BirthDeathParams {
            c_max: 4,
            birth_rate: 1e-3,
            death_rate: 1e-3,
            base_gain_rate: 2e-4,
            outgroup_root_prior: None,
            transition_prob_threshold: 0.3,
        };
        let res = prune_pav_cnv_on_tree(&uid, &tree, &obs, &PavCnvModel::BirthDeath(params)).unwrap();
        assert_eq!(res.segment_states.len(), 4);
        let st_h0 = res.segment_states.iter().find(|s| s.haplotype_id == "h0").unwrap();
        let st_h2 = res.segment_states.iter().find(|s| s.haplotype_id == "h2").unwrap();
        assert_eq!(st_h0.copy_number, 2);
        assert_eq!(st_h2.copy_number, 1);
        for p in &res.node_state_posteriors {
            let sum: f64 = p.iter().sum();
            assert!((sum - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn test_tree_topology_from_block_tree_and_tskit() {
        let b_out = BlockTreeOutput {
            block_uid: StableUid::new("uid_blk"),
            node_times: vec![0.0, 25.0, 100.0],
            node_is_sample: vec![true, true, false],
            edges: vec![
                arrg_core::TreeEdgeOut {
                    left: 0.0,
                    right: 500.0,
                    parent_local: 2,
                    child_local: 0,
                },
                arrg_core::TreeEdgeOut {
                    left: 0.0,
                    right: 500.0,
                    parent_local: 2,
                    child_local: 1,
                },
            ],
            class_exposures: Vec::new(),
        };
        let topo = TreeTopology::from_block_tree_at(
            &b_out,
            &["h0".to_string(), "h1".to_string()],
            250.0,
        )
        .unwrap();
        assert_eq!(topo.root, 2);
        assert_eq!(topo.children[2], vec![0, 1]);

        let mut tables = TskitTables::new(500.0).unwrap();
        let n0 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 0.0, -1, -1, br#"{"haplotype_id":"h0"}"#)
            .unwrap();
        let n1 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 25.0, -1, -1, br#"{"haplotype_id":"h1"}"#)
            .unwrap();
        let n2 = tables.add_node(0, 100.0, -1, -1, &[]).unwrap();
        tables.add_edge(0.0, 500.0, n2, n0).unwrap();
        tables.add_edge(0.0, 500.0, n2, n1).unwrap();
        tables.sort().unwrap();

        let topo_ts = TreeTopology::from_tskit_tables_at(&tables, 250.0).unwrap();
        assert_eq!(topo_ts.root, 2);
        assert_eq!(topo_ts.node_times[1], 25.0);
    }
}
