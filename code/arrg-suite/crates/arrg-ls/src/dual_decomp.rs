//! Lagrangian dual decomposition for diploid phasing integrating LD HMM (`Subproblem 1`),
//! long-read / Hi-C cis-trans graphs, and Mendelian trio transmission factors (`Subproblem 2`)
//! (Appendix B, Algorithm 7 + Extensions Part 2.2).

use crate::fb::IntervalSpec;
use crate::viterbi::{
    diploid_viterbi_with_kernels, precompute_log_kernels, score_diploid_path, AdjacentFactor,
    DiploidViterbiConfig,
};
use anyhow::{bail, ensure};
use arrg_core::{logaddexp, AlleleId, ColorPhaseOverlayRecord, IndividualId, StableUid};
use std::collections::{HashMap, HashSet, VecDeque};

/// Per-individual input to `dual_decomposition_diploid_phasing`.
#[derive(Debug, Clone)]
pub struct DualDecompIndividualInput {
    pub individual_id: IndividualId,
    /// Optional per-site `StableUid`s (defaults to synthetic UIDs if `None`).
    pub stable_uids: Option<Vec<StableUid>>,
    /// Optional per-site per-allele `AlleleId`s (defaults to synthetic IDs if `None`).
    pub allele_ids: Option<Vec<Vec<AlleleId>>>,
    pub phase_block_id: String,
    pub log_emissions: Vec<Vec<f64>>,
    pub log_pi: Vec<f64>,
    pub intervals: Vec<IntervalSpec>,
    pub site_alleles: Vec<Vec<u16>>,
    pub num_alleles: Vec<usize>,
    pub adj_factors: Vec<Option<AdjacentFactor>>,
}

/// Long-range pairwise cis/trans linkage edge `(ind_u, site_u) <-> (ind_v, site_v)`
/// (typically `ind_u == ind_v` and `site_v > site_u + 1` for long reads or Hi-C).
#[derive(Debug, Clone)]
pub struct LongRangeEdge {
    pub ind_u: usize,
    pub site_u: usize,
    pub ind_v: usize,
    pub site_v: usize,
    pub m_u: usize,
    pub m_v: usize,
    /// Row-major `(m_u^2) x (m_v^2)` log-factor `psi_{u,v}(y_u, y_v)`.
    pub psi: Vec<f64>,
}

/// Mendelian trio (or selfing cross) transmission factor `psi_Mendel(y_{P1,t}, y_{P2,t}, y_{O,t})`
/// operating inside `Subproblem 2` (Extensions Part 2.2).
#[derive(Debug, Clone)]
pub struct MendelianTrioFactor {
    pub p1_ind: usize,
    pub p2_ind: usize,
    pub off_ind: usize,
    pub site: usize,
    pub num_alleles: usize,
    /// True if `p1_ind == p2_ind` (selfing cross).
    pub selfing: bool,
    /// True if offspring slot 0 is maternal (`p1`) and slot 1 is paternal (`p2`).
    pub ordered_parents: bool,
    /// Mendelian error / de novo mutation leakage rate `eps in [0, 0.25]`.
    pub mendel_eps: f64,
}

impl MendelianTrioFactor {
    #[inline]
    fn p_trans(allele: usize, par_a: usize, par_b: usize, m: usize, eps: f64) -> f64 {
        if m <= 1 {
            return 1.0;
        }
        let eps = eps.clamp(0.0, 0.25);
        let p_alt = eps / ((m - 1) as f64);
        let pa = if allele == par_a { 1.0 - eps } else { p_alt };
        let pb = if allele == par_b { 1.0 - eps } else { p_alt };
        0.5 * (pa + pb)
    }

    pub fn eval_trio(&self, y_p1: usize, y_p2: usize, y_off: usize) -> f64 {
        let m = self.num_alleles;
        let p1a = y_p1 / m;
        let p1b = y_p1 % m;
        let p2a = y_p2 / m;
        let p2b = y_p2 % m;
        let c1 = y_off / m;
        let c2 = y_off % m;

        let prob = if self.ordered_parents {
            Self::p_trans(c1, p1a, p1b, m, self.mendel_eps)
                * Self::p_trans(c2, p2a, p2b, m, self.mendel_eps)
        } else {
            0.5 * (Self::p_trans(c1, p1a, p1b, m, self.mendel_eps)
                * Self::p_trans(c2, p2a, p2b, m, self.mendel_eps)
                + Self::p_trans(c2, p1a, p1b, m, self.mendel_eps)
                    * Self::p_trans(c1, p2a, p2b, m, self.mendel_eps))
        };
        if prob > 0.0 {
            prob.ln()
        } else {
            f64::NEG_INFINITY
        }
    }

    pub fn eval_selfing(&self, y_par: usize, y_off: usize) -> f64 {
        let m = self.num_alleles;
        let pa = y_par / m;
        let pb = y_par % m;
        let c1 = y_off / m;
        let c2 = y_off % m;
        let prob = Self::p_trans(c1, pa, pb, m, self.mendel_eps)
            * Self::p_trans(c2, pa, pb, m, self.mendel_eps);
        if prob > 0.0 {
            prob.ln()
        } else {
            f64::NEG_INFINITY
        }
    }
}

/// Configuration for `dual_decomposition_diploid_phasing`.
#[derive(Debug, Clone)]
pub struct DualDecompConfig {
    pub max_iters: usize,
    /// Polyak step scale `gamma_r in (0, 2)` (default `1.0`).
    pub polyak_gamma: f64,
    pub gap_tol: f64,
    pub bp_max_iters: usize,
    pub bp_damping: f64,
    pub eps: f64,
    pub break_symmetry: bool,
}

impl Default for DualDecompConfig {
    fn default() -> Self {
        Self {
            max_iters: 150,
            polyak_gamma: 1.25,
            gap_tol: 1e-9,
            bp_max_iters: 30,
            bp_damping: 0.5,
            eps: 1e-15,
            break_symmetry: true,
        }
    }
}

/// Output of `dual_decomposition_diploid_phasing`.
#[derive(Debug, Clone)]
pub struct DualDecompOutput {
    /// Best diploid copying paths `c_best` per individual.
    pub paths: Vec<Vec<(usize, usize)>>,
    /// Best ordered allele pairs `(a(k1), a(k2))` per individual and site.
    pub allele_pairs: Vec<Vec<(u16, u16)>>,
    pub best_primal: f64,
    pub best_dual: f64,
    /// Explicit optimality gap certificate `L_best - P_best >= 0` (`0.0` when exact consensus reached).
    pub gap: f64,
    pub iterations: usize,
    pub converged: bool,
    /// Soft phase posteriors formatted as `ColorPhaseOverlayRecord`s.
    pub phase_overlays: Vec<ColorPhaseOverlayRecord>,
    /// Per-iteration `(L_best, P_best)` convergence trace.
    pub dual_trace: Vec<(f64, f64)>,
}

#[derive(Debug, Clone)]
struct FactorNode {
    vars: Vec<usize>,
    /// Row-major table indexed by `vars`'s mixed-radix state tuple.
    table: Vec<f64>,
}

/// Evaluates the exact objective of an assignment `y` on a factor graph component.
fn eval_component_energy(
    vars_c: &[usize],
    factors_c: &[&FactorNode],
    unary: &[Vec<f64>],
    domains: &[usize],
    y: &[usize],
) -> f64 {
    let mut val = 0.0;
    for &v in vars_c {
        let u = unary[v][y[v]];
        if u == f64::NEG_INFINITY {
            return f64::NEG_INFINITY;
        }
        val += u;
    }
    for f in factors_c {
        let mut idx = 0usize;
        for &v in &f.vars {
            idx = idx * domains[v] + y[v];
        }
        let fv = f.table[idx];
        if fv == f64::NEG_INFINITY {
            return f64::NEG_INFINITY;
        }
        val += fv;
    }
    val
}

/// Exact tree max-product DP on an acyclic factor-graph component with root-to-leaf backtracking.
fn solve_tree_component(
    vars_c: &[usize],
    factors_c: &[&FactorNode],
    unary: &[Vec<f64>],
    domains: &[usize],
    y_out: &mut [usize],
) -> f64 {
    let nv = vars_c.len();
    let nf = factors_c.len();
    let mut var_local: HashMap<usize, usize> = HashMap::with_capacity(nv);
    for (i, &v) in vars_c.iter().enumerate() {
        var_local.insert(v, i);
    }

    // Build bipartite adjacency: var_to_fac[lv] and fac_to_var[lf]
    let mut var_to_fac: Vec<Vec<usize>> = vec![Vec::new(); nv];
    let mut fac_to_var: Vec<Vec<usize>> = vec![Vec::new(); nf];
    for (lf, f) in factors_c.iter().enumerate() {
        for &v in &f.vars {
            let lv = var_local[&v];
            var_to_fac[lv].push(lf);
            fac_to_var[lf].push(lv);
        }
    }

    // Root BFS from local var 0
    let mut parent_fac_of_var: Vec<Option<usize>> = vec![None; nv];
    let mut parent_var_of_fac: Vec<Option<usize>> = vec![None; nf];
    let mut order_vars: Vec<usize> = Vec::with_capacity(nv);
    let mut order_facs: Vec<usize> = Vec::with_capacity(nf);

    #[derive(Clone, Copy)]
    enum NodeKind {
        Var(usize),
        Fac(usize),
    }
    let mut bfs_order: Vec<NodeKind> = Vec::with_capacity(nv + nf);
    let mut q = VecDeque::new();
    let mut seen_v = vec![false; nv];
    let mut seen_f = vec![false; nf];
    seen_v[0] = true;
    q.push_back(NodeKind::Var(0));

    while let Some(node) = q.pop_front() {
        bfs_order.push(node);
        match node {
            NodeKind::Var(lv) => {
                order_vars.push(lv);
                for &lf in &var_to_fac[lv] {
                    if !seen_f[lf] {
                        seen_f[lf] = true;
                        parent_var_of_fac[lf] = Some(lv);
                        q.push_back(NodeKind::Fac(lf));
                    }
                }
            }
            NodeKind::Fac(lf) => {
                order_facs.push(lf);
                for &lv in &fac_to_var[lf] {
                    if !seen_v[lv] {
                        seen_v[lv] = true;
                        parent_fac_of_var[lv] = Some(lf);
                        q.push_back(NodeKind::Var(lv));
                    }
                }
            }
        }
    }

    // Upward pass (post-order):
    // msg_v_to_f[lf] -> message from child var lv to parent factor lf (wait: keyed by lv since each non-root var has 1 parent factor)
    let mut msg_v_to_parent_f: Vec<Vec<f64>> = vars_c
        .iter()
        .map(|&v| vec![0.0; domains[v]])
        .collect();
    let mut msg_f_to_parent_v: Vec<Vec<f64>> = factors_c
        .iter()
        .enumerate()
        .map(|(lf, _)| {
            let pv = parent_var_of_fac[lf].unwrap_or(0);
            vec![0.0; domains[vars_c[pv]]]
        })
        .collect();

    for &node in bfs_order.iter().rev() {
        match node {
            NodeKind::Var(lv) => {
                let gv = vars_c[lv];
                let dv = domains[gv];
                if parent_fac_of_var[lv].is_some() {
                    let mut m = unary[gv].clone();
                    for &lf in &var_to_fac[lv] {
                        if parent_var_of_fac[lf] == Some(lv) {
                            let mf = &msg_f_to_parent_v[lf];
                            for y in 0..dv {
                                m[y] = if m[y] > f64::NEG_INFINITY && mf[y] > f64::NEG_INFINITY {
                                    m[y] + mf[y]
                                } else {
                                    f64::NEG_INFINITY
                                };
                            }
                        }
                    }
                    msg_v_to_parent_f[lv] = m;
                }
            }
            NodeKind::Fac(lf) => {
                let f = factors_c[lf];
                let pv = parent_var_of_fac[lf].unwrap();
                let arity = f.vars.len();
                let f_doms: Vec<usize> = f.vars.iter().map(|&gv| domains[gv]).collect();
                let pv_pos = fac_to_var[lf].iter().position(|&x| x == pv).unwrap();
                let d_pv = f_doms[pv_pos];
                let mut out_m = vec![f64::NEG_INFINITY; d_pv];

                let total_entries = f.table.len();
                let mut coords = vec![0usize; arity];
                for idx in 0..total_entries {
                    let mut rem = idx;
                    for p in (0..arity).rev() {
                        coords[p] = rem % f_doms[p];
                        rem /= f_doms[p];
                    }
                    let mut val = f.table[idx];
                    if val > f64::NEG_INFINITY {
                        for (pos, &lv_u) in fac_to_var[lf].iter().enumerate() {
                            if pos != pv_pos {
                                let mu = msg_v_to_parent_f[lv_u][coords[pos]];
                                if mu == f64::NEG_INFINITY {
                                    val = f64::NEG_INFINITY;
                                    break;
                                }
                                val += mu;
                            }
                        }
                    }
                    let y_pv = coords[pv_pos];
                    if val > out_m[y_pv] {
                        out_m[y_pv] = val;
                    }
                }
                msg_f_to_parent_v[lf] = out_m;
            }
        }
    }

    // Root selection
    let gv0 = vars_c[0];
    let d0 = domains[gv0];
    let mut root_scores = unary[gv0].clone();
    for &lf in &var_to_fac[0] {
        let mf = &msg_f_to_parent_v[lf];
        for y in 0..d0 {
            root_scores[y] = if root_scores[y] > f64::NEG_INFINITY && mf[y] > f64::NEG_INFINITY {
                root_scores[y] + mf[y]
            } else {
                f64::NEG_INFINITY
            };
        }
    }
    let mut best_y0 = 0usize;
    let mut best_val = f64::NEG_INFINITY;
    for y in 0..d0 {
        if root_scores[y] > best_val {
            best_val = root_scores[y];
            best_y0 = y;
        }
    }
    y_out[gv0] = best_y0;

    // Downward backtracking from root to leaves
    for &node in &bfs_order {
        if let NodeKind::Fac(lf) = node {
            let f = factors_c[lf];
            let pv = parent_var_of_fac[lf].unwrap();
            let pv_pos = fac_to_var[lf].iter().position(|&x| x == pv).unwrap();
            let y_pv = y_out[vars_c[pv]];
            let arity = f.vars.len();
            let f_doms: Vec<usize> = f.vars.iter().map(|&gv| domains[gv]).collect();
            let total_entries = f.table.len();
            let mut best_entry = f64::NEG_INFINITY;
            let mut best_coords = vec![0usize; arity];
            let mut coords = vec![0usize; arity];

            for idx in 0..total_entries {
                let mut rem = idx;
                for p in (0..arity).rev() {
                    coords[p] = rem % f_doms[p];
                    rem /= f_doms[p];
                }
                if coords[pv_pos] != y_pv {
                    continue;
                }
                let mut val = f.table[idx];
                if val > f64::NEG_INFINITY {
                    for (pos, &lv_u) in fac_to_var[lf].iter().enumerate() {
                        if pos != pv_pos {
                            let mu = msg_v_to_parent_f[lv_u][coords[pos]];
                            if mu == f64::NEG_INFINITY {
                                val = f64::NEG_INFINITY;
                                break;
                            }
                            val += mu;
                        }
                    }
                }
                if val > best_entry {
                    best_entry = val;
                    best_coords.copy_from_slice(&coords);
                }
            }
            for (pos, &lv_u) in fac_to_var[lf].iter().enumerate() {
                if pos != pv_pos {
                    y_out[vars_c[lv_u]] = best_coords[pos];
                }
            }
        }
    }

    eval_component_energy(vars_c, factors_c, unary, domains, y_out)
}

/// Exact enumeration for small cyclic components (`prod D_v <= 4096`).
fn solve_exact_small_cyclic(
    vars_c: &[usize],
    factors_c: &[&FactorNode],
    unary: &[Vec<f64>],
    domains: &[usize],
    y_out: &mut [usize],
) -> f64 {
    let nv = vars_c.len();
    let total: usize = vars_c.iter().map(|&v| domains[v]).product();
    let mut best_val = f64::NEG_INFINITY;
    let mut best_assign = vec![0usize; nv];
    let mut assign = vec![0usize; nv];

    for code in 0..total {
        let mut rem = code;
        for i in (0..nv).rev() {
            let d = domains[vars_c[i]];
            assign[i] = rem % d;
            rem /= d;
            y_out[vars_c[i]] = assign[i];
        }
        let val = eval_component_energy(vars_c, factors_c, unary, domains, y_out);
        if val > best_val {
            best_val = val;
            best_assign.copy_from_slice(&assign);
        }
    }
    for i in 0..nv {
        y_out[vars_c[i]] = best_assign[i];
    }
    best_val
}

/// Damped loopy max-product BP + ICM polish for large cyclic Hi-C/trio components.
fn solve_loopy_bp_component(
    vars_c: &[usize],
    factors_c: &[&FactorNode],
    unary: &[Vec<f64>],
    domains: &[usize],
    max_iters: usize,
    damping: f64,
    y_out: &mut [usize],
) -> f64 {
    let nv = vars_c.len();
    let nf = factors_c.len();
    let mut var_local: HashMap<usize, usize> = HashMap::with_capacity(nv);
    for (i, &v) in vars_c.iter().enumerate() {
        var_local.insert(v, i);
    }

    let mut var_to_fac: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nv]; // (lf, pos_in_f)
    let mut fac_to_var: Vec<Vec<usize>> = vec![Vec::new(); nf];
    for (lf, f) in factors_c.iter().enumerate() {
        for (pos, &v) in f.vars.iter().enumerate() {
            let lv = var_local[&v];
            var_to_fac[lv].push((lf, pos));
            fac_to_var[lf].push(lv);
        }
    }

    let mut m_f_to_v: Vec<Vec<Vec<f64>>> = factors_c
        .iter()
        .map(|f| f.vars.iter().map(|&gv| vec![0.0; domains[gv]]).collect())
        .collect();
    let mut m_v_to_f: Vec<Vec<Vec<f64>>> = factors_c
        .iter()
        .map(|f| f.vars.iter().map(|&gv| vec![0.0; domains[gv]]).collect())
        .collect();

    for _iter in 0..max_iters.max(1) {
        // Variable -> factor
        for lv in 0..nv {
            let gv = vars_c[lv];
            let dv = domains[gv];
            let mut total_b = unary[gv].clone();
            for &(lf, pos) in &var_to_fac[lv] {
                for y in 0..dv {
                    let msg = m_f_to_v[lf][pos][y];
                    total_b[y] = if total_b[y] > f64::NEG_INFINITY && msg > f64::NEG_INFINITY {
                        total_b[y] + msg
                    } else {
                        f64::NEG_INFINITY
                    };
                }
            }
            for &(lf, pos) in &var_to_fac[lv] {
                let mut out = vec![0.0; dv];
                let mut mx = f64::NEG_INFINITY;
                for y in 0..dv {
                    let msg = m_f_to_v[lf][pos][y];
                    let v = if total_b[y] > f64::NEG_INFINITY && msg.is_finite() {
                        total_b[y] - msg
                    } else {
                        unary[gv][y]
                    };
                    out[y] = v;
                    if v > mx {
                        mx = v;
                    }
                }
                if mx.is_finite() {
                    for v in &mut out {
                        if *v > f64::NEG_INFINITY {
                            *v -= mx;
                        }
                    }
                }
                m_v_to_f[lf][pos] = out;
            }
        }

        // Factor -> variable (damped)
        for (lf, f) in factors_c.iter().enumerate() {
            let arity = f.vars.len();
            let f_doms: Vec<usize> = f.vars.iter().map(|&gv| domains[gv]).collect();
            let total_entries = f.table.len();
            for target_pos in 0..arity {
                let d_t = f_doms[target_pos];
                let mut new_msg = vec![f64::NEG_INFINITY; d_t];
                let mut coords = vec![0usize; arity];
                for idx in 0..total_entries {
                    let mut rem = idx;
                    for p in (0..arity).rev() {
                        coords[p] = rem % f_doms[p];
                        rem /= f_doms[p];
                    }
                    let mut val = f.table[idx];
                    if val > f64::NEG_INFINITY {
                        for p in 0..arity {
                            if p != target_pos {
                                let mv = m_v_to_f[lf][p][coords[p]];
                                if mv == f64::NEG_INFINITY {
                                    val = f64::NEG_INFINITY;
                                    break;
                                }
                                val += mv;
                            }
                        }
                    }
                    let yt = coords[target_pos];
                    if val > new_msg[yt] {
                        new_msg[yt] = val;
                    }
                }
                let mx = new_msg.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                if mx.is_finite() {
                    for v in &mut new_msg {
                        if *v > f64::NEG_INFINITY {
                            *v -= mx;
                        }
                    }
                }
                let old_msg = &mut m_f_to_v[lf][target_pos];
                for y in 0..d_t {
                    if new_msg[y].is_finite() && old_msg[y].is_finite() {
                        old_msg[y] = (1.0 - damping) * new_msg[y] + damping * old_msg[y];
                    } else {
                        old_msg[y] = new_msg[y];
                    }
                }
            }
        }
    }

    // Decode beliefs
    for lv in 0..nv {
        let gv = vars_c[lv];
        let dv = domains[gv];
        let mut best_y = 0usize;
        let mut best_b = f64::NEG_INFINITY;
        for y in 0..dv {
            let mut b = unary[gv][y];
            if b > f64::NEG_INFINITY {
                for &(lf, pos) in &var_to_fac[lv] {
                    let msg = m_f_to_v[lf][pos][y];
                    if msg == f64::NEG_INFINITY {
                        b = f64::NEG_INFINITY;
                        break;
                    }
                    b += msg;
                }
            }
            if b > best_b {
                best_b = b;
                best_y = y;
            }
        }
        y_out[gv] = best_y;
    }

    // 2 rounds of coordinate-wise ICM polish
    for _ in 0..2 {
        for &gv in vars_c {
            let dv = domains[gv];
            let mut best_y = y_out[gv];
            let mut best_e = eval_component_energy(vars_c, factors_c, unary, domains, y_out);
            for y in 0..dv {
                y_out[gv] = y;
                let e = eval_component_energy(vars_c, factors_c, unary, domains, y_out);
                if e > best_e {
                    best_e = e;
                    best_y = y;
                }
            }
            y_out[gv] = best_y;
        }
    }

    eval_component_energy(vars_c, factors_c, unary, domains, y_out)
}

/// Solves Subproblem 2 over connected components of the phase factor graph.
fn solve_phase_graph(
    domains: &[usize],
    unary: &[Vec<f64>],
    factors: &[FactorNode],
    bp_max_iters: usize,
    bp_damping: f64,
) -> (Vec<usize>, f64) {
    let n_vars = domains.len();
    let mut y_out = vec![0usize; n_vars];
    if n_vars == 0 {
        return (y_out, 0.0);
    }

    let mut var_to_fac: Vec<Vec<usize>> = vec![Vec::new(); n_vars];
    for (fi, f) in factors.iter().enumerate() {
        for &v in &f.vars {
            var_to_fac[v].push(fi);
        }
    }

    let mut visited_v = vec![false; n_vars];
    let mut visited_f = vec![false; factors.len()];
    let mut total_energy = 0.0;

    for start_v in 0..n_vars {
        if visited_v[start_v] {
            continue;
        }
        let mut vars_c = Vec::new();
        let mut fac_indices_c = Vec::new();
        let mut q = VecDeque::new();
        visited_v[start_v] = true;
        q.push_back(start_v);

        while let Some(v) = q.pop_front() {
            vars_c.push(v);
            for &fi in &var_to_fac[v] {
                if !visited_f[fi] {
                    visited_f[fi] = true;
                    fac_indices_c.push(fi);
                    for &u in &factors[fi].vars {
                        if !visited_v[u] {
                            visited_v[u] = true;
                            q.push_back(u);
                        }
                    }
                }
            }
        }

        let factors_c: Vec<&FactorNode> = fac_indices_c.iter().map(|&i| &factors[i]).collect();

        if vars_c.len() == 1 && factors_c.is_empty() {
            let v = vars_c[0];
            let mut best_y = 0usize;
            let mut best_u = f64::NEG_INFINITY;
            for (y, &u) in unary[v].iter().enumerate() {
                if u > best_u {
                    best_u = u;
                    best_y = y;
                }
            }
            y_out[v] = best_y;
            total_energy += best_u;
            continue;
        }

        // Check if component is a tree (no duplicate vars within a factor and |E_bipartite| == |V| + |F| - 1)
        let mut no_self_dup = true;
        let mut bip_edges = 0usize;
        for f in &factors_c {
            bip_edges += f.vars.len();
            let uniq: HashSet<usize> = f.vars.iter().copied().collect();
            if uniq.len() != f.vars.len() {
                no_self_dup = false;
            }
        }
        let is_tree = no_self_dup && bip_edges == vars_c.len() + factors_c.len() - 1;

        let comp_e = if is_tree {
            solve_tree_component(&vars_c, &factors_c, unary, domains, &mut y_out)
        } else {
            let prod = vars_c
                .iter()
                .try_fold(1usize, |acc, &v| acc.checked_mul(domains[v]));
            if let Some(total) = prod.filter(|&p| p <= 4096) {
                let _ = total;
                solve_exact_small_cyclic(&vars_c, &factors_c, unary, domains, &mut y_out)
            } else {
                solve_loopy_bp_component(
                    &vars_c,
                    &factors_c,
                    unary,
                    domains,
                    bp_max_iters,
                    bp_damping,
                    &mut y_out,
                )
            }
        };
        total_energy += comp_e;
    }

    (y_out, total_energy)
}

/// Evaluates `f_long(g(c))` directly on a candidate set of paths across all individuals.
fn eval_long_factors_on_paths(
    paths: &[Vec<(usize, usize)>],
    individuals: &[DualDecompIndividualInput],
    long_edges: &[LongRangeEdge],
    mendel_factors: &[MendelianTrioFactor],
) -> f64 {
    let mut sum = 0.0;
    for e in long_edges {
        let (k1u, k2u) = paths[e.ind_u][e.site_u];
        let (k1v, k2v) = paths[e.ind_v][e.site_v];
        let xu1 = individuals[e.ind_u].site_alleles[e.site_u][k1u] as usize;
        let xu2 = individuals[e.ind_u].site_alleles[e.site_u][k2u] as usize;
        let yv1 = individuals[e.ind_v].site_alleles[e.site_v][k1v] as usize;
        let yv2 = individuals[e.ind_v].site_alleles[e.site_v][k2v] as usize;
        let gu = xu1 * e.m_u + xu2;
        let gv = yv1 * e.m_v + yv2;
        let val = e.psi[gu * (e.m_v * e.m_v) + gv];
        if val == f64::NEG_INFINITY {
            return f64::NEG_INFINITY;
        }
        sum += val;
    }
    for mf in mendel_factors {
        let m = mf.num_alleles;
        let (kp1a, kp1b) = paths[mf.p1_ind][mf.site];
        let yp1 = individuals[mf.p1_ind].site_alleles[mf.site][kp1a] as usize * m
            + individuals[mf.p1_ind].site_alleles[mf.site][kp1b] as usize;
        let (koa, kob) = paths[mf.off_ind][mf.site];
        let yo = individuals[mf.off_ind].site_alleles[mf.site][koa] as usize * m
            + individuals[mf.off_ind].site_alleles[mf.site][kob] as usize;
        let val = if mf.selfing {
            mf.eval_selfing(yp1, yo)
        } else {
            let (kp2a, kp2b) = paths[mf.p2_ind][mf.site];
            let yp2 = individuals[mf.p2_ind].site_alleles[mf.site][kp2a] as usize * m
                + individuals[mf.p2_ind].site_alleles[mf.site][kp2b] as usize;
            mf.eval_trio(yp1, yp2, yo)
        };
        if val == f64::NEG_INFINITY {
            return f64::NEG_INFINITY;
        }
        sum += val;
    }
    sum
}

/// Computes soft phase posteriors (`ColorPhaseOverlayRecord`) along the phased copying path
/// via an exact `O(L)` 2-state phase-spin Forward-Backward pass `(k1, k2)` vs `(k2, k1)`.
fn build_phase_overlays(
    individuals: &[DualDecompIndividualInput],
    paths: &[Vec<(usize, usize)>],
    kernels_per_ind: &[Vec<crate::kernel::LogTransitionKernel>],
    long_edges: &[LongRangeEdge],
    mendel_factors: &[MendelianTrioFactor],
) -> Vec<ColorPhaseOverlayRecord> {
    let mut overlays = Vec::new();

    for (ind_idx, ind) in individuals.iter().enumerate() {
        let path = &paths[ind_idx];
        let l = path.len();
        let n = ind.log_pi.len();
        let kernels = &kernels_per_ind[ind_idx];

        // 2-state chain: state 0 = (k1, k2) as chosen, state 1 = (k2, k1) swapped
        let mut log_emit_2 = vec![[0.0f64; 2]; l];
        for t in 0..l {
            let (k1, k2) = path[t];
            log_emit_2[t][0] = ind.log_emissions[t][k1 * n + k2];
            log_emit_2[t][1] = ind.log_emissions[t][k2 * n + k1];
        }
        // Fold long-range cis/trans preferences evaluated against partners' chosen phases
        for e in long_edges {
            if e.ind_u == ind_idx && e.ind_v == ind_idx {
                let (k1v, k2v) = path[e.site_v];
                let yv1 = ind.site_alleles[e.site_v][k1v] as usize;
                let yv2 = ind.site_alleles[e.site_v][k2v] as usize;
                let gv = yv1 * e.m_v + yv2;
                let (k1u, k2u) = path[e.site_u];
                let xu1 = ind.site_alleles[e.site_u][k1u] as usize;
                let xu2 = ind.site_alleles[e.site_u][k2u] as usize;
                let d_v = e.m_v * e.m_v;
                log_emit_2[e.site_u][0] += e.psi[(xu1 * e.m_u + xu2) * d_v + gv];
                log_emit_2[e.site_u][1] += e.psi[(xu2 * e.m_u + xu1) * d_v + gv];

                let gu = xu1 * e.m_u + xu2;
                log_emit_2[e.site_v][0] += e.psi[gu * d_v + (yv1 * e.m_v + yv2)];
                log_emit_2[e.site_v][1] += e.psi[gu * d_v + (yv2 * e.m_v + yv1)];
            }
        }
        for mf in mendel_factors {
            if mf.off_ind == ind_idx {
                let m = mf.num_alleles;
                let (kp1a, kp1b) = path[mf.site];
                let _ = (kp1a, kp1b);
                let (p1a, p1b) = paths[mf.p1_ind][mf.site];
                let yp1 = individuals[mf.p1_ind].site_alleles[mf.site][p1a] as usize * m
                    + individuals[mf.p1_ind].site_alleles[mf.site][p1b] as usize;
                let (koa, kob) = path[mf.site];
                let xa = ind.site_alleles[mf.site][koa] as usize;
                let xb = ind.site_alleles[mf.site][kob] as usize;
                let y_as = xa * m + xb;
                let y_sw = xb * m + xa;
                if mf.selfing {
                    log_emit_2[mf.site][0] += mf.eval_selfing(yp1, y_as);
                    log_emit_2[mf.site][1] += mf.eval_selfing(yp1, y_sw);
                } else {
                    let (p2a, p2b) = paths[mf.p2_ind][mf.site];
                    let yp2 = individuals[mf.p2_ind].site_alleles[mf.site][p2a] as usize * m
                        + individuals[mf.p2_ind].site_alleles[mf.site][p2b] as usize;
                    log_emit_2[mf.site][0] += mf.eval_trio(yp1, yp2, y_as);
                    log_emit_2[mf.site][1] += mf.eval_trio(yp1, yp2, y_sw);
                }
            }
        }

        let mut trans_2 = vec![[[0.0f64; 2]; 2]; l.saturating_sub(1)];
        for t in 0..l.saturating_sub(1) {
            let (k1, k2) = path[t];
            let (k1p, k2p) = path[t + 1];
            let ker = &kernels[t];
            let cmap = &ind.intervals[t].class_map;
            let tr = |a_k: usize, b_k: usize| -> f64 {
                if a_k == b_k {
                    ker.l_stay[a_k]
                } else {
                    ker.l_jump[cmap[a_k] * ker.k + cmap[b_k]] + ker.pi_tilde[b_k]
                }
            };
            let stay_pair = tr(k1, k1p) + tr(k2, k2p);
            let swap_pair = tr(k1, k2p) + tr(k2, k1p);
            let (a0_0, a0_1) = (
                ind.site_alleles[t][k1] as usize,
                ind.site_alleles[t][k2] as usize,
            );
            let (a1_0, a1_1) = (
                ind.site_alleles[t + 1][k1p] as usize,
                ind.site_alleles[t + 1][k2p] as usize,
            );
            let adj_00 = ind.adj_factors[t]
                .as_ref()
                .map_or(0.0, |adj| adj.get(a0_0, a0_1, a1_0, a1_1));
            let adj_01 = ind.adj_factors[t]
                .as_ref()
                .map_or(0.0, |adj| adj.get(a0_0, a0_1, a1_1, a1_0));
            let adj_10 = ind.adj_factors[t]
                .as_ref()
                .map_or(0.0, |adj| adj.get(a0_1, a0_0, a1_0, a1_1));
            let adj_11 = ind.adj_factors[t]
                .as_ref()
                .map_or(0.0, |adj| adj.get(a0_1, a0_0, a1_1, a1_0));

            trans_2[t][0][0] = stay_pair + adj_00;
            trans_2[t][0][1] = swap_pair + adj_01;
            trans_2[t][1][0] = swap_pair + adj_10;
            trans_2[t][1][1] = stay_pair + adj_11;
        }

        // 2-state Forward-Backward in log space
        let mut fwd = vec![[0.0f64; 2]; l];
        fwd[0][0] = log_emit_2[0][0];
        fwd[0][1] = log_emit_2[0][1];
        for t in 1..l {
            for s_next in 0..2 {
                let p0 = fwd[t - 1][0] + trans_2[t - 1][0][s_next];
                let p1 = fwd[t - 1][1] + trans_2[t - 1][1][s_next];
                fwd[t][s_next] = logaddexp(p0, p1) + log_emit_2[t][s_next];
            }
        }
        let mut bwd = vec![[0.0f64; 2]; l];
        for t in (0..l.saturating_sub(1)).rev() {
            for s in 0..2 {
                let b0 = trans_2[t][s][0] + log_emit_2[t + 1][0] + bwd[t + 1][0];
                let b1 = trans_2[t][s][1] + log_emit_2[t + 1][1] + bwd[t + 1][1];
                bwd[t][s] = logaddexp(b0, b1);
            }
        }

        for t in 0..l {
            let (k1, k2) = path[t];
            let x1 = ind.site_alleles[t][k1];
            let x2 = ind.site_alleles[t][k2];
            let p_cis = if x1 == x2 {
                1.0
            } else {
                let l0 = fwd[t][0] + bwd[t][0];
                let l1 = fwd[t][1] + bwd[t][1];
                let z = logaddexp(l0, l1);
                if z.is_finite() {
                    (l0 - z).exp().clamp(0.0, 1.0)
                } else {
                    0.5
                }
            };

            let uid = ind
                .stable_uids
                .as_ref()
                .map(|u| u[t].clone())
                .unwrap_or_else(|| StableUid::new(format!("uid_site_{t}")));
            let aid = |allele: u16| -> AlleleId {
                ind.allele_ids
                    .as_ref()
                    .and_then(|v| v.get(t))
                    .and_then(|v| v.get(allele as usize))
                    .cloned()
                    .unwrap_or_else(|| AlleleId::new(format!("m{t}_a{allele}")))
            };

            overlays.push(ColorPhaseOverlayRecord {
                stable_uid: uid.clone(),
                allele_id: aid(x1),
                individual_id: ind.individual_id.clone(),
                hap_slot: 1,
                posterior_prob: p_cis,
                phase_block_id: ind.phase_block_id.clone(),
                source: "arrg_ls_dual_decomp".to_string(),
            });
            overlays.push(ColorPhaseOverlayRecord {
                stable_uid: uid,
                allele_id: aid(x2),
                individual_id: ind.individual_id.clone(),
                hap_slot: 2,
                posterior_prob: p_cis,
                phase_block_id: ind.phase_block_id.clone(),
                source: "arrg_ls_dual_decomp".to_string(),
            });
        }
    }

    overlays
}

/// Certified diploid phasing via Lagrangian dual decomposition (Appendix B, Algorithm 7),
/// coupling `Subproblem 1` (exact `O(L(K^2 N + N^2))` diploid Viterbi with `-lambda_t`) and
/// `Subproblem 2` (panel-independent factor graph over long-read/Hi-C edges and Mendelian trio
/// transmission factors `psi_Mendel(y_{P1,t}, y_{P2,t}, y_{O,t})`).
pub fn dual_decomposition_diploid_phasing(
    individuals: &[DualDecompIndividualInput],
    long_edges: &[LongRangeEdge],
    mendel_factors: &[MendelianTrioFactor],
    config: &DualDecompConfig,
) -> anyhow::Result<DualDecompOutput> {
    let n_ind = individuals.len();
    ensure!(n_ind > 0, "individuals must be non-empty");

    // Precompute kernels & validate inputs
    let mut kernels_per_ind = Vec::with_capacity(n_ind);
    for (idx, ind) in individuals.iter().enumerate() {
        let l = ind.log_emissions.len();
        let n = ind.log_pi.len();
        ensure!(l > 0 && n > 0, "individual {idx} empty emissions or pi");
        ensure!(ind.intervals.len() == l - 1, "ind {idx} intervals len");
        ensure!(ind.site_alleles.len() == l, "ind {idx} site_alleles len");
        ensure!(ind.num_alleles.len() == l, "ind {idx} num_alleles len");
        ensure!(ind.adj_factors.len() == l - 1, "ind {idx} adj_factors len");

        let max_lp = ind.log_pi.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mut pi: Vec<f64> = ind.log_pi.iter().map(|&v| (v - max_lp).exp()).collect();
        let sum_pi: f64 = pi.iter().sum();
        ensure!(sum_pi > 0.0, "ind {idx} log_pi invalid");
        for p in &mut pi {
            *p /= sum_pi;
        }
        kernels_per_ind.push(precompute_log_kernels(&ind.intervals, &pi, config.eps)?);
    }

    // Collect V_long variables `(ind_idx, site)` incident to any long-range or Mendelian factor
    let mut var_map: HashMap<(usize, usize), usize> = HashMap::new();
    let mut var_keys: Vec<(usize, usize)> = Vec::new();
    let mut var_domains: Vec<usize> = Vec::new();

    let mut register_var = |ind_idx: usize, site: usize| -> anyhow::Result<usize> {
        ensure!(ind_idx < n_ind, "individual index {ind_idx} out of bounds");
        ensure!(
            site < individuals[ind_idx].log_emissions.len(),
            "site {site} out of bounds for individual {ind_idx}"
        );
        if let Some(&vid) = var_map.get(&(ind_idx, site)) {
            return Ok(vid);
        }
        let m = individuals[ind_idx].num_alleles[site];
        let vid = var_keys.len();
        var_map.insert((ind_idx, site), vid);
        var_keys.push((ind_idx, site));
        var_domains.push(m * m);
        Ok(vid)
    };

    let mut factors: Vec<FactorNode> = Vec::with_capacity(long_edges.len() + mendel_factors.len());
    for e in long_edges {
        let vu = register_var(e.ind_u, e.site_u)?;
        let vv = register_var(e.ind_v, e.site_v)?;
        ensure!(
            e.m_u == individuals[e.ind_u].num_alleles[e.site_u]
                && e.m_v == individuals[e.ind_v].num_alleles[e.site_v],
            "long edge allele cardinality mismatch"
        );
        ensure!(
            e.psi.len() == (e.m_u * e.m_u) * (e.m_v * e.m_v),
            "long edge psi length mismatch"
        );
        factors.push(FactorNode {
            vars: vec![vu, vv],
            table: e.psi.clone(),
        });
    }

    let mut has_ordered_mendel = false;
    for mf in mendel_factors {
        if mf.ordered_parents {
            has_ordered_mendel = true;
        }
        let vp1 = register_var(mf.p1_ind, mf.site)?;
        let vo = register_var(mf.off_ind, mf.site)?;
        let m = mf.num_alleles;
        let d = m * m;
        if mf.selfing {
            let mut table = vec![0.0; d * d];
            for yp in 0..d {
                for yo in 0..d {
                    table[yp * d + yo] = mf.eval_selfing(yp, yo);
                }
            }
            factors.push(FactorNode {
                vars: vec![vp1, vo],
                table,
            });
        } else {
            let vp2 = register_var(mf.p2_ind, mf.site)?;
            let mut table = vec![0.0; d * d * d];
            for yp1 in 0..d {
                for yp2 in 0..d {
                    for yo in 0..d {
                        table[(yp1 * d + yp2) * d + yo] = mf.eval_trio(yp1, yp2, yo);
                    }
                }
            }
            factors.push(FactorNode {
                vars: vec![vp1, vp2, vo],
                table,
            });
        }
    }

    // Symmetry breaking is safe only when there are no ordered/multi-individual asymmetric couplings
    let use_sym_break = config.break_symmetry && n_ind == 1 && !has_ordered_mendel;

    // Trivial case: no long-range or Mendelian couplings
    if var_keys.is_empty() {
        let mut paths = Vec::with_capacity(n_ind);
        let mut allele_pairs = Vec::with_capacity(n_ind);
        let mut total_score = 0.0;
        for (idx, ind) in individuals.iter().enumerate() {
            let out = diploid_viterbi_with_kernels(
                &ind.log_emissions,
                &ind.log_pi,
                &ind.intervals,
                &kernels_per_ind[idx],
                &ind.site_alleles,
                &ind.num_alleles,
                &ind.adj_factors,
                &DiploidViterbiConfig {
                    break_symmetry: use_sym_break,
                    first_het_site: None,
                    checkpoint_stride: None,
                    eps: config.eps,
                },
            )?;
            total_score += out.best_score;
            let ap = out
                .path
                .iter()
                .enumerate()
                .map(|(t, &(k1, k2))| (ind.site_alleles[t][k1], ind.site_alleles[t][k2]))
                .collect();
            paths.push(out.path);
            allele_pairs.push(ap);
        }
        let phase_overlays = build_phase_overlays(
            individuals,
            &paths,
            &kernels_per_ind,
            long_edges,
            mendel_factors,
        );
        return Ok(DualDecompOutput {
            paths,
            allele_pairs,
            best_primal: total_score,
            best_dual: total_score,
            gap: 0.0,
            iterations: 1,
            converged: true,
            phase_overlays,
            dual_trace: vec![(total_score, total_score)],
        });
    }

    // Determine single-individual symmetry-break site t0 if enabled, and mirror it in Subproblem 2
    let mut forced_t0: Option<usize> = None;
    let mut sym_unary_mask: Vec<Vec<f64>> = var_domains.iter().map(|&d| vec![0.0; d]).collect();

    if use_sym_break {
        let ind = &individuals[0];
        let v_out = diploid_viterbi_with_kernels(
            &ind.log_emissions,
            &ind.log_pi,
            &ind.intervals,
            &kernels_per_ind[0],
            &ind.site_alleles,
            &ind.num_alleles,
            &ind.adj_factors,
            &DiploidViterbiConfig {
                break_symmetry: true,
                first_het_site: None,
                checkpoint_stride: None,
                eps: config.eps,
            },
        )?;
        forced_t0 = v_out.first_het_site;
        if let Some(t0) = forced_t0 {
            if let Some(&vid) = var_map.get(&(0, t0)) {
                let m = ind.num_alleles[t0];
                for x1 in 0..m {
                    for x2 in 0..m {
                        if x1 > x2 {
                            sym_unary_mask[vid][x1 * m + x2] = f64::NEG_INFINITY;
                        }
                    }
                }
            }
        }
    }

    let n_vars = var_keys.len();
    let mut lambda: Vec<Vec<f64>> = var_domains.iter().map(|&d| vec![0.0; d]).collect();
    let mut sub2_unary: Vec<Vec<f64>> = sym_unary_mask.clone();

    let mut p_best = f64::NEG_INFINITY;
    let mut l_best = f64::INFINITY;
    let mut c_best: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut dual_trace = Vec::new();
    let mut converged = false;
    let mut iterations = 0usize;
    let mut stagnation = 0usize;
    let mut step_gamma = config.polyak_gamma;

    // Pre-allocate shifted log_emissions per individual
    let mut shifted_emissions: Vec<Vec<Vec<f64>>> = individuals
        .iter()
        .map(|ind| ind.log_emissions.clone())
        .collect();

    for r in 0..config.max_iters.max(1) {
        iterations = r + 1;

        // Shift unary emissions by -lambda_t(g_t(k1, k2))
        for (vid, &(ind_idx, t)) in var_keys.iter().enumerate() {
            let ind = &individuals[ind_idx];
            let n = ind.log_pi.len();
            let m = ind.num_alleles[t];
            let alleles_t = &ind.site_alleles[t];
            let base_le = &ind.log_emissions[t];
            let dst_le = &mut shifted_emissions[ind_idx][t];
            for k1 in 0..n {
                let x1 = alleles_t[k1] as usize;
                for k2 in 0..n {
                    let x2 = alleles_t[k2] as usize;
                    let g = x1 * m + x2;
                    let orig = base_le[k1 * n + k2];
                    dst_le[k1 * n + k2] = if orig > f64::NEG_INFINITY {
                        orig - lambda[vid][g]
                    } else {
                        f64::NEG_INFINITY
                    };
                }
            }
        }

        // Subproblem 1: exact diploid Viterbi per individual
        let mut c_curr = Vec::with_capacity(n_ind);
        let mut v_hmm_total = 0.0;
        let mut f_hmm_total = 0.0;
        for (idx, ind) in individuals.iter().enumerate() {
            let out = diploid_viterbi_with_kernels(
                &shifted_emissions[idx],
                &ind.log_pi,
                &ind.intervals,
                &kernels_per_ind[idx],
                &ind.site_alleles,
                &ind.num_alleles,
                &ind.adj_factors,
                &DiploidViterbiConfig {
                    break_symmetry: use_sym_break,
                    first_het_site: forced_t0,
                    checkpoint_stride: None,
                    eps: config.eps,
                },
            )?;
            v_hmm_total += out.best_score;
            f_hmm_total += score_diploid_path(
                &out.path,
                &ind.log_emissions,
                &ind.log_pi,
                &ind.intervals,
                &kernels_per_ind[idx],
                &ind.site_alleles,
                &ind.adj_factors,
            );
            c_curr.push(out.path);
        }

        // Subproblem 2: panel-independent phase graph with unary = +lambda (plus optional sym mask)
        for vid in 0..n_vars {
            for g in 0..var_domains[vid] {
                sub2_unary[vid][g] = if sym_unary_mask[vid][g] == f64::NEG_INFINITY {
                    f64::NEG_INFINITY
                } else {
                    lambda[vid][g]
                };
            }
        }
        let (y_curr, v_long) = solve_phase_graph(
            &var_domains,
            &sub2_unary,
            &factors,
            config.bp_max_iters,
            config.bp_damping,
        );

        let l_curr = v_hmm_total + v_long;
        if l_curr < l_best - 1e-12 {
            l_best = l_curr;
            stagnation = 0;
        } else {
            if l_curr < l_best {
                l_best = l_curr;
            }
            stagnation += 1;
            if stagnation >= 10 {
                step_gamma = (step_gamma * 0.75).max(0.1);
                stagnation = 0;
            }
        }
        let f_long_curr = eval_long_factors_on_paths(&c_curr, individuals, long_edges, mendel_factors);
        let p_curr = if f_long_curr > f64::NEG_INFINITY {
            f_hmm_total + f_long_curr
        } else {
            f64::NEG_INFINITY
        };
        if p_curr > p_best || c_best.is_empty() {
            p_best = p_curr;
            c_best = c_curr.clone();
        }
        dual_trace.push((l_best, p_best));

        // Disagreement set D
        let mut disagree: Vec<(usize, usize, usize)> = Vec::new();
        for (vid, &(ind_idx, t)) in var_keys.iter().enumerate() {
            let m = individuals[ind_idx].num_alleles[t];
            let (k1, k2) = c_curr[ind_idx][t];
            let g_c = (individuals[ind_idx].site_alleles[t][k1] as usize) * m
                + (individuals[ind_idx].site_alleles[t][k2] as usize);
            let g_y = y_curr[vid];
            if g_c != g_y {
                disagree.push((vid, g_c, g_y));
            }
        }

        if disagree.is_empty() {
            p_best = p_best.max(l_curr);
            l_best = l_best.min(l_curr);
            converged = true;
            break;
        }

        if p_best.is_finite() && (l_best - p_best).max(0.0) <= config.gap_tol {
            converged = true;
            break;
        }

        // Polyak subgradient update
        let eta = if p_best.is_finite() {
            let gap_now = (l_curr - p_best).max(0.0);
            let raw = step_gamma * gap_now / (2.0 * (disagree.len() as f64));
            if raw > 1e-12 {
                raw
            } else {
                0.05 / ((r + 1) as f64).sqrt()
            }
        } else {
            1.0 / ((r + 1) as f64).sqrt()
        };

        for (vid, g_c, g_y) in disagree {
            lambda[vid][g_c] += eta;
            lambda[vid][g_y] -= eta;
        }
    }

    if c_best.is_empty() {
        bail!("dual decomposition failed to produce a primal path");
    }

    let gap = if converged {
        0.0
    } else {
        (l_best - p_best).max(0.0)
    };

    let allele_pairs: Vec<Vec<(u16, u16)>> = individuals
        .iter()
        .enumerate()
        .map(|(idx, ind)| {
            c_best[idx]
                .iter()
                .enumerate()
                .map(|(t, &(k1, k2))| (ind.site_alleles[t][k1], ind.site_alleles[t][k2]))
                .collect()
        })
        .collect();

    let phase_overlays = build_phase_overlays(
        individuals,
        &c_best,
        &kernels_per_ind,
        long_edges,
        mendel_factors,
    );

    Ok(DualDecompOutput {
        paths: c_best,
        allele_pairs,
        best_primal: p_best,
        best_dual: l_best,
        gap,
        iterations,
        converged,
        phase_overlays,
        dual_trace,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::viterbi::ReadLinkageObservation;

    fn make_het_panel_individual(
        id: &str,
        l: usize,
        panel_alleles: &[Vec<u16>],
        dosage_gls: &[Vec<f64>],
        recomb_rate: f64,
    ) -> DualDecompIndividualInput {
        let n = panel_alleles[0].len();
        let log_pi = vec![-(n as f64).ln(); n];
        let intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|_| IntervalSpec {
                k: 1,
                class_map: vec![0; n],
                omega: vec![recomb_rate],
            })
            .collect();
        let log_emissions: Vec<Vec<f64>> = (0..l)
            .map(|t| {
                let mut em = vec![0.0; n * n];
                for k1 in 0..n {
                    for k2 in 0..n {
                        let g = (panel_alleles[t][k1] + panel_alleles[t][k2]) as usize;
                        em[k1 * n + k2] = dosage_gls[t][g];
                    }
                }
                em
            })
            .collect();
        DualDecompIndividualInput {
            individual_id: IndividualId::new(id),
            stable_uids: None,
            allele_ids: None,
            phase_block_id: "pb_0".to_string(),
            log_emissions,
            log_pi,
            intervals,
            site_alleles: panel_alleles.to_vec(),
            num_alleles: vec![2; l],
            adj_factors: vec![None; l - 1],
        }
    }

    #[test]
    fn test_dual_decomp_read_backed_reaches_zero_gap() {
        // 6 sites, 4 panel haplotypes.
        // LD favors (h0, h1) = (0,0,0, 1,1,1) vs (1,1,1, 0,0,0) OR switch at midpoint,
        // while a long-range read spanning (1, 4) locks cis phase (0,1) at site 1 with (0,1) at site 4!
        let l = 6;
        let panel_alleles = vec![
            vec![0, 1, 0, 1],
            vec![0, 1, 0, 1],
            vec![0, 1, 1, 0],
            vec![0, 1, 1, 0],
            vec![0, 1, 0, 1],
            vec![0, 1, 0, 1],
        ];
        // Target is heterozygous (dosage=1) at sites 1 and 4, homozygous 0/0 at 0,2,3,5?
        // Wait: make all sites heterozygous (dosage=1), so LD has a switch-ambiguous midpoint,
        // and long-range read (1, 4) couples site 1 and site 4 in cis!
        let dosage_gls = vec![vec![-10.0, 0.0, -10.0]; l];
        let ind = make_het_panel_individual("ind_o", l, &panel_alleles, &dosage_gls, 0.2);

        // Long-range read spanning (1, 4) observing alleles (0, 0) on same molecule -> cis (0,1)+(0,1)
        let mol = ReadLinkageObservation {
            site_u_likelihoods: vec![0.99, 0.01],
            site_v_likelihoods: vec![0.99, 0.01],
            eps_trans: 0.01,
        };
        let psi = crate::viterbi::compute_read_pair_factor(&[mol], 2, 2).unwrap();
        let long_edges = vec![LongRangeEdge {
            ind_u: 0,
            site_u: 1,
            ind_v: 0,
            site_v: 4,
            m_u: 2,
            m_v: 2,
            psi,
        }];

        let out = dual_decomposition_diploid_phasing(
            &[ind],
            &long_edges,
            &[],
            &DualDecompConfig::default(),
        )
        .unwrap();

        assert_eq!(out.gap, 0.0, "expected gap == 0.0, got {}", out.gap);
        assert!(out.converged);
        // Site 1 and site 4 must be phased in cis: (0,1) and (0,1) or (1,0) and (1,0)
        assert_eq!(out.allele_pairs[0][1], out.allele_pairs[0][4]);
        assert!(!out.phase_overlays.is_empty());
    }

    #[test]
    fn test_dual_decomp_mendelian_trio_reaches_zero_gap() {
        // Joint trio phasing: P1, P2, and Offspring across 5 sites.
        // At sites 1 & 3, Offspring is het (0/1) with flat LD, P1 is hom 0/0 at site 1 & 1/1 at site 3,
        // P2 is hom 1/1 at site 1 & 0/0 at site 3.
        // Mendelian trio factor forces Offspring's ordered phase (maternal, paternal) = (0,1) at site 1
        // and (1,0) at site 3, bridging LD across the trio with gap == 0.0!
        let l = 5;
        let panel_alleles = vec![vec![0, 1, 0, 1]; l];
        let gl_00 = vec![0.0, -30.0, -60.0];
        let gl_01 = vec![-30.0, 0.0, -30.0];
        let gl_11 = vec![-60.0, -30.0, 0.0];

        let p1_gls = vec![
            gl_00.clone(),
            gl_00.clone(),
            gl_01.clone(),
            gl_11.clone(),
            gl_11.clone(),
        ];
        let p2_gls = vec![
            gl_11.clone(),
            gl_11.clone(),
            gl_01.clone(),
            gl_00.clone(),
            gl_00.clone(),
        ];
        let off_gls = vec![
            gl_01.clone(),
            gl_01.clone(),
            gl_01.clone(),
            gl_01.clone(),
            gl_01.clone(),
        ];

        let ind_p1 = make_het_panel_individual("P1", l, &panel_alleles, &p1_gls, 0.15);
        let ind_p2 = make_het_panel_individual("P2", l, &panel_alleles, &p2_gls, 0.15);
        let ind_off = make_het_panel_individual("O", l, &panel_alleles, &off_gls, 0.15);

        let mendel_factors: Vec<MendelianTrioFactor> = (0..l)
            .map(|t| MendelianTrioFactor {
                p1_ind: 0,
                p2_ind: 1,
                off_ind: 2,
                site: t,
                num_alleles: 2,
                selfing: false,
                ordered_parents: true,
                mendel_eps: 1e-4,
            })
            .collect();

        // Add a long-read edge on Offspring between site 0 and site 4 observing (0, 1)
        let mol = ReadLinkageObservation {
            site_u_likelihoods: vec![0.98, 0.02],
            site_v_likelihoods: vec![0.02, 0.98],
            eps_trans: 0.01,
        };
        let psi = crate::viterbi::compute_read_pair_factor(&[mol], 2, 2).unwrap();
        let long_edges = vec![LongRangeEdge {
            ind_u: 2,
            site_u: 0,
            ind_v: 2,
            site_v: 4,
            m_u: 2,
            m_v: 2,
            psi,
        }];

        let out = dual_decomposition_diploid_phasing(
            &[ind_p1, ind_p2, ind_off],
            &long_edges,
            &mendel_factors,
            &DualDecompConfig::default(),
        )
        .unwrap();

        assert_eq!(out.gap, 0.0, "expected trio gap == 0.0, got {}", out.gap);
        assert!(out.converged);
        // Offspring ordered (mat, pat): site 1 = (0, 1), site 3 = (1, 0), site 4 = (1, 0)
        assert_eq!(out.allele_pairs[2][1], (0, 1));
        assert_eq!(out.allele_pairs[2][3], (1, 0));
        assert_eq!(out.allele_pairs[2][4], (1, 0));
    }

    #[test]
    fn test_dual_decomp_cyclic_hic_triangle_reaches_zero_gap() {
        // 5 sites with a 3-node Hi-C triangle cycle among sites (0, 2, 4) -> tests exact small-cyclic solver!
        let l = 5;
        let panel_alleles = vec![
            vec![0, 1, 0, 1],
            vec![0, 1, 0, 1],
            vec![0, 1, 1, 0],
            vec![0, 1, 1, 0],
            vec![0, 1, 0, 1],
        ];
        let dosage_gls = vec![vec![-15.0, 0.0, -15.0]; l];
        let ind = make_het_panel_individual("ind_cyc", l, &panel_alleles, &dosage_gls, 0.2);

        let mol_cis = ReadLinkageObservation {
            site_u_likelihoods: vec![0.98, 0.02],
            site_v_likelihoods: vec![0.98, 0.02],
            eps_trans: 0.01,
        };
        let psi_cis = crate::viterbi::compute_read_pair_factor(&[mol_cis], 2, 2).unwrap();
        let long_edges = vec![
            LongRangeEdge {
                ind_u: 0,
                site_u: 0,
                ind_v: 0,
                site_v: 2,
                m_u: 2,
                m_v: 2,
                psi: psi_cis.clone(),
            },
            LongRangeEdge {
                ind_u: 0,
                site_u: 2,
                ind_v: 0,
                site_v: 4,
                m_u: 2,
                m_v: 2,
                psi: psi_cis.clone(),
            },
            LongRangeEdge {
                ind_u: 0,
                site_u: 0,
                ind_v: 0,
                site_v: 4,
                m_u: 2,
                m_v: 2,
                psi: psi_cis,
            },
        ];

        let out = dual_decomposition_diploid_phasing(
            &[ind],
            &long_edges,
            &[],
            &DualDecompConfig::default(),
        )
        .unwrap();
        assert_eq!(out.gap, 0.0);
        assert!(out.converged);
        assert_eq!(out.allele_pairs[0][0], out.allele_pairs[0][2]);
        assert_eq!(out.allele_pairs[0][2], out.allele_pairs[0][4]);
    }
}
