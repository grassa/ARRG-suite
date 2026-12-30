//! Fast Diploid Viterbi Phasing with Read-Backed Cis/Trans Factors
//! (Appendix B, Algorithms 5 and 6) and `sqrt(L)` memory checkpointing.

use crate::fb::IntervalSpec;
use crate::kernel::{compute_class_transition_kernel, compute_class_weights, LogTransitionKernel};
use anyhow::{bail, ensure};

/// Single-molecule read-backed linkage observation spanning two sites `u < v`
/// (Appendix B, Equation B.4).
#[derive(Debug, Clone)]
pub struct ReadLinkageObservation {
    /// Likelihoods `P_tilde_r(o_{r,u} | x)` for `x in 0..m_u`.
    pub site_u_likelihoods: Vec<f64>,
    /// Likelihoods `P_tilde_r(o_{r,v} | y)` for `y in 0..m_v`.
    pub site_v_likelihoods: Vec<f64>,
    /// Assay/distance-dependent chimera or trans-contact probability `eps_trans in [0, 0.5)`.
    pub eps_trans: f64,
}

/// Computes the pairwise cis/trans log factor `psi_{u,v}((x1, x2), (y1, y2))`
/// of shape `(m_u^2) x (m_v^2)` (row-major) from physical linkage molecules (Eq. B.4-B.5).
pub fn compute_read_pair_factor(
    molecules: &[ReadLinkageObservation],
    m_u: usize,
    m_v: usize,
) -> anyhow::Result<Vec<f64>> {
    ensure!(m_u > 0 && m_v > 0, "allele counts must be positive");
    let d_u = m_u * m_u;
    let d_v = m_v * m_v;
    let mut psi = vec![0.0; d_u * d_v];

    for (r_idx, mol) in molecules.iter().enumerate() {
        ensure!(
            mol.site_u_likelihoods.len() == m_u,
            "molecule {r_idx} u likelihoods len != m_u={m_u}"
        );
        ensure!(
            mol.site_v_likelihoods.len() == m_v,
            "molecule {r_idx} v likelihoods len != m_v={m_v}"
        );
        let eps = mol.eps_trans.clamp(0.0, 0.499999);
        let cis_w = 0.5 * (1.0 - eps);
        let trans_w = 0.5 * eps;

        for x1 in 0..m_u {
            let pu1 = mol.site_u_likelihoods[x1];
            for x2 in 0..m_u {
                let pu2 = mol.site_u_likelihoods[x2];
                let gu = x1 * m_u + x2;
                for y1 in 0..m_v {
                    let pv1 = mol.site_v_likelihoods[y1];
                    for y2 in 0..m_v {
                        let pv2 = mol.site_v_likelihoods[y2];
                        let gv = y1 * m_v + y2;
                        let lik = cis_w * (pu1 * pv1 + pu2 * pv2) + trans_w * (pu1 * pv2 + pu2 * pv1);
                        psi[gu * d_v + gv] += if lik > 0.0 {
                            lik.ln()
                        } else {
                            f64::NEG_INFINITY
                        };
                    }
                }
            }
        }
    }
    Ok(psi)
}

/// Adjacent `(t, t+1)` allele-pair cis/trans linkage factor `psi_{t,t+1}((x1, x2), (y1, y2))`.
#[derive(Debug, Clone)]
pub struct AdjacentFactor {
    pub m_t: usize,
    pub m_next: usize,
    /// Row-major `((x1 * m_t + x2) * (m_next * m_next)) + (y1 * m_next + y2)`.
    pub psi: Vec<f64>,
}

impl AdjacentFactor {
    pub fn from_molecules(
        molecules: &[ReadLinkageObservation],
        m_t: usize,
        m_next: usize,
    ) -> anyhow::Result<Self> {
        let psi = compute_read_pair_factor(molecules, m_t, m_next)?;
        Ok(Self { m_t, m_next, psi })
    }

    #[inline]
    pub fn get(&self, x1: usize, x2: usize, y1: usize, y2: usize) -> f64 {
        let gu = x1 * self.m_t + x2;
        let gv = y1 * self.m_next + y2;
        self.psi[gu * (self.m_next * self.m_next) + gv]
    }
}

/// Exact `O(K^2 + N)` subset-masked 1D Max-Plus operator (Appendix B, Algorithm 5).
///
/// Computes `u_out[k'] = max_{k in M} [v[k] + log P(k, k')]` and the maximizing
/// predecessor index `bp_out[k']` (`-1` if `u_out[k'] == -inf`), where `M` is
/// `active_subset` (or all `0..N` when `None`).
pub fn max_plus_1d(
    v: &[f64],
    active_subset: Option<&[usize]>,
    class_map: &[usize],
    kernel: &LogTransitionKernel,
    u_out: &mut [f64],
    bp_out: &mut [isize],
) {
    let n = v.len();
    let k_t = kernel.k;
    debug_assert_eq!(class_map.len(), n);
    debug_assert_eq!(u_out.len(), n);
    debug_assert_eq!(bp_out.len(), n);

    let mut a_max = vec![f64::NEG_INFINITY; k_t];
    let mut k_hat = vec![-1isize; k_t];

    // Step 1: Gather class maxima over M in O(|M|)
    match active_subset {
        Some(subset) => {
            for &k in subset {
                let vk = v[k];
                if vk > f64::NEG_INFINITY {
                    let a = class_map[k];
                    if vk > a_max[a] {
                        a_max[a] = vk;
                        k_hat[a] = k as isize;
                    }
                }
            }
        }
        None => {
            for k in 0..n {
                let vk = v[k];
                if vk > f64::NEG_INFINITY {
                    let a = class_map[k];
                    if vk > a_max[a] {
                        a_max[a] = vk;
                        k_hat[a] = k as isize;
                    }
                }
            }
        }
    }

    // Step 2: Class-to-class jump maxima in O(K^2)
    let mut s_max = vec![f64::NEG_INFINITY; k_t];
    let mut a_hat = vec![-1isize; k_t];
    for a in 0..k_t {
        let aa = a_max[a];
        if aa == f64::NEG_INFINITY {
            continue;
        }
        let l_row = &kernel.l_jump[a * k_t..(a + 1) * k_t];
        for b in 0..k_t {
            let lj = l_row[b];
            if lj > f64::NEG_INFINITY {
                let cand = aa + lj;
                if cand > s_max[b] {
                    s_max[b] = cand;
                    a_hat[b] = a as isize;
                }
            }
        }
    }

    // Step 3: Scatter jump branch to all targets in O(N)
    for kp in 0..n {
        let b = class_map[kp];
        let sb = s_max[b];
        let pt = kernel.pi_tilde[kp];
        if sb > f64::NEG_INFINITY && pt > f64::NEG_INFINITY && a_hat[b] >= 0 {
            u_out[kp] = sb + pt;
            bp_out[kp] = k_hat[a_hat[b] as usize];
        } else {
            u_out[kp] = f64::NEG_INFINITY;
            bp_out[kp] = -1;
        }
    }

    // Step 4: Evaluate stay branch only for k' in M in O(|M|)
    match active_subset {
        Some(subset) => {
            for &kp in subset {
                let vkp = v[kp];
                let ls = kernel.l_stay[kp];
                if vkp > f64::NEG_INFINITY && ls > f64::NEG_INFINITY {
                    let v_stay = vkp + ls;
                    if v_stay >= u_out[kp] {
                        u_out[kp] = v_stay;
                        bp_out[kp] = kp as isize;
                    }
                }
            }
        }
        None => {
            for kp in 0..n {
                let vkp = v[kp];
                let ls = kernel.l_stay[kp];
                if vkp > f64::NEG_INFINITY && ls > f64::NEG_INFINITY {
                    let v_stay = vkp + ls;
                    if v_stay >= u_out[kp] {
                        u_out[kp] = v_stay;
                        bp_out[kp] = kp as isize;
                    }
                }
            }
        }
    }
}

/// Exact `O(m_t^2 (K_t^2 N + N^2))` diploid Viterbi transition step (Appendix B, Algorithm 6),
/// reducing to `O(K_t^2 N + N^2)` when `adj_factor` is `None`.
#[allow(clippy::too_many_arguments)]
pub fn diploid_viterbi_step(
    delta_t: &[f64],
    n: usize,
    class_map: &[usize],
    kernel: &LogTransitionKernel,
    alleles_t: &[u16],
    m_t: usize,
    alleles_next: &[u16],
    adj_factor: Option<&AdjacentFactor>,
    delta_tilde_next: &mut [f64],
    bp_k1: &mut [isize],
    bp_k2: &mut [isize],
) {
    debug_assert_eq!(delta_t.len(), n * n);
    debug_assert_eq!(delta_tilde_next.len(), n * n);
    debug_assert_eq!(bp_k1.len(), n * n);
    debug_assert_eq!(bp_k2.len(), n * n);

    let mut col_in = vec![0.0; n];
    let mut col_out = vec![0.0; n];
    let mut col_bp = vec![0isize; n];
    let mut row_out = vec![0.0; n];
    let mut row_bp = vec![0isize; n];

    match adj_factor {
        None => {
            let mut h_mat = vec![f64::NEG_INFINITY; n * n];
            let mut p1_mat = vec![-1isize; n * n];

            // Sweep 1: columnwise over k1 for each k2
            for k2 in 0..n {
                for k1 in 0..n {
                    col_in[k1] = delta_t[k1 * n + k2];
                }
                max_plus_1d(&col_in, None, class_map, kernel, &mut col_out, &mut col_bp);
                for k1p in 0..n {
                    h_mat[k1p * n + k2] = col_out[k1p];
                    p1_mat[k1p * n + k2] = col_bp[k1p];
                }
            }

            // Sweep 2: rowwise over k2 for each k1'
            for k1p in 0..n {
                max_plus_1d(
                    &h_mat[k1p * n..(k1p + 1) * n],
                    None,
                    class_map,
                    kernel,
                    &mut row_out,
                    &mut row_bp,
                );
                for k2p in 0..n {
                    let idx = k1p * n + k2p;
                    delta_tilde_next[idx] = row_out[k2p];
                    let k2_star = row_bp[k2p];
                    bp_k2[idx] = k2_star;
                    bp_k1[idx] = if k2_star >= 0 {
                        p1_mat[k1p * n + (k2_star as usize)]
                    } else {
                        -1
                    };
                }
            }
        }
        Some(adj) => {
            // Partition haplotypes by allele x in 0..m_t
            let mut h_x: Vec<Vec<usize>> = vec![Vec::new(); m_t];
            for (k, &a) in alleles_t.iter().enumerate() {
                let ax = a as usize;
                if ax < m_t {
                    h_x[ax].push(k);
                }
            }

            delta_tilde_next.fill(f64::NEG_INFINITY);
            bp_k1.fill(-1);
            bp_k2.fill(-1);

            let mut h_mats: Vec<Vec<f64>> = vec![vec![f64::NEG_INFINITY; n * n]; m_t];
            let mut p1_mats: Vec<Vec<isize>> = vec![vec![-1isize; n * n]; m_t];

            // Sweep 1: for each x1 in A_t and k2 in 0..N
            for x1 in 0..m_t {
                if h_x[x1].is_empty() {
                    continue;
                }
                for k2 in 0..n {
                    for k1 in 0..n {
                        col_in[k1] = delta_t[k1 * n + k2];
                    }
                    max_plus_1d(
                        &col_in,
                        Some(&h_x[x1]),
                        class_map,
                        kernel,
                        &mut col_out,
                        &mut col_bp,
                    );
                    for k1p in 0..n {
                        h_mats[x1][k1p * n + k2] = col_out[k1p];
                        p1_mats[x1][k1p * n + k2] = col_bp[k1p];
                    }
                }
            }

            // Sweep 2: for each (x1, x2) in A_t^2 and k1' in 0..N
            for x1 in 0..m_t {
                if h_x[x1].is_empty() {
                    continue;
                }
                for x2 in 0..m_t {
                    if h_x[x2].is_empty() {
                        continue;
                    }
                    for k1p in 0..n {
                        let y1 = alleles_next[k1p] as usize;
                        max_plus_1d(
                            &h_mats[x1][k1p * n..(k1p + 1) * n],
                            Some(&h_x[x2]),
                            class_map,
                            kernel,
                            &mut row_out,
                            &mut row_bp,
                        );
                        for k2p in 0..n {
                            let u_val = row_out[k2p];
                            if u_val == f64::NEG_INFINITY {
                                continue;
                            }
                            let y2 = alleles_next[k2p] as usize;
                            let psi_val = adj.get(x1, x2, y1, y2);
                            if psi_val == f64::NEG_INFINITY {
                                continue;
                            }
                            let val = u_val + psi_val;
                            let idx = k1p * n + k2p;
                            if val > delta_tilde_next[idx] {
                                let k2_star = row_bp[k2p];
                                delta_tilde_next[idx] = val;
                                bp_k2[idx] = k2_star;
                                bp_k1[idx] = if k2_star >= 0 {
                                    p1_mats[x1][k1p * n + (k2_star as usize)]
                                } else {
                                    -1
                                };
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Configuration for `diploid_viterbi`.
#[derive(Debug, Clone)]
pub struct DiploidViterbiConfig {
    /// Break `(k1, k2) <-> (k2, k1)` label symmetry at the first informative het site `t_0`.
    pub break_symmetry: bool,
    /// Optional explicit index `t_0` for label symmetry breaking; auto-detected if `None`.
    pub first_het_site: Option<usize>,
    /// Optional checkpoint stride `B` (defaults to `ceil(sqrt(L))` for `O(sqrt(L) N^2)` peak memory).
    pub checkpoint_stride: Option<usize>,
    pub eps: f64,
}

impl Default for DiploidViterbiConfig {
    fn default() -> Self {
        Self {
            break_symmetry: true,
            first_het_site: None,
            checkpoint_stride: None,
            eps: 1e-15,
        }
    }
}

/// Output of `diploid_viterbi`.
#[derive(Debug, Clone)]
pub struct DiploidViterbiOutput {
    pub path: Vec<(usize, usize)>,
    pub best_score: f64,
    pub first_het_site: Option<usize>,
}

pub(crate) fn precompute_log_kernels(
    intervals: &[IntervalSpec],
    pi_from_log: &[f64],
    eps: f64,
) -> anyhow::Result<Vec<LogTransitionKernel>> {
    let n = pi_from_log.len();
    let mut kernels = Vec::with_capacity(intervals.len());
    for (t, iv) in intervals.iter().enumerate() {
        ensure!(iv.k > 0, "interval {t} must have k > 0");
        ensure!(iv.class_map.len() == n, "interval {t} class_map len != N");
        ensure!(iv.omega.len() == iv.k * iv.k, "interval {t} omega len != k^2");
        let w = compute_class_weights(&iv.class_map, iv.k, pi_from_log);
        for (a, &wa) in w.iter().enumerate() {
            ensure!(wa > 0.0, "interval {t} class {a} has zero weight");
        }
        let (e_diag, m_k) = compute_class_transition_kernel(&iv.omega, iv.k, &w, eps);
        kernels.push(LogTransitionKernel::from_kernel(
            &e_diag,
            &m_k,
            iv.k,
            &iv.class_map,
            &w,
            pi_from_log,
        ));
    }
    Ok(kernels)
}

fn detect_first_het_site(
    log_emissions: &[Vec<f64>],
    site_alleles: &[Vec<u16>],
    n: usize,
) -> Option<usize> {
    for (t, (le, al)) in log_emissions.iter().zip(site_alleles.iter()).enumerate() {
        let mut max_hom = f64::NEG_INFINITY;
        let mut max_het = f64::NEG_INFINITY;
        for k1 in 0..n {
            for k2 in 0..n {
                let s = le[k1 * n + k2];
                if al[k1] == al[k2] {
                    if s > max_hom {
                        max_hom = s;
                    }
                } else if s > max_het {
                    max_het = s;
                }
            }
        }
        if max_het > f64::NEG_INFINITY && max_het >= max_hom - 1e-9 {
            return Some(t);
        }
    }
    None
}

#[inline]
fn apply_symmetry_mask(delta: &mut [f64], alleles_t0: &[u16], n: usize) {
    for k1 in 0..n {
        let a1 = alleles_t0[k1];
        for k2 in 0..n {
            if a1 > alleles_t0[k2] {
                delta[k1 * n + k2] = f64::NEG_INFINITY;
            }
        }
    }
}

/// Exact diploid Viterbi solver using `sqrt(L)` checkpointing (`O(sqrt(L) N^2)` peak memory)
/// and optional adjacent read-backed cis/trans factors (Appendix B, Algorithm 6).
pub fn diploid_viterbi(
    log_emissions: &[Vec<f64>],
    log_pi: &[f64],
    intervals: &[IntervalSpec],
    site_alleles: &[Vec<u16>],
    num_alleles: &[usize],
    adj_factors: &[Option<AdjacentFactor>],
    config: &DiploidViterbiConfig,
) -> anyhow::Result<DiploidViterbiOutput> {
    let l = log_emissions.len();
    let n = log_pi.len();
    ensure!(l > 0, "log_emissions must be non-empty");
    ensure!(n > 0, "log_pi must be non-empty");
    ensure!(intervals.len() == l - 1, "intervals len != L-1");
    ensure!(site_alleles.len() == l, "site_alleles len != L");
    ensure!(num_alleles.len() == l, "num_alleles len != L");
    ensure!(adj_factors.len() == l - 1, "adj_factors len != L-1");

    for t in 0..l {
        ensure!(log_emissions[t].len() == n * n, "log_emissions[{t}] len != N^2");
        ensure!(site_alleles[t].len() == n, "site_alleles[{t}] len != N");
        if t + 1 < l {
            if let Some(ref adj) = adj_factors[t] {
                ensure!(
                    adj.m_t == num_alleles[t] && adj.m_next == num_alleles[t + 1],
                    "adj_factors[{t}] allele cardinalities mismatch"
                );
            }
        }
    }

    // Recover normalized linear weights pi for kernel construction
    let max_lp = log_pi.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut pi: Vec<f64> = log_pi.iter().map(|&v| (v - max_lp).exp()).collect();
    let sum_pi: f64 = pi.iter().sum();
    ensure!(sum_pi > 0.0, "log_pi weights sum to zero");
    for p in &mut pi {
        *p /= sum_pi;
    }

    let kernels = precompute_log_kernels(intervals, &pi, config.eps)?;
    diploid_viterbi_with_kernels(
        log_emissions,
        log_pi,
        intervals,
        &kernels,
        site_alleles,
        num_alleles,
        adj_factors,
        config,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn diploid_viterbi_with_kernels(
    log_emissions: &[Vec<f64>],
    log_pi: &[f64],
    intervals: &[IntervalSpec],
    kernels: &[LogTransitionKernel],
    site_alleles: &[Vec<u16>],
    num_alleles: &[usize],
    adj_factors: &[Option<AdjacentFactor>],
    config: &DiploidViterbiConfig,
) -> anyhow::Result<DiploidViterbiOutput> {
    let l = log_emissions.len();
    let n = log_pi.len();

    let t0 = if config.break_symmetry {
        config
            .first_het_site
            .or_else(|| detect_first_het_site(log_emissions, site_alleles, n))
    } else {
        None
    };

    let stride = config
        .checkpoint_stride
        .unwrap_or_else(|| ((l as f64).sqrt().ceil() as usize).max(1))
        .max(1);

    let mut checkpoints: Vec<Vec<f64>> = Vec::with_capacity(l / stride + 1);
    let mut delta = vec![0.0; n * n];
    for k1 in 0..n {
        for k2 in 0..n {
            delta[k1 * n + k2] = log_pi[k1] + log_pi[k2] + log_emissions[0][k1 * n + k2];
        }
    }
    if t0 == Some(0) {
        apply_symmetry_mask(&mut delta, &site_alleles[0], n);
    }

    let mut delta_next = vec![0.0; n * n];
    let mut dummy_bp1 = vec![0isize; n * n];
    let mut dummy_bp2 = vec![0isize; n * n];

    // Forward pass saving checkpoints every `stride` sites -> O(sqrt(L) N^2) memory
    for t in 0..l {
        if t % stride == 0 {
            checkpoints.push(delta.clone());
        }
        if t + 1 < l {
            diploid_viterbi_step(
                &delta,
                n,
                &intervals[t].class_map,
                &kernels[t],
                &site_alleles[t],
                num_alleles[t],
                &site_alleles[t + 1],
                adj_factors[t].as_ref(),
                &mut delta_next,
                &mut dummy_bp1,
                &mut dummy_bp2,
            );
            let le_next = &log_emissions[t + 1];
            for idx in 0..n * n {
                delta_next[idx] = if delta_next[idx] > f64::NEG_INFINITY
                    && le_next[idx] > f64::NEG_INFINITY
                {
                    delta_next[idx] + le_next[idx]
                } else {
                    f64::NEG_INFINITY
                };
            }
            if t0 == Some(t + 1) {
                apply_symmetry_mask(&mut delta_next, &site_alleles[t + 1], n);
            }
            std::mem::swap(&mut delta, &mut delta_next);
        }
    }

    // Best terminal state at t = L - 1
    let mut best_score = f64::NEG_INFINITY;
    let mut best_idx = 0usize;
    for (idx, &v) in delta.iter().enumerate() {
        if v > best_score {
            best_score = v;
            best_idx = idx;
        }
    }
    if !best_score.is_finite() {
        bail!("diploid Viterbi reached -inf at all terminal states");
    }

    let mut cur_k1 = best_idx / n;
    let mut cur_k2 = best_idx % n;
    let mut path = vec![(0usize, 0usize); l];
    path[l - 1] = (cur_k1, cur_k2);

    // Block-wise replay traceback using checkpoints -> at most B backpointer tables in memory
    let num_blocks = checkpoints.len();
    for b_idx in (0..num_blocks).rev() {
        let blk_start = b_idx * stride;
        let blk_end = ((b_idx + 1) * stride - 1).min(l - 1);
        let replay_end = (blk_end + 1).min(l - 1);
        let n_steps = replay_end - blk_start;

        let mut bp1_blk = vec![vec![-1isize; n * n]; n_steps];
        let mut bp2_blk = vec![vec![-1isize; n * n]; n_steps];
        delta.copy_from_slice(&checkpoints[b_idx]);

        for step in 0..n_steps {
            let t = blk_start + step;
            diploid_viterbi_step(
                &delta,
                n,
                &intervals[t].class_map,
                &kernels[t],
                &site_alleles[t],
                num_alleles[t],
                &site_alleles[t + 1],
                adj_factors[t].as_ref(),
                &mut delta_next,
                &mut bp1_blk[step],
                &mut bp2_blk[step],
            );
            let le_next = &log_emissions[t + 1];
            for idx in 0..n * n {
                delta_next[idx] = if delta_next[idx] > f64::NEG_INFINITY
                    && le_next[idx] > f64::NEG_INFINITY
                {
                    delta_next[idx] + le_next[idx]
                } else {
                    f64::NEG_INFINITY
                };
            }
            if t0 == Some(t + 1) {
                apply_symmetry_mask(&mut delta_next, &site_alleles[t + 1], n);
            }
            std::mem::swap(&mut delta, &mut delta_next);
        }

        // Traceback from replay_end down to blk_start
        for t in (blk_start..replay_end).rev() {
            let step = t - blk_start;
            let idx = cur_k1 * n + cur_k2;
            let pk1 = bp1_blk[step][idx];
            let pk2 = bp2_blk[step][idx];
            if pk1 < 0 || pk2 < 0 {
                bail!("broken backpointer at site {t} -> {}", t + 1);
            }
            cur_k1 = pk1 as usize;
            cur_k2 = pk2 as usize;
            path[t] = (cur_k1, cur_k2);
        }
    }

    Ok(DiploidViterbiOutput {
        path,
        best_score,
        first_het_site: t0,
    })
}

/// Evaluates the exact HMM objective `f_HMM(c_{1:L})` for a diploid copying path.
pub(crate) fn score_diploid_path(
    path: &[(usize, usize)],
    log_emissions: &[Vec<f64>],
    log_pi: &[f64],
    intervals: &[IntervalSpec],
    kernels: &[LogTransitionKernel],
    site_alleles: &[Vec<u16>],
    adj_factors: &[Option<AdjacentFactor>],
) -> f64 {
    let l = path.len();
    let n = log_pi.len();
    let (k1_0, k2_0) = path[0];
    let mut score = log_pi[k1_0] + log_pi[k2_0] + log_emissions[0][k1_0 * n + k2_0];
    for t in 0..l - 1 {
        let (k1, k2) = path[t];
        let (k1p, k2p) = path[t + 1];
        let ker = &kernels[t];
        let cmap = &intervals[t].class_map;
        let lp1 = if k1 == k1p {
            ker.l_stay[k1]
        } else {
            ker.l_jump[cmap[k1] * ker.k + cmap[k1p]] + ker.pi_tilde[k1p]
        };
        let lp2 = if k2 == k2p {
            ker.l_stay[k2]
        } else {
            ker.l_jump[cmap[k2] * ker.k + cmap[k2p]] + ker.pi_tilde[k2p]
        };
        score += lp1 + lp2 + log_emissions[t + 1][k1p * n + k2p];
        if let Some(ref adj) = adj_factors[t] {
            score += adj.get(
                site_alleles[t][k1] as usize,
                site_alleles[t][k2] as usize,
                site_alleles[t + 1][k1p] as usize,
                site_alleles[t + 1][k2p] as usize,
            );
        }
    }
    score
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kernel::dense_transition_matrix;
    use arrg_core::seeded_rng;
    use rand::Rng;

    #[test]
    fn test_max_plus_1d_matches_brute_force() {
        let mut rng = seeded_rng(123);
        let n = 12;
        let k = 3;
        let class_map: Vec<usize> = (0..n).map(|i| i % k).collect();
        let raw_pi: Vec<f64> = (0..n).map(|_| rng.random_range(0.5..2.0)).collect();
        let sum_pi: f64 = raw_pi.iter().sum();
        let pi: Vec<f64> = raw_pi.iter().map(|v| v / sum_pi).collect();
        let w = compute_class_weights(&class_map, k, &pi);
        let omega = vec![0.4, 0.05, 0.0, 0.1, 0.5, 0.2, 0.02, 0.15, 0.6];
        let (ed, mk) = compute_class_transition_kernel(&omega, k, &w, 1e-15);
        let kernel = LogTransitionKernel::from_kernel(&ed, &mk, k, &class_map, &w, &pi);
        let p_dense = dense_transition_matrix(&ed, &mk, k, &class_map, &w, &pi);

        let v: Vec<f64> = (0..n).map(|_| rng.random_range(-10.0..0.0)).collect();
        let subset = vec![1usize, 2, 4, 7, 10, 11];
        let mut u_fast = vec![0.0; n];
        let mut bp_fast = vec![-1isize; n];
        max_plus_1d(&v, Some(&subset), &class_map, &kernel, &mut u_fast, &mut bp_fast);

        for kp in 0..n {
            let mut best = f64::NEG_INFINITY;
            let mut best_k = -1isize;
            for &kk in &subset {
                let lp = p_dense[kk * n + kp].ln();
                let cand = v[kk] + lp;
                if cand > best {
                    best = cand;
                    best_k = kk as isize;
                }
            }
            assert!((u_fast[kp] - best).abs() < 1e-12);
            assert_eq!(bp_fast[kp], best_k);
        }
    }

    #[test]
    fn test_diploid_viterbi_exact_and_checkpoint_equivalence() {
        let mut rng = seeded_rng(321);
        let n = 5;
        let l = 11;
        let raw_pi: Vec<f64> = (0..n).map(|_| rng.random_range(0.5..2.0)).collect();
        let sum_pi: f64 = raw_pi.iter().sum();
        let pi: Vec<f64> = raw_pi.iter().map(|v| v / sum_pi).collect();
        let log_pi: Vec<f64> = pi.iter().map(|&p| p.ln()).collect();

        let intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|t| IntervalSpec {
                k: 2,
                class_map: (0..n).map(|h| (h + t) % 2).collect(),
                omega: vec![0.3, 0.05, 0.08, 0.4],
            })
            .collect();
        let site_alleles: Vec<Vec<u16>> = (0..l)
            .map(|t| (0..n).map(|k| ((t + k) % 2) as u16).collect())
            .collect();
        let num_alleles = vec![2usize; l];
        let log_emissions: Vec<Vec<f64>> = (0..l)
            .map(|_| (0..n * n).map(|_| rng.random_range(-4.0..0.0)).collect())
            .collect();

        let adj_factors: Vec<Option<AdjacentFactor>> = (0..l - 1)
            .map(|t| {
                if t % 2 == 0 {
                    let mol = ReadLinkageObservation {
                        site_u_likelihoods: vec![0.9, 0.1],
                        site_v_likelihoods: vec![0.85, 0.15],
                        eps_trans: 0.02,
                    };
                    Some(AdjacentFactor::from_molecules(&[mol], 2, 2).unwrap())
                } else {
                    None
                }
            })
            .collect();

        let kernels = precompute_log_kernels(&intervals, &pi, 1e-15).unwrap();

        // Compare stride=1 (full storage) vs sqrt(L) checkpointing (stride=4) vs stride=2
        let res_full = diploid_viterbi(
            &log_emissions,
            &log_pi,
            &intervals,
            &site_alleles,
            &num_alleles,
            &adj_factors,
            &DiploidViterbiConfig {
                break_symmetry: true,
                first_het_site: None,
                checkpoint_stride: Some(1),
                eps: 1e-15,
            },
        )
        .unwrap();

        let res_sqrt = diploid_viterbi(
            &log_emissions,
            &log_pi,
            &intervals,
            &site_alleles,
            &num_alleles,
            &adj_factors,
            &DiploidViterbiConfig {
                break_symmetry: true,
                first_het_site: None,
                checkpoint_stride: None,
                eps: 1e-15,
            },
        )
        .unwrap();

        assert!((res_full.best_score - res_sqrt.best_score).abs() < 1e-12);
        assert_eq!(res_full.path, res_sqrt.path);
        let eval_score = score_diploid_path(
            &res_sqrt.path,
            &log_emissions,
            &log_pi,
            &intervals,
            &kernels,
            &site_alleles,
            &adj_factors,
        );
        assert!((eval_score - res_sqrt.best_score).abs() < 1e-12);
    }
}
