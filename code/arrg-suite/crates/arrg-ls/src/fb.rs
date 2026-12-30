//! Arrangement-class lumpable Forward-Backward inference (Appendix A, Algorithm 4),
//! exact factored Kronecker diploid FB, polyploid coordinate-ascent peeling FB,
//! and structure-aware local ancestry painting.

use crate::kernel::{compute_class_transition_kernel, compute_class_weights};
use anyhow::{bail, ensure};
use arrg_core::logsumexp;

/// Per-interval structural class partition and class-to-class rate matrix.
#[derive(Debug, Clone)]
pub struct IntervalSpec {
    /// Number of populated local arrangement classes `K_t`.
    pub k: usize,
    /// Class index `c_t(k) in 0..k` for each active panel haplotype `k in 0..N`.
    pub class_map: Vec<usize>,
    /// Row-major `k x k` non-negative class switching rate matrix `Omega_t`.
    pub omega: Vec<f64>,
}

/// Precomputed interval kernel quantities reused across sweeps/passes.
#[derive(Debug, Clone)]
pub(crate) struct PrecomputedInterval {
    pub k: usize,
    pub class_map: Vec<usize>,
    pub class_weights: Vec<f64>,
    pub e_diag: Vec<f64>,
    pub m_k: Vec<f64>,
}

pub(crate) fn precompute_intervals(
    intervals: &[IntervalSpec],
    pi: &[f64],
    eps: f64,
) -> anyhow::Result<Vec<PrecomputedInterval>> {
    let n = pi.len();
    let mut out = Vec::with_capacity(intervals.len());
    for (t, iv) in intervals.iter().enumerate() {
        ensure!(iv.k > 0, "interval {t} must have k > 0");
        ensure!(
            iv.class_map.len() == n,
            "interval {t} class_map length {} != N={n}",
            iv.class_map.len()
        );
        ensure!(
            iv.omega.len() == iv.k * iv.k,
            "interval {t} omega length {} != k^2={}",
            iv.omega.len(),
            iv.k * iv.k
        );
        for (h, &c) in iv.class_map.iter().enumerate() {
            ensure!(c < iv.k, "interval {t} haplotype {h} class {c} >= k={}", iv.k);
        }
        let class_weights = compute_class_weights(&iv.class_map, iv.k, pi);
        for (a, &wa) in class_weights.iter().enumerate() {
            ensure!(
                wa > 0.0,
                "interval {t} class {a} has zero weight W_a; prune empty classes"
            );
        }
        let (e_diag, m_k) = compute_class_transition_kernel(&iv.omega, iv.k, &class_weights, eps);
        out.push(PrecomputedInterval {
            k: iv.k,
            class_map: iv.class_map.clone(),
            class_weights,
            e_diag,
            m_k,
        });
    }
    Ok(out)
}

/// Output of the haploid lumpable Forward-Backward pass (Algorithm 4).
#[derive(Debug, Clone)]
pub struct HaploidFbOutput {
    /// Emission-exclusive copying posteriors `gamma^{\t}_{t,k}` (`L * N`, row-major `[t * N + k]`).
    pub gamma_excl: Vec<f64>,
    /// Full-data copying posteriors `P(c_t = k | D_{1:L})` (`L * N`, row-major `[t * N + k]`).
    pub gamma_post: Vec<f64>,
    /// Per-site leave-one-marker-out predictive log-likelihood `ln(z_t) - ln(Z^{\t})`.
    pub loo_ll: Vec<f64>,
    /// Per-interval expected class jump counts `Xi_jump_t(a, b)` (`L - 1` matrices of size `K_t^2`).
    pub xi_jump: Vec<Vec<f64>>,
    /// Per-interval expected class stay counts `Xi_stay_t(a)` (`L - 1` vectors of size `K_t`).
    pub xi_stay: Vec<Vec<f64>>,
    /// Total marginal log-likelihood `sum_t ln z_t`.
    pub total_ll: f64,
}

/// Exact `O(K_t^2 + N)` per-interval haploid lumpable Forward-Backward pass (Appendix A, Alg. 4).
///
/// Rescales each site's emission vector internally by its maximum so arbitrarily small
/// or large emission scales never underflow or overflow while producing identical posteriors,
/// exact `loo_ll_t`, and exact `xi_jump`.
pub fn lumpable_forward_backward_haploid(
    emissions: &[Vec<f64>],
    pi: &[f64],
    intervals: &[IntervalSpec],
    eps: f64,
) -> anyhow::Result<HaploidFbOutput> {
    let l = emissions.len();
    let n = pi.len();
    ensure!(l > 0, "emissions must be non-empty");
    ensure!(n > 0, "panel weights pi must be non-empty");
    ensure!(
        intervals.len() == l - 1,
        "intervals length {} must equal L-1={}",
        intervals.len(),
        l - 1
    );
    let pi_sum: f64 = pi.iter().sum();
    ensure!(
        (pi_sum - 1.0).abs() < 1e-9 && pi.iter().all(|&p| p > 0.0),
        "pi must be strictly positive and sum to 1 (got sum={pi_sum})"
    );
    for (t, e_t) in emissions.iter().enumerate() {
        ensure!(
            e_t.len() == n,
            "emissions[{t}] length {} != N={n}",
            e_t.len()
        );
    }

    let pre = precompute_intervals(intervals, pi, eps)?;
    haploid_fb_with_precomputed(emissions, pi, &pre)
}

/// Convenience wrapper accepting log-emissions `log P(D_t | c_t = k)`.
pub fn lumpable_forward_backward_haploid_log(
    log_emissions: &[Vec<f64>],
    pi: &[f64],
    intervals: &[IntervalSpec],
    eps: f64,
) -> anyhow::Result<HaploidFbOutput> {
    let l = log_emissions.len();
    let n = pi.len();
    ensure!(l > 0, "log_emissions must be non-empty");
    let mut max_logs = Vec::with_capacity(l);
    let mut scaled_emit = Vec::with_capacity(l);
    for (t, le) in log_emissions.iter().enumerate() {
        ensure!(le.len() == n, "log_emissions[{t}] length {} != N={n}", le.len());
        let m = le.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        ensure!(m.is_finite(), "all log_emissions are -inf at site {t}");
        max_logs.push(m);
        scaled_emit.push(le.iter().map(|&v| (v - m).exp()).collect());
    }
    let mut out = lumpable_forward_backward_haploid(&scaled_emit, pi, intervals, eps)?;
    for (t, &m) in max_logs.iter().enumerate() {
        out.loo_ll[t] += m;
        out.total_ll += m;
    }
    Ok(out)
}

pub(crate) fn haploid_fb_with_precomputed(
    emissions: &[Vec<f64>],
    pi: &[f64],
    pre: &[PrecomputedInterval],
) -> anyhow::Result<HaploidFbOutput> {
    let l = emissions.len();
    let n = pi.len();

    let mut alpha_tilde = vec![0.0; l * n];
    alpha_tilde[..n].copy_from_slice(pi);
    let mut alpha = vec![0.0; l * n];
    let mut zs = vec![0.0; l];
    let mut log_scales = vec![0.0; l];
    let mut a_all: Vec<Vec<f64>> = Vec::with_capacity(l.saturating_sub(1));

    let mut total_ll = 0.0;
    let mut e_scaled = vec![0.0; n];

    // Forward pass (Algorithm 4, lines 5-12)
    for t in 0..l {
        let max_e = emissions[t]
            .iter()
            .copied()
            .fold(0.0_f64, |acc, v| if v > acc { v } else { acc });
        if max_e <= 0.0 || !max_e.is_finite() {
            bail!("invalid or zero emissions at site {t}");
        }
        let inv_scale = 1.0 / max_e;
        let log_s = max_e.ln();
        log_scales[t] = log_s;

        let at_row = &alpha_tilde[t * n..(t + 1) * n];
        let mut z_t = 0.0;
        for k in 0..n {
            let ek = emissions[t][k].max(0.0) * inv_scale;
            e_scaled[k] = ek;
            let prod = at_row[k] * ek;
            alpha[t * n + k] = prod;
            z_t += prod;
        }
        if z_t <= 0.0 || !z_t.is_finite() {
            bail!("zero forward normalizer z_t at site {t}");
        }
        zs[t] = z_t;
        total_ll += z_t.ln() + log_s;

        let inv_z = 1.0 / z_t;
        for k in 0..n {
            alpha[t * n + k] *= inv_z;
        }

        if t + 1 < l {
            let iv = &pre[t];
            let k_t = iv.k;
            let mut a_vec = vec![0.0; k_t];
            for k in 0..n {
                a_vec[iv.class_map[k]] += alpha[t * n + k];
            }
            let mut s_vec = vec![0.0; k_t];
            for a in 0..k_t {
                let aa = a_vec[a];
                if aa == 0.0 {
                    continue;
                }
                let row = &iv.m_k[a * k_t..(a + 1) * k_t];
                for b in 0..k_t {
                    s_vec[b] += aa * row[b];
                }
            }
            let next_base = (t + 1) * n;
            let cur_base = t * n;
            for k in 0..n {
                let b = iv.class_map[k];
                alpha_tilde[next_base + k] =
                    iv.e_diag[b] * alpha[cur_base + k] + (pi[k] / iv.class_weights[b]) * s_vec[b];
            }
            a_all.push(a_vec);
        }
    }

    // Backward pass + coupling outputs (Algorithm 4, lines 13-22)
    let mut beta = vec![1.0; n];
    let mut beta_next = vec![0.0; n];
    let mut beta_tilde = vec![0.0; n];
    let mut gamma_excl = vec![0.0; l * n];
    let mut gamma_post = vec![0.0; l * n];
    let mut loo_ll = vec![0.0; l];
    let mut xi_jump: Vec<Vec<f64>> = vec![Vec::new(); l.saturating_sub(1)];
    let mut xi_stay: Vec<Vec<f64>> = vec![Vec::new(); l.saturating_sub(1)];

    for t in (0..l).rev() {
        let base = t * n;
        let mut z_excl = 0.0;
        let mut z_post = 0.0;
        for k in 0..n {
            let ge = alpha_tilde[base + k] * beta[k];
            let gp = alpha[base + k] * beta[k];
            gamma_excl[base + k] = ge;
            gamma_post[base + k] = gp;
            z_excl += ge;
            z_post += gp;
        }
        if z_excl <= 0.0 || z_post <= 0.0 {
            bail!("zero backward normalizer at site {t}");
        }
        let inv_ze = 1.0 / z_excl;
        let inv_zp = 1.0 / z_post;
        for k in 0..n {
            gamma_excl[base + k] *= inv_ze;
            gamma_post[base + k] *= inv_zp;
        }
        loo_ll[t] = (zs[t].ln() + log_scales[t]) - z_excl.ln();

        if t > 0 {
            let iv = &pre[t - 1];
            let k_prev = iv.k;
            let inv_scale = (-log_scales[t]).exp();
            for k in 0..n {
                beta_tilde[k] = emissions[t][k].max(0.0) * inv_scale * beta[k];
            }
            let mut b_vec = vec![0.0; k_prev];
            for k in 0..n {
                let b = iv.class_map[k];
                b_vec[b] += pi[k] * beta_tilde[k];
            }
            for b in 0..k_prev {
                b_vec[b] /= iv.class_weights[b];
            }

            let mut r_vec = vec![0.0; k_prev];
            let mut jump_mat = vec![0.0; k_prev * k_prev];
            let inv_zt = 1.0 / zs[t];
            let a_prev = &a_all[t - 1];
            for a in 0..k_prev {
                let mut r_a = 0.0;
                let row = &iv.m_k[a * k_prev..(a + 1) * k_prev];
                for b in 0..k_prev {
                    let m_ab = row[b];
                    r_a += m_ab * b_vec[b];
                    jump_mat[a * k_prev + b] = inv_zt * m_ab * a_prev[a] * b_vec[b];
                }
                r_vec[a] = r_a;
            }
            xi_jump[t - 1] = jump_mat;

            let mut stay_vec = vec![0.0; k_prev];
            let prev_alpha = &alpha[(t - 1) * n..t * n];
            for k in 0..n {
                let a = iv.class_map[k];
                stay_vec[a] += prev_alpha[k] * beta_tilde[k];
            }
            for a in 0..k_prev {
                stay_vec[a] *= iv.e_diag[a] * inv_zt;
            }
            xi_stay[t - 1] = stay_vec;

            for k in 0..n {
                let a = iv.class_map[k];
                beta_next[k] = inv_zt * (iv.e_diag[a] * beta_tilde[k] + r_vec[a]);
            }
            std::mem::swap(&mut beta, &mut beta_next);
        }
    }

    Ok(HaploidFbOutput {
        gamma_excl,
        gamma_post,
        loo_ll,
        xi_jump,
        xi_stay,
        total_ll,
    })
}

/// Projects emission-exclusive haploid posteriors onto allele probabilities `pi^{ARRG}(g)` at one site.
pub fn exclusive_haploid_allele_priors(
    gamma_excl_site: &[f64],
    alleles: &[u16],
    num_alleles: usize,
) -> Vec<f64> {
    let mut priors = vec![0.0; num_alleles];
    for (&g, &a) in gamma_excl_site.iter().zip(alleles.iter()) {
        let idx = a as usize;
        if idx < num_alleles {
            priors[idx] += g;
        }
    }
    priors
}

/// Configuration for the diploid Kronecker Forward-Backward pass.
#[derive(Debug, Clone)]
pub struct DiploidFbConfig {
    pub eps: f64,
    /// Optional autozygous diagonal (`k1 == k2`) prior weight in `[0, 1]`.
    /// `0.0` (default) uses exact Kronecker product prior `pi_k1 * pi_k2`.
    pub autozygous_prior_weight: f64,
    /// Optional interval lengths (length `L - 1`) for length-weighted `F_ROH`.
    pub interval_lengths: Option<Vec<f64>>,
}

impl Default for DiploidFbConfig {
    fn default() -> Self {
        Self {
            eps: 1e-15,
            autozygous_prior_weight: 0.0,
            interval_lengths: None,
        }
    }
}

/// Output of the exact factored Kronecker diploid Forward-Backward pass.
#[derive(Debug, Clone)]
pub struct DiploidFbOutput {
    /// Emission-exclusive joint copying posteriors `gamma^{\t}_t(k1, k2)` (`L` vectors of size `N * N`).
    pub gamma_excl: Vec<Vec<f64>>,
    /// Emission-exclusive dosage priors `pi^{ARRG}_i(g)` for `g in 0..=2` if `panel_alleles` provided.
    pub pi_arrg_dosage: Option<Vec<Vec<f64>>>,
    /// Per-site leave-one-marker-out predictive log-likelihood `ln(z_t) - ln(Z^{\t})`.
    pub loo_ll: Vec<f64>,
    /// Per-interval expected class jump counts summed over both homologs (`L - 1` matrices of size `K_t^2`).
    pub xi_jump: Vec<Vec<f64>>,
    /// Per-site posterior probability of autozygosity / ROH (`sum_k P(c_t = (k, k) | D_{1:L})`).
    pub roh_posterior: Vec<f64>,
    /// Genome-wide inbreeding coefficient `F_ROH`.
    pub f_roh: f64,
    /// Total marginal log-likelihood `sum_t ln z_t`.
    pub total_ll: f64,
}

/// Applies 1D forward operator `u' = P^T u` on a vector of length `N` in `O(K^2 + N)`.
#[inline]
fn forward_1d_vec(
    u: &[f64],
    iv: &PrecomputedInterval,
    pi: &[f64],
    a_buf: &mut [f64],
    s_buf: &mut [f64],
    out: &mut [f64],
) {
    let n = u.len();
    let k_t = iv.k;
    a_buf[..k_t].fill(0.0);
    for k in 0..n {
        a_buf[iv.class_map[k]] += u[k];
    }
    s_buf[..k_t].fill(0.0);
    for a in 0..k_t {
        let aa = a_buf[a];
        if aa == 0.0 {
            continue;
        }
        let row = &iv.m_k[a * k_t..(a + 1) * k_t];
        for b in 0..k_t {
            s_buf[b] += aa * row[b];
        }
    }
    for k in 0..n {
        let b = iv.class_map[k];
        out[k] = iv.e_diag[b] * u[k] + (pi[k] / iv.class_weights[b]) * s_buf[b];
    }
}

/// Applies 1D backward operator `v = P u` on a vector of length `N` in `O(K^2 + N)`.
#[inline]
fn backward_1d_vec(
    u: &[f64],
    iv: &PrecomputedInterval,
    pi: &[f64],
    b_buf: &mut [f64],
    r_buf: &mut [f64],
    out: &mut [f64],
) {
    let n = u.len();
    let k_t = iv.k;
    b_buf[..k_t].fill(0.0);
    for k in 0..n {
        let b = iv.class_map[k];
        b_buf[b] += pi[k] * u[k];
    }
    for b in 0..k_t {
        b_buf[b] /= iv.class_weights[b];
    }
    r_buf[..k_t].fill(0.0);
    for a in 0..k_t {
        let row = &iv.m_k[a * k_t..(a + 1) * k_t];
        let mut r_a = 0.0;
        for b in 0..k_t {
            r_a += row[b] * b_buf[b];
        }
        r_buf[a] = r_a;
    }
    for k in 0..n {
        let a = iv.class_map[k];
        out[k] = iv.e_diag[a] * u[k] + r_buf[a];
    }
}

/// Exact factored Kronecker diploid Forward-Backward pass in `O(K_t^2 N + N^2)` per interval
/// (Appendix A, Section A.3).
///
/// Computes `\tilde{F}_{t+1} = P_t^T F_t P_t` and `B_t = z_{t+1}^{-1} P_t \tilde{B}_{t+1} P_t^T`
/// via two sequential 1D gather-transform-scatter sweeps, emitting exclusive genotype priors,
/// `loo_ll_t`, summed class jump expectations across both homologs, and diagonal (`k1 == k2`)
/// ROH / autozygosity posteriors plus `F_ROH`.
pub fn lumpable_forward_backward_diploid(
    emissions: &[Vec<f64>],
    pi: &[f64],
    intervals: &[IntervalSpec],
    panel_alleles: Option<&[Vec<u16>]>,
    config: &DiploidFbConfig,
) -> anyhow::Result<DiploidFbOutput> {
    let l = emissions.len();
    let n = pi.len();
    ensure!(l > 0, "emissions must be non-empty");
    ensure!(n > 0, "panel weights pi must be non-empty");
    ensure!(
        intervals.len() == l - 1,
        "intervals length {} must equal L-1={}",
        intervals.len(),
        l - 1
    );
    let pi_sum: f64 = pi.iter().sum();
    ensure!(
        (pi_sum - 1.0).abs() < 1e-9 && pi.iter().all(|&p| p > 0.0),
        "pi must be strictly positive and sum to 1"
    );
    for (t, e_t) in emissions.iter().enumerate() {
        ensure!(
            e_t.len() == n * n,
            "emissions[{t}] length {} != N^2={}",
            e_t.len(),
            n * n
        );
    }
    if let Some(pa) = panel_alleles {
        ensure!(pa.len() == l, "panel_alleles length {} != L={l}", pa.len());
        for (t, row) in pa.iter().enumerate() {
            ensure!(row.len() == n, "panel_alleles[{t}] length {} != N={n}", row.len());
        }
    }
    if let Some(ref lens) = config.interval_lengths {
        ensure!(
            lens.len() == l - 1,
            "interval_lengths len {} != L-1={}",
            lens.len(),
            l - 1
        );
    }

    let pre = precompute_intervals(intervals, pi, config.eps)?;
    let max_k = pre.iter().map(|p| p.k).max().unwrap_or(1);

    let w_roh = config.autozygous_prior_weight.clamp(0.0, 1.0);
    let mut f_tilde: Vec<Vec<f64>> = Vec::with_capacity(l);
    let mut f_post: Vec<Vec<f64>> = Vec::with_capacity(l);
    let mut t_sweeps: Vec<Vec<f64>> = Vec::with_capacity(l.saturating_sub(1));
    let mut f0 = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut val = (1.0 - w_roh) * pi[i] * pi[j];
            if i == j {
                val += w_roh * pi[i];
            }
            f0[i * n + j] = val;
        }
    }
    f_tilde.push(f0);

    let mut zs = vec![0.0; l];
    let mut log_scales = vec![0.0; l];
    let mut total_ll = 0.0;

    let mut a_mat = vec![0.0; n * max_k];
    let mut s_mat = vec![0.0; n * max_k];
    let mut a_buf = vec![0.0; max_k];
    let mut s_buf = vec![0.0; max_k];

    // Forward pass
    for t in 0..l {
        let max_e = emissions[t]
            .iter()
            .copied()
            .fold(0.0_f64, |acc, v| if v > acc { v } else { acc });
        if max_e <= 0.0 || !max_e.is_finite() {
            bail!("invalid or zero diploid emissions at site {t}");
        }
        let inv_scale = 1.0 / max_e;
        let log_s = max_e.ln();
        log_scales[t] = log_s;

        let ft = &f_tilde[t];
        let mut f_cur = vec![0.0; n * n];
        let mut z_t = 0.0;
        for idx in 0..n * n {
            let prod = ft[idx] * (emissions[t][idx].max(0.0) * inv_scale);
            f_cur[idx] = prod;
            z_t += prod;
        }
        if z_t <= 0.0 || !z_t.is_finite() {
            bail!("zero diploid forward normalizer z_t at site {t}");
        }
        zs[t] = z_t;
        total_ll += z_t.ln() + log_s;
        let inv_z = 1.0 / z_t;
        for v in &mut f_cur {
            *v *= inv_z;
        }

        if t + 1 < l {
            let iv = &pre[t];
            let k_t = iv.k;
            // Sweep 1 (columnwise on F_t: T = P^T F_t)
            a_mat[..n * k_t].fill(0.0);
            for k1 in 0..n {
                let a = iv.class_map[k1];
                let f_row = &f_cur[k1 * n..(k1 + 1) * n];
                for k2 in 0..n {
                    a_mat[k2 * k_t + a] += f_row[k2];
                }
            }
            s_mat[..n * k_t].fill(0.0);
            for k2 in 0..n {
                let a_row = &a_mat[k2 * k_t..(k2 + 1) * k_t];
                let s_row = &mut s_mat[k2 * k_t..(k2 + 1) * k_t];
                for a in 0..k_t {
                    let aa = a_row[a];
                    if aa == 0.0 {
                        continue;
                    }
                    let m_row = &iv.m_k[a * k_t..(a + 1) * k_t];
                    for b in 0..k_t {
                        s_row[b] += aa * m_row[b];
                    }
                }
            }
            let mut t_mat = vec![0.0; n * n];
            for k1p in 0..n {
                let b = iv.class_map[k1p];
                let e_b = iv.e_diag[b];
                let w_scale = pi[k1p] / iv.class_weights[b];
                let f_row = &f_cur[k1p * n..(k1p + 1) * n];
                let t_row = &mut t_mat[k1p * n..(k1p + 1) * n];
                for k2 in 0..n {
                    t_row[k2] = e_b * f_row[k2] + w_scale * s_mat[k2 * k_t + b];
                }
            }

            // Sweep 2 (rowwise on T: F_tilde_{t+1} = T P)
            let mut f_next = vec![0.0; n * n];
            for k1p in 0..n {
                forward_1d_vec(
                    &t_mat[k1p * n..(k1p + 1) * n],
                    iv,
                    pi,
                    &mut a_buf,
                    &mut s_buf,
                    &mut f_next[k1p * n..(k1p + 1) * n],
                );
            }
            t_sweeps.push(t_mat);
            f_tilde.push(f_next);
        }
        f_post.push(f_cur);
    }

    // Backward pass
    let mut beta = vec![1.0; n * n];
    let mut beta_tilde = vec![0.0; n * n];
    let mut u_mat = vec![0.0; n * n];
    let mut beta_prev = vec![0.0; n * n];
    let mut b_buf = vec![0.0; max_k];
    let mut r_buf = vec![0.0; max_k];

    let mut gamma_excl: Vec<Vec<f64>> = vec![Vec::new(); l];
    let mut loo_ll = vec![0.0; l];
    let mut xi_jump: Vec<Vec<f64>> = vec![Vec::new(); l.saturating_sub(1)];
    let mut roh_posterior = vec![0.0; l];
    let mut pi_arrg_dosage = panel_alleles.map(|_| vec![vec![0.0; 3]; l]);

    for t in (0..l).rev() {
        let ft = &f_tilde[t];
        let fp = &f_post[t];
        let mut ge = vec![0.0; n * n];
        let mut z_excl = 0.0;
        let mut z_post = 0.0;
        let mut diag_post_sum = 0.0;
        for idx in 0..n * n {
            let v = ft[idx] * beta[idx];
            ge[idx] = v;
            z_excl += v;
            z_post += fp[idx] * beta[idx];
        }
        if z_excl <= 0.0 || z_post <= 0.0 {
            bail!("zero diploid backward normalizer at site {t}");
        }
        let inv_ze = 1.0 / z_excl;
        for v in &mut ge {
            *v *= inv_ze;
        }
        for k in 0..n {
            diag_post_sum += fp[k * n + k] * beta[k * n + k];
        }
        roh_posterior[t] = (diag_post_sum / z_post).clamp(0.0, 1.0);
        loo_ll[t] = (zs[t].ln() + log_scales[t]) - z_excl.ln();

        if let (Some(pa), Some(ref mut out_pi)) = (panel_alleles, &mut pi_arrg_dosage) {
            let alleles_t = &pa[t];
            let mut d_priors = [0.0; 3];
            for k1 in 0..n {
                let a1 = alleles_t[k1] as usize;
                let ge_row = &ge[k1 * n..(k1 + 1) * n];
                for k2 in 0..n {
                    let g = a1 + alleles_t[k2] as usize;
                    if g <= 2 {
                        d_priors[g] += ge_row[k2];
                    }
                }
            }
            out_pi[t] = d_priors.to_vec();
        }
        gamma_excl[t] = ge;

        if t > 0 {
            let iv = &pre[t - 1];
            let k_prev = iv.k;
            let inv_scale = (-log_scales[t]).exp();
            let inv_zt = 1.0 / zs[t];
            for idx in 0..n * n {
                beta_tilde[idx] = emissions[t][idx].max(0.0) * inv_scale * beta[idx];
            }

            // Sweep 1 (rowwise on beta_tilde: U(k1', k2) = sum_{k2'} P(k2, k2') beta_tilde(k1', k2'))
            for k1p in 0..n {
                backward_1d_vec(
                    &beta_tilde[k1p * n..(k1p + 1) * n],
                    iv,
                    pi,
                    &mut b_buf,
                    &mut r_buf,
                    &mut u_mat[k1p * n..(k1p + 1) * n],
                );
            }

            // Class jump expectations across both homologs:
            // Homolog 1: A1(k2, a) = sum_{k1 in C_a} F_{t-1}(k1, k2),
            //            B1(k2, b) = (1/W_b) sum_{k1' in C_b} pi_{k1'} U(k1', k2)
            // Homolog 2: A2(k1', a) = sum_{k2 in C_a} T_{t-1}(k1', k2),
            //            B2(k1', b) = (1/W_b) sum_{k2' in C_b} pi_{k2'} beta_tilde(k1', k2')
            let f_prev = &f_post[t - 1];
            let t_mat = &t_sweeps[t - 1];
            a_mat[..n * k_prev].fill(0.0);
            s_mat[..n * k_prev].fill(0.0);
            for k1 in 0..n {
                let a = iv.class_map[k1];
                let p_k1 = pi[k1];
                let f_row = &f_prev[k1 * n..(k1 + 1) * n];
                let u_row = &u_mat[k1 * n..(k1 + 1) * n];
                for k2 in 0..n {
                    a_mat[k2 * k_prev + a] += f_row[k2];
                    s_mat[k2 * k_prev + a] += p_k1 * u_row[k2];
                }
            }
            for k2 in 0..n {
                for b in 0..k_prev {
                    s_mat[k2 * k_prev + b] /= iv.class_weights[b];
                }
            }

            let mut jump_mat = vec![0.0; k_prev * k_prev];
            for k2 in 0..n {
                let a_row = &a_mat[k2 * k_prev..(k2 + 1) * k_prev];
                let b_row = &s_mat[k2 * k_prev..(k2 + 1) * k_prev];
                for a in 0..k_prev {
                    let aa = a_row[a];
                    if aa == 0.0 {
                        continue;
                    }
                    for b in 0..k_prev {
                        jump_mat[a * k_prev + b] += aa * b_row[b];
                    }
                }
            }

            // Homolog 2 contribution
            a_mat[..n * k_prev].fill(0.0);
            s_mat[..n * k_prev].fill(0.0);
            for k1p in 0..n {
                let t_row = &t_mat[k1p * n..(k1p + 1) * n];
                let bt_row = &beta_tilde[k1p * n..(k1p + 1) * n];
                let a_row = &mut a_mat[k1p * k_prev..(k1p + 1) * k_prev];
                let b_row = &mut s_mat[k1p * k_prev..(k1p + 1) * k_prev];
                for k2 in 0..n {
                    let c = iv.class_map[k2];
                    a_row[c] += t_row[k2];
                    b_row[c] += pi[k2] * bt_row[k2];
                }
                for b in 0..k_prev {
                    b_row[b] /= iv.class_weights[b];
                }
                for a in 0..k_prev {
                    let aa = a_row[a];
                    if aa == 0.0 {
                        continue;
                    }
                    for b in 0..k_prev {
                        jump_mat[a * k_prev + b] += aa * b_row[b];
                    }
                }
            }
            for a in 0..k_prev {
                for b in 0..k_prev {
                    jump_mat[a * k_prev + b] *= iv.m_k[a * k_prev + b] * inv_zt;
                }
            }
            xi_jump[t - 1] = jump_mat;

            // Sweep 2 (columnwise on U: B_{t-1}(k1, k2) = z_t^{-1} sum_{k1'} P(k1, k1') U(k1', k2))
            s_mat[..n * k_prev].fill(0.0);
            for k1p in 0..n {
                let b = iv.class_map[k1p];
                let p_k1p = pi[k1p];
                let u_row = &u_mat[k1p * n..(k1p + 1) * n];
                for k2 in 0..n {
                    s_mat[k2 * k_prev + b] += p_k1p * u_row[k2];
                }
            }
            for k2 in 0..n {
                for b in 0..k_prev {
                    s_mat[k2 * k_prev + b] /= iv.class_weights[b];
                }
            }
            a_mat[..n * k_prev].fill(0.0);
            for k2 in 0..n {
                let b_row = &s_mat[k2 * k_prev..(k2 + 1) * k_prev];
                let r_row = &mut a_mat[k2 * k_prev..(k2 + 1) * k_prev];
                for a in 0..k_prev {
                    let m_row = &iv.m_k[a * k_prev..(a + 1) * k_prev];
                    let mut r_a = 0.0;
                    for b in 0..k_prev {
                        r_a += m_row[b] * b_row[b];
                    }
                    r_row[a] = r_a;
                }
            }
            for k1 in 0..n {
                let a = iv.class_map[k1];
                let ea = iv.e_diag[a];
                let u_row = &u_mat[k1 * n..(k1 + 1) * n];
                let bp_row = &mut beta_prev[k1 * n..(k1 + 1) * n];
                for k2 in 0..n {
                    bp_row[k2] = inv_zt * (ea * u_row[k2] + a_mat[k2 * k_prev + a]);
                }
            }
            std::mem::swap(&mut beta, &mut beta_prev);
        }
    }

    let f_roh = if let Some(ref lens) = config.interval_lengths {
        let mut num = 0.0;
        let mut den = 0.0;
        for (t, &len_t) in lens.iter().enumerate() {
            let w = len_t.max(0.0);
            num += w * 0.5 * (roh_posterior[t] + roh_posterior[t + 1]);
            den += w;
        }
        if den > 0.0 {
            num / den
        } else {
            roh_posterior.iter().sum::<f64>() / (l as f64)
        }
    } else {
        roh_posterior.iter().sum::<f64>() / (l as f64)
    };

    Ok(DiploidFbOutput {
        gamma_excl,
        pi_arrg_dosage,
        loo_ll,
        xi_jump,
        roh_posterior,
        f_roh,
        total_ll,
    })
}

/// Configuration for polyploid (`p_i in {3, 4}`) coordinate-ascent peeling FB.
#[derive(Debug, Clone)]
pub struct PolyploidPeelingConfig {
    pub ploidy: usize,
    pub max_sweeps: usize,
    pub tol: f64,
    pub eps: f64,
}

impl Default for PolyploidPeelingConfig {
    fn default() -> Self {
        Self {
            ploidy: 4,
            max_sweeps: 12,
            tol: 1e-6,
            eps: 1e-15,
        }
    }
}

/// Output of polyploid coordinate-ascent peeling FB.
#[derive(Debug, Clone)]
pub struct PolyploidFbOutput {
    /// Per-homolog emission-exclusive posteriors `q^{excl}_{h, t, k}` (`ploidy` vectors of `L * N`).
    pub homolog_gamma_excl: Vec<Vec<f64>>,
    /// Per-homolog full-data posteriors `q_{h, t, k}` (`ploidy` vectors of `L * N`).
    pub homolog_gamma_post: Vec<Vec<f64>>,
    /// Emission-exclusive dosage priors `pi^{ARRG}_i(g)` for `g in 0..=ploidy`.
    pub pi_arrg_dosage: Vec<Vec<f64>>,
    /// Per-site leave-one-marker-out predictive log-likelihood `ln sum_g P(D_t | g) pi^{ARRG}_i(g)`.
    pub loo_ll: Vec<f64>,
    /// Per-interval expected class jump counts summed across all `p_i` homologs.
    pub xi_jump: Vec<Vec<f64>>,
    pub sweeps_run: usize,
    pub converged: bool,
}

/// Polyploid coordinate-ascent homolog-peeling Forward-Backward (`O(p_i (K_t^2 + N))` per interval).
///
/// Supports `ploidy >= 2` (specifically designed for triploids `p_i = 3` and tetraploids `p_i = 4`).
/// Each coordinate-ascent sweep holds the marginal posteriors of the other `p_i - 1` homologs fixed,
/// convolves their alternate-allele probabilities in `O(p_i^2)` to form effective haploid
/// emissions, and runs `O(K_t^2 + N)` lumpable haploid FB on the active homolog.
pub fn polyploid_peeling_fb(
    dosage_log_gls: &[Vec<f64>],
    panel_alleles: &[Vec<u16>],
    pi: &[f64],
    intervals: &[IntervalSpec],
    config: &PolyploidPeelingConfig,
) -> anyhow::Result<PolyploidFbOutput> {
    let p = config.ploidy;
    let l = dosage_log_gls.len();
    let n = pi.len();
    ensure!(p >= 2, "polyploid_peeling_fb requires ploidy >= 2");
    ensure!(l > 0, "dosage_log_gls must be non-empty");
    ensure!(n > 0, "pi must be non-empty");
    ensure!(panel_alleles.len() == l, "panel_alleles length != L");
    ensure!(intervals.len() == l - 1, "intervals length != L-1");

    for (t, gl) in dosage_log_gls.iter().enumerate() {
        ensure!(
            gl.len() == p + 1,
            "dosage_log_gls[{t}] length {} != ploidy+1={}",
            gl.len(),
            p + 1
        );
        ensure!(panel_alleles[t].len() == n, "panel_alleles[{t}] length != N");
        for &a in &panel_alleles[t] {
            ensure!(a <= 1, "biallelic alleles (0/1) expected at site {t}, got {a}");
        }
    }

    let pre = precompute_intervals(intervals, pi, config.eps)?;

    // Initialize marginal posteriors q[h] with dosage-informed symmetry breaking
    // at the first informative variable site so heterozygous dosages separate across homologs.
    let mut q_post: Vec<Vec<f64>> = Vec::with_capacity(p);
    let first_var_site = (0..l).find(|&t| {
        let has_0 = panel_alleles[t].iter().any(|&a| a == 0);
        let has_1 = panel_alleles[t].iter().any(|&a| a == 1);
        has_0 && has_1
    });
    let g_map_t0 = first_var_site
        .and_then(|t0| {
            dosage_log_gls[t0]
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap_or(std::cmp::Ordering::Equal))
                .map(|(g, _)| g)
        })
        .unwrap_or(p / 2);

    for h in 0..p {
        let mut qh = vec![0.0; l * n];
        let target_a_t0: Option<u16> = if first_var_site.is_some() && g_map_t0 > 0 && g_map_t0 < p {
            Some(if h < g_map_t0 { 1 } else { 0 })
        } else {
            None
        };
        for t in 0..l {
            let mut sum = 0.0;
            for k in 0..n {
                let mut w = pi[k] * (1.0 + 0.05 * (((h * 11 + k * 7 + t) % 5) as f64) / 4.0);
                if let (Some(t0), Some(ta)) = (first_var_site, target_a_t0) {
                    if panel_alleles[t0][k] == ta {
                        w *= 4.0;
                    }
                }
                qh[t * n + k] = w;
                sum += w;
            }
            for k in 0..n {
                qh[t * n + k] /= sum;
            }
        }
        q_post.push(qh);
    }

    let mut q_excl: Vec<Vec<f64>> = vec![vec![0.0; l * n]; p];
    let mut xi_by_h: Vec<Vec<Vec<f64>>> = vec![Vec::new(); p];
    let mut emit_h = vec![vec![0.0; n]; l];
    let mut sweeps_run = 0;
    let mut converged = false;

    for _sweep in 0..config.max_sweeps.max(1) {
        sweeps_run += 1;
        let mut max_delta = 0.0_f64;

        for h in 0..p {
            // Compute peeled effective emissions for homolog h at every site t
            for t in 0..l {
                // Convolve alternate-allele probabilities of the other p - 1 homologs
                let mut dist = vec![0.0; p];
                dist[0] = 1.0;
                for hp in 0..p {
                    if hp == h {
                        continue;
                    }
                    let q_slice = &q_post[hp][t * n..(t + 1) * n];
                    let p_alt: f64 = q_slice
                        .iter()
                        .zip(panel_alleles[t].iter())
                        .filter(|&(_, &a)| a == 1)
                        .map(|(&q, _)| q)
                        .sum::<f64>()
                        .clamp(0.0, 1.0);
                    let p_ref = 1.0 - p_alt;
                    for d in (1..p).rev() {
                        dist[d] = dist[d] * p_ref + dist[d - 1] * p_alt;
                    }
                    dist[0] *= p_ref;
                }

                let gl = &dosage_log_gls[t];
                let m_gl = gl.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let mut e0 = 0.0;
                let mut e1 = 0.0;
                for d in 0..p {
                    let pd = dist[d];
                    if pd > 0.0 {
                        if gl[d].is_finite() {
                            e0 += pd * (gl[d] - m_gl).exp();
                        }
                        if gl[d + 1].is_finite() {
                            e1 += pd * (gl[d + 1] - m_gl).exp();
                        }
                    }
                }
                let e0 = e0.max(1e-300);
                let e1 = e1.max(1e-300);
                for k in 0..n {
                    emit_h[t][k] = if panel_alleles[t][k] == 0 { e0 } else { e1 };
                }
            }

            let out_h = haploid_fb_with_precomputed(&emit_h, pi, &pre)?;
            for i in 0..l * n {
                let d = (out_h.gamma_post[i] - q_post[h][i]).abs();
                if d > max_delta {
                    max_delta = d;
                }
            }
            q_post[h] = out_h.gamma_post;
            q_excl[h] = out_h.gamma_excl;
            xi_by_h[h] = out_h.xi_jump;
        }

        if max_delta < config.tol {
            converged = true;
            break;
        }
    }

    // Compute emission-exclusive dosage priors and calibrated LOO predictive LL per site
    let mut pi_arrg_dosage = Vec::with_capacity(l);
    let mut loo_ll = Vec::with_capacity(l);
    for t in 0..l {
        let mut dist = vec![0.0; p + 1];
        dist[0] = 1.0;
        for h in 0..p {
            let q_slice = &q_excl[h][t * n..(t + 1) * n];
            let p_alt: f64 = q_slice
                .iter()
                .zip(panel_alleles[t].iter())
                .filter(|&(_, &a)| a == 1)
                .map(|(&q, _)| q)
                .sum::<f64>()
                .clamp(0.0, 1.0);
            let p_ref = 1.0 - p_alt;
            for d in (1..=p).rev() {
                dist[d] = dist[d] * p_ref + dist[d - 1] * p_alt;
            }
            dist[0] *= p_ref;
        }
        let terms: Vec<f64> = (0..=p)
            .map(|g| {
                if dist[g] > 0.0 && dosage_log_gls[t][g].is_finite() {
                    dosage_log_gls[t][g] + dist[g].ln()
                } else {
                    f64::NEG_INFINITY
                }
            })
            .collect();
        loo_ll.push(logsumexp(&terms));
        pi_arrg_dosage.push(dist);
    }

    // Sum class jump expectations across all p_i homologs
    let mut xi_jump: Vec<Vec<f64>> = Vec::with_capacity(l.saturating_sub(1));
    for t in 0..l.saturating_sub(1) {
        let sz = pre[t].k * pre[t].k;
        let mut sum_mat = vec![0.0; sz];
        for h in 0..p {
            for idx in 0..sz {
                sum_mat[idx] += xi_by_h[h][t][idx];
            }
        }
        xi_jump.push(sum_mat);
    }

    Ok(PolyploidFbOutput {
        homolog_gamma_excl: q_excl,
        homolog_gamma_post: q_post,
        pi_arrg_dosage,
        loo_ll,
        xi_jump,
        sweeps_run,
        converged,
    })
}

/// Configuration for structure-aware Local Ancestry Inference (LAI).
#[derive(Debug, Clone)]
pub struct LaiConfig {
    /// Number of ancestry populations `P_anc`.
    pub num_pops: usize,
    /// Ancestry population index `0..num_pops` for each reference haplotype `k in 0..N`.
    pub pop_of_hap: Vec<usize>,
    /// Per-interval local karyotype index for each haplotype (`(L-1) x N`).
    pub karyotypes_per_interval: Vec<Vec<usize>>,
    /// Per-interval `P_anc x P_anc` ancestry switching rate matrix (`(L-1) x P_anc^2`).
    pub pop_switch_rates: Vec<Vec<f64>>,
    /// Per-interval heterokaryotypic recombination modifier `kappa in [0, 1]` (applied when `g_a != g_b`).
    pub heterokaryotype_kappa: Vec<f64>,
    /// If `true`, runs exact Kronecker diploid LAI; if `false`, runs haploid LAI.
    pub diploid: bool,
    pub eps: f64,
}

/// Output of structure-aware Local Ancestry Inference (`local_ancestry_paint`).
#[derive(Debug, Clone)]
pub struct LaiOutput {
    /// Full-data ancestry posterior per site (`L` vectors of length `num_pops`, summing to 1.0).
    pub ancestry_posteriors: Vec<Vec<f64>>,
    /// Emission-exclusive ancestry posterior per site (`L` vectors of length `num_pops`).
    pub ancestry_excl_posteriors: Vec<Vec<f64>>,
    /// Per-interval expected admixture jump matrix (`L - 1` row-major `num_pops x num_pops` matrices),
    /// marginalized over karyotypes for `rmap` Source 3.
    pub admixture_jumps: Vec<Vec<f64>>,
    /// Per-site LOO predictive log-likelihood.
    pub loo_ll: Vec<f64>,
    pub total_ll: f64,
}

/// Structure-aware Local Ancestry Inference parameterizing CTMC classes as
/// `(ancestry_pop, karyotype)` (Extensions Part 2 / Section 1).
///
/// Reuses `lumpable_forward_backward_haploid` or `lumpable_forward_backward_diploid`,
/// suppressing switches across heterokaryotypic structural breakpoints via `kappa`
/// and returning per-site ancestry posteriors + `rmap` Source 3 admixture jump counts.
pub fn local_ancestry_paint(
    emissions: &[Vec<f64>],
    pi: &[f64],
    config: &LaiConfig,
) -> anyhow::Result<LaiOutput> {
    let l = emissions.len();
    let n = pi.len();
    let p_anc = config.num_pops;
    ensure!(l > 0, "emissions must be non-empty");
    ensure!(n > 0, "pi must be non-empty");
    ensure!(p_anc > 0, "num_pops must be > 0");
    ensure!(config.pop_of_hap.len() == n, "pop_of_hap length != N");
    ensure!(
        config.karyotypes_per_interval.len() == l - 1,
        "karyotypes_per_interval len != L-1"
    );
    ensure!(
        config.pop_switch_rates.len() == l - 1,
        "pop_switch_rates len != L-1"
    );
    ensure!(
        config.heterokaryotype_kappa.len() == l - 1,
        "heterokaryotype_kappa len != L-1"
    );
    for (k, &pop) in config.pop_of_hap.iter().enumerate() {
        ensure!(pop < p_anc, "hap {k} pop {pop} >= num_pops={p_anc}");
    }

    // Build populated (pop, karyotype) classes per interval
    let mut intervals = Vec::with_capacity(l - 1);
    let mut class_pops_per_iv: Vec<Vec<usize>> = Vec::with_capacity(l - 1);

    for t in 0..l - 1 {
        ensure!(
            config.karyotypes_per_interval[t].len() == n,
            "karyotypes_per_interval[{t}] len != N"
        );
        ensure!(
            config.pop_switch_rates[t].len() == p_anc * p_anc,
            "pop_switch_rates[{t}] len != P_anc^2"
        );
        let kappa_het = config.heterokaryotype_kappa[t].clamp(0.0, 1.0);
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        let mut class_map = vec![0; n];
        for h in 0..n {
            let key = (config.pop_of_hap[h], config.karyotypes_per_interval[t][h]);
            let cid = match pairs.iter().position(|&x| x == key) {
                Some(idx) => idx,
                None => {
                    pairs.push(key);
                    pairs.len() - 1
                }
            };
            class_map[h] = cid;
        }
        let k_t = pairs.len();
        let mut omega = vec![0.0; k_t * k_t];
        let rates = &config.pop_switch_rates[t];
        for a in 0..k_t {
            let (pa, ga) = pairs[a];
            for b in 0..k_t {
                let (pb, gb) = pairs[b];
                let kappa = if ga == gb { 1.0 } else { kappa_het };
                omega[a * k_t + b] = rates[pa * p_anc + pb].max(0.0) * kappa;
            }
        }
        class_pops_per_iv.push(pairs.into_iter().map(|(p, _)| p).collect());
        intervals.push(IntervalSpec {
            k: k_t,
            class_map,
            omega,
        });
    }

    if !config.diploid {
        let fb = lumpable_forward_backward_haploid(emissions, pi, &intervals, config.eps)?;
        let mut ancestry_posteriors = vec![vec![0.0; p_anc]; l];
        let mut ancestry_excl_posteriors = vec![vec![0.0; p_anc]; l];
        for t in 0..l {
            for h in 0..n {
                let pop = config.pop_of_hap[h];
                ancestry_posteriors[t][pop] += fb.gamma_post[t * n + h];
                ancestry_excl_posteriors[t][pop] += fb.gamma_excl[t * n + h];
            }
        }
        let mut admixture_jumps = Vec::with_capacity(l - 1);
        for t in 0..l - 1 {
            let k_t = intervals[t].k;
            let cpops = &class_pops_per_iv[t];
            let mut pop_mat = vec![0.0; p_anc * p_anc];
            for a in 0..k_t {
                for b in 0..k_t {
                    pop_mat[cpops[a] * p_anc + cpops[b]] += fb.xi_jump[t][a * k_t + b];
                }
            }
            admixture_jumps.push(pop_mat);
        }
        Ok(LaiOutput {
            ancestry_posteriors,
            ancestry_excl_posteriors,
            admixture_jumps,
            loo_ll: fb.loo_ll,
            total_ll: fb.total_ll,
        })
    } else {
        let fb = lumpable_forward_backward_diploid(
            emissions,
            pi,
            &intervals,
            None,
            &DiploidFbConfig {
                eps: config.eps,
                ..Default::default()
            },
        )?;
        let mut ancestry_posteriors = vec![vec![0.0; p_anc]; l];
        let mut ancestry_excl_posteriors = vec![vec![0.0; p_anc]; l];
        // For diploid, compute full-data posterior marginal from gamma_excl and site emissions
        for t in 0..l {
            let ge = &fb.gamma_excl[t];
            let em = &emissions[t];
            let mut z = 0.0;
            for k1 in 0..n {
                let p1 = config.pop_of_hap[k1];
                for k2 in 0..n {
                    let idx = k1 * n + k2;
                    let p2 = config.pop_of_hap[k2];
                    let g_e = ge[idx];
                    ancestry_excl_posteriors[t][p1] += 0.5 * g_e;
                    ancestry_excl_posteriors[t][p2] += 0.5 * g_e;
                    let g_p = g_e * em[idx].max(0.0);
                    ancestry_posteriors[t][p1] += 0.5 * g_p;
                    ancestry_posteriors[t][p2] += 0.5 * g_p;
                    z += g_p;
                }
            }
            if z > 0.0 {
                for p in 0..p_anc {
                    ancestry_posteriors[t][p] /= z;
                }
            }
        }
        let mut admixture_jumps = Vec::with_capacity(l - 1);
        for t in 0..l - 1 {
            let k_t = intervals[t].k;
            let cpops = &class_pops_per_iv[t];
            let mut pop_mat = vec![0.0; p_anc * p_anc];
            for a in 0..k_t {
                for b in 0..k_t {
                    pop_mat[cpops[a] * p_anc + cpops[b]] += fb.xi_jump[t][a * k_t + b];
                }
            }
            admixture_jumps.push(pop_mat);
        }
        Ok(LaiOutput {
            ancestry_posteriors,
            ancestry_excl_posteriors,
            admixture_jumps,
            loo_ll: fb.loo_ll,
            total_ll: fb.total_ll,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kernel::dense_transition_matrix;
    use arrg_core::seeded_rng;
    use rand::Rng;

    /// Brute-force O(N^2) per-interval haploid Forward-Backward oracle.
    fn brute_force_haploid_fb(
        emissions: &[Vec<f64>],
        pi: &[f64],
        intervals: &[IntervalSpec],
    ) -> HaploidFbOutput {
        let l = emissions.len();
        let n = pi.len();
        let mut p_mats = Vec::with_capacity(l - 1);
        for iv in intervals {
            let w = compute_class_weights(&iv.class_map, iv.k, pi);
            let (ed, mk) = compute_class_transition_kernel(&iv.omega, iv.k, &w, 1e-15);
            p_mats.push(dense_transition_matrix(&ed, &mk, iv.k, &iv.class_map, &w, pi));
        }

        let mut alpha_tilde = vec![vec![0.0; n]; l];
        let mut alpha = vec![vec![0.0; n]; l];
        let mut zs = vec![0.0; l];
        alpha_tilde[0] = pi.to_vec();
        let mut total_ll = 0.0;

        for t in 0..l {
            let mut z = 0.0;
            for k in 0..n {
                alpha[t][k] = alpha_tilde[t][k] * emissions[t][k];
                z += alpha[t][k];
            }
            zs[t] = z;
            total_ll += z.ln();
            for k in 0..n {
                alpha[t][k] /= z;
            }
            if t + 1 < l {
                let p = &p_mats[t];
                for kp in 0..n {
                    let mut sum = 0.0;
                    for k in 0..n {
                        sum += alpha[t][k] * p[k * n + kp];
                    }
                    alpha_tilde[t + 1][kp] = sum;
                }
            }
        }

        let mut beta = vec![vec![1.0; n]; l];
        let mut gamma_excl = vec![0.0; l * n];
        let mut gamma_post = vec![0.0; l * n];
        let mut loo_ll = vec![0.0; l];

        for t in (0..l).rev() {
            let mut ze = 0.0;
            let mut zp = 0.0;
            for k in 0..n {
                ze += alpha_tilde[t][k] * beta[t][k];
                zp += alpha[t][k] * beta[t][k];
            }
            for k in 0..n {
                gamma_excl[t * n + k] = (alpha_tilde[t][k] * beta[t][k]) / ze;
                gamma_post[t * n + k] = (alpha[t][k] * beta[t][k]) / zp;
            }
            loo_ll[t] = zs[t].ln() - ze.ln();
            if t > 0 {
                let p = &p_mats[t - 1];
                for k in 0..n {
                    let mut sum = 0.0;
                    for kp in 0..n {
                        sum += p[k * n + kp] * emissions[t][kp] * beta[t][kp];
                    }
                    beta[t - 1][k] = sum / zs[t];
                }
            }
        }

        HaploidFbOutput {
            gamma_excl,
            gamma_post,
            loo_ll,
            xi_jump: vec![],
            xi_stay: vec![],
            total_ll,
        }
    }

    /// Brute-force O(N^4) diploid Kronecker FB oracle on small N.
    fn brute_force_diploid_fb(
        emissions: &[Vec<f64>],
        pi: &[f64],
        intervals: &[IntervalSpec],
    ) -> (Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>, Vec<f64>, f64) {
        let l = emissions.len();
        let n = pi.len();
        let n2 = n * n;

        let mut p1d = Vec::with_capacity(l - 1);
        let mut mk_list = Vec::with_capacity(l - 1);
        let mut w_list = Vec::with_capacity(l - 1);
        for iv in intervals {
            let w = compute_class_weights(&iv.class_map, iv.k, pi);
            let (ed, mk) = compute_class_transition_kernel(&iv.omega, iv.k, &w, 1e-15);
            p1d.push(dense_transition_matrix(&ed, &mk, iv.k, &iv.class_map, &w, pi));
            mk_list.push(mk);
            w_list.push(w);
        }

        let mut ft = vec![vec![0.0; n2]; l];
        for i in 0..n {
            for j in 0..n {
                ft[0][i * n + j] = pi[i] * pi[j];
            }
        }
        let mut fp = vec![vec![0.0; n2]; l];
        let mut zs = vec![0.0; l];
        let mut total_ll = 0.0;

        for t in 0..l {
            let mut z = 0.0;
            for idx in 0..n2 {
                fp[t][idx] = ft[t][idx] * emissions[t][idx];
                z += fp[t][idx];
            }
            zs[t] = z;
            total_ll += z.ln();
            for idx in 0..n2 {
                fp[t][idx] /= z;
            }
            if t + 1 < l {
                let p = &p1d[t];
                for k1p in 0..n {
                    for k2p in 0..n {
                        let mut sum = 0.0;
                        for k1 in 0..n {
                            for k2 in 0..n {
                                sum += fp[t][k1 * n + k2] * p[k1 * n + k1p] * p[k2 * n + k2p];
                            }
                        }
                        ft[t + 1][k1p * n + k2p] = sum;
                    }
                }
            }
        }

        let mut beta = vec![vec![1.0; n2]; l];
        let mut gamma_excl = vec![vec![0.0; n2]; l];
        let mut loo_ll = vec![0.0; l];
        let mut roh_post = vec![0.0; l];
        let mut xi_jump = vec![Vec::new(); l - 1];

        for t in (0..l).rev() {
            let mut ze = 0.0;
            let mut zp = 0.0;
            for idx in 0..n2 {
                ze += ft[t][idx] * beta[t][idx];
                zp += fp[t][idx] * beta[t][idx];
            }
            for idx in 0..n2 {
                gamma_excl[t][idx] = (ft[t][idx] * beta[t][idx]) / ze;
            }
            for k in 0..n {
                roh_post[t] += (fp[t][k * n + k] * beta[t][k * n + k]) / zp;
            }
            loo_ll[t] = zs[t].ln() - ze.ln();

            if t > 0 {
                let iv = &intervals[t - 1];
                let p = &p1d[t - 1];
                let mk = &mk_list[t - 1];
                let w = &w_list[t - 1];
                let k_t = iv.k;
                for k1 in 0..n {
                    for k2 in 0..n {
                        let mut sum = 0.0;
                        for k1p in 0..n {
                            for k2p in 0..n {
                                sum += p[k1 * n + k1p]
                                    * p[k2 * n + k2p]
                                    * emissions[t][k1p * n + k2p]
                                    * beta[t][k1p * n + k2p];
                            }
                        }
                        beta[t - 1][k1 * n + k2] = sum / zs[t];
                    }
                }
                // Brute-force class jumps across both homologs
                let mut jm = vec![0.0; k_t * k_t];
                for k1 in 0..n {
                    let a1 = iv.class_map[k1];
                    for k2 in 0..n {
                        let a2 = iv.class_map[k2];
                        for k1p in 0..n {
                            let b1 = iv.class_map[k1p];
                            for k2p in 0..n {
                                let b2 = iv.class_map[k2p];
                                let w1 = fp[t - 1][k1 * n + k2]
                                    * emissions[t][k1p * n + k2p]
                                    * beta[t][k1p * n + k2p]
                                    / zs[t];
                                let j1 = mk[a1 * k_t + b1] * (pi[k1p] / w[b1]) * p[k2 * n + k2p];
                                let j2 = p[k1 * n + k1p] * mk[a2 * k_t + b2] * (pi[k2p] / w[b2]);
                                jm[a1 * k_t + b1] += w1 * j1;
                                jm[a2 * k_t + b2] += w1 * j2;
                            }
                        }
                    }
                }
                xi_jump[t - 1] = jm;
            }
        }

        (gamma_excl, loo_ll, xi_jump, roh_post, total_ll)
    }

    #[test]
    fn test_haploid_fb_matches_bruteforce_and_exact_emission_exclusion() {
        let mut rng = seeded_rng(42);
        let n = 10;
        let l = 8;
        let raw_pi: Vec<f64> = (0..n).map(|_| rng.random_range(0.5..2.0)).collect();
        let sum_pi: f64 = raw_pi.iter().sum();
        let pi: Vec<f64> = raw_pi.iter().map(|v| v / sum_pi).collect();

        let intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|t| {
                let k = if t % 2 == 0 { 3 } else { 2 };
                let class_map: Vec<usize> = (0..n).map(|h| (h + t) % k).collect();
                let omega: Vec<f64> = (0..k * k).map(|_| rng.random_range(0.05..1.5)).collect();
                IntervalSpec {
                    k,
                    class_map,
                    omega,
                }
            })
            .collect();

        let emissions: Vec<Vec<f64>> = (0..l)
            .map(|_| (0..n).map(|_| rng.random_range(0.05..1.0)).collect())
            .collect();

        let fast = lumpable_forward_backward_haploid(&emissions, &pi, &intervals, 1e-15).unwrap();
        let brute = brute_force_haploid_fb(&emissions, &pi, &intervals);

        assert!((fast.total_ll - brute.total_ll).abs() < 1e-12);
        for t in 0..l {
            assert!(
                (fast.loo_ll[t] - brute.loo_ll[t]).abs() < 1e-12,
                "site {t} loo_ll mismatch"
            );
            for k in 0..n {
                assert!(
                    (fast.gamma_excl[t * n + k] - brute.gamma_excl[t * n + k]).abs() < 1e-12,
                    "gamma_excl({t},{k}) mismatch"
                );
                assert!(
                    (fast.gamma_post[t * n + k] - brute.gamma_post[t * n + k]).abs() < 1e-12
                );
            }
        }

        // Exact emission-exclusion check: changing emissions[t*] must NOT change gamma_excl[t*]
        let t_star = 3;
        let mut perturbed = emissions.clone();
        for k in 0..n {
            perturbed[t_star][k] = rng.random_range(0.01..5.0);
        }
        let fast2 =
            lumpable_forward_backward_haploid(&perturbed, &pi, &intervals, 1e-15).unwrap();
        for k in 0..n {
            assert!(
                (fast.gamma_excl[t_star * n + k] - fast2.gamma_excl[t_star * n + k]).abs() < 1e-13,
                "emission exclusion violated at site {t_star}, k={k}"
            );
        }

        // Conservation of stay + jump expectations = 1.0 per interval
        for t in 0..l - 1 {
            let sum_stay: f64 = fast.xi_stay[t].iter().sum();
            let sum_jump: f64 = fast.xi_jump[t].iter().sum();
            assert!((sum_stay + sum_jump - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn test_diploid_kronecker_fb_matches_bruteforce() {
        let mut rng = seeded_rng(77);
        let n = 5;
        let l = 6;
        let raw_pi: Vec<f64> = (0..n).map(|_| rng.random_range(0.5..2.0)).collect();
        let sum_pi: f64 = raw_pi.iter().sum();
        let pi: Vec<f64> = raw_pi.iter().map(|v| v / sum_pi).collect();

        let intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|t| {
                let k = 2;
                let class_map: Vec<usize> = (0..n).map(|h| (h + t) % k).collect();
                let omega = vec![0.4, 0.05, 0.12, 0.6];
                IntervalSpec {
                    k,
                    class_map,
                    omega,
                }
            })
            .collect();

        let panel_alleles: Vec<Vec<u16>> = (0..l)
            .map(|t| (0..n).map(|k| ((t + k) % 2) as u16).collect())
            .collect();
        let emissions: Vec<Vec<f64>> = (0..l)
            .map(|_| (0..n * n).map(|_| rng.random_range(0.05..1.0)).collect())
            .collect();

        let fast = lumpable_forward_backward_diploid(
            &emissions,
            &pi,
            &intervals,
            Some(&panel_alleles),
            &DiploidFbConfig::default(),
        )
        .unwrap();
        let (b_gamma, b_loo, b_xi, b_roh, b_ll) =
            brute_force_diploid_fb(&emissions, &pi, &intervals);

        assert!((fast.total_ll - b_ll).abs() < 1e-12);
        for t in 0..l {
            assert!((fast.loo_ll[t] - b_loo[t]).abs() < 1e-12);
            assert!((fast.roh_posterior[t] - b_roh[t]).abs() < 1e-12);
            for idx in 0..n * n {
                assert!(
                    (fast.gamma_excl[t][idx] - b_gamma[t][idx]).abs() < 1e-12,
                    "diploid gamma_excl mismatch at t={t}, idx={idx}"
                );
            }
            let pi_d = &fast.pi_arrg_dosage.as_ref().unwrap()[t];
            assert!((pi_d.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        }
        for t in 0..l - 1 {
            for idx in 0..4 {
                assert!(
                    (fast.xi_jump[t][idx] - b_xi[t][idx]).abs() < 1e-12,
                    "diploid xi_jump mismatch at t={t}, idx={idx}"
                );
            }
        }
    }

    #[test]
    fn test_polyploid_peeling_and_lai() {
        let n = 6;
        let l = 10;
        let pi = vec![1.0 / (n as f64); n];
        // Panel haplotypes: 0..3 carry 0s, 3..6 carry 1s at alternating sites
        let panel_alleles: Vec<Vec<u16>> = (0..l)
            .map(|t| {
                (0..n)
                    .map(|k| {
                        if k < 3 {
                            (t % 2) as u16
                        } else {
                            ((t + 1) % 2) as u16
                        }
                    })
                    .collect()
            })
            .collect();
        let intervals: Vec<IntervalSpec> = (0..l - 1)
            .map(|_| IntervalSpec {
                k: 2,
                class_map: vec![0, 0, 0, 1, 1, 1],
                omega: vec![0.1, 0.01, 0.01, 0.1],
            })
            .collect();
        // Tetraploid with dosage = 2 at all sites (2 copies of hap-group 0 + 2 copies of hap-group 1)
        let gls: Vec<Vec<f64>> = (0..l)
            .map(|_| vec![-20.0, -5.0, -0.05, -5.0, -20.0])
            .collect();
        let poly = polyploid_peeling_fb(
            &gls,
            &panel_alleles,
            &pi,
            &intervals,
            &PolyploidPeelingConfig {
                ploidy: 4,
                max_sweeps: 15,
                tol: 1e-7,
                eps: 1e-15,
            },
        )
        .unwrap();
        assert_eq!(poly.pi_arrg_dosage.len(), l);
        for t in 0..l {
            assert!(
                poly.pi_arrg_dosage[t][2] > 0.7,
                "expected tetraploid exclusive prior peak at dosage 2, got {:?}",
                poly.pi_arrg_dosage[t]
            );
        }

        // Structure-aware LAI: 2 pops x 2 karyotypes
        let pop_of_hap = vec![0, 0, 0, 1, 1, 1];
        let karyotypes_per_interval = vec![vec![0, 0, 1, 0, 1, 1]; l - 1];
        let pop_switch_rates = vec![vec![0.1, 0.02, 0.02, 0.1]; l - 1];
        let heterokaryotype_kappa = vec![0.05; l - 1];
        let emissions: Vec<Vec<f64>> = (0..l)
            .map(|t| {
                if t < 5 {
                    vec![0.9, 0.9, 0.9, 0.05, 0.05, 0.05]
                } else {
                    vec![0.05, 0.05, 0.05, 0.9, 0.9, 0.9]
                }
            })
            .collect();
        let lai = local_ancestry_paint(
            &emissions,
            &pi,
            &LaiConfig {
                num_pops: 2,
                pop_of_hap,
                karyotypes_per_interval,
                pop_switch_rates,
                heterokaryotype_kappa,
                diploid: false,
                eps: 1e-15,
            },
        )
        .unwrap();
        assert!(lai.ancestry_posteriors[1][0] > 0.85);
        assert!(lai.ancestry_posteriors[8][1] > 0.85);
        // Admixture jump 0 -> 1 peaks around site 4->5
        assert!(lai.admixture_jumps[4][0 * 2 + 1] > lai.admixture_jumps[0][0 * 2 + 1]);

        // Triploid (p = 3) peeling test: 2 copies from clade 0 + 1 copy from clade 1
        // True dosage alternates 1 (even t) and 2 (odd t)
        let gls_3n: Vec<Vec<f64>> = (0..l)
            .map(|t| {
                if t % 2 == 0 {
                    vec![-12.0, -0.05, -8.0, -20.0]
                } else {
                    vec![-20.0, -8.0, -0.05, -12.0]
                }
            })
            .collect();
        let poly3 = polyploid_peeling_fb(
            &gls_3n,
            &panel_alleles,
            &pi,
            &intervals,
            &PolyploidPeelingConfig {
                ploidy: 3,
                max_sweeps: 15,
                tol: 1e-7,
                eps: 1e-15,
            },
        )
        .unwrap();
        for t in 0..l {
            let expected_d = if t % 2 == 0 { 1 } else { 2 };
            assert!(
                poly3.pi_arrg_dosage[t][expected_d] > 0.75,
                "t={t} expected_d={expected_d} got {:?}",
                poly3.pi_arrg_dosage[t]
            );
        }

        // Diploid ROH / F_ROH test: target copies hap 0 on both homologs vs distinct haps
        let mut emit_roh = vec![vec![0.01; n * n]; l];
        for t in 0..l {
            emit_roh[t][0 * n + 0] = 1.0;
        }
        let roh_out = lumpable_forward_backward_diploid(
            &emit_roh,
            &pi,
            &intervals,
            Some(&panel_alleles),
            &DiploidFbConfig {
                autozygous_prior_weight: 0.2,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(roh_out.f_roh > 0.85, "expected high F_ROH, got {}", roh_out.f_roh);

        // Diploid LAI test (admixed het 50/50 across pops 0 and 1)
        let mut emit_dip_lai = vec![vec![0.02; n * n]; l];
        for t in 0..l {
            emit_dip_lai[t][0 * n + 3] = 1.0;
            emit_dip_lai[t][3 * n + 0] = 1.0;
        }
        let dip_lai = local_ancestry_paint(
            &emit_dip_lai,
            &pi,
            &LaiConfig {
                num_pops: 2,
                pop_of_hap: vec![0, 0, 0, 1, 1, 1],
                karyotypes_per_interval: vec![vec![0, 0, 1, 0, 1, 1]; l - 1],
                pop_switch_rates: vec![vec![0.1, 0.02, 0.02, 0.1]; l - 1],
                heterokaryotype_kappa: vec![0.05; l - 1],
                diploid: true,
                eps: 1e-15,
            },
        )
        .unwrap();
        assert!((dip_lai.ancestry_posteriors[5][0] - 0.5).abs() < 0.05);
        assert!((dip_lai.ancestry_posteriors[5][1] - 0.5).abs() < 0.05);
    }
}
