//! Cancellation-free arrangement-class lumpable CTMC transition kernel
//! (Appendix A, Theorem A.1 and Algorithm 3).

use arrg_core::logaddexp;

/// Precomputed log-space transition tables for an interval `t`, used by 1D and
/// diploid Viterbi (`MaxPlus1D` / `DiploidViterbiStep`, Appendix B).
#[derive(Debug, Clone)]
pub struct LogTransitionKernel {
    pub k: usize,
    pub l_stay: Vec<f64>,
    pub l_jump: Vec<f64>,
    pub pi_tilde: Vec<f64>,
}

impl LogTransitionKernel {
    /// Builds log-space transition quantities from `(e_diag, m_k)` and haplotype weights.
    ///
    /// Equations (B.1)--(B.2):
    /// - `l_stay(k) = logaddexp(ln(e_diag[c(k)]), ln(M_K(c(k), c(k))) + pi_tilde(k))`
    /// - `l_jump(a, b) = ln(M_K(a, b))`
    /// - `pi_tilde(k') = ln(pi[k'] / W[c(k')])`
    pub fn from_kernel(
        e_diag: &[f64],
        m_k: &[f64],
        k: usize,
        class_map: &[usize],
        class_weights: &[f64],
        pi: &[f64],
    ) -> Self {
        let n = class_map.len();
        debug_assert_eq!(e_diag.len(), k);
        debug_assert_eq!(m_k.len(), k * k);
        debug_assert_eq!(class_weights.len(), k);
        debug_assert_eq!(pi.len(), n);

        let l_jump: Vec<f64> = m_k
            .iter()
            .map(|&v| if v > 0.0 { v.ln() } else { f64::NEG_INFINITY })
            .collect();

        let mut pi_tilde = Vec::with_capacity(n);
        let mut l_stay = Vec::with_capacity(n);
        for h in 0..n {
            let a = class_map[h];
            let w_a = class_weights[a];
            let pt = if pi[h] > 0.0 && w_a > 0.0 {
                (pi[h] / w_a).ln()
            } else {
                f64::NEG_INFINITY
            };
            pi_tilde.push(pt);

            let log_ed = if e_diag[a] > 0.0 {
                e_diag[a].ln()
            } else {
                f64::NEG_INFINITY
            };
            let log_self_jump = if l_jump[a * k + a].is_finite() && pt.is_finite() {
                l_jump[a * k + a] + pt
            } else {
                f64::NEG_INFINITY
            };
            l_stay.push(logaddexp(log_ed, log_self_jump));
        }

        Self {
            k,
            l_stay,
            l_jump,
            pi_tilde,
        }
    }
}

/// Computes class weights `W_a = sum_{k in C_a} pi_k` for `a in 0..k`.
pub fn compute_class_weights(class_map: &[usize], k: usize, pi: &[f64]) -> Vec<f64> {
    let mut w = vec![0.0; k];
    for (&c, &p) in class_map.iter().zip(pi.iter()) {
        if c < k {
            w[c] += p;
        }
    }
    w
}

/// Computes the cancellation-free arrangement-class transition kernel `(e_diag, M_K)`
/// via uniformization and nonnegative semigroup squaring (Appendix A, Algorithm 3).
///
/// Given a `k x k` row-major class rate matrix `omega` (`Omega_{a,b} >= 0`),
/// positive class weights `class_weights` (`W_a > 0`), and series tolerance `eps`
/// (defaulting to `1e-15` if non-positive), returns `(e_diag, m_k)` where:
/// - `e_diag[a] = exp(-d_a)` with `d_a = sum_b Omega_{a,b} W_b`
/// - `m_k[a * k + b] = (exp(Q_K) - exp(-D_K))_{a,b} >= 0` with `Q_K = -D_K + Omega diag(W)`.
///
/// Every entry is computed without catastrophic cancellation and is guaranteed `>= 0.0`.
pub fn compute_class_transition_kernel(
    omega: &[f64],
    k: usize,
    class_weights: &[f64],
    eps: f64,
) -> (Vec<f64>, Vec<f64>) {
    if k == 0 {
        return (Vec::new(), Vec::new());
    }
    assert_eq!(omega.len(), k * k, "omega must have k*k entries");
    assert_eq!(class_weights.len(), k, "class_weights must have k entries");

    let eps = if eps > 0.0 && eps.is_finite() {
        eps
    } else {
        1e-15
    };

    // Step 1: d_a = sum_b Omega_{a,b} W_b, rho = max_a d_a.
    let mut d = vec![0.0; k];
    let mut rho = 0.0_f64;
    for a in 0..k {
        let mut sum_a = 0.0;
        let row = &omega[a * k..(a + 1) * k];
        for b in 0..k {
            let val = row[b].max(0.0) * class_weights[b].max(0.0);
            sum_a += val;
        }
        d[a] = sum_a;
        if sum_a > rho {
            rho = sum_a;
        }
    }

    // Step 2: rho == 0 limit.
    if rho <= 0.0 {
        return (vec![1.0; k], vec![0.0; k * k]);
    }

    // Step 3: choose m = max(0, ceil(log2(2*rho))) so rho_tilde = 2^{-m} * rho <= 0.5.
    let mut m: u32 = if 2.0 * rho <= 1.0 {
        0
    } else {
        (2.0 * rho).log2().ceil().max(0.0) as u32
    };
    let mut s = 0.5_f64.powi(m as i32);
    let mut rho_tilde = s * rho;
    while rho_tilde > 0.5 {
        m += 1;
        s *= 0.5;
        rho_tilde = s * rho;
    }

    // Step 4: c_a = 1 - d_a / rho >= 0, A_off = rho^{-1} Omega W, B_unif = diag(c) + A_off.
    let inv_rho = 1.0 / rho;
    let mut c = vec![0.0; k];
    let mut a_off = vec![0.0; k * k];
    let mut b_unif = vec![0.0; k * k];
    for a in 0..k {
        let ca = (1.0 - d[a] * inv_rho).max(0.0);
        c[a] = ca;
        for b in 0..k {
            let a_ab = (omega[a * k + b].max(0.0) * class_weights[b].max(0.0)) * inv_rho;
            a_off[a * k + b] = a_ab;
            b_unif[a * k + b] = if a == b { ca + a_ab } else { a_ab };
        }
    }

    // Step 5: subtraction-free uniformization series M_K(s) = exp(-rho_tilde) sum_{r>=1} (rho_tilde^r / r!) Delta_r.
    let exp_neg_rt = (-rho_tilde).exp();
    let mut w = exp_neg_rt * rho_tilde;
    let mut w_cum = exp_neg_rt + w;
    let mut w_series_sum = w;
    let mut delta = a_off.clone();
    let mut delta_next = vec![0.0; k * k];
    let mut c_pow = vec![1.0; k];
    let mut m_mat: Vec<f64> = delta.iter().map(|&v| w * v).collect();

    let mut r: usize = 1;
    // Continue until both Poisson tail (1 - w_cum) and relative series increment (w / w_series_sum)
    // are below eps so even tiny rho (~1e-12) achieves full relative machine precision.
    while ((1.0 - w_cum) > eps || w > eps * w_series_sum) && w > 0.0 && r < 256 {
        r += 1;
        for a in 0..k {
            c_pow[a] *= c[a];
        }
        // Delta_r = Delta_{r-1} * B_unif + diag(c_pow) * A_off
        for a in 0..k {
            let ca = c_pow[a];
            for b in 0..k {
                let mut acc = ca * a_off[a * k + b];
                for l in 0..k {
                    acc += delta[a * k + l] * b_unif[l * k + b];
                }
                delta_next[a * k + b] = acc;
            }
        }
        std::mem::swap(&mut delta, &mut delta_next);

        w *= rho_tilde / (r as f64);
        w_cum += w;
        w_series_sum += w;
        for i in 0..k * k {
            m_mat[i] += w * delta[i];
        }
    }

    // Step 6: nonnegative semigroup squaring m times.
    let mut e_diag: Vec<f64> = d.iter().map(|&da| (-s * da).exp()).collect();
    let mut m_next = vec![0.0; k * k];
    for _ in 0..m {
        for a in 0..k {
            let ea = e_diag[a];
            for b in 0..k {
                let eb = e_diag[b];
                let mut sq = 0.0;
                for l in 0..k {
                    sq += m_mat[a * k + l] * m_mat[l * k + b];
                }
                m_next[a * k + b] = ea * m_mat[a * k + b] + m_mat[a * k + b] * eb + sq;
            }
        }
        std::mem::swap(&mut m_mat, &mut m_next);
        for a in 0..k {
            e_diag[a] *= e_diag[a];
        }
    }

    (e_diag, m_mat)
}

/// Expands `(e_diag, m_k)` into the full dense `N x N` haplotype transition matrix
/// `P(k, k') = e^{-d_a} delta_{k,k'} + M_K(a, b) * pi_{k'} / W_b` (Theorem A.1).
pub fn dense_transition_matrix(
    e_diag: &[f64],
    m_k: &[f64],
    k: usize,
    class_map: &[usize],
    class_weights: &[f64],
    pi: &[f64],
) -> Vec<f64> {
    let n = class_map.len();
    let mut p = vec![0.0; n * n];
    for i in 0..n {
        let a = class_map[i];
        for j in 0..n {
            let b = class_map[j];
            let mut val = m_k[a * k + b] * (pi[j] / class_weights[b]);
            if i == j {
                val += e_diag[a];
            }
            p[i * n + j] = val;
        }
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Dense matrix exponential via Padé-free scaling-and-squaring Taylor series of order 24
    /// for testing Alg. 3 across moderate to large rates.
    fn dense_expm(mat: &[f64], k: usize) -> Vec<f64> {
        let max_norm = (0..k)
            .map(|r| (0..k).map(|c| mat[r * k + c].abs()).sum::<f64>())
            .fold(0.0_f64, f64::max);
        let m = if max_norm <= 0.25 {
            0
        } else {
            (4.0 * max_norm).log2().ceil().max(0.0) as u32
        };
        let s = 0.5_f64.powi(m as i32);
        let mut a: Vec<f64> = mat.iter().map(|&v| v * s).collect();

        let mut res = vec![0.0; k * k];
        for i in 0..k {
            res[i * k + i] = 1.0;
        }
        let mut term = res.clone();
        for r in 1..=24 {
            let mut next = vec![0.0; k * k];
            for i in 0..k {
                for j in 0..k {
                    let mut sum = 0.0;
                    for l in 0..k {
                        sum += term[i * k + l] * a[l * k + j];
                    }
                    next[i * k + j] = sum / (r as f64);
                }
            }
            for i in 0..k * k {
                res[i] += next[i];
            }
            term = next;
        }
        for _ in 0..m {
            let mut sq = vec![0.0; k * k];
            for i in 0..k {
                for j in 0..k {
                    let mut sum = 0.0;
                    for l in 0..k {
                        sum += res[i * k + l] * res[l * k + j];
                    }
                    sq[i * k + j] = sum;
                }
            }
            res = sq;
        }
        let _ = &mut a;
        res
    }

    #[test]
    fn test_k1_li_stephens_limit() {
        for &d in &[0.0, 1e-12, 1e-6, 0.25, 3.5, 20.0, 50.0] {
            let (e_diag, m_k) = compute_class_transition_kernel(&[d], 1, &[1.0], 1e-15);
            assert_eq!(e_diag.len(), 1);
            assert_eq!(m_k.len(), 1);
            assert!(e_diag[0] >= 0.0);
            assert!(m_k[0] >= 0.0);
            assert!((e_diag[0] - (-d).exp()).abs() < 1e-15);
            let exact_m = -(-d).exp_m1();
            if exact_m > 0.0 {
                let rel_err = (m_k[0] - exact_m).abs() / exact_m;
                assert!(rel_err < 1e-14, "d={d} rel_err={rel_err}");
            } else {
                assert_eq!(m_k[0], 0.0);
            }
            assert!((e_diag[0] + m_k[0] - 1.0).abs() < 1e-14);
        }
    }

    #[test]
    fn test_rho_zero_and_extreme_rates() {
        let omega_zero = vec![0.0; 9];
        let w = vec![0.4, 0.35, 0.25];
        let (ed, mk) = compute_class_transition_kernel(&omega_zero, 3, &w, 1e-15);
        assert_eq!(ed, vec![1.0, 1.0, 1.0]);
        assert_eq!(mk, vec![0.0; 9]);

        // Test asymmetric Omega with d_a spanning [1e-12, 50.0]
        let omega = vec![
            1e-12, 0.0, 1e-12, // tiny exit rate
            12.0, 5.0, 3.0,    // moderate rate
            80.0, 40.0, 20.0,  // high rate (~50)
        ];
        let (ed, mk) = compute_class_transition_kernel(&omega, 3, &w, 1e-15);
        assert!(ed.iter().all(|&v| v >= 0.0 && v.is_finite()));
        assert!(mk.iter().all(|&v| v >= 0.0 && v.is_finite()));

        // Row stochasticity: e_diag[a] + sum_b M_K[a, b] == 1.0
        for a in 0..3 {
            let row_sum = ed[a] + (0..3).map(|b| mk[a * 3 + b]).sum::<f64>();
            assert!((row_sum - 1.0).abs() < 1e-14, "row {a} sum={row_sum}");
        }
    }

    #[test]
    fn test_alg3_vs_dense_expm_and_cancellation_free() {
        let w = vec![0.5, 0.3, 0.2];
        // Base asymmetric rate matrix
        let base_omega = vec![
            1.2, 0.15, 0.05, //
            0.35, 0.9, 0.25, //
            0.08, 0.4, 1.5, //
        ];

        // Moderate-to-large scales: compare P_K = diag(e_diag) + M_K directly against dense expm(Q_K),
        // and M_K against expm(Q_K) - exp(-D_K) when d_a is >= 1e-3 (where naive subtraction isn't destroyed).
        for &scale in &[1e-12, 1e-8, 1e-4, 1e-2, 0.5, 2.0, 10.0, 20.0] {
            let omega: Vec<f64> = base_omega.iter().map(|&v| v * scale).collect();
            let (ed, mk) = compute_class_transition_kernel(&omega, 3, &w, 1e-15);
            assert!(ed.iter().all(|&v| v >= 0.0));
            assert!(mk.iter().all(|&v| v >= 0.0));

            let mut d = vec![0.0; 3];
            let mut q_k = vec![0.0; 9];
            for a in 0..3 {
                for b in 0..3 {
                    let rate = omega[a * 3 + b] * w[b];
                    d[a] += rate;
                    q_k[a * 3 + b] += rate;
                }
                q_k[a * 3 + a] -= d[a];
            }
            let p_dense = dense_expm(&q_k, 3);

            // Check P_K = diag(e_diag) + M_K matches dense expm(Q_K) to < 1e-13
            for a in 0..3 {
                for b in 0..3 {
                    let p_alg3 = mk[a * 3 + b] + if a == b { ed[a] } else { 0.0 };
                    let diff = (p_alg3 - p_dense[a * 3 + b]).abs();
                    assert!(
                        diff < 1e-13,
                        "scale={scale} ({a},{b}) p_alg3={p_alg3} p_dense={}",
                        p_dense[a * 3 + b]
                    );
                    if a != b || scale >= 1e-2 {
                        let m_dense = p_dense[a * 3 + b] - if a == b { (-d[a]).exp() } else { 0.0 };
                        if m_dense > 1e-12 {
                            let rel = (mk[a * 3 + b] - m_dense).abs() / m_dense;
                            assert!(
                                rel < 1e-13,
                                "scale={scale} ({a},{b}) mk={} m_dense={m_dense} rel={rel}",
                                mk[a * 3 + b]
                            );
                        }
                    }
                }
            }

            // For tiny scales (d_a ~ 1e-12), verify M_K against exact 2nd-order Taylor:
            // M_K = (Omega W) + 0.5 * (Q_K^2 - D_K^2)
            if scale <= 1e-8 {
                let mut m_taylor = vec![0.0; 9];
                for a in 0..3 {
                    for b in 0..3 {
                        let mut q2 = 0.0;
                        for l in 0..3 {
                            q2 += q_k[a * 3 + l] * q_k[l * 3 + b];
                        }
                        let d2 = if a == b { d[a] * d[a] } else { 0.0 };
                        m_taylor[a * 3 + b] = omega[a * 3 + b] * w[b] + 0.5 * (q2 - d2);
                        let rel = (mk[a * 3 + b] - m_taylor[a * 3 + b]).abs() / m_taylor[a * 3 + b];
                        assert!(
                            rel < 1e-13,
                            "tiny scale={scale} ({a},{b}) mk={} taylor={} rel={rel}",
                            mk[a * 3 + b],
                            m_taylor[a * 3 + b]
                        );
                    }
                }
            }
        }
    }
}
