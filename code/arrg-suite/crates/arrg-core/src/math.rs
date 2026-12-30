use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

#[inline]
pub fn logaddexp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    if a >= b {
        a + (b - a).exp().ln_1p()
    } else {
        b + (a - b).exp().ln_1p()
    }
}

pub fn logsumexp(vals: &[f64]) -> f64 {
    let max_v = vals
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, |a, b| if b > a { b } else { a });
    if max_v == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    let sum: f64 = vals
        .iter()
        .map(|&v| {
            if v == f64::NEG_INFINITY {
                0.0
            } else {
                (v - max_v).exp()
            }
        })
        .sum();
    max_v + sum.ln()
}

/// Lanczos approximation for ln(Gamma(z)) for z > 0.
pub fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ];
    if z < 0.5 {
        let sin_pi = (std::f64::consts::PI * z).sin().abs().max(1e-300);
        return std::f64::consts::PI.ln() - sin_pi.ln() - ln_gamma(1.0 - z);
    }
    let z = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

#[inline]
pub fn ln_choose(n: u64, k: u64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if k == 0 || k == n {
        return 0.0;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

/// Log PMF of BetaBinomial(k | n, alpha, beta).
pub fn log_beta_binomial_pmf(k: u64, n: u64, alpha: f64, beta: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if n == 0 {
        return 0.0;
    }
    let alpha = alpha.max(1e-9);
    let beta = beta.max(1e-9);
    ln_choose(n, k)
        + ln_gamma(k as f64 + alpha)
        + ln_gamma((n - k) as f64 + beta)
        - ln_gamma(n as f64 + alpha + beta)
        + ln_gamma(alpha + beta)
        - ln_gamma(alpha)
        - ln_gamma(beta)
}

#[inline]
pub fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
pub fn logit(p: f64) -> f64 {
    let p = p.clamp(1e-12, 1.0 - 1e-12);
    (p / (1.0 - p)).ln()
}

pub fn seeded_rng(seed: u64) -> ChaCha8Rng {
    ChaCha8Rng::seed_from_u64(seed)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_beta_binomial_sums_to_one() {
        let n = 12;
        let mut logs = Vec::new();
        for k in 0..=n {
            logs.push(log_beta_binomial_pmf(k, n, 2.5, 4.0));
        }
        let total = logsumexp(&logs).exp();
        assert!((total - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_logaddexp_stability() {
        let a = -1000.0;
        let b = -1000.0;
        assert!((logaddexp(a, b) - (-1000.0 + 2.0_f64.ln())).abs() < 1e-12);
    }
}
