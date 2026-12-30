use anyhow::{bail, Result};
use serde::{Deserialize, Serialize};

/// Canonical 4-state DNA base index: A=0, C=1, G=2, T=3.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum DnaBase {
    A = 0,
    C = 1,
    G = 2,
    T = 3,
}

impl DnaBase {
    #[inline]
    pub fn from_char(c: char) -> Option<Self> {
        match c.to_ascii_uppercase() {
            'A' => Some(Self::A),
            'C' => Some(Self::C),
            'G' => Some(Self::G),
            'T' | 'U' => Some(Self::T),
            _ => None,
        }
    }

    #[inline]
    pub fn to_char(self) -> char {
        match self {
            Self::A => 'A',
            Self::C => 'C',
            Self::G => 'G',
            Self::T => 'T',
        }
    }

    #[inline]
    pub fn is_purine(self) -> bool {
        matches!(self, Self::A | Self::G)
    }

    #[inline]
    pub fn bit(self) -> u8 {
        1u8 << (self as u8)
    }
}

/// Converts a single IUPAC nucleotide character into a 4-bit DNA ambiguity mask (`A=1, C=2, G=4, T=8`).
/// Returns `0x0F` (all 4 bases) for `'N'`, `'-'`, `'?'`, or unrecognized symbols.
#[inline]
pub fn iupac_to_dna_mask(c: char) -> u8 {
    match c.to_ascii_uppercase() {
        'A' => 0b0001,
        'C' => 0b0010,
        'G' => 0b0100,
        'T' | 'U' => 0b1000,
        'M' => 0b0011, // A | C
        'R' => 0b0101, // A | G
        'W' => 0b1001, // A | T
        'S' => 0b0110, // C | G
        'Y' => 0b1010, // C | T
        'K' => 0b1100, // G | T
        'V' => 0b0111, // A | C | G
        'H' => 0b1011, // A | C | T
        'D' => 0b1101, // A | G | T
        'B' => 0b1110, // C | G | T
        _ => 0b1111,   // N / missing / gap
    }
}

/// Converts a 4-bit DNA mask into an IUPAC character.
#[inline]
pub fn dna_mask_to_iupac(mask: u8) -> char {
    match mask & 0x0F {
        0b0001 => 'A',
        0b0010 => 'C',
        0b0100 => 'G',
        0b1000 => 'T',
        0b0011 => 'M',
        0b0101 => 'R',
        0b1001 => 'W',
        0b0110 => 'S',
        0b1010 => 'Y',
        0b1100 => 'K',
        0b0111 => 'V',
        0b1011 => 'H',
        0b1101 => 'D',
        0b1110 => 'B',
        _ => 'N',
    }
}

/// Fills a Felsenstein tip likelihood vector `L_tip(b)` from a bitmask over `k` states.
/// If `mask == 0` (no observed bit), treats as completely missing (`1.0` for all states).
#[inline]
pub fn fill_tip_likelihood_from_mask(mask: u64, num_states: usize, out: &mut [f64]) {
    let full = if num_states >= 64 {
        u64::MAX
    } else {
        (1u64 << num_states) - 1
    };
    let effective = if (mask & full) == 0 { full } else { mask & full };
    for (i, slot) in out.iter_mut().take(num_states).enumerate() {
        *slot = if (effective & (1u64 << i)) != 0 {
            1.0
        } else {
            0.0
        };
    }
}

/// Continuous-time Markov chain substitution model family.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum SubstModel {
    /// Jukes-Cantor (1969), 4-state DNA, uniform stationary frequencies.
    Jc69,
    /// Kimura 2-Parameter (1980), 4-state DNA, uniform frequencies + transition/transversion ratio `kappa`.
    K80,
    /// Hasegawa-Kishino-Yano (1985), 4-state DNA, empirical base frequencies `[pi_A, pi_C, pi_G, pi_T]` + `kappa`.
    Hky85 { pi: [f64; 4] },
    /// Generalized `K`-state F81 / JC69 model (`pi` of length `K >= 2`) for multi-allelic bubbles, indels, or binary SV states.
    GeneralizedF81 { pi: Vec<f64> },
}

impl SubstModel {
    /// Constructs a validated HKY85 model from empirical base frequencies `[A, C, G, T]`.
    pub fn hky85(pi: [f64; 4]) -> Result<Self> {
        let mut clean = [0.0f64; 4];
        let mut sum = 0.0;
        for i in 0..4 {
            if !pi[i].is_finite() || pi[i] < 0.0 {
                bail!("invalid HKY85 base frequency at index {}: {}", i, pi[i]);
            }
            clean[i] = pi[i].max(1e-8);
            sum += clean[i];
        }
        if sum <= 0.0 {
            bail!("HKY85 base frequencies sum to zero");
        }
        for v in &mut clean {
            *v /= sum;
        }
        Ok(Self::Hky85 { pi: clean })
    }

    /// Estimates global empirical base frequencies `[A, C, G, T]` from reference sequences.
    pub fn hky85_from_sequences<'a>(seqs: impl IntoIterator<Item = &'a [u8]>) -> Result<Self> {
        let mut counts = [0u64; 4];
        for seq in seqs {
            for &b in seq {
                match b.to_ascii_uppercase() {
                    b'A' => counts[0] += 1,
                    b'C' => counts[1] += 1,
                    b'G' => counts[2] += 1,
                    b'T' | b'U' => counts[3] += 1,
                    _ => {}
                }
            }
        }
        let total: u64 = counts.iter().sum();
        if total == 0 {
            return Self::hky85([0.25; 4]);
        }
        let pi = [
            counts[0] as f64 / total as f64,
            counts[1] as f64 / total as f64,
            counts[2] as f64 / total as f64,
            counts[3] as f64 / total as f64,
        ];
        Self::hky85(pi)
    }

    /// Generalized symmetric `K`-state JC69 model (`pi_i = 1/K`).
    pub fn jc69_k(k: usize) -> Result<Self> {
        if k < 2 {
            bail!("Generalized K-state model requires K >= 2, got {}", k);
        }
        Ok(Self::GeneralizedF81 {
            pi: vec![1.0 / k as f64; k],
        })
    }

    /// Generalized `K`-state F81 model with arbitrary stationary distribution `pi`.
    pub fn f81(pi: Vec<f64>) -> Result<Self> {
        if pi.len() < 2 {
            bail!("F81 model requires at least 2 states");
        }
        let mut clean = Vec::with_capacity(pi.len());
        let mut sum = 0.0;
        for &p in &pi {
            if !p.is_finite() || p < 0.0 {
                bail!("invalid F81 stationary frequency {}", p);
            }
            let v = p.max(1e-8);
            clean.push(v);
            sum += v;
        }
        for v in &mut clean {
            *v /= sum;
        }
        Ok(Self::GeneralizedF81 { pi: clean })
    }

    #[inline]
    pub fn num_states(&self) -> usize {
        match self {
            Self::Jc69 | Self::K80 | Self::Hky85 { .. } => 4,
            Self::GeneralizedF81 { pi } => pi.len(),
        }
    }

    #[inline]
    pub fn has_kappa(&self) -> bool {
        matches!(self, Self::K80 | Self::Hky85 { .. })
    }

    /// Stationary frequency slice / fill into `out`.
    pub fn fill_stationary(&self, out: &mut [f64]) {
        match self {
            Self::Jc69 | Self::K80 => {
                for v in out.iter_mut().take(4) {
                    *v = 0.25;
                }
            }
            Self::Hky85 { pi } => {
                out[..4].copy_from_slice(pi);
            }
            Self::GeneralizedF81 { pi } => {
                out[..pi.len()].copy_from_slice(pi);
            }
        }
    }

    /// Computes exact continuous-time Markov chain transition matrix `P(d)` (row-major `K x K`,
    /// where `out[i * K + j] = P_{ij}(d)`).
    ///
    /// Implements exact closed-form solutions:
    /// - **JC69**: `P_ij(d) = 0.25*(1 - exp(-4d/3))`
    /// - **K80**: exact Kimura 2-parameter ts/tv transition matrix
    /// - **HKY85**: exact scaling `S = 2*(pi_A*pi_G*kappa + pi_C*pi_T*kappa + pi_R*pi_Y)`, `beta = d/S`,
    ///   with exact purine/pyrimidine transition and transversion closed forms
    /// - **Generalized F81/JC69**: `S = 1 - sum_i pi_i^2`, `beta = d/S`, `P_ij = pi_j*(1 - exp(-beta))`
    pub fn transition_matrix_into(&self, d: f64, kappa: f64, out: &mut [f64]) {
        let d = d.max(0.0);
        let kappa = kappa.max(1e-6);
        match self {
            Self::Jc69 => {
                let e = (-4.0 * d / 3.0).exp();
                let off = 0.25 * (1.0 - e);
                let diag = 0.25 + 0.75 * e;
                for i in 0..4 {
                    for j in 0..4 {
                        out[i * 4 + j] = if i == j { diag } else { off };
                    }
                }
            }
            Self::K80 => {
                Self::hky85_matrix_into(&[0.25, 0.25, 0.25, 0.25], d, kappa, out);
            }
            Self::Hky85 { pi } => {
                Self::hky85_matrix_into(pi, d, kappa, out);
            }
            Self::GeneralizedF81 { pi } => {
                let k = pi.len();
                let sum_sq: f64 = pi.iter().map(|&p| p * p).sum();
                let scale = (1.0 - sum_sq).max(1e-12);
                let beta = d / scale;
                let exp_neg_beta = (-beta).exp();
                let one_minus_e = 1.0 - exp_neg_beta;
                for i in 0..k {
                    let mut row_off = 0.0;
                    for j in 0..k {
                        if i != j {
                            let p = (pi[j] * one_minus_e).clamp(0.0, 1.0);
                            out[i * k + j] = p;
                            row_off += p;
                        }
                    }
                    out[i * k + i] = (1.0 - row_off).clamp(0.0, 1.0);
                }
            }
        }
    }

    /// Convenience allocating wrapper returning `P(d)` as a row-major `Vec<f64>`.
    pub fn transition_matrix(&self, d: f64, kappa: f64) -> Vec<f64> {
        let k = self.num_states();
        let mut buf = vec![0.0; k * k];
        self.transition_matrix_into(d, kappa, &mut buf);
        buf
    }

    #[inline]
    fn hky85_matrix_into(pi: &[f64; 4], d: f64, kappa: f64, out: &mut [f64]) {
        let pi_a = pi[0];
        let pi_c = pi[1];
        let pi_g = pi[2];
        let pi_t = pi[3];
        let pi_r = (pi_a + pi_g).max(1e-12);
        let pi_y = (pi_c + pi_t).max(1e-12);

        // Scaling factor S ensures branch length d equals expected substitutions per site
        let s = (2.0 * (pi_a * pi_g * kappa + pi_c * pi_t * kappa + pi_r * pi_y)).max(1e-12);
        let beta = d / s;

        let e_tv = (-beta).exp();
        let one_minus_e_tv = 1.0 - e_tv;
        let e_r = (-beta * (kappa * pi_r + pi_y)).exp();
        let e_y = (-beta * (kappa * pi_y + pi_r)).exp();

        let factor_ts_r = 1.0 + (pi_y / pi_r) * e_tv - e_r / pi_r;
        let factor_ts_y = 1.0 + (pi_r / pi_y) * e_tv - e_y / pi_y;

        // State ordering: 0=A (R), 1=C (Y), 2=G (R), 3=T (Y)
        for i in 0..4 {
            let i_purine = i == 0 || i == 2;
            let mut row_off = 0.0;
            for j in 0..4 {
                if i == j {
                    continue;
                }
                let j_purine = j == 0 || j == 2;
                let p = if i_purine != j_purine {
                    pi[j] * one_minus_e_tv
                } else if i_purine {
                    pi[j] * factor_ts_r
                } else {
                    pi[j] * factor_ts_y
                };
                let p = p.clamp(0.0, 1.0);
                out[i * 4 + j] = p;
                row_off += p;
            }
            out[i * 4 + i] = (1.0 - row_off).clamp(0.0, 1.0);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn test_hky85_row_sums_reversibility_and_expected_rate() {
        let pi = [0.32, 0.18, 0.17, 0.33]; // GC = 0.35 (AT-rich plant genome)
        let model = SubstModel::hky85(pi).unwrap();
        let kappa = 3.5;

        for &d in &[0.0, 1e-5, 0.05, 0.3, 2.5] {
            let p = model.transition_matrix(d, kappa);
            for i in 0..4 {
                let row_sum: f64 = (0..4).map(|j| p[i * 4 + j]).sum();
                assert_relative_eq!(row_sum, 1.0, epsilon = 1e-12);
                for j in 0..4 {
                    // Detailed balance: pi_i P_ij(d) = pi_j P_ji(d)
                    assert_relative_eq!(
                        pi[i] * p[i * 4 + j],
                        pi[j] * p[j * 4 + i],
                        epsilon = 1e-12
                    );
                }
            }
        }

        // Check expected substitution rate at small d -> total off-diagonal prob sum / d -> 1.0
        let d_small = 1e-7;
        let p_small = model.transition_matrix(d_small, kappa);
        let mut expected_subs = 0.0;
        for i in 0..4 {
            expected_subs += pi[i] * (1.0 - p_small[i * 4 + i]);
        }
        assert_relative_eq!(expected_subs / d_small, 1.0, epsilon = 1e-5);
    }

    #[test]
    fn test_hky85_reduces_to_k80_and_jc69() {
        let k80 = SubstModel::K80;
        let hky_unif = SubstModel::hky85([0.25; 4]).unwrap();
        let p_k80 = k80.transition_matrix(0.2, 2.7);
        let p_hky = hky_unif.transition_matrix(0.2, 2.7);
        for (a, b) in p_k80.iter().zip(p_hky.iter()) {
            assert_relative_eq!(a, b, epsilon = 1e-12);
        }

        let jc = SubstModel::Jc69;
        let p_jc = jc.transition_matrix(0.2, 1.0);
        let p_k80_1 = k80.transition_matrix(0.2, 1.0);
        let f81_4 = SubstModel::jc69_k(4).unwrap().transition_matrix(0.2, 1.0);
        for i in 0..16 {
            assert_relative_eq!(p_jc[i], p_k80_1[i], epsilon = 1e-12);
            assert_relative_eq!(p_jc[i], f81_4[i], epsilon = 1e-12);
        }
    }

    #[test]
    fn test_generalized_k_state_f81_detailed_balance() {
        let pi = vec![0.1, 0.25, 0.4, 0.15, 0.1];
        let model = SubstModel::f81(pi.clone()).unwrap();
        let p = model.transition_matrix(0.15, 1.0);
        let k = pi.len();
        for i in 0..k {
            let row_sum: f64 = (0..k).map(|j| p[i * k + j]).sum();
            assert_relative_eq!(row_sum, 1.0, epsilon = 1e-12);
            for j in 0..k {
                assert_relative_eq!(pi[i] * p[i * k + j], pi[j] * p[j * k + i], epsilon = 1e-12);
            }
        }
    }
}
