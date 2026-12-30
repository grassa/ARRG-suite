use arrg_core::IdentifiabilityStatus;
use serde::{Deserialize, Serialize};

/// Identifies the five data/prior modalities in `arrg-rmap`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum DataSourceKind {
    ExternalGeneticMap,
    ArgExposure,
    AdmixtureLai,
    CovariatePrior,
    DirectPedigree,
}

/// Per-interval Fisher Information and structural identifiability diagnostic.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IntervalFisherBreakdown {
    pub interval_idx: usize,
    pub interval_id: String,
    pub fisher_source1_dm: f64,
    pub fisher_source2_dm: f64,
    pub fisher_source3_dm: f64,
    pub fisher_source5_dm: f64,
    pub fisher_prior_dm: f64,
    pub fisher_kappa_hom: f64,
    pub fisher_kappa_het: f64,
    pub schur_anchored_info_dm: f64,
    pub schur_anchored_info_kappa: f64,
    pub identifiability_r0_scale: IdentifiabilityStatus,
    pub identifiability_kappa: IdentifiabilityStatus,
}

/// Cohort-wide parameter identifiability diagnostic report across all intervals and global scales.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IdentifiabilityReport {
    pub per_interval: Vec<IntervalFisherBreakdown>,
    pub global_eta_anchored: bool,
    pub global_ne_anchored: bool,
    pub global_adm_anchored: bool,
    pub n_anchored_r0: usize,
    pub n_confounded_ne: usize,
    pub n_confounded_adm: usize,
    pub n_prior_only: usize,
}

/// Symmetric dense matrix helper for Fisher Information and Laplace Hessian inversion.
#[derive(Debug, Clone)]
pub struct DenseSymMatrix {
    pub dim: usize,
    pub data: Vec<f64>,
}

impl DenseSymMatrix {
    pub fn zeros(dim: usize) -> Self {
        Self {
            dim,
            data: vec![0.0; dim * dim],
        }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.dim + c]
    }

    #[inline]
    pub fn add_to(&mut self, r: usize, c: usize, val: f64) {
        self.data[r * self.dim + c] += val;
    }

    /// Adds outer product `weight * j * j^T` into the symmetric matrix.
    pub fn add_rank1(&mut self, weight: f64, j: &[f64]) {
        if weight <= 0.0 {
            return;
        }
        let n = self.dim;
        for r in 0..n {
            let jr = j[r];
            if jr == 0.0 {
                continue;
            }
            let wjr = weight * jr;
            let row_off = r * n;
            for c in 0..n {
                let jc = j[c];
                if jc != 0.0 {
                    self.data[row_off + c] += wjr * jc;
                }
            }
        }
    }

    pub fn add_matrix(&mut self, other: &Self) {
        assert_eq!(self.dim, other.dim);
        for (a, b) in self.data.iter_mut().zip(other.data.iter()) {
            *a += *b;
        }
    }

    /// Computes `(self + diag_ridge * I)^{-1}` via Cholesky `L L^T` factorization.
    /// Returns `None` if not positive definite even after adding the ridge.
    pub fn invert_spd(&self, diag_ridge: f64) -> Option<Self> {
        let n = self.dim;
        if n == 0 {
            return Some(Self::zeros(0));
        }
        let mut l = vec![0.0_f64; n * n];
        for i in 0..n {
            for j in 0..=i {
                let mut sum = self.get(i, j);
                if i == j {
                    sum += diag_ridge;
                }
                for k in 0..j {
                    sum -= l[i * n + k] * l[j * n + k];
                }
                if i == j {
                    if !sum.is_finite() || sum <= 0.0 {
                        return None;
                    }
                    l[i * n + j] = sum.sqrt();
                } else {
                    l[i * n + j] = sum / l[j * n + j];
                }
            }
        }

        // Solve L * Y = I, then L^T * X = Y
        let mut inv = vec![0.0_f64; n * n];
        let mut y = vec![0.0_f64; n];
        for col in 0..n {
            for i in 0..n {
                let mut sum = if i == col { 1.0 } else { 0.0 };
                for k in 0..i {
                    sum -= l[i * n + k] * y[k];
                }
                y[i] = sum / l[i * n + i];
            }
            for i in (0..n).rev() {
                let mut sum = y[i];
                for k in (i + 1)..n {
                    sum -= l[k * n + i] * inv[k * n + col];
                }
                inv[i * n + col] = sum / l[i * n + i];
            }
        }
        Some(Self { dim: n, data: inv })
    }

    /// Solves `(self + diag_ridge * I) * x = b` via Cholesky factorization.
    pub fn solve_spd(&self, b: &[f64], diag_ridge: f64) -> Option<Vec<f64>> {
        let n = self.dim;
        if n == 0 {
            return Some(Vec::new());
        }
        let mut l = vec![0.0_f64; n * n];
        for i in 0..n {
            for j in 0..=i {
                let mut sum = self.get(i, j);
                if i == j {
                    sum += diag_ridge;
                }
                for k in 0..j {
                    sum -= l[i * n + k] * l[j * n + k];
                }
                if i == j {
                    if !sum.is_finite() || sum <= 0.0 {
                        return None;
                    }
                    l[i * n + j] = sum.sqrt();
                } else {
                    l[i * n + j] = sum / l[j * n + j];
                }
            }
        }

        let mut y = vec![0.0_f64; n];
        for i in 0..n {
            let mut sum = b[i];
            for k in 0..i {
                sum -= l[i * n + k] * y[k];
            }
            y[i] = sum / l[i * n + i];
        }
        let mut x = vec![0.0_f64; n];
        for i in (0..n).rev() {
            let mut sum = y[i];
            for k in (i + 1)..n {
                sum -= l[k * n + i] * x[k];
            }
            x[i] = sum / l[i * n + i];
        }
        Some(x)
    }
}

/// Accumulator for building the 5-source Fisher Information diagnostic matrix.
/// Parameter layout:
///   `0..n_iv`                : `log(ΔM_{0,t})`
///   `n_iv`                   : `log(η)`
///   `n_iv + 1`               : `log(ν_{N_e})`  (4 * N_e nuisance scale for Source 2)
///   `n_iv + 2`               : `log(ν_adm)`    (admixture 2 m(1-m)t nuisance scale for Source 3)
///   `n_iv + 3 .. n_iv+3+n_c` : `log(κ_c)`      (per-inversion-cluster suppression scale)
pub struct FisherDiagnosticBuilder {
    pub n_iv: usize,
    pub n_clusters: usize,
    pub f_s1: DenseSymMatrix,
    pub f_s2: DenseSymMatrix,
    pub f_s3: DenseSymMatrix,
    pub f_s5: DenseSymMatrix,
    pub prior_diag: Vec<f64>,
    pub interval_cluster: Vec<Option<usize>>,
    pub kappa_hom_info: Vec<f64>,
    pub kappa_het_info: Vec<f64>,
    pub interval_ids: Vec<String>,
}

impl FisherDiagnosticBuilder {
    pub fn new(
        interval_ids: Vec<String>,
        interval_cluster: Vec<Option<usize>>,
        n_clusters: usize,
    ) -> Self {
        let n_iv = interval_ids.len();
        let dim = n_iv + 3 + n_clusters;
        Self {
            n_iv,
            n_clusters,
            f_s1: DenseSymMatrix::zeros(dim),
            f_s2: DenseSymMatrix::zeros(dim),
            f_s3: DenseSymMatrix::zeros(dim),
            f_s5: DenseSymMatrix::zeros(dim),
            prior_diag: vec![0.0; n_iv],
            interval_cluster,
            kappa_hom_info: vec![0.0; n_iv],
            kappa_het_info: vec![0.0; n_iv],
            interval_ids,
        }
    }

    pub fn dim(&self) -> usize {
        self.n_iv + 3 + self.n_clusters
    }

    pub fn idx_eta(&self) -> usize {
        self.n_iv
    }

    pub fn idx_ne(&self) -> usize {
        self.n_iv + 1
    }

    pub fn idx_adm(&self) -> usize {
        self.n_iv + 2
    }

    pub fn idx_cluster(&self, c: usize) -> usize {
        self.n_iv + 3 + c
    }

    /// Evaluates Schur-complement information on the data-only Fisher matrix (Sources 1, 2, 3, 5)
    /// and classifies `identifiability_r0_scale` and `identifiability_kappa` for every interval.
    pub fn analyze(&self) -> IdentifiabilityReport {
        let dim = self.dim();
        let mut f_data = DenseSymMatrix::zeros(dim);
        f_data.add_matrix(&self.f_s1);
        f_data.add_matrix(&self.f_s2);
        f_data.add_matrix(&self.f_s3);
        f_data.add_matrix(&self.f_s5);

        let ridge = 1e-10_f64;
        let cov = f_data.invert_spd(ridge);

        let schur_info = |idx: usize| -> f64 {
            let raw = f_data.get(idx, idx);
            if raw <= 1e-12 {
                return 0.0;
            }
            if let Some(ref inv) = cov {
                let var = inv.get(idx, idx);
                if var > 0.0 && var.is_finite() {
                    return (1.0 / var - ridge).max(0.0);
                }
            }
            0.0
        };

        let schur_eta = schur_info(self.idx_eta());
        let schur_ne = schur_info(self.idx_ne());
        let schur_adm = schur_info(self.idx_adm());

        let global_eta_anchored = schur_eta > 1e-6;
        let global_ne_anchored = f_data.get(self.idx_ne(), self.idx_ne()) > 1e-9 && schur_ne > 1e-6;
        let global_adm_anchored =
            f_data.get(self.idx_adm(), self.idx_adm()) > 1e-9 && schur_adm > 1e-6;

        let mut per_interval = Vec::with_capacity(self.n_iv);
        let mut n_anchored_r0 = 0;
        let mut n_confounded_ne = 0;
        let mut n_confounded_adm = 0;
        let mut n_prior_only = 0;

        for t in 0..self.n_iv {
            let fs1 = self.f_s1.get(t, t);
            let fs2 = self.f_s2.get(t, t);
            let fs3 = self.f_s3.get(t, t);
            let fs5 = self.f_s5.get(t, t);
            let f_tot = fs1 + fs2 + fs3 + fs5;
            let schur_dm = schur_info(t);

            let status_r0 = if f_tot <= 1e-9 {
                IdentifiabilityStatus::PriorOnly
            } else if schur_dm > 1e-5 * f_tot && schur_dm > 1e-7 {
                IdentifiabilityStatus::Anchored
            } else if fs2 > 1e-9 && fs2 >= fs3 {
                IdentifiabilityStatus::ConfoundedNe
            } else if fs3 > 1e-9 {
                IdentifiabilityStatus::ConfoundedAdmTime
            } else {
                IdentifiabilityStatus::PriorOnly
            };

            match status_r0 {
                IdentifiabilityStatus::Anchored => n_anchored_r0 += 1,
                IdentifiabilityStatus::ConfoundedNe => n_confounded_ne += 1,
                IdentifiabilityStatus::ConfoundedAdmTime => n_confounded_adm += 1,
                IdentifiabilityStatus::PriorOnly => n_prior_only += 1,
            }

            let (schur_k, status_kappa) = if let Some(c) = self.interval_cluster[t] {
                let c_idx = self.idx_cluster(c);
                let fk_raw = f_data.get(c_idx, c_idx);
                let sk = schur_info(c_idx);
                let st = if self.kappa_het_info[t] <= 1e-9 && fk_raw <= 1e-9 {
                    IdentifiabilityStatus::PriorOnly
                } else if sk > 1e-5 * fk_raw && sk > 1e-7 && self.kappa_het_info[t] > 1e-9 {
                    IdentifiabilityStatus::Anchored
                } else if self.kappa_het_info[t] > 1e-9 && self.kappa_hom_info[t] <= 1e-9 {
                    if fs2 >= fs3 && fs2 > 1e-9 {
                        IdentifiabilityStatus::ConfoundedNe
                    } else if fs3 > 1e-9 {
                        IdentifiabilityStatus::ConfoundedAdmTime
                    } else {
                        IdentifiabilityStatus::PriorOnly
                    }
                } else {
                    IdentifiabilityStatus::PriorOnly
                };
                (sk, st)
            } else {
                // Colinear interval (not inside/flanking an inversion): κ ≡ 1 by definition.
                let st = if f_tot <= 1e-9 {
                    IdentifiabilityStatus::PriorOnly
                } else {
                    IdentifiabilityStatus::Anchored
                };
                (f_tot, st)
            };

            per_interval.push(IntervalFisherBreakdown {
                interval_idx: t,
                interval_id: self.interval_ids[t].clone(),
                fisher_source1_dm: fs1,
                fisher_source2_dm: fs2,
                fisher_source3_dm: fs3,
                fisher_source5_dm: fs5,
                fisher_prior_dm: self.prior_diag[t],
                fisher_kappa_hom: self.kappa_hom_info[t],
                fisher_kappa_het: self.kappa_het_info[t],
                schur_anchored_info_dm: schur_dm,
                schur_anchored_info_kappa: schur_k,
                identifiability_r0_scale: status_r0,
                identifiability_kappa: status_kappa,
            });
        }

        IdentifiabilityReport {
            per_interval,
            global_eta_anchored,
            global_ne_anchored,
            global_adm_anchored,
            n_anchored_r0,
            n_confounded_ne,
            n_confounded_adm,
            n_prior_only,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_schur_complement_detects_ne_confounding_vs_anchoring() {
        let mut builder = FisherDiagnosticBuilder::new(
            vec!["iv0".into(), "iv1".into(), "iv2".into()],
            vec![None, Some(0), None],
            1,
        );
        let dim = builder.dim();

        // Interval 0 & 1 have Source 2 (ARG exposure) with both hom and het on iv1
        // Note: Source 2 absorbs global η into ν_Ne (so j[idx_eta] = 0, j[idx_ne] = 1).
        for (t, is_het) in [(0, false), (1, false), (1, true)] {
            let mut j = vec![0.0; dim];
            j[t] = 1.0;
            j[builder.idx_ne()] = 1.0;
            if is_het {
                j[builder.idx_cluster(0)] = 1.0;
                builder.kappa_het_info[t] += 50.0;
            } else {
                builder.kappa_hom_info[t] += 50.0;
            }
            builder.f_s2.add_rank1(50.0, &j);
        }

        // Without Source 1 or Source 5: iv0 and iv1 are CONFOUNDED_NE for r0, iv2 is PRIOR_ONLY,
        // while iv1's kappa is ANCHORED via hom vs het contrast!
        let rep_unanchored = builder.analyze();
        assert_eq!(
            rep_unanchored.per_interval[0].identifiability_r0_scale,
            IdentifiabilityStatus::ConfoundedNe
        );
        assert_eq!(
            rep_unanchored.per_interval[1].identifiability_r0_scale,
            IdentifiabilityStatus::ConfoundedNe
        );
        assert_eq!(
            rep_unanchored.per_interval[2].identifiability_r0_scale,
            IdentifiabilityStatus::PriorOnly
        );
        assert_eq!(
            rep_unanchored.per_interval[1].identifiability_kappa,
            IdentifiabilityStatus::Anchored
        );

        // Now add Source 5 reference-class direct pedigree on interval 0 (independent of N_e,
        // defines baseline Morgan r_0 so j5[idx_eta] = 0, and propagates scale anchoring via ν_Ne to iv1!)
        let mut j5 = vec![0.0; dim];
        j5[0] = 1.0;
        builder.f_s5.add_rank1(40.0, &j5);

        let rep_anchored = builder.analyze();
        assert_eq!(
            rep_anchored.per_interval[0].identifiability_r0_scale,
            IdentifiabilityStatus::Anchored
        );
        assert_eq!(
            rep_anchored.per_interval[1].identifiability_r0_scale,
            IdentifiabilityStatus::Anchored
        );
        assert_eq!(
            rep_anchored.per_interval[2].identifiability_r0_scale,
            IdentifiabilityStatus::PriorOnly
        );
    }
}
