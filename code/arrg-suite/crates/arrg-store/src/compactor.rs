use crate::parquet_io::{
    genotypes_gl_path, read_library_evidence, write_genotypes_gl,
};
use anyhow::{ensure, Context, Result};
use arrg_core::{GenotypeGlRecord, IndividualId, LibraryEvidenceRecord, MarkerId, StableUid};
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

/// Sums prior-free `log_likelihood` across all libraries of each individual,
/// returning records sorted in block-major order `(stable_uid, marker_id, individual_id, dosage)`.
/// `GenotypeGlRecord` strictly contains data-only log-likelihoods with zero priors and no hard GT calls.
pub fn compact_evidence_records(records: &[LibraryEvidenceRecord]) -> Result<Vec<GenotypeGlRecord>> {
    let mut acc: BTreeMap<(StableUid, MarkerId, IndividualId, u8), f64> = BTreeMap::new();
    for rec in records {
        ensure!(
            rec.log_likelihood.is_finite(),
            "non-finite log_likelihood {} in library '{}' for individual '{}' marker '{}'",
            rec.log_likelihood,
            rec.library_id,
            rec.individual_id,
            rec.marker_id
        );
        let key = (
            rec.stable_uid.clone(),
            rec.marker_id.clone(),
            rec.individual_id.clone(),
            rec.dosage,
        );
        *acc.entry(key).or_insert(0.0) += rec.log_likelihood;
    }

    let out: Vec<GenotypeGlRecord> = acc
        .into_iter()
        .map(
            |((stable_uid, marker_id, individual_id, dosage), log_likelihood)| GenotypeGlRecord {
                stable_uid,
                marker_id,
                individual_id,
                dosage,
                log_likelihood,
            },
        )
        .collect();

    for rec in &out {
        ensure!(
            rec.log_likelihood.is_finite(),
            "summed log_likelihood overflowed to non-finite for {} / {} / {}",
            rec.stable_uid,
            rec.marker_id,
            rec.individual_id
        );
    }

    Ok(out)
}

/// Reads all `<evidence_dir>/*.parquet` (`LibraryEvidenceRecord` files), sums prior-free
/// `log_likelihood` across libraries per individual, sorts by `(stable_uid, marker_id, individual_id, dosage)`,
/// and writes `<out_gl_path>` (`genotypes_gl.parquet`) with ZSTD level 3.
pub fn compact_evidence_to_block_major(
    evidence_dir: impl AsRef<Path>,
    out_gl_path: impl AsRef<Path>,
) -> Result<usize> {
    let evidence_dir = evidence_dir.as_ref();
    let mut paths = Vec::new();
    if evidence_dir.exists() {
        for entry in fs::read_dir(evidence_dir).with_context(|| {
            format!(
                "failed to read genotype_evidence directory {}",
                evidence_dir.display()
            )
        })? {
            let entry = entry?;
            let path = entry.path();
            if path.is_file() && path.extension().and_then(|s| s.to_str()) == Some("parquet") {
                paths.push(path);
            }
        }
    }
    paths.sort();

    let mut all_records = Vec::new();
    for path in paths {
        all_records.extend(read_library_evidence(&path)?);
    }

    let compacted = compact_evidence_records(&all_records)?;
    let count = compacted.len();
    write_genotypes_gl(out_gl_path, &compacted)?;
    Ok(count)
}

/// Convenience wrapper for `<workspace_dir>/genotype_evidence` -> `<workspace_dir>/genotypes_gl.parquet`.
pub fn compact_workspace_evidence(workspace_dir: impl AsRef<Path>) -> Result<usize> {
    let ws = workspace_dir.as_ref();
    compact_evidence_to_block_major(ws.join("genotype_evidence"), genotypes_gl_path(ws))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parquet_io::{genotype_evidence_path, read_genotypes_gl, write_library_evidence};
    use arrg_core::LibraryId;
    use tempfile::tempdir;

    #[test]
    fn test_compact_evidence_to_block_major_sums_and_sorts() {
        let dir = tempdir().unwrap();
        let lib1 = LibraryId::new("lib1");
        let lib2 = LibraryId::new("lib2");

        // Two libraries for ind1 (plus ind2 in lib2), deliberately unsorted
        write_library_evidence(
            genotype_evidence_path(dir.path(), &lib1),
            &[
                LibraryEvidenceRecord {
                    library_id: lib1.clone(),
                    individual_id: IndividualId::new("ind1"),
                    stable_uid: StableUid::new("uid_b"),
                    marker_id: MarkerId::new("m1"),
                    dosage: 1,
                    log_likelihood: -2.0,
                },
                LibraryEvidenceRecord {
                    library_id: lib1.clone(),
                    individual_id: IndividualId::new("ind1"),
                    stable_uid: StableUid::new("uid_a"),
                    marker_id: MarkerId::new("m1"),
                    dosage: 0,
                    log_likelihood: -0.5,
                },
            ],
        )
        .unwrap();

        write_library_evidence(
            genotype_evidence_path(dir.path(), &lib2),
            &[
                LibraryEvidenceRecord {
                    library_id: lib2.clone(),
                    individual_id: IndividualId::new("ind1"),
                    stable_uid: StableUid::new("uid_a"),
                    marker_id: MarkerId::new("m1"),
                    dosage: 0,
                    log_likelihood: -0.3,
                },
                LibraryEvidenceRecord {
                    library_id: lib2.clone(),
                    individual_id: IndividualId::new("ind2"),
                    stable_uid: StableUid::new("uid_a"),
                    marker_id: MarkerId::new("m1"),
                    dosage: 0,
                    log_likelihood: -1.2,
                },
            ],
        )
        .unwrap();

        let count = compact_workspace_evidence(dir.path()).unwrap();
        assert_eq!(count, 3);

        let gls = read_genotypes_gl(genotypes_gl_path(dir.path())).unwrap();
        assert_eq!(gls.len(), 3);

        // Verify block-major sort order: (stable_uid, marker_id, individual_id, dosage)
        assert_eq!(gls[0].stable_uid.as_str(), "uid_a");
        assert_eq!(gls[0].individual_id.as_str(), "ind1");
        assert!((gls[0].log_likelihood - (-0.8)).abs() < 1e-12);

        assert_eq!(gls[1].stable_uid.as_str(), "uid_a");
        assert_eq!(gls[1].individual_id.as_str(), "ind2");
        assert!((gls[1].log_likelihood - (-1.2)).abs() < 1e-12);

        assert_eq!(gls[2].stable_uid.as_str(), "uid_b");
        assert_eq!(gls[2].individual_id.as_str(), "ind1");
        assert!((gls[2].log_likelihood - (-2.0)).abs() < 1e-12);
    }

    #[test]
    fn test_compact_rejects_nan_or_inf() {
        let bad = vec![LibraryEvidenceRecord {
            library_id: LibraryId::new("lib1"),
            individual_id: IndividualId::new("ind1"),
            stable_uid: StableUid::new("uid_a"),
            marker_id: MarkerId::new("m1"),
            dosage: 0,
            log_likelihood: f64::NAN,
        }];
        assert!(compact_evidence_records(&bad).is_err());
    }
}
