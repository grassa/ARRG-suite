# Epochs, Validation & Export

For most analyses, `arrg epoch` orchestrates the coupled inference loop, `arrg validate` enforces scientific and storage invariants, and `arrg export` produces standard bioinformatics flat files.

## 1. Run an Epoch Update (`arrg epoch`)

```bash
arrg epoch --workspace ./cohort.arrg \
  --engine native \
  --mcmc-samples 16 \
  --seed 20261215 \
  --k 31 \
  --threads 16 \
  --chrom chr1
```

Pass `--clean-rebuild` to bypass incremental SHA-256 DAG reuse, or `--epoch-id <ID>` to specify a custom epoch label.

## 2. Deterministic Validation (`arrg validate`)

```bash
arrg validate --workspace ./cohort.arrg --strict
```

Checks enforced:

- SQLite foreign-key integrity and WAL consistency;
- Valid probability simplices in `[0, 1]` summing to `1.0` (within `1e-4`);
- Evidence-only GL isolation (zero prior contamination in `genotypes_gl.parquet`);
- `tskit` tree sequence validity, active-carrier (`Z=1`) connectivity, and isolated absent-carrier (`Z=0`) nodes;
- Strict-mode checks requiring committed epoch, `segments.parquet`, and `rate_map.parquet`.

## 3. Inspect Workspace Status (`arrg status`)

```bash
arrg status --workspace ./cohort.arrg --json
```

Reports entity counts (`individuals`, `outgroups`, `samples`, `libraries`, `pedigree_edges`, `relatedness_pairs`, `graph_versions`, `epochs`), the latest committed epoch, and SHA-256 digests for every workspace artifact.

## 4. Bulk Exports (`arrg export`)

```bash
# BGZF-compressed VCF v4.3 (genotypes + SVs)
arrg export vcf --workspace ./cohort.arrg \
  --output cohort.vcf.gz --prior-family arrg_ls

# GFA v1.1 macro-synteny graph + haplotype paths
arrg export gfa --workspace ./cohort.arrg \
  --output synteny.gfa --version 1

# PLINK2 / GWAS dosage + lower-triangular GRM bundle
arrg export gwas --workspace ./cohort.arrg \
  --output-prefix gwas --prior-family arrg_ls
```

See [File Formats](../reference/file-formats.md) for the complete list of internal and exported formats, and [Python API](../reference/python-api.md) for loading committed epochs directly in Python via `arrg_py.open_epoch`.
