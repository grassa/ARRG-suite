# Quickstart

This quickstart runs the bundled self-contained mini cohort (`examples/mini_cohort/`) against your compiled `arrg` binary. No internet access, SRA accessions, or Kraken 2 database are required.

## 1. Run the End-to-End Script

From the repository root:

```bash
./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out
```

The script automatically locates `arrg` from `ARRG_BIN`, `code/arrg-suite/target/release/arrg`, or `PATH`, and executes:

1. `arrg init` — initialize the workspace directory and SQLite WAL registry.
2. `arrg register` — register 4 individuals (3 ingroup diploids + 1 haploid outgroup), 4 samples (including 1 dated herbarium specimen at age 120 ± 5 generations), 4 libraries, and 1 maternal pedigree edge.
3. `arrg epoch` — construct the catalog, run k-mer ingestion, outgroup polarization, structure-aware copying, local ARG inference, reconciliation, rate-map estimation, and SHA-256 epoch commit.
4. `arrg validate --strict` — enforce foreign-key, probability-simplex, evidence-only GL, and `tskit` tree invariants.
5. `arrg status --json` — print cohort counts and content-addressed SHA-256 digests.
6. `arrg liftover` — project `features.bed` across the homology axis.
7. `arrg design` — rank candidate follow-up assays by expected information gain per USD.
8. `arrg export vcf | gfa | gwas` — emit standard downstream formats.

## 2. Inspect Key Outputs

### Measured Reference Output (`arrg 0.2.0`, macOS arm64)

- **Total wall-clock runtime:** `0.079 s` (all steps combined)
- **Strict validation:**

```json
{
  "workspace": "/tmp/arrg_mini_cohort_out/cohort.arrg",
  "strict": true,
  "valid": true,
  "sqlite_checked": true,
  "trees_checked": true,
  "segments_checked": 2,
  "gl_records_checked": 28,
  "posterior_simplices_checked": 12,
  "rearrangements_checked": 0,
  "z0_checks_passed": 7,
  "violations": []
}
```

- **Exported files in `/tmp/arrg_mini_cohort_out/`:**
  - `cohort.arrg/` — workspace containing `registry.sqlite`, `epoch_manifest.json`, `ancestry.trees`, and Parquet evidence/posterior tables
  - `status.json` — workspace summary and SHA-256 digests
  - `cohort.vcf.gz` — VCF v4.3 export (4 records)
  - `synteny.gfa` — GFA v1.1 macro-synteny graph (2 records)
  - `gwas.{pvar,psam,dosage.tsv,grm.bin,grm.id,grm.N.bin}` — PLINK2/GWAS matrices
  - `design.json` — EIG/USD assay recommendations
  - `lifted.bed` — liftover output (note: `pav_absent: 2` on this toy fixture because it contains no `chr1` PAF mappings)

## 3. Standalone Streaming Preprocessing Check (Optional)

If you have network access or a local Kraken 2 `.k2d` database, inspect remote SRA metadata without downloading reads:

```bash
arrg-prep meta --sra ERR3239334
```

Or run the fused streaming preprocessor:

```bash
arrg-prep run --sra ERR3239334 --preset auto \
  --kraken-db /path/to/kraken2_db --target-taxid 33090 \
  --out-endogenous ./clean.fq.zst \
  --kreport ./run.kreport.tsv \
  --qc-json ./run.qc.json
```

See [Streaming Preprocessing](../workflows/preprocessing.md) for all presets, decontamination modes, and partitioning flags.
