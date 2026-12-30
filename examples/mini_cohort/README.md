# ARRG-suite Mini Cohort Example

A tiny, self-contained synthetic cohort designed to verify an `arrg-suite` installation and demonstrate an end-to-end command workflow on an ordinary workstation in under one second—no external downloads or Kraken 2 database required.

## Contents

| File | Description |
|---|---|
| `data/ind1.fa` | Diploid Tier 1 haplotype assembly (`ind1#H1#chr1`, `ind1#H2#chr1`, 72 bp synthetic locus with 1 heterozygous SNP) |
| `data/ind2.fa` | Diploid Tier 1 haplotype assembly (`ind2#H1#chr1`, `ind2#H2#chr1`) |
| `data/ind3_herbarium.fa` | Tier 3 historic/herbarium reads (4 single-end reads for dated sample `s3`) |
| `data/og1.fa` | Haploid outgroup assembly (`og1#chr1`) |
| `data/individuals.tsv` | Individual metadata (3 ingroup diploids + 1 haploid outgroup) |
| `data/samples.tsv` | Sample metadata including dated herbarium age (`collection_age_gen = 120.0`, `age_sd_gen = 5.0`) |
| `data/libraries.tsv` | Library manifests pointing to relative `data/*.fa` paths |
| `data/pedigree.tsv` | One recorded maternal pedigree link (`ind3` ← `ind1`) |
| `data/features.bed` | Sample BED intervals for `arrg liftover` |
| `run_example.sh` | Executable script running `init`, `register`, `epoch`, `validate --strict`, `status`, `liftover`, `design`, and `export` (`vcf`, `gfa`, `gwas`) |

## Run

```bash
./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out
```

The script automatically resolves `arrg` from `ARRG_BIN`, `code/arrg-suite/target/release/arrg`, or `PATH`.

## Measured Reference Run

- **Binary:** `arrg 0.2.0` (release build, macOS arm64)
- **Wall-clock runtime:** `0.079 s` (all 9 steps combined)
- **Validation:** `valid: true`, `strict: true`, `segments_checked: 2`, `gl_records_checked: 28`, `posterior_simplices_checked: 12`, `z0_checks_passed: 7`, `violations: []`
- **Produced artifacts:** `cohort.arrg/` (SQLite registry, Parquet tables, `ancestry.trees`, `epoch_manifest.json`), `status.json`, `cohort.vcf.gz`, `synteny.gfa`, `gwas.{pvar,psam,dosage.tsv,grm.bin,grm.id,grm.N.bin}`, `design.json`, `lifted.bed`

## Scope & Limitations

This fixture uses a minimal 72 bp repetitive synthetic sequence purely as a functional smoke test of workspace creation, epoch execution, strict validation, and bioinformatics export. Because of its size, it does **not** demonstrate biological accuracy, large-scale structural rearrangements, or streaming SRA/Kraken 2 preprocessing (see `docs/validation/` and `docs/workflows/preprocessing.md`). In this run, `liftover` reports `pav_absent: 2` because the toy workspace contains no `chr1` PAF alignments in `crosswalk.paf.gz`.
