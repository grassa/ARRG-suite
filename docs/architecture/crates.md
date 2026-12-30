# Workspace Crates & Packages

Complete module map for `/code/arrg-suite/` (`version = "0.2.0"`, Rust 2021 edition, 13 crates + 2 Python packages).

## Rust Workspace Crates

| Crate | LOC | Unit Tests | Responsibility |
|---|---:|---:|---|
| `arrg-core` | 967 | 2 | Shared domain IDs, split-only homology intervals, enums, numerically stable math primitives (`logaddexp`, Beta-Binomial), Parquet/SQLite schemas, and `TreeEngine` interface |
| `arrg-store` | 5,901 | 7 | Vendored C99 `tskit` + `kastore` FFI, SQLite WAL provenance registry, ZSTD Arrow/Parquet I/O & compactor, deterministic validator, and exporters (PAF, FASTA, AGP, BEDPE, HapMap, VCF v4.3/BCF, GFA v1.1, PLINK2) |
| `arrg-prep` | 5,097 | 10 | Zero-temp-disk SRA/ENA HTTPS Range streaming (with `fasterq-dump` fallback), ENA/NCBI metadata auto-presets, 2-color poly-G & overlap trimming/merging, long-read chimera splitting, and native `mmap` Kraken 2 (`.k2d`) decontamination & multi-bucket partitioning |
| `arrg-kmer` | 4,509 | 14 | 2-bit canonical $k$-mers, ntHash, minimizers, PTRHash-inspired pilot-table static MPHF + organellar/contaminant sidecars, plain/gz/Zstd/stdin/FIFO streaming scanner with parallel merge, and `ggcat`/in-memory colored cDBG bridge |
| `arrg-cbc` | 5,478 | 12 | Snarl/knot detection & contraction (`--repeat-fasta`), SFS-safe bubble LRT & paralog quarantine, 1D DP colinear block segmentation, 12-col PAF crosswalk, `TIGHT`/`DARK_SPAN` macro-adjacencies, and Linear Consensus Path (LCP) solver |
| `arrg-graphmark` | 5,249 | 14 | Knot-quarantined lazy $k$-escalation, 2-stage CELF submodular signature selector, Beta-Binomial & decorrelated Tier 3 signature-block GL models, ploidy/aneuploidy LRT, and Tier 5 callable-masked VCF/gVCF+BED ingester |
| `arrg-polarize` | 5,061 | 13 | Multi-outgroup ($1\dots M$) synteny-chained allele scoring, ambiguity-bitmask Felsenstein pruning, closed-form JC69/K80/HKY85 CTMC, Nelder–Mead ML branch lengths, EM Empirical Bayes unfolded SFS prior, and structural SV polarity |
| `arrg-ls` | 6,487 | 15 | Cancellation-free lumpable CTMC kernels, haploid/diploid/polyploid forward-backward copying, PBWT donor pruning, family-LOO & reliability gates, Lander–Green pedigree HMM, and dual-decomposition diploid phasing |
| `arrg-tree` | 2,878 | 5 | Active $Z=1$ carrier filtering, soft-GL painting, heterochronous dating, breakpoint SINGER-style MCMC rethreading, and cross-block stitching into `ancestry.trees` |
| `arrg-reconcile` | 3,731 | 10 | Felsenstein Dollo/birth-death PAV/CNV solver, DeCoSTAR extremity DP, herbarium-bounded rearrangement event ages, coordinate liftover, and EIG/USD experimental design |
| `arrg-rmap` | 4,451 | 12 | 5-source structure-conditioned recombination map ($r_0(x)\kappa(x)\eta$), 2-state+NCO meiosis HMM, Haldane–Waddington selfing transitions, and Schur-complement identifiability diagnostics |
| `arrg-epoch` | 5,628 | 5 | 4-tier content-addressed SHA-256 dependency DAG, LOO KDE novelty admission gate, split-only coordinate ledger, and cross-fitted coordinate-ascent EM coordinator |
| `arrg-cli` | 5,451 | 3 | Unified 16-subcommand `arrg` binary (`init`, `prep`, `register`, `build-catalog`, `ingest`, `polarize`, `ls`, `tree`, `reconcile`, `rmap`, `epoch`, `liftover`, `design`, `export`, `validate`, `status`) |

**Totals:** 60,888 LOC across 13 crates; **122 `#[test]` functions passing** (`cargo test --workspace --offline`).

## Python Packages (`code/arrg-suite/python/`)

| Package | LOC | Tests | Responsibility |
|---|---:|---:|---|
| `arrg_py` | 3,522 | 7 | Epoch bundle loader (`ArrgBundle`, `open_epoch`), CLI runner (`ArrgCli`), and `tsinfer`/`tsdate`/`SINGER` adapters (`TsinferTsdateAdapter`, `SingerSubprocessAdapter`) |
| `sim_bench` | 4,063 | 6 | `msprime` + structural rearrangement simulator, Tier 1–5 + outgroup assay synthesizer, bootstrap/paired-delta metrics, and pre-specified Stages A–E / Regimes R5–R8 validation protocol |
