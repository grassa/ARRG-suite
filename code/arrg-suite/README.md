# arrg-suite

Coupled Inference of Sequence Ancestry and Genome Architecture via an Ancestral Recombination and Rearrangement Graph (ARRG).

See the top-level [README.md](../../README.md) for installation, quickstart examples, and documentation links.

## Structure
- `vendor/tskit-c`: Vendored C99 `tskit` + `kastore` sources (override with `ARRG_TSKIT_C_DIR`).
- `crates/arrg-prep`: Zero-temp-disk SRA/ENA HTTP Range streaming fetcher, metadata-driven auto-presets (WGS, capture, ancient/herbarium, PacBio HiFi, ONT), synthetic/overlap/chimera trimmer, native `mmap` Kraken 2 (`.k2d`) classifier & multi-bucket partitioner, and standalone `arrg-prep` CLI.
- `crates/arrg-core`: Shared domain IDs, split-only homology intervals, enums, math primitives, Parquet/SQLite schemas, and `TreeEngine` interface.
- `crates/arrg-store`: Embedded C99 `tskit` + `kastore` FFI, SQLite WAL registry, ZSTD Arrow/Parquet I/O & compactor, validator, and standard bioinformatics exporters (PAF, FASTA, AGP, BEDPE, HapMap, VCF/BCF, GFA, PLINK2).
- `crates/arrg-kmer`: 2-bit canonical k-mers, ntHash, minimizers, Pilot-Table static MPHF + organellar/contaminant sidecars, plain/gz/Zstd/stdin/FIFO streaming scanner with parallel merge, and `ggcat` cDBG + 3-layer color rollup bridge.
- `crates/arrg-polarize`: Multi-outgroup (1..M) syntenic alignment, allele-level bubble scoring, ambiguity-bitmask Felsenstein pruning, closed-form JC69/K80/HKY85 CTMC, Nelder-Mead ML branch lengths, EM Empirical Bayes unfolded SFS prior, and structural SV polarization.
- `crates/arrg-ls`: Cancellation-free lumpable CTMC kernels, forward-backward copying (haploid, Kronecker diploid, polyploid peeling, LAI, ROH), PBWT pruning, family-LOO reliability gates, Lander-Green pedigree HMM, and dual-decomposition diploid phasing.
- `crates/arrg-cbc`: Snarl/knot detector & contractor, `--repeat-fasta` classifier, SFS-safe bubble LRT & paralog filter, DP colinear block segmenter, 12-col PAF crosswalk, `TIGHT`/`DARK_SPAN` macro-adjacencies, and Linear Consensus Path solver.
- `crates/arrg-graphmark`: Knot-quarantined lazy k-escalation, 2-stage CELF submodular signature selector, Beta-Binomial & decorrelated signature-block GL models, ploidy/aneuploidy LRT, and Tier 5 VCF/gVCF+BED ingester.
- `crates/arrg-tree`: Native `arrg-ls`-backed local tree sequence inference, heterochronous dating, breakpoint SINGER-style MCMC rethreading, and cross-block stitching.
- `crates/arrg-reconcile`: Felsenstein Dollo/birth-death PAV/CNV solver, DeCoSTAR extremity DP, branch-placed rearrangements with herbarium tip-age bounds, liftover, and EIG experimental design.
- `crates/arrg-rmap`: Structure-conditioned 5-source recombination map & identifiability engine (incl. 2-state+NCO meiosis HMM and Haldane-Waddington selfing transitions).
- `crates/arrg-epoch`: Content-addressed SHA-256 dependency DAG, LOO KDE novelty gate, split-only coordinate ledger, and cross-fitted coordinate-ascent EM coordinator.
- `crates/arrg-cli`: Unified `arrg` CLI binary (16 subcommands, including `arrg prep`).
- `python/arrg_py`: Python bundle loader and `tsinfer`/`tsdate`/`SINGER` adapters.
- `python/sim_bench`: `msprime` + structural rearrangement ground-truth simulator, T1–T5 + outgroup assay synthesizer, and Stages A–E / Regimes R5–R8 validation suite.

## Build & Test
```bash
cargo build --release --bin arrg --bin arrg-prep
cargo test --workspace
```

## Author, Acknowledgments & License
- **Christopher J. Grassa** *(Corresponding Author)* — Semivara LLC, St. Augustine, FL, USA (`c.j.grassa@gmail.com`)

**AI Assistance Disclosure:** Antigravity (Google DeepMind) assisted with software implementation, testing, and documentation under the author's direction.

Free for non-commercial use with attribution; commercial licenses available from Semivara LLC. See [../../LICENSE](../../LICENSE) and [../../THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md).
