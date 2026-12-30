# Architecture Overview

ARRG-suite is organized as a **three-layer polyglot computational framework** combining systems-level throughput with established evolutionary-genetics standards:

1. **Rust Workspace (13 crates, 60,888 LOC):** All core data structures, zero-temp-disk streaming preprocessing, $k$-mer/MPHF indexing, graph contraction, genotyping likelihoods, multi-outgroup polarization, CTMC copying/phasing, local ARG stitching, structural reconciliation, recombination-map estimation, SHA-256 epoch orchestration, and unified CLI binaries (`arrg`, `arrg-prep`).
2. **Vendored C99 `tskit` + `kastore` (`code/arrg-suite/vendor/tskit-c/`):** Compiled directly into `arrg-store` via `cc`, providing binary-exact tree-sequence interoperability with Python `tskit`.
3. **Python Packages (2 packages, 7,585 LOC):** `arrg_py` (epoch bundle reader, CLI wrapper, `tsinfer`/`tsdate`/`SINGER` adapters) and `sim_bench` (`msprime` + structural rearrangement simulation and pre-specified validation harness).

![ARRG-suite end-to-end data-processing workflow](../assets/data-workflow.svg)

## Key Architectural Choices

- **Zero OpenSSL system dependency:** `SQLite` (`bundled`), `Zstd`, and TLS (`rustls` via `ureq`) build natively with `cargo`.
- **Single-pass streaming front end:** `arrg-prep` eliminates intermediate FASTQ dumps between SRA acquisition, trimming, chimera splitting, and `mmap` Kraken 2 decontamination.
- **Immutable evidence vs. iterative priors:** Data-only GLs live separately from copying/tree/structural posteriors and are checked by `arrg validate --strict`.
- **Content-addressed epochs:** Every committed snapshot records SHA-256 digests in `registry.sqlite` and `epoch_manifest.json`.

Explore the details in [Workspace Crates & Packages](crates.md), [Data Model](data-model.md), [Storage & Formats](storage.md), and [Execution Engine & DAG](execution-engine.md).
