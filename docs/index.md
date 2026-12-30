# ARRG-suite

<p class="arrg-tagline">Ancestry meets genome architecture.</p>

**ARRG-suite** is a computational framework for reconstructing sequence ancestry and structural genome evolution in complex populations. Built as a 13-crate Rust workspace with vendored C99 `tskit`/`kastore` bindings and Python SDK/benchmark packages (`v0.2.0`), it replaces single-linear-reference assumptions with an **Ancestral Recombination and Rearrangement Graph (ARRG)**.

![ARRG conceptual diagram showing stable segment identities across rearranged genomes coupled to local coalescent genealogies](assets/arrg-concept.svg)

## Why ARRG-suite?

Population genomics, pangenomics, and evolutionary reconstruction routinely analyze populations that violate single-reference assumptions:

- **Structural rearrangements** (inversions, translocations, insertions, deletions, duplications) break colinearity and suppress local recombination.
- **Lineage-specific sequences** vanish when every individual is projected onto one reference assembly.
- **Repeat tangles and paralogs** collapse into false heterozygosity and corrupt site-frequency spectra (SFS) and local genealogies.
- **Heterochronous cohorts** (historical collections, herbarium specimens, ancient DNA) mix damaged low-coverage reads with modern phased assemblies.
- **Polyploid and aneuploid genomes** require arbitrary-ploidy likelihoods rather than hard-coded diploid assumptions.

ARRG-suite separates **sequence ancestry** (local `tskit` genealogies over a split-only homology axis anchored by stable segment UIDs) from **genome architecture** (presence/absence $Z$, copy number $C$, ordered/oriented karyotypes $G$, breakpoint adjacencies, and branch-placed events $\mathcal{E}$), coupling them through anti-circular Bayesian inference.

## Explore the Documentation

| Section | What You Will Find |
|---|---|
| [Getting Started](getting-started/installation.md) | Build prerequisites, zero-download [quickstart](getting-started/quickstart.md) (`0.079 s` measured smoke test), cohort setup, and example dataset |
| [Scientific Concepts](concepts/overview.md) | Sequence ancestry vs. genome architecture, split-only homology axis, formal ARRG model, anti-circular inference, and glossary |
| [Workflows](workflows/preprocessing.md) | Streaming SRA/Kraken 2 preprocessing, graph construction, genotyping, polarization, ancestry/phasing, reconciliation, and exports |
| [Architecture](architecture/overview.md) | Layered Rust/C99/Python design, all 13 crates, data model, SQLite/Parquet/`tskit` storage, and SHA-256 epoch DAG |
| [Validation](validation/overview.md) | Evidence-based maturity matrix, `sim_bench` protocol, Stages A–E & Regimes R5–R8, reliability invariants, and known limitations |
| [Reference](reference/cli.md) | Verified CLI reference (`arrg` & `arrg-prep`), cohort TSV schemas, file formats, Python API, and downloadable PDF manual & whitepaper |

## Current Maturity at a Glance

- **Software workspace & reference manual:** Synchronized at **`v0.2.0`** (13 Rust crates, 122 passing unit/integration tests; 2 Python packages).
- **Real-data smoke checks:** `arrg-prep` native `mmap` Kraken 2 decontamination verified on `k2_viral` (PhiX174/TMV) and 15 GB PlusPFP databases.
- **Empirical benchmark tables:** Full multi-seed `sim_bench` endpoint tables remain pre-specified (`[TBD]` in the technical whitepaper). See the [Capability & Evidence Matrix](validation/overview.md) and [Known Limitations](validation/limitations.md) for transparent status.

## Licensing & Attribution

- **Author & Correspondence:** Christopher J. Grassa — Semivara LLC, St. Augustine, FL, USA (`c.j.grassa@gmail.com`)
- **License:** Free for **non-commercial use with attribution** (academic, educational, personal, and non-profit research). Commercial use requires a separate written license from Semivara LLC. See [`LICENSE`](https://github.com/grassa/ARRG-suite/blob/main/LICENSE) and [`THIRD_PARTY_NOTICES.md`](https://github.com/grassa/ARRG-suite/blob/main/THIRD_PARTY_NOTICES.md).
- **AI Assistance Disclosure:** Antigravity (Google DeepMind) assisted with software implementation, testing, and documentation drafting under the author's direction. The author reviewed all code and text and retains sole responsibility for the repository.
