<p align="center">
  <img src="docs/assets/logo.svg" alt="ARRG-suite logo" width="68" height="68" />
</p>

<h1 align="center">ARRG-suite</h1>

<p align="center"><strong>Ancestry meets genome architecture.</strong></p>

<p align="center">
  <a href="https://github.com/grassa/ARRG-suite/actions/workflows/docs.yml"><img src="https://github.com/grassa/ARRG-suite/actions/workflows/docs.yml/badge.svg" alt="Docs QA & Pages" /></a>
  <a href="https://grassa.github.io/ARRG-suite/"><img src="https://img.shields.io/badge/docs-grassa.github.io%2FARRG--suite-0F766E" alt="Documentation Site" /></a>
  <img src="https://img.shields.io/badge/version-0.2.0-1E293B" alt="Version 0.2.0" />
  <img src="https://img.shields.io/badge/license-Non--Commercial%20%2B%20Commercial-B45309" alt="License" />
</p>

**ARRG-suite** is a computational framework for reconstructing sequence ancestry and structural genome evolution in complex populations. Built as a 13-crate Rust workspace with vendored C99 `tskit`/`kastore` bindings and Python SDK/simulation packages, it targets population genomics, pangenomics, structural variation, non-model organisms, polyploid/aneuploid populations, and heterochronous collections (herbarium vouchers and ancient DNA).

---

## Conceptual Schematic

```text
  LAYER 1: GENOME ARCHITECTURE   (order, orientation, Z, C, adjacencies, events E)
  ──────────────────────────────────────────────────────────────────────────────
    G1:  [ +S1 ] ── [ +S2 ] ── [ +S3 ] ── [ +S4 ] ── [ +S5 ]         (C=1, Z=1)
    G2:  [ +S1 ] ── [ -S3 ] ── [ -S2 ] ── [ +S4 ] ── [ +S5a ][ +S5b ] (inv, dup)
    G3:  [ +S1 ] ── [ +S2 ] ── [ +S3 ] ─── (Z=0) ─── [ +S5 ]         (S4 absent)
                             ▲                 ▲
          r(x)=r0(x)·κ(x)·η  │                 │  Dollo / DeCoSTAR
                             ▼                 ▼
  LAYER 2: SEQUENCE ANCESTRY     (split-only homology axis & local tskit trees)
  ──────────────────────────────────────────────────────────────────────────────
          │  Tree 1  │  Tree 2  │  Tree 3  │  Tree 4   │  Tree 5  │
          │          │  ◆ E:inv │          │ (G3 iso.) │  ◆ E:dup │
    Axis: [  SEG_1   ][  SEG_2   ][  SEG_3   ][  SEG_4   ][  SEG_5   ]
```

See the full editable vector diagrams in [`docs/assets/`](docs/assets/) and the conceptual guide at [grassa.github.io/ARRG-suite/concepts/overview/](https://grassa.github.io/ARRG-suite/concepts/overview/).

---

## Why ARRG Exists

Projecting structurally heterogeneous populations onto a single linear reference drops lineage-specific sequence, collapses paralogs into false heterozygosity, distorts local site-frequency spectra and linkage disequilibrium, and invalidates coordinates whenever new assemblies arrive.

ARRG-suite separates **sequence ancestry** (local `tskit` genealogies over active carriers $Z=1$ on a split-only homology axis anchored by stable segment UIDs) from **genome architecture** (presence/absence $Z$, copy number $C$, ordered/oriented karyotypes $G$, `TIGHT`/`DARK_SPAN` adjacencies, and branch-placed events $\mathcal{E}$), while coupling them through anti-circular Bayesian inference.

---

## Capabilities & Maturity Matrix

| Scientific Task | CLI / Module | Status |
|---|---|---|
| Zero-temp-disk SRA/ENA streaming, metadata presets, trimming, chimera split & `mmap` Kraken 2 `.k2d` decontamination | `arrg-prep` / `arrg ingest --sra` | Real-data smoke-tested (`k2_viral`, 15 GB PlusPFP) |
| Reference-free colored cDBG, repeat knot contraction, paralog quarantine & split-only homology axis | `arrg build-catalog` (`arrg-kmer`, `arrg-cbc`) | Implemented (unit-tested) |
| Marker discovery, 2-stage CELF signatures, arbitrary-ploidy Beta-Binomial & Tier 3 GLs, Tier 5 VCF/BED ingest | `arrg ingest` (`arrg-graphmark`) | Implemented (unit-tested) |
| Multi-outgroup ($1\dots M$) HKY85/K80/JC69 pruning, EM unfolded SFS & SV polarity | `arrg polarize` (`arrg-polarize`) | Implemented (unit-tested)* |
| Structure-aware Li–Stephens copying, family-LOO/reliability gates, pedigree HMM & diploid phasing | `arrg ls` (`arrg-ls`) | Implemented (unit-tested) |
| Local block ARG inference (`Z=1` active carriers, heterochronous ages) & `tskit` stitching | `arrg tree` (`arrg-tree`, `arrg_py`) | Experimental / integration-tested |
| Dollo/birth-death PAV/CNV, DeCoSTAR extremity DP, herbarium age bounds, liftover & EIG/USD design | `arrg reconcile`, `liftover`, `design` | Experimental / integration-tested |
| 5-source structure-conditioned recombination map $r_0(x)\kappa(x)\eta$ & Schur diagnostics | `arrg rmap` (`arrg-rmap`) | Implemented (unit-tested) |
| 4-tier SHA-256 epoch DAG, strict validation & bulk export (VCF v4.3, GFA v1.1, PLINK2/GWAS) | `arrg epoch`, `validate`, `export` | Implemented (unit-tested) |
| Multi-tier synthetic simulation & Stages A–E / Regimes R5–R8 benchmark harness | `python/sim_bench` | Pre-specified (empirical tables `[TBD]`) |

*\*Minor float-rounding edge case (`1.0000000000000002` in `ancestral_prob_json`) documented in [Known Limitations](docs/validation/limitations.md).*

---

## Installation & Quickstart

### Prerequisites
- Rust toolchain (`rustc >= 1.80`, `cargo`) and C99 compiler (`clang` or `gcc`) — SQLite, Zstd, and `rustls` compile with zero OpenSSL dependency
- Optional: Kraken 2 `.k2d` database, `minimap2`, `ggcat`, `fasterq-dump`, Python 3.11+ (`tskit`, `msprime`, `pyarrow`, `pandas`, `numpy`, `scipy`)

### Build & Test
```bash
git clone https://github.com/grassa/ARRG-suite.git
cd ARRG-suite/code/arrg-suite
cargo build --release --bin arrg --bin arrg-prep
cargo test --workspace
```

---

## Reproducible Example Workflow

Run the bundled, zero-download mini cohort fixture (4 individuals including 1 dated herbarium sample and 1 outgroup, 1 pedigree edge):

```bash
cd ../..
./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out
```

Measured reference run (`arrg 0.2.0`, macOS arm64, 2 threads): completes `init`, `register`, `epoch`, `validate --strict`, `status --json`, `liftover`, `design`, and `export` (`vcf`, `gfa`, `gwas`) in **`0.079 s`** with `"valid": true, "violations": []`. See [`examples/mini_cohort/README.md`](examples/mini_cohort/README.md) for inputs, outputs, and scope caveats.

---

## Architecture Overview

```text
ARRG-suite/
├── code/arrg-suite/      # 13 Rust crates (60.9k LOC, 122 tests) + vendored C99 tskit/kastore + Python SDK
├── examples/mini_cohort/ # Self-contained runnable workstation fixture
├── docs/                 # MkDocs Material site + downloadable Reference Manual v0.2.0 + editable SVGs
├── manuscript/           # Technical whitepaper v2 (LaTeX/PDF) + publication figures
└── scripts/check_docs.py # Automated documentation link, SVG, nav & CLI-sync QA checker
```

Full crate-by-crate breakdown: [docs/architecture/crates.md](docs/architecture/crates.md).

---

## Documentation

- **Documentation Website (MkDocs Material):** [https://grassa.github.io/ARRG-suite/](https://grassa.github.io/ARRG-suite/)
- **Reference Manual (`v0.2.0`, 5 Parts + Appendices A–E):** [PDF](docs/arrg-suite/arrg_suite_manual.pdf) · [Interactive HTML5](docs/arrg-suite/arrg_suite_manual.html) · [LaTeX](docs/arrg-suite/arrg_suite_manual.tex) · [BibTeX](docs/arrg-suite/references.bib)
- **CLI & Python Reference:** [CLI](docs/reference/cli.md) · [Configuration](docs/reference/configuration.md) · [File Formats](docs/reference/file-formats.md) · [Python API](docs/reference/python-api.md)

---

## Validation & Benchmarking

- Rust workspace: **122/122 tests passing** (`cargo test --workspace --offline`).
- Python SDK & `sim_bench`: `code/arrg-suite/python/` implements Stages A–E (ancestry concordance, structural F1, phasing/GL calibration, incremental vs. clean-rebuild equivalence, bidirectional depth sweeps) and Regimes R5–R8 (panel mismatch, map identifiability, herbarium age bounds).
- Full multi-seed empirical endpoint tables remain `[TBD]` in the whitepaper — see [Validation & Maturity](docs/validation/overview.md) and [Known Limitations](docs/validation/limitations.md).

---

## Scientific Background & Whitepaper

- [Technical Whitepaper PDF (`arrg_whitepaper_version2.pdf`)](manuscript/arrg_whitepaper_version2.pdf)
- [LaTeX Source (`arrg_whitepaper_version2.tex`)](manuscript/arrg_whitepaper_version2.tex) & [Figures](manuscript/figures_project/suite/)

---

## Contributing & Development

See [CONTRIBUTING.md](CONTRIBUTING.md), [Testing & QA](docs/development/testing.md), and the [Roadmap](docs/development/roadmap.md).

---

## Citation

Machine-readable citation metadata is available in [CITATION.cff](CITATION.cff):

> Grassa, C. J. (2026). *ARRG-suite: Coupled Inference of Sequence Ancestry and Genome Architecture via an Ancestral Recombination and Rearrangement Graph* (Version 0.2.0). Semivara LLC, St. Augustine, FL. https://github.com/grassa/ARRG-suite

---

## License & Acknowledgments

**Author & Correspondence:** Christopher J. Grassa — Semivara LLC, St. Augustine, FL, USA (`c.j.grassa@gmail.com`).

**License:** `arrg-suite` is **free for non-commercial use with attribution** (academic, educational, personal, and non-profit research). **Commercial use is not permitted under the non-commercial license** and requires a separate written agreement from Semivara LLC — contact Christopher J. Grassa (`c.j.grassa@gmail.com`). See [LICENSE](LICENSE) for full terms. Vendored `tskit`/`kastore` C sources (`code/arrg-suite/vendor/tskit-c/`, MIT License) and third-party Rust/Python packages retain their respective upstream licenses; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

**AI Assistance Disclosure:** Antigravity (Google DeepMind's agentic AI coding and documentation assistant) assisted with software implementation, testing, and documentation drafting under the author's direction. The author reviewed all code and text and retains sole responsibility for the scientific design, correctness, and content of this repository.
