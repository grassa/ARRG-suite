# arrg-suite

**Coupled Inference of Sequence Ancestry and Genome Architecture via an Ancestral Recombination and Rearrangement Graph (ARRG)**

`arrg-suite` is a high-performance bioinformatics framework (13 Rust crates with vendored C99 `tskit`/`kastore` bindings plus Python SDK and simulation benchmarks) built for structurally dynamic, pangenomic, and heterochronous cohorts—especially plants, herbarium collections, polyploids, and non-model taxa.

Rather than forcing rearranged genomes onto a single linear reference axis, `arrg-suite` separates **sequence ancestry** (local `tskit` genealogies over a split-only homology axis anchored by stable segment UIDs) from **genome architecture** (copy number $C$, presence/absence $Z$, ordered/oriented karyotypes $G$, breakpoint adjacencies, and branch-placed structural events $\mathcal{E}$), while coupling them through anti-circular Bayesian inference.

---

## Architecture & Modules

| Module | Layer | Role |
|---|---|---|
| `arrg-prep` | Front end (`arrg-prep` CLI & `arrg prep`) | Zero-temp-disk SRA/ENA HTTPS Range streaming (with `fasterq-dump --stdout` fallback), ENA/NCBI SDL metadata auto-presets (modern WGS, capture, ancient/herbarium, PacBio HiFi, ONT), 2-color poly-G & overlap trimming/merging, long-read chimera/palindrome splitting, and native read-only `mmap` Kraken 2 (`.k2d`) taxonomic decontamination & multi-bucket partitioning |
| `arrg-core` | Core | Shared domain IDs, split-only homology intervals, enums, math primitives, Parquet/SQLite schemas, and `TreeEngine` interface |
| `arrg-store` | Storage & FFI | Vendored C99 `tskit` + `kastore` FFI, SQLite WAL provenance registry, ZSTD Arrow/Parquet I/O & compactor, deterministic validator, and exporters (PAF, FASTA, AGP, BEDPE, HapMap, VCF v4.3/BCF, GFA v1.1, PLINK2) |
| `arrg-kmer` | Indexing | 2-bit canonical $k$-mers, ntHash, minimizers, PTRHash-inspired pilot-table static MPHF + organellar/contaminant sidecars, plain/gz/Zstd/stdin/FIFO streaming scanner with parallel merge, and `ggcat`/in-memory colored cDBG bridge |
| `arrg-cbc` | Graph blocks | Snarl/knot detection & contraction (`--repeat-fasta`), SFS-safe bubble LRT & paralog quarantine, 1D DP colinear block segmentation, 12-col PAF crosswalk, `TIGHT`/`DARK_SPAN` macro-adjacencies, and Linear Consensus Path (LCP) solver |
| `arrg-graphmark` | Genotyping | Knot-quarantined lazy $k$-escalation, 2-stage CELF submodular signature selector, Beta-Binomial & decorrelated Tier 3 signature-block GL models, ploidy/aneuploidy LRT, and Tier 5 callable-masked VCF/gVCF+BED ingester |
| `arrg-polarize` | Polarization | Multi-outgroup ($1\dots M$) synteny-chained allele scoring, ambiguity-bitmask Felsenstein pruning, closed-form JC69/K80/HKY85 CTMC, Nelder-Mead ML branch lengths, EM Empirical Bayes unfolded SFS prior, and structural SV polarity |
| `arrg-ls` | Copying & Phasing | Cancellation-free lumpable CTMC kernels, haploid/diploid/polyploid forward-backward copying, PBWT donor pruning, family-LOO & reliability gates, Lander-Green pedigree HMM, and dual-decomposition diploid phasing |
| `arrg-tree` | Local ARGs | Active $Z=1$ carrier filtering, soft-GL painting, heterochronous dating, breakpoint SINGER-style MCMC rethreading, and cross-block stitching into `ancestry.trees` |
| `arrg-reconcile` | Reconciliation | Felsenstein Dollo/birth-death PAV/CNV solver, DeCoSTAR extremity DP, herbarium-bounded rearrangement event ages, coordinate liftover, and EIG/USD experimental design |
| `arrg-rmap` | Recombination | 5-source structure-conditioned recombination map ($r_0(x)\kappa(x)\eta$), 2-state+NCO meiosis HMM, Haldane-Waddington selfing transitions, and Schur-complement identifiability diagnostics |
| `arrg-epoch` | Orchestration | 4-tier content-addressed SHA-256 dependency DAG ($\mathcal{G}_{\mathrm{dep}}$), LOO KDE novelty admission gate, split-only coordinate ledger, and cross-fitted coordinate-ascent EM coordinator |
| `arrg-cli` | CLI (`arrg`) | Unified 16-subcommand binary wrapping the full suite (`init`, `prep`, `register`, `build-catalog`, `ingest`, `polarize`, `ls`, `tree`, `reconcile`, `rmap`, `epoch`, `liftover`, `design`, `export`, `validate`, `status`) |
| `python/arrg_py` | Python SDK | Epoch bundle loader (`tskit.TreeSequence` + `pyarrow`/`pandas`) and `tsinfer`/`tsdate`/`SINGER` adapters |
| `python/sim_bench` | Benchmarking | `msprime` + structural rearrangement simulator, Tier 1–5 + outgroup assay synthesizer, and pre-specified Stages A–E / Regimes R5–R8 validation harness |

---

## Repository Layout

```text
ARRG/
├── README.md
├── LICENSE
├── THIRD_PARTY_NOTICES.md
├── code/
│   └── arrg-suite/                 # Self-contained Rust + C99 + Python workspace
│       ├── Cargo.toml
│       ├── crates/                 # 13 Rust crates (arrg-prep .. arrg-cli)
│       ├── vendor/tskit-c/         # Vendored C99 tskit + kastore sources
│       └── python/                 # arrg_py SDK & sim_bench harness
├── docs/
│   └── arrg-suite/                 # Reference manual (v0.2.0)
│       ├── arrg_suite_manual.pdf
│       ├── arrg_suite_manual.html
│       ├── arrg_suite_manual.md
│       ├── arrg_suite_manual.tex
│       ├── references.bib
│       └── figures/dataflow_priors.{dot,svg,pdf}
└── manuscript/
    ├── arrg_whitepaper_version2.tex
    ├── arrg_whitepaper_version2.pdf
    ├── extensions.md
    └── figures_project/suite/      # Publication figures (SVG/PDF/PNG)
```

---

## Installation

### Prerequisites
- Rust toolchain (`rustc >= 1.80`, `cargo`)
- C99 compiler (`gcc` or `clang`) for vendored `tskit`/`kastore` (`SQLite`, `Zstd`, and `rustls` TLS compile automatically with zero OpenSSL dependency)
- Optional runtime tools: pre-built Kraken 2 `.k2d` database (`k2_pluspfp_16gb`, `k2_viral`, etc.), `minimap2` (for `arrg polarize`), `ggcat` (for `--use-ggcat`), and `fasterq-dump` (only as a VDB-only SRA fallback)
- Optional Python 3.11+ for `arrg_py` and `sim_bench` (`tskit`, `msprime`, `pyarrow`, `pandas`, `numpy`, `scipy`)

### Build & Test
```bash
cd code/arrg-suite
cargo build --release --bin arrg --bin arrg-prep
cargo test --workspace

# Executables:
#   code/arrg-suite/target/release/arrg
#   code/arrg-suite/target/release/arrg-prep
```

---

## Quickstart

### Zero-Temp-Disk SRA → Trim → Kraken 2 → ARRG
```bash
# 1. Inspect remote run metadata & auto-selected trimming preset
arrg-prep meta --sra ERR3239334

# 2. Initialize workspace & register cohort TSVs
arrg init --workspace ./cohort.arrg
arrg register --workspace ./cohort.arrg \
  --individuals inds.tsv --samples samps.tsv --libraries libs.tsv

# 3. Build cDBG, contract knots, segment blocks & compile MPHF catalog
arrg build-catalog --workspace ./cohort.arrg --k 31 \
  --organellar-fasta cp_mt.fa --threads 16

# 4. Stream remote SRA reads straight into ARRG Parquet (zero intermediate FASTQ)
arrg ingest --workspace ./cohort.arrg --library-id LIB1 \
  --sra ERR3239334 --kraken-db /path/to/kraken2_db --target-taxid 3483 \
  --partition viruses=10239=./partitions/viruses.fq.zst \
  --kreport ./logs/LIB1.kreport.tsv --qc-json ./logs/LIB1.qc.json \
  --threads 16

# 5. Multi-outgroup polarization, epoch update, validation & exports
arrg polarize --workspace ./cohort.arrg --outgroup og1.fa.gz --outgroup og2.fa.gz
arrg epoch --workspace ./cohort.arrg --threads 16
arrg validate --workspace ./cohort.arrg
arrg export vcf --workspace ./cohort.arrg --output cohort.vcf.gz --prior-family arrg_ls
```

Standalone `arrg-prep` can also be used independently of ARRG:
```bash
arrg-prep run --sra SRR10971019 --preset auto \
  --kraken-db /path/to/kraken2_db --target-taxid 3483 \
  --out-endogenous ./clean.fq.zst --kreport ./run.kreport.tsv --qc-json ./run.qc.json
```

---

## Documentation

- **Reference Manual (v0.2.0, 5 Parts + Appendices A–E):**
  - [PDF Manual](docs/arrg-suite/arrg_suite_manual.pdf)
  - [Interactive HTML5 Manual](docs/arrg-suite/arrg_suite_manual.html) (sidebar TOC, MathJax equations, inline SVG dataflow diagram)
  - [Markdown Manual](docs/arrg-suite/arrg_suite_manual.md)
  - [LaTeX Source](docs/arrg-suite/arrg_suite_manual.tex) & [BibTeX](docs/arrg-suite/references.bib)
- **Technical Whitepaper:**
  - [Whitepaper PDF](manuscript/arrg_whitepaper_version2.pdf) & [LaTeX Source](manuscript/arrg_whitepaper_version2.tex)

---

## Author & Correspondence

- **Christopher J. Grassa** *(Corresponding Author)* — Semivara LLC, St. Augustine, FL, USA (`c.j.grassa@gmail.com`)

## Acknowledgments & AI Assistance Disclosure

Antigravity (Google DeepMind's agentic AI coding and documentation assistant) assisted with software implementation, testing, and documentation drafting under the author's direction. The author reviewed all code and text and retains sole responsibility for the scientific design, correctness, and content of this repository.

---

## License

`arrg-suite` is **free for non-commercial use with attribution** (academic, educational, personal, and non-profit research). Commercial use requires a separate written license agreement from **Semivara LLC** — contact Christopher J. Grassa (`c.j.grassa@gmail.com`). See [LICENSE](LICENSE) for full terms.

Vendored `tskit`/`kastore` C sources (`code/arrg-suite/vendor/tskit-c/`, MIT License) and linked third-party Rust/Python packages retain their respective permissive upstream licenses; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for the complete audit.
