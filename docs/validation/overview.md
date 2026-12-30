# Validation Overview & Capability Matrix

Scientific credibility requires distinguishing **implemented, unit-tested code** from **empirically validated benchmarks**. ARRG-suite's maturity labels follow strict evidence rules:

- <span class="arrg-badge-stable">Real-Data Smoke-Tested</span> — Unit-tested plus verified on real public sequence/database inputs; published throughput tables pending.
- <span class="arrg-badge-stable">Unit-Tested</span> — Core algorithm implemented and passing automated unit/integration tests on synthetic data; large-scale empirical benchmarks unarchived.
- <span class="arrg-badge-exp">Experimental / Integration-Tested</span> — Implemented and exercised by integration tests; external adapters or approximations still maturing.
- <span class="arrg-badge-prespec">Pre-Specified (Unmeasured)</span> — Simulation harness and metrics implemented and unit-tested, while full multi-seed empirical endpoint tables remain `[TBD]` in the technical whitepaper.

## Capability & Evidence Matrix

| Capability | Module(s) | Tests | Evidence | Status |
|---|---|---|---|---|
| Zero-temp-disk SRA/ENA streaming, presets, trimming, chimera split, `mmap` Kraken 2 `.k2d` decontamination | `arrg-prep`, `arrg-cli` | 10 Rust tests (incl. `k2_viral`) | Verified on local `k2_viral` (PhiX174/TMV) and 15 GB PlusPFP on Linux server | <span class="arrg-badge-stable">Real-Data Smoke-Tested</span> |
| Hybrid SQLite WAL + ZSTD Parquet + vendored C99 `tskit`/`kastore`, validator, bulk exporters | `arrg-core`, `arrg-store` | 9 Rust tests + `arrg_py` tests | Schema & round-trip invariants + `examples/mini_cohort/` (`0.079 s`) | <span class="arrg-badge-stable">Unit-Tested</span> |
| 2-bit canonical $k$-mers, ntHash, minimizers, pilot-table MPHF, streaming scanner, cDBG bridge | `arrg-kmer` | 14 Rust tests | Unit & streaming calibration tests (`--use-ggcat` needs external `ggcat`) | <span class="arrg-badge-stable">Unit-Tested</span> |
| Knot contraction, SFS-safe bubble LRT, paralog quarantine, 1D DP blocks, split-only axis, PAF crosswalk, LCP | `arrg-cbc` | 12 Rust tests | Synthetic graph/block unit tests | <span class="arrg-badge-stable">Unit-Tested</span> |
| Lazy $k$-escalation, 2-stage CELF signatures, Beta-Binomial & Tier 3 GLs, ploidy LRT, Tier 5 VCF/BED ingest | `arrg-graphmark` | 14 Rust tests | Synthetic GL calibration & ploidy tests | <span class="arrg-badge-stable">Unit-Tested</span> |
| Multi-outgroup ($1\dots M$) Felsenstein pruning, JC69/K80/HKY85, ML branch lengths, EM SFS & SV polarity | `arrg-polarize` | 13 Rust tests | Unit + 3-outgroup GC-biased synthetic tests *(rounding bug noted in [Limitations](limitations.md))* | <span class="arrg-badge-stable">Unit-Tested</span> |
| Lumpable CTMC copying, PBWT pruning, family-LOO & reliability gate, Lander–Green, dual-decomposition phasing | `arrg-ls` | 15 Rust tests | Unit & synthetic switch-error tests | <span class="arrg-badge-stable">Unit-Tested</span> |
| Local block ARGs ($Z=1$ active carriers, heterochronous dating, MCMC rethreading, stitching) | `arrg-tree`, `arrg_py` | 5 Rust + 3 Python adapter tests | Native + `tsinfer`/`tsdate` synthetic tests; `SINGER` mock-tested | <span class="arrg-badge-exp">Experimental / Integration-Tested</span> |
| Dollo/birth-death PAV/CNV, DeCoSTAR extremity DP, herbarium age bounds, liftover, EIG/USD design | `arrg-reconcile`, `arrg-cli` | 10 Rust + CLI e2e test | Synthetic reconciliation, liftover & design tests | <span class="arrg-badge-exp">Experimental / Integration-Tested</span> |
| 5-source structure-conditioned recombination map, meiosis HMM, selfing transitions, Schur diagnostics | `arrg-rmap` | 12 Rust tests | Synthetic identifiability & recovery tests | <span class="arrg-badge-stable">Unit-Tested</span> |
| 4-tier SHA-256 DAG, LOO KDE admission gate, split-only ledger, cross-fitted EM coordinator | `arrg-epoch`, `arrg-cli` | 5 Rust + Rust/Python e2e | Multi-batch incremental/clean-rebuild tests at CI scale (21 kb) | <span class="arrg-badge-stable">Unit-Tested</span> |
| Python SDK (`ArrgBundle`, `ArrgCli`, adapters) | `python/arrg_py` | 7 Python tests | 6/6 core unit tests + release CLI e2e test (no `pyproject.toml` yet) | <span class="arrg-badge-exp">Experimental / Integration-Tested</span> |
| Stages A–E & Regimes R5–R8 simulation/benchmark suite | `python/sim_bench` | 6 Python tests | Harness & metrics unit-tested; full multi-seed endpoint tables `[TBD]` | <span class="arrg-badge-prespec">Pre-Specified (Unmeasured)</span> |

No fabricated benchmark numbers appear anywhere in this repository.
