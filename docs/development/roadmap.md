# Roadmap

Planned improvements prioritized by scientific credibility and developer experience (no timelines promised):

1. **Archived multi-seed `sim_bench` benchmarks:** Run full multi-seed `ci` (105 kb) and `flagship` (1.05 Mb) Stage A–E and Regime R5–R8 evaluations, archive JSON reports with seeds/provenance, and replace `[TBD]` entries in `manuscript/arrg_whitepaper_version2.tex`.
2. **Python packaging (`pyproject.toml`):** Package `arrg_py` and `sim_bench` for clean `pip install -e` usage and eliminate manual `PYTHONPATH` configuration.
3. **Real-cohort empirical validation:** Publish reproducible empirical benchmarks across structurally dynamic, heterochronous, and polyploid cohorts, including measured throughput/memory curves for `arrg-prep` streaming vs. legacy `sra-tools` + `bbduk` + `kraken2` pipelines.
4. **Optional Rust/Python software CI:** Extend `.github/workflows/` beyond documentation QA once benchmark fixtures and CI caching budgets are configured.
