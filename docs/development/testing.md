# Testing & Documentation QA

ARRG-suite maintains four complementary verification layers:

| Layer | Command | Coverage |
|---|---|---|
| **Rust workspace unit & integration tests** | `cargo test --workspace` (in `code/arrg-suite`) | 122 tests across all 13 crates (incl. real `k2_viral` test when `test_data/k2_viral` is present) |
| **Python SDK & simulation tests** | `PYTHONPATH=code/arrg-suite/python python3 -m unittest discover -s code/arrg-suite/python -v` | 13 tests across `arrg_py` (incl. release-CLI e2e test) and `sim_bench` |
| **Workstation example smoke test** | `./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out` | Runs `init`, `register`, `epoch`, `validate --strict`, `status`, `liftover`, `design`, `export` (`vcf`, `gfa`, `gwas`) |
| **Documentation QA & build** | `python3 scripts/check_docs.py --check-cli && mkdocs build --strict` | Checks internal links, asset paths, SVG XML well-formedness, `mkdocs.yml` nav coverage, version sync (`0.2.0`), and live CLI subcommand sync |

## Continuous Integration

`.github/workflows/docs.yml` runs documentation QA (`python scripts/check_docs.py`), builds the static site (`mkdocs build --strict`), and deploys pushes on `main` to GitHub Pages (`https://grassa.github.io/ARRG-suite/`).

Per current project scope, automated CI runs **documentation QA and Pages deployment only**; Rust and Python suites are executed locally prior to releases.
