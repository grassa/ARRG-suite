# Installation

ARRG-suite compiles into two native executables (`arrg` and `arrg-prep`) from a self-contained Rust workspace with vendored C99 `tskit` and `kastore` sources. SQLite, Zstd, and TLS (`rustls`) are compiled cleanly with **zero OpenSSL system dependency**.

## Prerequisites

### Required Toolchain
- **Rust:** `rustc >= 1.80` and `cargo` (install via [rustup.rs](https://rustup.rs/))
- **C99 compiler:** `clang` (macOS Xcode Command Line Tools) or `gcc` (Linux) to compile vendored `tskit`/`kastore`
- **Git:** to clone the repository

### Optional Runtime Tools
| Tool | Needed For | Notes |
|---|---|---|
| Pre-built Kraken 2 `.k2d` database | `arrg-prep tax` / `run`, `arrg ingest --kraken-db` | e.g., `k2_viral`, `k2_pluspfp_16gb`; memory-mapped read-only |
| `minimap2` | `arrg polarize` (external alignment path) | Optional when alignments are precomputed |
| `ggcat` | `arrg build-catalog --use-ggcat` | Optional alternative to the built-in in-memory cDBG builder |
| `fasterq-dump` | SRA VDB-only fallback | Only needed when HTTPS Range streaming is unavailable |
| Python 3.11+ | `arrg_py` SDK & `sim_bench` | Packages: `tskit`, `msprime`, `pyarrow`, `pandas`, `numpy`, `scipy` (and `tsinfer`/`tsdate` for adapter workflows) |

## Build from Source

```bash
git clone https://github.com/grassa/ARRG-suite.git
cd ARRG-suite/code/arrg-suite

# Build optimized release binaries
cargo build --release --bin arrg --bin arrg-prep

# Verify version
./target/release/arrg --version       # arrg 0.2.0
./target/release/arrg-prep --version  # arrg-prep 0.2.0
```

Optionally add `target/release` to your `PATH` or copy `arrg` and `arrg-prep` into `~/.local/bin/`:

```bash
export PATH="$PWD/target/release:$PATH"
```

## Verify the Build

Run the Rust workspace test suite (122 unit and integration tests):

```bash
cargo test --workspace
```

(In offline environments with cached crates, pass `--offline`.)

## Python SDK & Simulation Harness

`arrg_py` and `sim_bench` live under `code/arrg-suite/python/` and do **not** yet ship a `pyproject.toml` installer (see [Known Limitations](../validation/limitations.md)). Add the directory to `PYTHONPATH`:

```bash
export PYTHONPATH="/path/to/ARRG-suite/code/arrg-suite/python:${PYTHONPATH:-}"
python3 -c "import arrg_py, sim_bench; print('OK')"
```

Run the Python unit tests:

```bash
python3 -m unittest discover -s /path/to/ARRG-suite/code/arrg-suite/python -v
```

## Next Steps

- Run the zero-download smoke test in [Quickstart](quickstart.md).
- Inspect the bundled data in [Example Dataset](example-dataset.md).
- Prepare your own sequencing data in [Your First Cohort](first-cohort.md).
