# Contributing

Thank you for your interest in **ARRG-suite**.

## Scope & Principles

- **Scientific integrity:** Every technical claim in docs or PRs must match actual source code, tests, or measured outputs. Do not fabricate benchmark results or hide limitations.
- **No silent breaking changes:** Preserve public CLI signatures, schemas, workspace formats, and existing licensing/attribution notices unless explicitly agreed.
- **Keep docs synchronized:** When changing CLI flags or documentation pages, run `python scripts/check_docs.py --check-cli` and `mkdocs build --strict`.

## Development Checks

```bash
# Rust workspace (13 crates, 122 tests)
cd code/arrg-suite
cargo build --release --bin arrg --bin arrg-prep
cargo test --workspace

# Workstation example smoke test
cd ../..
./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out

# Python SDK & simulation harness
PYTHONPATH=code/arrg-suite/python python3 -m unittest discover -s code/arrg-suite/python -v

# Documentation QA & strict site build
pip install -r docs/requirements.txt
python3 scripts/check_docs.py --check-cli
mkdocs build --strict
```

## Licensing Note

By contributing, please note that ARRG-suite is dual-licensed: **free for non-commercial use with attribution**, with commercial licensing managed by **Semivara LLC** (`c.j.grassa@gmail.com`). See `LICENSE` and `THIRD_PARTY_NOTICES.md`.
