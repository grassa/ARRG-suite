# Contributing to ARRG-suite

Contributions to documentation, tests, bug fixes, and benchmarks are welcome. Please read the guidelines in [docs/development/contributing.md](docs/development/contributing.md) before opening a pull request.

## Quick Verification Checklist

```bash
# Rust tests
cd code/arrg-suite && cargo test --workspace && cd ../..

# Mini cohort smoke test
./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out

# Python SDK & simulation tests
PYTHONPATH=code/arrg-suite/python python3 -m unittest discover -s code/arrg-suite/python -v

# Documentation QA & strict build
pip install -r docs/requirements.txt
python3 scripts/check_docs.py --check-cli
mkdocs build --strict
```

## Licensing

`arrg-suite` is **free for non-commercial use with attribution**; commercial use requires a separate written license from **Semivara LLC** (`c.j.grassa@gmail.com`). See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
