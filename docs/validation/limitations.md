# Known Limitations

This page candidly documents current scientific, engineering, and packaging limitations discovered through code inspection and live testing (`v0.2.0`).

## Scientific & Validation Limitations

- **Unarchived multi-seed empirical benchmarks:** Although `sim_bench` implements Stages A–E and Regimes R5–R8, full multi-seed empirical endpoint tables in the technical whitepaper remain `[TBD]`. No real-cohort accuracy or biobank-scale runtime/memory benchmarks are published yet.
- ** Toy quickstart scope:** `examples/mini_cohort/` uses a 72 bp repetitive synthetic sequence purely as a functional smoke test; it does not demonstrate biological accuracy, complex structural rearrangements, or streaming SRA/Kraken 2 performance.
- **External optional tools:** `--use-ggcat` requires external `ggcat`; `arrg tree --engine singer` requires external `SINGER` (currently mock-tested only); `arrg polarize` optionally invokes `minimap2`; VDB-only SRA runs fall back to `fasterq-dump`.

## Observed Code & Packaging Defects

- **`arrg-polarize` floating-point rounding edge case:** On a 156 bp synthetic sequence tested during Phase 0–6 verification, `arrg-polarize` emitted `ancestral_prob_json` values of `1.0000000000000002` ($\sim 2.2 \times 10^{-16}$ above `1.0`). Because `arrg-store/src/validate.rs` checks `[0.0, 1.0]` with zero upper-bound tolerance, `arrg epoch` aborted at the strict release gate. Fix deferred (outside documentation-only scope).
- **No `pyproject.toml` for Python packages:** `arrg_py` and `sim_bench` cannot yet be `pip install`ed and require `PYTHONPATH=code/arrg-suite/python`.
- **`tsinfer.SampleData` deprecation warning:** `code/arrg-suite/python/arrg_py/adapters.py:369` uses deprecated `tsinfer.SampleData` under newer `tsinfer` releases (tests still pass).
- **Manual build scripts outside repository:** The compiled monolithic manual artifacts under `docs/arrg-suite/` (`v0.2.0`) are preserved as authoritative downloads, while their upstream generator scripts currently live outside this git tree.

## Scope & Licensing Boundaries

- Commercial use is **not** permitted under the non-commercial license; commercial users must obtain a separate written license from Semivara LLC (`c.j.grassa@gmail.com`).
