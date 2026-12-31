# Python API (`arrg_py` & `sim_bench`)

Both Python packages reside in `code/arrg-suite/python/` (currently imported via `PYTHONPATH=code/arrg-suite/python`; no `pyproject.toml` yet).

## `arrg_py` Public Exports

| Symbol | Role |
|---|---|
| `open_epoch(workspace, epoch_id=None, lazy=True)` | Load the latest committed (or specified) epoch as an `ArrgBundle` |
| `ArrgBundle` | Holds `tskit.TreeSequence` (`ancestry.trees`), Parquet tables (`pyarrow`/`pandas`), `EpochInfo`, and `.validate()` returning `ValidationReport` |
| `ArrgCli` | Subprocess wrapper around the compiled `arrg` binary with automatic release/debug/env discovery |
| `TsinferTsdateAdapter` | Python `TreeEngine` adapter running `tsinfer` + `tsdate` on active-carrier local blocks (uses `tsinfer.VariantData` via in-memory `zarr` when available, with `SampleData` fallback) |
| `SingerSubprocessAdapter` | Python `TreeEngine` adapter invoking an external `SINGER` binary (raises `SingerUnavailableError` if absent) |
| `get_adapter` / `run_adapter_cli` | Adapter factory and CLI entrypoint invoked by `arrg tree --engine` |
| `TABLE_SCHEMAS` / `PARQUET_TABLE_FILES` / `LIBRARY_EVIDENCE_SCHEMA` | Canonical schema constants |

### Example: Opening a Committed Epoch

```python
from arrg_py import open_epoch

bundle = open_epoch("/tmp/arrg_mini_cohort_out/cohort.arrg")
print(bundle.epoch_info)
report = bundle.validate()
assert report.valid, report.violations
ts = bundle.tree_sequence
print(f"trees={ts.num_trees}, samples={ts.num_samples}, seq_len={ts.sequence_length}")
```

## `sim_bench` Public Entrypoints

- `SimulationConfig`, `simulate_cohort(cfg)` — generate `CohortGroundTruth` at `ci` (105 kb) or `flagship` (1.05 Mb) scales.
- `AssayConfig`, `generate_assays(truth, out_dir, cfg)` — write multi-tier TSV manifests and simulated assay files.
- `ProtocolConfig`, `run_protocol(cfg)` — execute Stages A–E and Regimes R5–R8 with bootstrap CIs (`ProtocolResult.write_report`).
- Metrics: `tree_interval_distance`, `z_f1_score`, `adjacency_f1_score`, `segment_order_orientation_accuracy`, `stratified_phase_switch_error`, `genotype_concordance`, `brier_score`, `nll_calibration`, `bootstrap_ci`, `paired_delta_ci`.
