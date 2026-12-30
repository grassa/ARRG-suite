# Benchmark Stages & Regimes

`sim_bench/protocol.py` and `sim_bench/metrics.py` implement a pre-specified validation protocol organized into five progressive stages (**Stages A–E**) and four robustness regimes (**Regimes R5–R8**).

!!! important "Empirical Endpoint Status"
    The protocol runner, bootstrap CI estimators (`bootstrap_ci`), and paired equivalence checks (`paired_delta_ci`) are **implemented and unit-tested**. However, full multi-seed empirical endpoint tables in the technical whitepaper (`Table~\ref{tab:endpoints}`) still carry `[TBD]` placeholders. No empirical accuracy or scaling claims should be interpreted as finalized until archived multi-seed runs are published.

## Implemented Evaluation Stages (Stages A–E)

| Stage | Focus | Implemented Metrics (`sim_bench/metrics.py`) |
|---|---|---|
| **Stage A** | Ancestry & topology concordance | `tree_interval_distance` across local genealogical blocks |
| **Stage B** | Structural presence/absence & architecture | `z_f1_score`, `adjacency_f1_score`, `segment_order_orientation_accuracy` |
| **Stage C** | Phasing & likelihood calibration | `stratified_phase_switch_error`, `genotype_concordance`, `brier_score`, `nll_calibration` |
| **Stage D** | Incremental vs. clean-rebuild equivalence | `evaluate_stage_d_incremental` with paired bootstrap delta CIs (`PairedDeltaEstimate`) across `n_batches_stage_d = 3` |
| **Stage E** | Bidirectional coupling & depth sweep | `evaluate_stage_e_bidirectional` across depths `(0.5, 1.0, 2.0)` with LOO vs. no-LOO self-priming audits |

## Robustness Regimes (R5–R8)

| Regime | Perturbation Tested | Helper Function |
|---|---|---|
| **R5** | Reference/panel population mismatch | `evaluate_r5_panel_mismatch` |
| **R6 & R7** | Recombination map misspecification & identifiability | `evaluate_r6_r7_map_identifiability` |
| **R8** | Herbarium specimen age-bound sensitivity | `evaluate_r8_herbarium_age_bounds` |

## Reproducibility Parameters (`ProtocolConfig`)

- Default seeds: `(42, 43, 44)`
- Scales: `"ci"` (105 kb) or `"flagship"` (1.05 Mb)
- Bootstrap resamples: `n_boot = 500`
- Reliability gate defaults: `gate_tau = 0.6`, `gate_slope = 4.0`
- JSON provenance export: `ProtocolResult.write_report(out_path)`
