# Reliability & Anti-Circularity

Because ARRG-suite couples sequence ancestry and genome architecture iteratively, both Rust (`arrg validate --strict`) and Python (`arrg_py.ArrgBundle.validate()`) enforce deterministic reliability invariants.

## Enforced Invariants (`arrg validate --strict`)

1. **SQLite Foreign-Key Integrity:** Every library maps to a valid sample; every sample maps to a valid individual; pedigree edges reference valid individuals.
2. **Probability Simplex Validity:** Posterior and ancestral probability distributions must lie strictly in `[0, 1]` and sum to `1.0` within `1e-4` (note: a minor `1.0000000000000002` float-rounding edge case in `arrg-polarize` is tracked in [Known Limitations](limitations.md)).
3. **Evidence-Only GL Isolation:** `genotypes_gl.parquet` must contain pure data-derived likelihoods with zero population-prior contamination and no `NaN`/`Inf` entries.
4. **`Z = 0` Tree Isolation:** Absent carriers at any segment interval must remain isolated sample nodes with no parent edge in `ancestry.trees`.
5. **Heterochronous Age Bounds:** Sample node times in `ancestry.trees` must respect recorded `collection_age_gen` constraints.
6. **Strict Release Gates (`--strict`):** Requires a committed epoch, `segments.parquet`, and `rate_map.parquet`.

## Leave-One-Out & Reliability Gating

- **Family-LOO (`arrg-ls`):** Excludes an individual's own libraries and recorded family cluster during copying and log-likelihood scoring to prevent self-priming.
- **Reliability Gate ($g_u$):** Persisted in `reliability_gates.parquet` for transparent auditing of which individuals receive high or down-weighted copying confidence.
- **Tier 5 Quarantine (`arrg-epoch`):** External VCF libraries (`is_tier5_external = true`) cannot enter the slow lane or alter canonical segment definitions.
