# Ancestry & Phasing Inference (`arrg ls` & `arrg tree`)

Sequence ancestry inference operates in two linked steps: **structure-aware haplotype copying/phasing** (`arrg ls`) and **local block genealogy reconstruction & stitching** (`arrg tree`).

## 1. Structure-Aware Copying & Phasing (`arrg ls`)

`arrg-ls` executes:

- **Cancellation-free lumpable CTMC kernels:** Evolves Li–Stephens copying probabilities using the structure-conditioned recombination rate $r(x) = r_0(x)\kappa(x)\eta$.
- **PBWT donor pruning:** Limits copying states per block to `--max-active-donors` (default `32`) for tractable scaling.
- **Family-LOO & reliability gates ($g_u$):** Excludes self/family libraries during copying evaluation to prevent circular self-priming.
- **Pedigree & diploid phasing:** Combines Lander–Green pedigree HMM transitions with dual-decomposition diploid phasing across arbitrary-ploidy likelihoods.

```bash
arrg ls --workspace ./cohort.arrg \
  --max-active-donors 32 \
  --threads 16
```

## 2. Local Block Genealogies (`arrg tree`)

`arrg-tree` infers local trees strictly over **active carriers ($Z=1$)**—leaving absent carriers ($Z=0$) as isolated sample nodes—places heterochronous specimens at their sampling ages $t_u = a_u$, runs localized MCMC rethreading inside breakpoint clusters, and stitches blocks into a sorted binary `tskit` tree sequence (`ancestry.trees`).

```bash
# Built-in native engine (deterministic seed)
arrg tree --workspace ./cohort.arrg \
  --engine native \
  --mcmc-samples 16 \
  --seed 20261215 \
  --threads 16
```

### Engine Options

| `--engine` | Status | Requirements |
|---|---|---|
| `native` | Implemented (Unit-Tested) | None (pure Rust built-in) |
| `tsinfer` | Experimental / Integration-Tested | Python `arrg_py` + `tsinfer`/`tsdate` (`VariantData` via in-memory `zarr`, with `SampleData` fallback) |
| `singer` | Experimental / Mock-Tested | External `SINGER` binary on `PATH` |

See [Python API](../reference/python-api.md) for direct `TsinferTsdateAdapter` and `SingerSubprocessAdapter` usage.
