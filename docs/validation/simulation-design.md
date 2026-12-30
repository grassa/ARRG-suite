# Simulation Design (`sim_bench`)

`code/arrg-suite/python/sim_bench/` treats synthetic benchmarking as a first-class scientific component of the repository. It generates ground-truth ARRG cohorts using `msprime` coupled with explicit structural rearrangements, then synthesizes realistic Tier 1–5 and multi-outgroup sequencing assays.

## Ground-Truth Generator (`simulator.py`)

Each simulated cohort constructs 8 canonical segments (`SEG_1`–`SEG_7` plus an insertion/absence segment `SEG_ins`) featuring:

- **Inversion** spanning `SEG_2`–`SEG_3` with local recombination suppression $\kappa(x)$ dropping to $\kappa_{\min}$ at breakpoints;
- **Translocation** breakpoint at `SEG_6`–`SEG_7`;
- **Presence/absence insertion** (`SEG_ins`) where $Z=0$ haplotypes remain strictly isolated sample nodes in `ground_truth.trees` and $Z=1$ haplotypes coalesce inside the local tree;
- **Contracted `DARK_SPAN` repeat knots** labeled by knot class (`LTR_TE`, `centromere_sat`);
- **Dated herbarium specimen** (`H7*`) placed at `collection_age_gen = 180.0`;
- **Multiple GC-biased HKY85 outgroups** (default `n_outgroups = 3`).

### Supported Scales

| Scale | Length | Purpose |
|---|---|---|
| `ci` | 105 kb | Fast unit testing and continuous checks |
| `flagship` | 1.05 Mb | Multi-seed empirical evaluation runs |

## Assay Synthesizer (`assays.py`)

From a single `CohortGroundTruth`, `generate_assays()` writes cohort TSV manifests (`individuals.tsv`, `samples.tsv`, `libraries.tsv`, `pedigree.tsv`) plus realistic assays spanning:

- **Tier 1:** Phased haplotype assemblies;
- **Tier 2:** Modern short-read WGS;
- **Tier 3:** Historic/herbarium reads with age and damage structure;
- **Tier 4:** Sparse targeted capture / marker coverage;
- **Tier 5:** Pre-called external VCF with callable-site masks;
- **Linking evidence:** Simulated long reads and Hi-C pairs.

## Running `sim_bench` Locally

```bash
export PYTHONPATH="$PWD/code/arrg-suite/python"
python3 -c "
from sim_bench import ProtocolConfig, run_protocol
cfg = ProtocolConfig(seeds=(42, 43, 44), scale='ci', n_boot=500)
res = run_protocol(cfg)
res.write_report('/tmp/arrg_sim_bench_ci.json')
print('Wrote report to /tmp/arrg_sim_bench_ci.json')
"
```

See [Benchmark Stages & Regimes](benchmark-stages.md) for the exact evaluation metrics and current status of archived multi-seed runs.
