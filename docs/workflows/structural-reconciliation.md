# Structural Reconciliation, Recombination Map, Liftover & Design

Once local block genealogies exist, `arrg-reconcile` and `arrg-rmap` connect sequence ancestry back to evolving genome architecture, coordinate projection, and experimental planning.

## 1. Structural Reconciliation (`arrg reconcile`)

Reconciles PAV/CNV states, extremity adjacencies (`TIGHT` and `DARK_SPAN`), and branch-placed structural rearrangement events onto local trees:

- **Felsenstein Dollo / reversible birth-death pruning** for segment presence/absence ($Z$) and copy number ($C$).
- **DeCoSTAR extremity adjacency DP** to trace rearrangements across oriented segment ends.
- **Herbarium-bounded event ages** using dated heterochronous samples ($t_u = a_u$).

```bash
arrg reconcile --workspace ./cohort.arrg --chrom chr1
```

## 2. Structure-Conditioned Recombination Map (`arrg rmap`)

Fits the 5-source model $r(x) = r_0(x)\,\kappa(x)\,\eta$ combining population-level LD/trees, meiosis HMM transitions (including Haldane–Waddington selfing expansion for F2/RILs and NCO vs. double-crossover separation inside inversions), and optional external genetic maps:

```bash
arrg rmap --workspace ./cohort.arrg \
  --genetic-map genetic_map.tsv \
  --chrom chr1
```

Schur-complement identifiability diagnostics report whether $N_e$ and local suppression $\kappa(x)$ are confounded or well-anchored.

## 3. Coordinate Liftover (`arrg liftover`)

Projects BED, GFF3, or bedGraph intervals between assemblies or between an assembly and the homology axis (`axis`) using `crosswalk.paf.gz`:

```bash
arrg liftover --workspace ./cohort.arrg \
  --from-asm axis --to-asm chr1 \
  --format bed \
  --input features.bed \
  --output lifted.bed
```

Intervals lacking a homologous mapping are explicitly diagnosed as `PAV_ABSENT` rather than silently discarded.

## 4. Experimental Design (`arrg design`)

Ranks follow-up actions by expected information gain per USD (`EIG/USD`) or selects minimal signature panels via two-stage CELF:

```bash
# Subcommand forms: sequencing | crosses | herbarium | assay
arrg design --workspace ./cohort.arrg \
  --mode sequencing --budget 500 --output design.json
```
