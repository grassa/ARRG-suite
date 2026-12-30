# Genome Architecture

**Genome architecture** captures *how* homologous genomic segments are organized within an individual haplotype or genome, independently of the fine-scale nucleotide tree within each segment.

## Structural State Variables

| Symbol | Name | Meaning |
|---|---|---|
| $Z$ | Presence / absence | Binary indicator ($Z \in \{0, 1\}$) of whether a canonical segment is carried by a haplotype |
| $C$ | Copy number | Non-negative integer copy count ($C \ge 0$) of a segment in a haplotype or individual |
| $G$ | Karyotype / path | Ordered, oriented sequence of canonical segments (`+S1, -S3, -S2, +S4, ...`) |
| $\mathcal{A}$ | Extremity adjacencies | Connections between oriented segment ends (`u+`, `u-`), classified as `TIGHT` or `DARK_SPAN` |
| $\mathcal{E}$ | Rearrangement events | Branch-placed structural mutations (inversions, deletions, insertions, duplications, translocations) |

## Macro-Adjacencies: `TIGHT` vs. `DARK_SPAN`

Not every junction between two unique homologous blocks can be resolved cleanly to single-base precision:

- **`TIGHT` adjacency:** Directly observed breakend junction between two canonical segment extremities with well-defined sequence continuity.
- **`DARK_SPAN` adjacency:** A junction separated by a contracted repetitive **knot** (e.g., LTR retrotransposon cluster, centromeric satellite array, telomeric repeat) whose internal sequence is intentionally quarantined rather than forced into spurious unique alignment.

Keeping `DARK_SPAN` explicit prevents massive repetitive insertions from distorting homology coordinates, genotyping likelihoods, or local recombination rate estimates across adjacent unique blocks.

## Structural Reconciliation

Given inferred local genealogies (`ancestry.trees`) and evidence-derived structural states ($Z, C, \mathcal{A}$), `arrg-reconcile` maps structural changes onto evolutionary history using:

- Felsenstein Dollo / reversible birth-death pruning for PAV and CNV states;
- DeCoSTAR-inspired dynamic programming for extremity adjacency evolution;
- Temporal bounding of rearrangement event ages using dated heterochronous/herbarium samples.
