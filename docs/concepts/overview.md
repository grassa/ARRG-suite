# Concepts Overview

Modern population genomics has outgrown the assumption that every individual in a cohort shares the same linear coordinate axis. Across pangenomes, non-model species, polyploid/aneuploid populations, and heterochronous collections (herbarium vouchers, museum specimens, ancient DNA), genomes routinely differ in:

- **Presence and absence** of multi-kilobase or megabase segments;
- **Copy number** of tandem and dispersed duplications;
- **Order and orientation** via inversions, translocations, and fusions/fissions;
- **Breakpoint adjacencies** often embedded inside repetitive DNA;
- **Sampling time and DNA damage** across historical and modern specimens.

When structurally heterogeneous genomes are aligned to one linear reference, three failures compound:

1. **Missingness bias:** Lineage-specific sequences absent from the reference disappear from downstream variant discovery and genealogy inference.
2. **Paralog and repeat collapse:** Non-orthologous copies pile onto one locus, inflating heterozygosity, distorting the site-frequency spectrum (SFS), and creating spurious linkage disequilibrium (LD).
3. **Coordinate fragility:** Adding a new reference-grade assembly alters global coordinates and forces re-indexing of annotations, maps, and prior results.

## ARRG-suite's Core Distinction

ARRG-suite addresses these failures by representing evolutionary history across **two distinct but coupled layers**:

1. **[Sequence Ancestry](sequence-ancestry.md):** The genealogical history of homologous sequence segments, represented as local `tskit` coalescent trees over a stable coordinate axis.
2. **[Genome Architecture](genome-architecture.md):** The structural organization of those segments—presence/absence ($Z$), copy number ($C$), order and orientation ($G$), breakpoint adjacencies, and branch-placed structural rearrangement events ($\mathcal{E}$).

Both layers are linked on a **[split-only homology axis](homology-axis.md)** anchored by canonical segment UIDs, and coupled statistically inside an **[anti-circular inference framework](inference-framework.md)**.

## Suggested Reading Order

- [Sequence Ancestry](sequence-ancestry.md) — Local genealogies, active carriers ($Z=1$), and heterochronous dates.
- [Genome Architecture](genome-architecture.md) — Karyotype states, `TIGHT` vs. `DARK_SPAN` adjacencies, and rearrangement events.
- [Split-Only Homology Axis](homology-axis.md) — Repeat knot contraction, SFS-safe QC, and epoch-stable segment IDs.
- [The ARRG Model](arrg.md) — Coupling equations between structural state and local recombination.
- [Inference Framework](inference-framework.md) — Evidence-only GLs, reliability gates, lumpable CTMC copying, and the 4-tier DAG.
- [Terminology Glossary](glossary.md) — Concise definitions used across the site, manual, and whitepaper.
