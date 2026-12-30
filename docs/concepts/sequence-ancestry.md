# Sequence Ancestry

**Sequence ancestry** describes how homologous copies of a genomic segment coalesce backward in time through mutation and recombination. In ARRG-suite, sequence ancestry is represented as a collection of local genealogical trees stitched into a `tskit` tree sequence (`ancestry.trees`).

## Key Properties

### Active Carriers vs. Absent Segments ($Z=1$ vs. $Z=0$)
Traditional tree sequences assume every sample haplotype is present at every coordinate position. In pangenomes with presence/absence variation (PAV), forcing an absent lineage ($Z=0$) into a coalescent tree invents false ancestry.

ARRG-suite separates carriers explicitly:

- **Active carriers ($Z = 1$):** Connected as leaves inside the local block genealogy.
- **Absent carriers ($Z = 0$):** Retained in the `tskit` node table as **isolated sample nodes** with no parent edge across that segment interval.

This invariant is checked deterministically by `arrg validate --strict` and by `arrg_py.ArrgBundle.validate()`.

### Local Genealogies and Recombination
Within a colinear homologous block, recombination creates transitions between neighboring local trees along the coordinate axis. Rather than requiring a single genome-wide phylogeny, `arrg-tree` infers local block genealogies (via the native engine or external `tsinfer`/`tsdate`/`SINGER` adapters) and stitches them across macro-adjacencies.

### Heterochronous Samples
Historical, herbarium, and ancient DNA samples carry non-zero sampling ages $a_u \ge 0$ (in generations before present) with optional uncertainty $\sigma_{a_u}$. Their leaf nodes sit at their sampling time $t_u = a_u$ rather than $t=0$, allowing tree inference and rearrangement age bounding to use temporal information honestly.

## Where Sequence Ancestry Lives in the Workspace

- **Artifact:** `ancestry.trees` (standard binary `tskit` tree sequence readable by both Rust C99 FFI and Python `tskit`).
- **Modules:** `arrg-ls` (copying/phasing posteriors), `arrg-tree` (local ARG inference and stitching), `arrg-store` (vendored C99 `tskit`/`kastore` bindings).
