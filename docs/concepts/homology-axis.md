# Split-Only Homology Axis

The **split-only homology axis** is the coordinate representation that lets ARRG-suite maintain stable segment identities across cohorts and across incremental epoch updates—without collapsing rearranged genomes onto one linear reference.

![Comparison of a single linear reference coordinate system against ARRG's split-only homology axis with repeat knot contraction](../assets/rearrangement-homology.svg)

## Core Design Principles

### 1. Canonical Segment UIDs
Each homologous colinear block discovered by `arrg-cbc` receives a stable unique identifier (e.g., `uid_seg_...`). Quarantined repetitive regions receive knot identifiers (`uid_knot_...`). Segment identity is defined by homology, not by position on a single reference genome.

### 2. Split-Only Coordinate Updates
In linear-reference workflows, adding a new genome with an insertion shifts downstream coordinates everywhere. In ARRG-suite's **split-only coordinate ledger** (`arrg-epoch`):

- Existing homologous intervals are **never shifted**;
- A newly discovered internal breakpoint only **subdivides** an existing segment into child intervals with explicit lineage links;
- New lineage-specific sequence receives a new canonical segment interval rather than being dropped.

This allows deterministic many-to-many coordinate projection via `crosswalk.paf.gz` and `arrg liftover`.

### 3. Repeat Knot Contraction & Paralog Quarantine
Before segmenting colinear blocks, `arrg-cbc` identifies snarls and high-multiplicity repeat tangles (optionally guided by `--repeat-fasta`) and contracts them into explicit `DARK_SPAN` knots. Separately, SFS-safe bubble QC protects genuine rare population singletons while pruning sequencing-error tips and quarantining collapsed paralogs (using depth, Hardy–Weinberg excess, and reciprocal best-hit diagnostics).

### 4. Linear Consensus Path (LCP)
For tools and visualizations that still benefit from a single 1D ordering, `arrg-cbc` computes a deterministic Linear Consensus Path that breaks structural feedback cycles cleanly, while retaining the full graph and haplotype paths in GFA v1.1 (`synteny.gfa`).
