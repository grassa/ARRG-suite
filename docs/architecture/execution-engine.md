# Execution Engine & Dependency DAG

`arrg-epoch` coordinates incremental cohort updates using a **4-tier SHA-256 dependency DAG** paired with a **novelty admission gate** and **split-only coordinate ledger**.

## The Four Dependency Tiers

| Tier | Scope | Lane | What Triggers Recompute |
|---|---|---|---|
| **Tier 0** | Inputs & Prep | Source | Newly registered libraries, updated metadata TSVs, or changed read digests |
| **Tier 1** | Catalog & Homology Axis | Slow lane | Novel sequence/breakpoints exceeding the LOO KDE admission threshold (Tier 5 VCFs strictly barred) |
| **Tier 2** | Evidence & Polarization | Fast lane | New libraries mapped against the frozen MPHF catalog; updated outgroup polarization inputs |
| **Tier 3** | Coupled Epoch Inference | Iterative EM | Dirty blocks or breakpoint clusters requiring `arrg-ls`, `arrg-tree`, `arrg-reconcile`, or `arrg-rmap` updates |

## Fast Lane vs. Slow Lane

- **Fast lane:** Most incoming Tier 2/3/4 libraries share homology with the existing catalog. They stream against `catalog.mphf` without changing canonical segment UIDs.
- **Slow lane:** Divergent Tier 1 assemblies carrying unrepresented sequence or breakpoints cross the boundary-reflected KDE novelty threshold and trigger split-only axis refinement.

## Clean Rebuild vs. Incremental Reuse

Running `arrg epoch` reuses cached blocks whose upstream SHA-256 digests did not change. Passing `--clean-rebuild` forces recomputation across all tiers from scratch—used in `sim_bench` Stage D to test paired equivalence between incremental and clean-rebuild runs.
