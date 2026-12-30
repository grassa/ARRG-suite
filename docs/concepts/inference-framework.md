# Inference Framework

Coupling sequence ancestry and genome architecture creates an obvious statistical hazard: **circularity** (using a prior derived from a sample's own noisy reads to re-score those same reads, or using phased calls built from an inferred tree to validate that tree). ARRG-suite prevents circularity through explicit architectural boundaries.

![ARRG-suite anti-circular inference architecture and 4-tier SHA-256 epoch DAG](../assets/inference-architecture.svg)

## Core Anti-Circularity Mechanisms

### 1. Strict Evidence-Only Genotype Likelihoods
`arrg-graphmark` writes data-only genotype likelihoods (`library_evidence` / `genotypes_gl.parquet`) derived strictly from read/k-mer observations and sequencing error/overdispersion/damage parameters—**never** multiplied by population allele-frequency priors, Li–Stephens copying posteriors, or tree priors.

`arrg validate --strict` enforces this separation deterministically before any epoch can be committed.

### 2. Family-LOO & Reliability Gating ($g_u$)
When performing Li–Stephens copying and phasing in `arrg-ls`, a target individual's own family members or duplicate libraries can cause **self-priming**. `arrg-ls` computes leave-one-out (family-LOO) likelihoods and applies a reliability gate $g_u \in [0, 1]$ to down-weight circular or low-information copying feedback.

### 3. Cross-Fitted Coordinate-Ascent EM
`arrg-epoch` orchestrates updates across the coupled components:

1. **Copying & phasing (`arrg-ls`)** conditioned on frozen evidence GLs, outgroup polarization priors, pedigree constraints, and current $r(x)$;
2. **Local ARG inference (`arrg-tree`)** over active carriers ($Z=1$);
3. **Structural reconciliation (`arrg-reconcile`)** placing PAV/CNV and adjacency events onto local trees;
4. **Recombination map update (`arrg-rmap`)** combining up to 5 evidence sources with Schur-complement identifiability diagnostics.

Iterations stop when the held-out/LOO log-likelihood converges or hits the configured tolerance.

### 4. Fast-Lane vs. Slow-Lane Admission
Using a boundary-reflected KDE novelty admission gate (`arrg-epoch`), new libraries are routed into:

- **Fast lane:** Mapped against the frozen catalog and MPHF index with no homology-axis split required;
- **Slow lane:** Triggered when novel sequence or structural breakpoints exceed the novelty threshold (note: Tier 5 external VCFs are strictly barred from entering the slow lane or redefining the homology axis).

### 5. Deterministic 4-Tier SHA-256 Dependency DAG
Every epoch records SHA-256 digests of its inputs and artifacts across four dependency tiers (`Tier 0` inputs → `Tier 1` catalog/axis → `Tier 2` evidence/SFS → `Tier 3` coupled epoch outputs). Unchanged blocks are reused rather than recomputed unnecessarily.
