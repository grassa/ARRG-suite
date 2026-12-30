# The ARRG Model

An **Ancestral Recombination and Rearrangement Graph (ARRG)** couples local sequence genealogies (`tskit` trees over the split-only homology axis) with evolving genome architecture ($Z, C, G, \mathcal{A}, \mathcal{E}$).

![ARRG conceptual diagram showing stable segment identities across rearranged genomes coupled to local coalescent genealogies](../assets/arrg-concept.svg)

## Mathematical Coupling

### 1. Structure Conditions Recombination
Structural heterozygosity suppresses effective meiotic recombination near inversion breakpoints, translocations, and insertion/deletion boundaries. `arrg-rmap` models the local effective recombination rate along the homology axis as:

$$
r(x) = r_0(x)\,\kappa(x)\,\eta
$$

where:

- $r_0(x)$ is the baseline colinear recombination rate;
- $\kappa(x) \in [0, 1]$ is the structural suppression factor (equal to $1$ in colinear single-copy regions, suppressed toward $\kappa_{\min}$ at inversion breakpoints and $0$ across absent PAV regions);
- $\eta$ is a global/family scaling factor estimated jointly with identifiability diagnostics (Schur complement).

### 2. Local Genealogies Condition Structural Event Placement
Branch-placed rearrangement events $\mathcal{E}$ are reconciled onto active-carrier local genealogies (`ancestry.trees`) via Dollo/birth-death PAV/CNV likelihoods and DeCoSTAR extremity-adjacency dynamic programming. Dated heterochronous samples ($t_u = a_u$) constrain the allowable age intervals of events separating ancestral and derived architectures.

### 3. Lumpable Structure-Conditioned Copying
When copying a target haplotype against a reference panel, `arrg-ls` evolves haplotype states using cancellation-free lumpable continuous-time Markov chain (CTMC) kernels whose transition rates incorporate the structure-conditioned recombination map $r(x)$ and segment presence/absence state $Z$.

## What an ARRG Is Not

- It is **not** simply a pangenome sequence graph (like a raw cDBG or variation graph) without genealogies or dated evolutionary events.
- It is **not** simply a `tskit` tree sequence built on a single reference coordinate system that drops non-reference sequence or forces absent alleles into trees.
- It does **not** treat inferred priors as raw observational data—see [Inference Framework](inference-framework.md).
