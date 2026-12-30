# Terminology Glossary

Consistent scientific definitions used across ARRG-suite documentation, the Reference Manual (`v0.2.0`), and the Technical Whitepaper.

| Term | Definition |
|---|---|
| **Active carrier ($Z=1$)** | A haplotype carrying a canonical segment, connected as a leaf in that segment's local `tskit` tree. Absent carriers ($Z=0$) remain isolated sample nodes. |
| **ARRG** | Ancestral Recombination and Rearrangement Graph: coupled evolutionary representation combining local sequence genealogies (`tskit` trees) with genome architecture ($Z, C, G, \mathcal{A}, \mathcal{E}$). |
| **Assay tier (Tier 1–5)** | Categorization of input data quality/resolution: Tier 1 haplotype assemblies, Tier 2 modern WGS, Tier 3 historic/herbarium/aDNA, Tier 4 targeted capture/markers, Tier 5 external VCF/gVCF+BED. |
| **CELF** | Cost-Effective Lazy Forward selection: greedy submodular optimization used by `arrg-graphmark` and `arrg design` to choose non-redundant signature markers under budget/assay constraints. |
| **cDBG** | Compacted de Bruijn graph built over cohort $k$-mers (`arrg-kmer`/`arrg-cbc`) to identify homologous sequence paths and bubbles without a single linear reference. |
| **`DARK_SPAN`** | Macro-adjacency class linking two unique homologous segments across a quarantined repetitive knot whose internal coordinates are intentionally contracted. |
| **DeCoSTAR DP** | Dynamic programming framework adapted in `arrg-reconcile` to reconstruct the gain, loss, and evolutionary history of segment extremity adjacencies along trees. |
| **Epoch** | A versioned, content-addressed snapshot of the ARRG workspace (`epoch_0001`, `epoch_0002`, ...) validated and committed with SHA-256 artifact digests. |
| **Evidence-only GL** | Genotype likelihood stored in `genotypes_gl.parquet` / `library_evidence` derived solely from sequencing observations and assay error/damage parameters, with zero population-prior contamination. |
| **Family-LOO** | Leave-one-out exclusion of an individual's own libraries and recorded family cluster during copying/evaluation to prevent self-priming circularity. |
| **Heterochronous sample** | A sample collected at a non-zero historical time ($a_u > 0$ generations before present), such as a dated herbarium voucher or ancient DNA specimen. |
| **Knot (repeat knot)** | A contracted snarl/tangle of repetitive sequence (e.g., LTR TE clusters, centromeric satellites) isolated from unique homology blocks and marker discovery. |
| **LCP** | Linear Consensus Path: deterministic 1D ordering of canonical segments derived from the macro-synteny graph for compatibility with linear tools. |
| **MPHF** | Minimal Perfect Hash Function (PTRHash-inspired pilot-table design in `arrg-kmer`) mapping frozen catalog $k$-mers to compact slot indices in single-pass streaming scans. |
| **Split-only homology axis** | Coordinate ledger in which adding new breakpoints only subdivides existing canonical segments and never shifts unrelated segment coordinates. |
| **`TIGHT` adjacency** | Directly resolved sequence junction between two canonical segment extremities with no intervening contracted repeat knot. |
