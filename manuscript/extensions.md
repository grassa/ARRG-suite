The six extensions fit cleanly into `arrg-suite`'s core separation of sequence ancestry and genome architecture—and they interlock directly: formalizing knots (1) defines the "dark space" boundaries needed for macro-synteny and a linear consensus path (4), which provides the clean scaffold for distant outgroup alignment (5), which in turn supplies ancestral polarization for SFS-safe QC (2) and local tree sequence inference (6).

---

## 1. Formalizing Assembly-Level Knots / Tangles & Repeat Classification

Currently, `cbc` isolates "complex repeat/breakpoint regions" via dynamic programming penalties ($R_{\mathrm{complexity}}, R_{\mathrm{discordance}}$) and records a `repeat_risk` summary in `segments`, while `graphmark` uses lazy $k$-escalation ($k_1 \to k_2$) to untangle short repeats. Formalizing knots explicitly at the assembly/cDBG boundary prevents wasted compute on unresolvable megabase repeats (centromeres, rDNA arrays, nested LTRs) without breaking synteny.

### Graph-Theoretic Formalization & Singularity Detection

In a bidirected cDBG, a **knot** can be formalized as a minimal bounded subgraph $H$ separated from the rest of the graph by clean entry/exit boundary unitigs (a generalized *snarl* / *ultrabubble*) whose internal topology crosses a **repeat singularity** defined by three measurable order parameters:

1. **Tier 1 self-multiplicity ($m_{\text{self}}(u) > 1$):** A single phased Tier 1 haploid assembly traverses unitig $u$ two or more times. This is an exact, threshold-free detector of entering a multi-copy repeat—no heuristic depth cutoff required for repeats present in $\ge 2$ copies in any assembly.
2. **Cyclomatic density and branching entropy:** High cycle rank $\nu(H) = \vert{}E(H)\vert{} - \vert{}V(H)\vert{} + 1$ per unit length, or sharp spikes in out-degree / color mixing (unitigs traversed by multiple non-homologous chromosomes).
3. **Normalized depth jump ($\hat{c}(u) = d(u)/\mu_{\text{hap}} > \tau_{\text{copy}}$):** Catches tandem arrays collapsed even in Tier 1 assemblies (e.g., rDNA or centromeric satellite arrays).

### Early $k$-mer Filter vs. In-Graph Detection

* **Avoid hard pre-assembly $k$-mer filtering:** Dropping high-frequency $k$-mers before `GGCAT`/`Bifrost` construction shatters unitigs at every interspersed transposable element (TE), turning internal portals into dangling dead-end tips and destroying the adjacency links needed in Extension 4.
* **Hybrid quarantine (recommended):** Use an early $k$-mer multiplicity screen to **soft-tag** high-copy $k$-mers (preventing lazy $k$-escalation and `graphmark` path enumeration from ever entering them), while keeping their immediate flanking boundary portals in the cDBG. Then run snarl/triconnected-component decomposition on the cDBG to contract each tangled subgraph $H$ into a single **typed knot node** preserving all external portal edges.

### Repeat FASTA Annotation (`--repeat-fasta`)

Exact $k=31$ or $k=61$ matching against a representative repeat FASTA will miss $10\text{--}25\%$ diverged plant LTRs and tandem satellites. A two-stage classifier avoids this blind spot cheaply:

1. **Fast sketch triage:** Index `--repeat-fasta` with short spaced $k$-mers or minimizers ($k \approx 15\text{--}19$) plus a lightweight monomer-periodicity detector (catching telomeric `TTTAGGG` and centromeric satellites even if diverged).
2. **Sensitive alignment on deduplicated knot unitigs only:** Run banded alignment (`minimap2 -x asm20` or profile scoring) strictly on the contracted knot unitigs—even when repeats comprise $75\%$ of physical genome length, their deduplicated cDBG unitigs are a small fraction of sequence mass.
3. **Downstream coupling:** Store `knot_class` (`telomere`, `centromere_sat`, `rDNA`, `LTR_TE`, `DNA_TE`, `segdup`, `unclassified`) in a `knots` table (or as a `segment_class = KNOT` subtype in `segments`). This directly enriches `rmap`'s genomic covariate prior (Source 4 in Table 2).



**Efficiency cost/gain:** Adding snarl contraction and repeat tagging adds $<5\%$ overhead to `cbc`, while short-circuiting lazy $k$-escalation and CELF signature search inside knots yields a **$5\text{--}20\times$ speedup** and major memory reduction in TE-rich plant genomes.

---

## 2. Graph Quality Control Without Truncating the SFS

### Current Coverage in the Whitepaper

The whitepaper includes tier-aware $k$-mer error correction (restricting Tier 1/2 edits to well-supported colored-graph $k$-mers while protecting alt alleles; disabling spectrum correction for Tier 3), exclusion of Tier 3 from cDBG construction, Stage 1 signature pruning ($\tau_{\mathrm{uniq}}, \tau_{\mathrm{det}}, \tau_{\mathrm{disc}}$), and likelihood-level error/overdispersion/contamination parameters ($e_l, \phi_l, c_l, E_l$). It does **not** currently specify explicit graph-cleaning QC rules (bubble-depth filters, paralog-collapse detection, or population $k$-mer hash checks) or safeguards against mixed-tier SFS ascertainment bias.

### The Core Rule: Decouple Within-Library Support from Cohort Frequency

Population-level $k$-mer frequency cutoffs (e.g., requiring cohort count $\ge 2$) catastrophically truncate singletons. The statistical distinction is straightforward:

* A true **singleton** in a $20\times$ diploid Tier 2 library has **within-library depth $\approx 10\times$** despite cohort allele count $= 1$.
* A **sequencing error** has **within-library depth $1\text{--}2\times$** even if random errors recur across hundreds of libraries.

### SFS-Preserving QC Stack

1. **Within-library bubble likelihood ratio test (LRT):** Prune dead-end tips and chaotic braids aggressively, but retain any clean simple bubble (SNP or small indel with unique flanking anchors) if supported by $\ge 1$ Tier 1 haplotype **or** if $\ge 1$ Tier 2 library passes a library-calibrated Poisson/Beta-Binomial LRT comparing heterozygote depth ($\mu_l/2$) against error rate ($e_l$) using base-quality-weighted independent read counts. For moderate coverage ($6\text{--}10\times$), a bubble-level LRT preserves singletons far better than a global $k$-mer cutoff.
2. **Paralog / collapsed-duplication filter (upper-tail bubble QC):** In plants, collapsed paralogs pollute graphs far worse than singletons. Flag bubbles exhibiting excess total depth ($\sim 2\times$ expected diploid depth across samples), excess fixed heterozygosity (severe HWE deviation), or $>p_i$ distinct read-backed haplotypes per individual. Filtering the *upper* depth/ploidy anomaly cleans the graph with zero truncation of the low-frequency SFS tail.
3. **Population $k$-mer hash as diagnostic & rescue—never a hard filter:** Use a cohort $k$-mer hash to (a) detect sample contamination or microbial/organellar DNA (high residual mass with abnormal GC/depth), and (b) rescue $1\text{--}2\times$ low-coverage reads at *already-known* polymorphic bubbles. Never delete a well-supported within-library $k$-mer solely because it is absent from the population hash.
4. **Explicit ascertainment tracking across tiers:** Because Tier 3 libraries bypass cDBG construction and stream against a frozen dictionary, they cannot contribute private singletons. Record a `discovery_cohort_mask` per epoch in `catalog_releases` so downstream SFS and demographic estimators either restrict unfolded SFS calculations to Tier 1/2 discovery individuals or apply exact ascertainment correction.



**Efficiency cost/gain:** Tip clipping and paralog-bubble pruning shrink marker tables and downstream `arrg-ls` state spaces by $15\text{--}40\%$ with negligible overhead during cDBG compaction.

---

## 3. Incorporating External Reference-Aligned VCF Cohorts

This integrates cleanly as **Tier 5 (`reference_vcf` / `reference_gvcf`)** entering the fast lane and writing directly into the immutable $\GL$ store, while strictly preserving `arrg-suite`'s rule against feeding hard `GT` calls into inference.

### Implementation Architecture

1. **Coordinate lifting via the reference path:** Because the reference genome $R$ is a Tier 1 color in the cDBG and mapped to every `cbc` block via the 12-column PAF crosswalk, each VCF record `(CHROM, POS, REF, ALT)` maps deterministically onto $R$'s walk through the local bubble.


2. **Allele reconciliation and $\GL$ ingestion:**
* *Existing graph allele:* Match `(REF, ALT)` to `alleles.parquet` and convert VCF `PL`/`GL` directly into `genotype_evidence` $\ell_{i,m}(g)$. If only `AD` is available, pass counts through `graphmark`'s Beta-Binomial model using a Tier-5-specific reference-mapping bias parameter $b_{\text{vcf}} > 0.5$ to compensate for alignment reference bias. If only `GT:GQ` exist, convert to calibrated soft $\GL$s rather than $\pm\infty$.
* *Novel SNP/small indel on $R$:* Attach as a simple site variant on $R$'s coordinate within the existing `cbc` block (no block re-segmentation needed), gated by the within-sample depth QC from Extension 2.


3. **Handling the critical failure mode (absence of evidence $\neq$ `0/0`):** Standard multi-sample VCFs omit invariant sites and carry zero direct signal inside non-reference insertions (`SEG_ins`), complex bubbles, or inversion breakpoints. Treating missing records as `0/0` hallucinates reference homozygotes across SVs.
* Require either **gVCF (`END`/`DP` reference blocks)** or a **per-sample callable-site BED mask** (`DP >= d_min, MAPQ >= q_min`).
* Emit strictly flat, uninformative likelihoods ($\ell_{i,m}(g) = 0$) at every uncallable site, every non-reference segment (`SEG_ins`), and every structural junction.
* *Optional depth signal:* Where gVCF `DP` is available, normalized read-depth drops across a reference `cbc` block can optionally emit a calibrated soft likelihood for $Z_{i,s} = 0$ (deletion or replacement by a diverged haplotype).


4. **Imputing alignment-missed variation via `arrg-ls`:** Once Tier 5 callable SNPs populate the $\GL$ store, running `arrg-ls` against the Tier 1/2 pangenome panel naturally imputes missing `SEG_ins` presence/absence ($Z$) and inversion karyotypes ($G$) through flanking LD—especially effectively for inversions where heterokaryotypic suppression ($\kappa \ll 1$) creates strong SNP-to-karyotype tags. The reliability gate $\alpha_i$ automatically throttles imputation if a Tier 5 individual comes from an unsampled lineage.


5. **Anti-pollution guardrail:** Tier 5 cohorts must never trigger slow-lane graph topology edits or serve as structural panel donors in $\calH_{-i}$, preventing single-reference alignment bias from feeding back into the pangenome graph.

**Efficiency cost/gain:** Streaming `htslib`/`cyvcf2` ingestion runs in $O(N_{\text{sites}} N_{\text{samples}})$—minutes rather than days compared to raw FASTQ $k$-mer counting—making large legacy resequencing cohorts immediately usable for ARG inference and SV imputation.

---

## 4. Large-Scale Segment Ordering Across "Dark Space" & Linear Consensus Path

### Why Raw GFA Is Insufficient

Standard GFA `P`/`W` lines trace *base-level unitig walks*. In plant genomes, two haplotypes with identical gene-space synteny (`SEG_1 -> [diverged TE island] -> SEG_2`) traverse completely different repeat knots (or break into separate contigs when masked), making their micro-scale GFA paths appear structurally discordant. While `arrg`'s `segments`, `segment_states` (order rank), and `adjacencies` tables already provide the right schema hooks, they benefit from formalizing a **two-scale (macro-synteny vs. micro-unitig) adjacency model**.

### Formalizing Dark-Space Macro-Adjacencies

Extend `adjacencies` with an explicit `adjacency_class`:

* **`TIGHT`:** Direct breakpoint-resolved `head`/`tail` join between consecutive `cbc` blocks in the cDBG.
* **`DARK_SPAN`:** A macro-synteny link `SEG_A:ext -> SEG_B:ext` bridging across one or more contracted knots (Extension 1) or masked intervals.

For every Tier 1 phased chromosome walk, project the walk strictly onto non-knot `cbc` blocks and collapse any intervening knot/masked sequence into a `DARK_SPAN` edge annotated with the haplotype's physical gap length $L_{\text{dark}, i}$ and dominant `knot_class`. Two colors entering completely different TE islands and rejoining at `SEG_2` now share the **exact same macro-adjacency `(SEG_1:t, SEG_2:h)**` while recording distinct physical gap annotations. For fragmented assemblies or Tier 2 samples, Hi-C contact links, ultra-long reads, and genetic maps provide probabilistic `DARK_SPAN` posteriors.

This pairs natively with `rmap`: because baseline genetic-distance increments $\Delta M_{0,t}$ are attached to *adjacency intervals* rather than raw base pairs, large haplotype-specific TE insertions inside a `DARK_SPAN` do not distort the shared homology coordinate axis, while $L_{\text{dark}}$ and `knot_class` can still modulate local recombination priors.

### Constructing a Linear Consensus Path (LCP)

Keep the split-only `tskit` coordinate axis strictly immutable across epochs (so novel appended segments never shift existing tree intervals, Figure 3B), and compute the **Linear Consensus Path** as a derived, versioned projection (`consensus_order` in `segments` + exported `consensus.fa` and `consensus.agp`/PAF):

1. Build the directed macro-adjacency graph over oriented `cbc` blocks, weighting each `TIGHT` or `DARK_SPAN` edge by Tier 1 haplotype frequency (optionally downweighting known derived inversions/translocations once polarized).
2. Per chromosome component, solve a **maximum-weight linear ordering** (minimum feedback arc set + topological sort / greedy heavy-edge scaffolding). Because this operates on $10^3\text{--}10^5$ `cbc` blocks rather than $10^8$ unitigs, it runs in seconds.
3. **Inline placement of polymorphic segments (`SEG_ins`):** Insert non-core segments inline at their highest-weight attachment junction (`SEG_4 -> SEG_ins -> SEG_5`) rather than leaving them at the right tail of the `tskit` axis, recording an exact mapping between `consensus_pos` and `(stable_uid, tskit_left, tskit_right)`.
4. **Representative sequence emission:** For each `cbc` block, emit a single representative sequence (either the `cbc` dominant backbone, a majority-rule base consensus, or a designated reference color where present), joined across `DARK_SPAN` edges by standardized `N`-spacers (fixed length or median $L_{\text{dark}}$ recorded in the companion AGP/BED file).

---

## 5. Outgroup Integration for ARG Rooting & Unfolding the SFS

### Why Post-`cbc` Alignment Beats Putting the Outgroup in the cDBG

For a distant outgroup (e.g., $10\%$ nucleotide divergence), the probability of an exact 31-mer match is $0.9^{31} \approx 3.8\%$. Inserting it into the cDBG fractures unitigs, inflates graph size, and degrades `cbc` segmentation. Running outgroup integration as a dedicated **post-`cbc` / pre-`arrg` DAG stage** (`cbc_blocks + LCP + outgroup.fa -> outgroup_polarize`) cleanly separates distant homology detection from exact $k$-mer variation graphing.

### Alignment & Bias-Free Polarization Workflow

1. **Macro-syntenic alignment:** Align the outgroup genome(s) to the Linear Consensus Path (Extension 4) using a synteny-aware aligner (`AnchorWave` if gene annotations exist, or `minimap2 -x asm20` / `LASTZ` with colinear chaining across `cbc` blocks). Syntenic chaining is critical in plant genomes to avoid aligning an ingroup segment to an ancient whole-genome duplication paralog.
2. **Allele-level scoring (eliminating consensus-allele bias):** Rather than reading the outgroup base off a single pairwise alignment to the consensus sequence (which biases indel and multi-allelic calls toward the consensus allele), extract the aligned outgroup slice spanning each marker bubble and score it locally against *all* candidate alleles in `alleles.parquet`.
3. **Probabilistic polarization (protecting the unfolded SFS):** Hard-assigning `ancestral = outgroup_base` underestimates multiple hits and CpG/transition homoplasy, inflating high-frequency derived variants. Instead, estimate posterior ancestral allele probabilities $P(A_m = a \mid \text{outgroup(s)}, \text{ingroup})$ under a substitution model (JC69/K80/HKY85 with branch-length and rate-matrix estimation via EM across 1–3 outgroups) and store `ancestral_prob` alongside `polarization_source` in `markers.parquet`.
4. **Structural polarization (major bonus):** Syntenic chaining of the outgroup across `cbc` blocks directly polarizes **genome architecture**—revealing whether the Standard or Inverted adjacency across `SEG_2--SEG_3` is ancestral, and whether `SEG_ins` is an ancestral segment lost in non-carriers (deletion) vs. a derived insertion (absent in the outgroup), directly informing the Dollo/reversible transition models in Equation (2.6).



### Inferring Root Placement When Outgroup Sequence Is Missing

When a segment lacks outgroup alignment (fast-evolving intergenic block or lineage-specific insertion):

* **Spatial inheritance along the ARG:** Adjacent local trees share most upper branches and root bipartitions. During chromosome-wide tree inference (Extension 6), propagate root-clade and TMRCA constraints from flanking outgroup-aligned blocks across unaligned intervals via recombination-aware threading.
* **Outgroup-free fallbacks for large unaligned regions:** Combine (a) coalescent / molecular-clock rooting, (b) minimum-age bounds from heterochronous herbarium tips ($a_u > 0$), and (c) frequency-weighted ancestral priors (for strictly neutral sites, $\Pr(\text{ancestral}) \approx \text{allele frequency}$), explicitly flagged as `polarization_source = 'inferred_no_outgroup'` so unfolded SFS analyses never conflate outgroup-polarized and frequency-polarized sites.



**Efficiency cost/gain:** One-time pairwise syntenic alignment takes minutes per outgroup genome, caches cleanly under SHA-256 in $\calG_{\mathrm{dep}}$, and only re-runs on dirty blocks when `cbc` segmentation changes.

---

## 6. Local Tree Sequence Inference Mechanics

### Current Status in the Whitepaper

**No—the suite does not currently specify or implement local tree sequence inference mechanics.** The whitepaper defines the `tskit.TableCollection` storage layer, the per-block parallelism boundary (Table 3), and the algorithmic hook in Algorithm 2 Step 10 (*"Thread new haplotypes and re-infer local trees $\calT_\beta$ conditional on current structural posteriors"*), and cites `tsinfer`/`tsdate`, `Relate`, `SINGER`, and `ARGweaver` as existing external frameworks, but neither derives a native inference engine nor defines a formal adapter contract.

### Implementation Options & Trade-Offs

| Option | Core Mechanism | Alignment with `arrg-suite` | Scalability & Caveats |
| --- | --- | --- | --- |
| **A1. Adapter to `tsinfer` + `tsdate**` | Infers ancestral haplotypes from polarized alleles + frequency, then threads samples via Li–Stephens copying. | Native `tskit` output; handles variable leaf sets ($Z=0$ masked); directly consumes Q5 polarization. | Scales to $10^4+$ haplotypes; **cannot** natively apply heterokaryotypic $\kappa(x)$ or provide posterior tree samples for `rmap` Source 2. |
| **A2. Adapter to `SINGER**` | MCMC branch-and-time threading sampler over ARGs. | **Best statistical match** for `rmap` Source 2 ($\E[N_{\mathrm{rec}}], \E[L_c]$) and dated tips ($a_u > 0$). | Slower ($O(N)$ per threading pass; best for $10^1\text{--}10^3$ haplotypes per block); requires patching for custom $r(x, G_i, G_j)$. |
| **A3. Adapter to `Relate**` | Asymmetric Li–Stephens painting $\to$ distance matrix $\to$ coalescent tree + branch-length MCMC. | Strong topology/branch accuracy; outputs `tskit`-convertible trees. | Rigid linear-coordinate and full-leaf assumptions make $Z=0$ and $\kappa(x)$ awkward. |
| **B. Native `arrg-tree` built on `arrg-ls` (recommended long-term)** | Reuses Appendix A's exact $O(K^3 + KN)$ lumpable CTMC engine (`LumpableForwardBackward`) to run either Relate-style asymmetric painting or SINGER-style branch threading. | **100% native support** for $\kappa(x)$, variable leaf sets ($Z_{i,s}=0$ masked per block), $\GL$ emissions (no hard genotypes), dated tips ($a_u > 0$), and Q5 ancestral probabilities. | Moderate engineering effort, but zero fragile patches to external C++ tools; scales cleanly per dirty block $\beta \in \calB_{\mathrm{dirty}}$. |

### Practical Two-Phase Path for Extension 6

1. **Phase 1 (Fastest path to Stage A–C benchmarks):** Build a clean **pluggable `TreeEngine` interface** per colinear block $\beta$ with a `tsinfer`/`tsdate` adapter for high-throughput testing and a `SINGER` adapter for small-cohort posterior calibration (`sim-bench` Stages A–E). Restrict each block's leaf set to active carriers $\{i : Z_{i,s} = 1\}$ and pass Q5 ancestral probabilities directly.
2. **Phase 2 (Native structure-aware engine):** Notice that Appendix A (`arrg-ls`) has *already* solved the hardest computational kernel for structure-aware ARG inference: an exact, cancellation-free, arrangement-class lumpable CTMC forward–backward pass. Implementing a **Relate-style asymmetric painting + coalescent tree builder** on top of `LumpableForwardBackward` (followed by a localized **SINGER-style branch-rethreading Gibbs step** inside dirty breakpoint clusters $\pm 3\ell_{\mathrm{out}}$) immediately unlocks full coupling between $\calT$, $Z$, $G$, $\GL$, and $r_0(x)\kappa(x)$ without leaving the `arrg-suite` codebase.


3. **Cross-block stitching:** Run local inference in parallel across dirty blocks $\beta \in \calB_{\mathrm{dirty}}$, then reconcile shared internal nodes across `TIGHT` and `DARK_SPAN` adjacencies via a lightweight boundary-threading pass so local genealogies remain coherent across syntenic dark space.

---

## Feasibility, Cost/Gain, and Priority Matrix

| Extension | Feasibility | Engineering Effort | Primary Compute Impact | Architectural Payoff |
| --- | --- | --- | --- | --- |
| **1. Knots & `--repeat-fasta**` | High | Medium | **$5\text{--}20\times$ speedup** in repeat-rich genomes | Essential for real plant genomes; eliminates tangle blowup in `graphmark`/`cbc`. |
| **2. SFS-Safe QC Stack** | High | Low–Medium | $15\text{--}40\%$ graph/marker reduction | Critical scientific validity; prevents singleton loss and paralog collapse. |
| **3. External VCF (Tier 5)** | High | Low | Negligible (streaming `htslib`) | Unlocks legacy aligned cohorts for SV/inversion imputation via `arrg-ls`. |
| **4. Dark Space & Linear Consensus** | High | Medium | Seconds at `cbc`-block scale | Preserves gene-space synteny across TE turnover; enables Extension 5. |
| **5. Outgroup Alignment & Polarization** | High | Medium | Minutes (cached in $\calG_{\mathrm{dep}}$) | Enables unfolded SFS, ARG rooting, and ancestral/derived SV polarization. |
| **6. Local Tree Inference** | Medium–High | Low (adapter) / High (native) | Dominates dirty-block runtime | **Blocking gap** for running `sim-bench` Stages A–E end-to-end. |

Would you like to formalize one of these next—for instance, drafting the mathematical specification and pseudocode for the **native `arrg-ls`-backed local tree inference engine** (Extension 6) or the **snarl-based knot contraction + `DARK_SPAN` macro-adjacency schema** (Extensions 1 & 4) so they slot straight into the whitepaper?

These two extensions are natural complements: **tiered, ambiguous colors** give the cDBG an honest representation of unresolved diploid/polyploid phase without prematurely forcing hard splits, while **pedigree and relationship priors** provide the cleanest statistical engine both for collapsing that color ambiguity into phased haplotypes and for breaking the $r_0 / 4N_e / \eta$ identifiability ridge in `rmap`.

---

## 1. Tiered and Ambiguous Sequence Color Assignment

Currently, `graphmark.sqlite` tracks the `individual -> sample -> library` hierarchy, and Figure 2A outlines Tier 1 assemblies entering as phased haplotype colors (`H1`/`H2`) while Tier 2 WGS enters as a collapsed diploid color (`T2*`) later split via `arrg-ls` feedback. Formalizing this cleanly on top of `ggcat` requires separating **immutable physical graph colors** from **logical tier rollups and mutable phase overlays**.

### Leveraging `ggcat`'s Color Architecture Without Graph Bloat

In `algbio/ggcat`, each input sequence/file maps to one or more color IDs (via `-d color_mapping.in`), and `ggcat` compresses color metadata by hashing each distinct color *set* to a 128-bit digest (`color_set_id`) and delta+run-length encoding the sorted color list.

A tempting mistake is to inject every hierarchical level (`taxon`, `population`, `individual`, `library`, `haplotype`) simultaneously as raw `ggcat` colors. That bloats every color bitvector, weakens delta-RLE compression, and forces full cDBG rebuilds whenever metadata or phasing changes. Instead, use a **three-layer factorized color model**:

1. **Physical Atomic Colors (inside `ggcat`):** Assign physical `ggcat` color IDs strictly at the finest *immutable sequence-origin resolution* available at graph construction time:
* `ind_i:H1`, `ind_i:H2` (or `H1..Hp`) for Tier 1 phased assemblies.
* `ind_i:PS_k:A`, `ind_i:PS_k:B` for locally phased but un-scaffolded contigs/unitigs (e.g., HiFi phase blocks without Hi-C)—preserving true within-block cis linkage while leaving inter-block phase explicitly unresolved.
* `ind_i:U` for unphased diploid/polyploid WGS unitigs or collapsed assemblies.


2. **Tiered Rollup Projection (zero graph duplication):** Store the color ontology DAG (`haplotype -> phase_block -> individual -> family -> population -> taxon`, plus `library -> sample -> individual`) in `graphmark.sqlite` alongside a sparse mapping matrix. Because `ggcat` already collapses $10^8+$ $k$-mers into a much smaller number of unique `color_set_id`s, projecting any tier query (e.g., *"which populations or individuals carry unitig $u$?"*) is a precomputed bitset OR over unique `color_set_id`s—giving $O(1)$ multi-tier lookups per unitig without storing redundant colors in the cDBG.
3. **Formal Ambiguous Semantics + Mutable Phase-Overlay Table:**
* Formally, an atomic color `ind_i:U` present on unitigs of a bubble represents a **set-valued / unordered multiset assignment**: on a homozygous backbone unitig it implies copy multiplicity $p_i$ (modulo PAV/copy-number $C_{i,s}$), whereas on two arms $\{a, b\}$ of a heterozygous bubble it encodes a latent permutation $\sigma_{i,m} \in S_{p_i}$ mapping alleles to haplotype slots `(ind_i:H1, ind_i:H2)` (for diploids, a binary phase spin $\sigma_{i,m} \in \{+1,-1\}$, matching Appendix B's $\phi_u$).


* **Do not rewrite the cDBG when phase improves:** Store resolved phase assignments in an epoch-versioned columnar overlay (`color_phase_overlay.parquet`: `(stable_uid, allele_id, individual_id, hap_slot, posterior_prob, phase_block_id, source)`). This keeps GGCAT artifacts SHA-256-immutable in $\calG_{\mathrm{dep}}$ across phasing iterations, natively preserves **soft phase posteriors** rather than hard haplotype splits (consistent with `arrg-suite`'s no-hard-calls rule), and only materializes new physical `H1`/`H2` colors in `ggcat` when an individual is promoted to a Tier 1/panel donor on a major graph rebuild.



### Code-Sharing Options with `algbio/ggcat`

* **Option A (Recommended — Upstream-compatible wrapper via `ggcat-api` / `ggcat-capi`):** Keep `ggcat` completely unpatched, generate atomic color IDs (`ind_i:H1`, `ind_i:U`, `ind_i:PS_k:A`) from `graphmark.sqlite`, and manage both hierarchical rollups and probabilistic phase overlays in `arrg-suite`'s Parquet/SQLite layer. Optionally compile with `--features kmer-counters` (or pair with KMC counts) when unitig-level abundance is needed for paralog/copy-number QC.
* **Option B (Forked custom `ColorSubset` trait in Rust):** Extend `ggcat`'s internal color-set encoder to store `(color_id, ploidy_flag/multiplicity)` inline. Faster for single-pass abundance-aware queries, but creates maintenance drift against upstream `ggcat` and still cannot represent epoch-mutable phase posteriors without rebuilding the index.

**Efficiency cost/gain:** Option A incurs essentially **zero** extra graph build time or memory over standard `ggcat`, eliminates graph rebuilds during iterative phasing, and allows `cbc` to distinguish locally phased contigs (`PS_k`) from wholly unphased WGS (`U`) at negligible lookup cost.

---

## 2. Pedigree and Relationship Priors for Phasing and Recombination Inference

Table 2 of the whitepaper already flags **Source 5 (Direct pedigrees and crosses)** as a primary identifiability anchor for absolute $r_0$, sex/ploidy scaling $\eta$, and heterokaryotypic $\kappa(x)$. Formalizing pedigree and relatedness priors unlocks both dramatic color-disambiguation gains and exact likelihood terms for `rmap`.

### Schema Support (Plant-Ready Pedigree & Relatedness Tables)

Add two tables to `graphmark.sqlite` linked to `individuals`:

* `pedigree_edges`: `(offspring_id, parent_id, role ∈ {maternal, paternal, self_parent, clonal_ramet, unknown}, prior_confidence, source ∈ {recorded, inferred})`. Explicitly supporting **selfing** ($P_1 = P_2$, essential for F2/RIL/S1 lines), **clones/ramets** (IBD2 $= 1$), and **half-sib maternal seed arrays** (common in wild/herbarium collections) avoids animal-centric diploid trio assumptions.
* `relatedness_graph`: Sparse pairs `(ind_i, ind_j, kinship_phi, k0, k1, k2, ibd_source)` estimated strictly from the immutable evidence-only $\GL$ table so cryptic relatives, duplicate accessions, and undocumented parent–offspring pairs are captured automatically.

### A. Phasing and Ambiguous Color Refinement (`U -> H1/H2`)

Pedigrees and relatives refine ambiguous colors at three distinct computational tiers:

1. **Direct Mendelian Color Splitting (Nuclear Families & Crosses):**
* Whenever parent `P1` is homozygous at a bubble arm (or carries a private allele) and offspring `O` carries ambiguous color `O:U` on both arms, Mendelian inheritance immediately pins `O:U` onto `(O:H_mat, O:H_pat)` with posterior governed solely by the parents' and offspring's $\GL$s.
* For **phased parents + unphased offspring**: in `arrg-ls`, offspring copying collapses from the full $N^2$ diploid panel space to a **$2 \times 2$ Lander–Green meiosis-indicator HMM** over parental homologs $(m_{\text{mat}}, m_{\text{pat}}) \in \{0,1\}^2$, plus a small leakage probability $\epsilon_{\text{ped}} \sim 10^{-3}$ into the background panel $\calH_{-O}$ (protecting against mislabeled crosses, pollen contamination, or *de novo* mutations). Complexity drops from $O(L(K^2 N + N^2))$ to **$O(L)$**—a $10^3\text{--}10^4\times$ speedup—while phasing cleanly across centromeres and `DARK_SPAN` knots where read-backed linkage breaks.
* For **unphased parents + multiple offspring (F1/F2/BC/half-sibs):** Progeny allele co-transmission phases the unphased parents `P1:U`, `P2:U` chromosome-wide, which in turn splits the offspring colors.


2. **Exact Integration with Appendix B's Dual Decomposition:**
* Appendix B already decouples each individual's $O(L(K^2 N + N^2))$ diploid Viterbi chain (`Subproblem 1`) from a panel-independent phase graph over low-dimensional allele-pair variables $y_t \in A_t^2$ (`Subproblem 2`) via Lagrange multipliers $\lambda_t(g)$.


* Adding Mendelian trio transmission factors $\psi_{\text{Mendel}}(y_{P_1,t}, y_{P_2,t}, y_{O,t})$ drops directly into `Subproblem 2`—allowing **joint LD + long-read/Hi-C + pedigree phasing** for partially phased or low-coverage trios without modifying the $O(K^2 N + N^2)$ `MaxPlus1D` Viterbi kernel at all.




3. **Structural Variant & Hemizygosity Resolution:**
* Under strict disomy, `P1 = A/A`, `P2 = B/B`, `O = A/-` looks like a genotyping error; in `arrg`, pairing Mendelian transmission with read depth directly resolves $Z_{O,s}$ hemizygosity (deletion transmission) and tracks inversion karyotypes (`Std` vs. `Inv`) through progeny without needing long reads on every offspring.


4. **Cryptic / Distant Relatives via Appendix A's Lumpable CTMC:**
* Theorem A.1 in Appendix A holds for *arbitrary* positive copying weights $\pi_k > 0$ and asymmetric class switching matrices $\Omega_{a,b}$. Incorporating a continuous relatedness prior requires zero new algorithms: either (a) tilt $\pi_k$ upward for known/inferred relatives, or (b) assign close relatives to a dedicated **kinship copying class** in $\Omega$ with a smaller effective coalescent time $\tau_{\text{eff, rel}} \ll 4N_e$, letting `arrg-ls` copy long unbroken IBD1 tracts from cousins/half-sibs to phase across `DARK_SPAN` gaps.





### B. Recombination Rate Inference (`rmap` Source 5)

Pedigrees provide exact, $N_e$-free likelihood terms that slot cleanly into `rmap`'s hierarchical Gaussian prior over $\log \Delta M_{0,t}$:

1. **Exact 2-State Meiosis HMM on the Homology Axis:**
* For each parent $P$ with karyotype pair $(G_{P,1}, G_{P,2})$ and meiotic sex/class $s_P$, run a 2-state forward–backward pass over transmitted homolog $v_{j,t} \in \{0,1\}$ along the parent's macro-synteny intervals (`TIGHT` + `DARK_SPAN`) with Haldane transition probability:

$$\theta_{j,t} = \frac{1}{2}\!\left(1 - \exp\!\left(-2\,\eta_{s_P}\,\kappa(x_t; G_{P,1}, G_{P,2})\,\Delta M_{0,t}\right)\right).$$


* Emissions integrate directly over the immutable $\GL$s of parent and offspring (and parental phase posteriors), so $0.5\text{--}2\times$ skim-sequenced F2/RIL progeny contribute calibrated crossover likelihoods without hard-calling errors.
* **Direct `DARK_SPAN` map measurement:** Even with zero markers inside a megabase repeat knot, flank-to-flank switches in the meiosis HMM measure $\Delta M_{0}$ across the `DARK_SPAN` edge directly.


2. **Separating Crossovers from Non-Crossover Gene Conversion (NCO) Inside Inversions:**
* In dense Tier 1/2 trios, a naive 2-state meiosis HMM misclassifies short ($\sim 0.1\text{--}2\,\mathrm{kb}$) NCO gene-conversion tracts as paired double crossovers, artificially inflating $r_0$ and $\kappa_{\min}$. Adding a transient "conversion" state (short stay length $\ell_{\text{NCO}}$) separates true crossovers from NCOs—and directly estimates intra-inversion gene conversion rates in heterokaryotypic parents!


3. **Selfing / RIL Multi-Generation Transitions:**
* For $g$-generation selfed lines (F2, RILs), swap the single-meiosis transition matrix for the exact Haldane–Waddington finite-generation Markov transition over $\{AA, Aa, aa\}$, accurately accounting for map expansion without distorting single-meiosis $r_0$.


4. **IBD-Tract Bridge for Non-Trio Relatives:**
* For known multi-generation pedigrees or distant relatives ($k$ meioses separating $i$ and $j$), IBD-tract endpoint densities scale as $k \cdot r_0(x)\kappa(x)\eta$, smoothly bridging direct pedigrees (Source 5) and deep ARG exposure (Source 2).





### Critical Anti-Circularity & Leakage Safeguards

Pedigrees introduce two subtle failure modes that need explicit rules in `epoch` and `arrg-ls`:

* **Family-level LOO for the reliability gate & population priors:** Standard individual LOO ($\calH_{-i}$) still leaves $i$'s parents and siblings in the copying panel. While you *want* relatives in the panel when computing the best possible phased haplotype or genotype posterior, you must **exclude first- and second-degree relatives ($\calH_{-\text{fam}(i)}$)** when calibrating the population-level reliability gate $\Delta_{\text{gate}}(i)$ and when estimating population-scaled ARG/LD exposure in `rmap` Source 2—otherwise pedigree sharing double-counts Source 5 data inside Source 2 and masks panel mismatch.
* **Pedigree-error escape hatch:** Always keep a non-zero background copying leakage $\epsilon_{\text{ped}} > 0$ (and a per-edge pedigree likelihood ratio audit) so a single mislabeled plant accession flags a pedigree conflict rather than corrupting parental phasing or injecting false crossovers into `rmap`.

---

## Feasibility, Trade-Offs, and Cost/Gain Summary

| Extension Component | Implementation Path | Compute Cost | Primary Payoff |
| --- | --- | --- | --- |
| **Atomic + Rolled-up Tiered Colors** | Upstream `ggcat` atomic color IDs + SQLite/Parquet `color_set_id` rollup DAG | Near-zero graph overhead; $O(1)$ per unitig tier lookup | Clean multi-tier queries (`hap/indiv/pop/taxon`) with zero color-bitvector bloat. |
| **Ambiguous Colors + Phase Overlay** | `ind_i:U` / `ind_i:PS_k` in cDBG + epoch-versioned `color_phase_overlay.parquet` | Eliminates cDBG rebuilds during phasing epochs | Preserves soft phase posteriors; keeps $\calG_{\mathrm{dep}}$ graph hashes intact. |
| **Pedigree-Guided Phasing** | $2 \times 2$ meiosis HMM (+ $\epsilon_{\text{ped}}$ leakage) or Appendix B `Subproblem 2` Mendelian factors | **$10^3\text{--}10^4\times$ faster** than $N^2$ copying on trios | Chromosome-wide phasing across `DARK_SPAN` knots; resolves hemizygosity & karyotype transmission. |
| **Continuous Relatedness Priors** | Kinship-weighted $\pi_k$ or kinship copying class in Appendix A's CTMC | Zero added asymptotic cost (reuses $O(K^3 + KN)$ kernel) | Exploits cryptic relatives / IBD1 sharing in wild or germplasm cohorts. |
| **Pedigree `rmap` (Source 5)** | 2-state (+ NCO) meiosis HMM & Haldane–Waddington selfing transitions on $\GL$ | $O(L)$ per meiosis (milliseconds/chr) | Anchors absolute Morgan $r_0$, heterochiasmy $\eta$, `DARK_SPAN` $\Delta M_0$, and direct heterokaryotype $\kappa(x)$. |

Would you like to sketch out the exact mathematical formulation for **coupling Mendelian trio factors into Appendix B's dual decomposition** (so unphased trios, long reads, Hi-C, and LD all optimize in one unified objective), or the **NCO-aware meiosis HMM likelihood for `rmap` Source 5**?


Because `arrg-suite` decouples clean mathematical primitives—immutable $\GL$s, an $O(K^3 + KN)$ lumpable CTMC engine, a split-only homology axis with PAF crosswalks, submodular CELF selection, and EIG scoring—a surprising number of high-value bioinformatics tools fall out as thin wrappers or alternate parameterizations of machinery you are already building.

---

## 1. Emergent Capabilities from `arrg-ls` (CTMC Kernel & Reliability Gate)

* **Structure-Aware Local Ancestry Inference (LAI) & Introgression Painting:** `LumpableForwardBackward` already partitions the reference panel into $K$ classes with arbitrary asymmetric switching rates $\Omega_{a,b}$ and emits class-level transition expectations $\Xi^{\mathrm{jump}}(a,b)$. Defining the $K$ classes as `(ancestry_population, karyotype)` turns `arrg-ls` into a native, low-coverage $\GL$-aware LAI engine (comparable to `Ancestry_HMM` or `RFMix`, except it handles inversions and PAVs instead of hallucinating switches at structural breakpoints). Better yet, $\Xi^{\mathrm{jump}}(a,b)$ directly feeds `rmap` Source 3 (admixture ancestry switches) with zero separate LAI pipeline.


* **Spatial Anomaly Scanning via Block-Wise $\Delta_{\text{gate}}(i, \beta)$:** Currently, the reliability gate collapses `loo_ll` into a single individual-level scalar $\Delta_{\text{gate}}(i)$. Emitting the *spatial profile* of `loo_ll` per colinear block $\beta$ gives you a free multi-purpose detector:


* Sharp localized dips in an otherwise high-$\alpha_i$ genome pinpoint **introgression tracts from an unsampled species or wild relative** (ghost introgression) and **somatic/assembly chimeras**.
* Whole-chromosome dips flag sample swaps, mislabeled taxa, or high contamination before they enter `epoch`.


* **Native Runs of Homozygosity (ROH) & Autozygosity Calling:** In diploid `arrg-ls`, the diagonal $k_1 = k_2$ of the $N \times N$ copying matrix corresponds to copying both homologs from the same panel haplotype. Adding a single lightweight "autozygous / IBD-to-self" emission state (or explicitly scoring $k_1 = k_2$ vs. $k_1 \neq k_2$) outputs calibrated, low-coverage ROH tracts and inbreeding coefficients $F_{\text{ROH}}$ directly from $\GL$s, which can also inform `rmap`'s inbreeding modifier $\eta$.


* **Ploidy, Aneuploidy & Segmental Dosage Diagnostics:** Combining per-block depth normalization with `graphmark`'s Beta-Binomial allelic balance ($g/p_i$) across `cbc` blocks trivially computes a chromosome-level likelihood ratio over candidate ploidies $p \in \{1, 2, 3, 4\}$. This catches triploids, aneuploid chromosomes, and large somatic deletions/duplications automatically—preventing silent genotyping distortion when an unexpected polyploid lands in a diploid cohort.



---

## 2. Emergent Capabilities from `graphmark`, Residual Streams & `cbc`

* **Organellar (Plastid / Mitochondrial) & Symbiont "Bycatch" Sidecar:** Incoming libraries already stream past the frozen MPHF dictionary and dump high-support non-catalog $k$-mers into a residual stream. In plant WGS and herbarium data, a huge fraction of those high-copy residual $k$-mers are plastid, mitochondrial, or microbial DNA—which would otherwise inflate novelty mass $\nu_i$ and trigger false slow-lane builds. Pre-seeding a small, tagged **organellar + common-contaminant mini-index** inside the frozen dictionary solves two problems at once:


* It scrubs organellar noise out of nuclear $\nu_i$ cleanly.
* It emits **free maternal/organellar haplotypes, organelle-to-nuclear copy ratios, and cytonuclear discordance flags** (comparing the plastid haplotype against the nuclear ARG and recorded maternal pedigree edges).


* **Universal Multi-Assembly Annotation Liftover (`arrg liftover`):** Because `cbc` already persists a standard 12-column PAF crosswalk mapping every `stable_uid` to every Tier 1 assembly (plus the Linear Consensus Path), projecting any BED/GFF3/BigWig feature—gene models, methylation tracks, ATAC-seq peaks, QTL intervals, or genetic maps—between any pair of assemblies or onto the shared homology axis is a small deterministic script. It naturally handles inverted coordinates (`strand = '-'`), copy-number splits, and PAV-absent genes without re-running whole-genome alignments.


* **Sub-Second Karyotype & Germplasm Barcoding (Real-Time / Ultra-Skim ID):** The frozen MPHF dictionary plus `graphmark`'s decorrelated signature-block model already supports ultra-low-coverage streaming. Running it in a "triage" mode on $0.01\text{--}0.05\times$ skim reads (or live Nanopore adaptive-sampling chunks) delivers instant probabilistic identification of **cultivar/clonal identity, inversion karyotype, population assignment, and organellar lineage** in seconds on a laptop.



---

## 3. Emergent Capabilities from Coupled ARGs, Pedigrees & Dated Tips

* **Molecular Tip-Dating & Provenance Auditing of Herbarium Specimens:** In `arrg`, a dated specimen ($a_u > 0$) constrains coalescence and rearrangement event ages. Inverting that exact same likelihood—holding the cohort ARG fixed and profiling over $a_u$ (optionally combined with the library's deamination profile $E_l$)—gives a **posterior date estimate for undated herbarium sheets** and flags misdated or mislabeled museum specimens whose evolutionary branch length contradicts their collection tag.


* **Structural-Variant Selection & Supergene / Sex-Chromosome Stratum Discovery:** Because rearrangements $\calE$ are placed directly on branches of $\calT$ with posterior ages $t_E$ alongside $\kappa(x)$ and $Z_{i,s}$, several high-impact evolutionary tests become post-processing queries over the Parquet tables:


* **Balancing selection vs. selective sweeps on inversions:** Compare posterior inversion age $t_{\text{inv}}$ against frequency and internal diversity (old intermediate-frequency inversions with suppressed $\kappa$ = supergene / balancing selection; young high-frequency inversions = sweep).
* **Sex-chromosome / mating-type locus discovery:** If `individuals` includes a sex or mating-type column, querying blocks with sex-biased $Z_{i,s}$, sex-specific depth ($C_{i,s}$), and heterokaryotypic $\kappa(x) \to 0$ automatically delineates pseudoautosomal boundaries and **evolutionary strata** (stepped $t_{\text{inv}}$ ages along the chromosome).
* **Deleterious / TE load inside recombination deserts:** Pairing outgroup polarization (Extension 5) with `DARK_SPAN` lengths ($L_{\text{dark}}$) lets you directly track derived-allele and TE accumulation inside non-recombining inversion clades relative to colinear clades.


* **Transmission Ratio Distortion (TRD) & Meiotic Drive Detection:** If you implement the 2-state pedigree meiosis HMM for `rmap` Source 5, testing whether parental homolog transmission deviates from $50:50$ across progeny costs a single summary sum over the HMM posteriors. Paired with annotated `centromere_sat` knots and polymorphic inversions, this immediately detects **meiotic drive elements and structural hybrid incompatibilities**.
* **Unified Pangenome GWAS / ARG-WAS Export:** Because `arrg-suite` maintains calibrated dosages (`DS`), $P(Z_{i,s}=1)$, $C_{i,s}$, karyotype states $G_i$, and local tree sequences $\calT_\beta$, exporting a single harmonized matrix (or genealogical relatedness matrix $K_{\text{ARG}}$) lets users run GWAS/QTL mapping across SNPs, PAVs, inversions, and **local ARG clades** simultaneously—recovering phenotypic variance hidden from standard single-reference SNP GWAS.



---

## 4. Emergent Capabilities from CELF Optimization & EIG Design

* **Automated Diagnostic Assay / Amplicon / Bait-Set Designer:** `graphmark` already implements two-stage submodular CELF selection maximizing informativeness $I(k)$ minus pairwise redundancy $R(k_a, k_b)$ within budget $M_{\max}$ (Algorithm 1). Exposing the objective function as a pluggable scoring profile turns the exact same optimizer into a **custom wet-lab assay designer**: swap $I(k)$ to maximize discrimination of target inversion breakpoints, cultivar fingerprints, or PAV presence/absence under primer/probe GC and melting-temperature filters (`Stage 1` pruning) to output minimal KASP, amplicon-seq, or hybrid-capture panels.


* **Optimal Cross Design & Herbarium Sampling via EIG:** Section 4.3's Expected Information Gain per dollar $U(i, a)$ currently scores `(accession, sequencing_assay)` pairs. The exact same entropy-reduction equation extends naturally to two other experimental decisions:


* **Which cross $(i \times j)$ to make next:** Score candidate parental pairs by expected reduction in posterior uncertainty of `rmap`'s $\kappa(x)$ or unresolved breakpoint adjacencies (automatically prioritizing heterokaryotypic crosses that segregate across poorly anchored blocks).
* **Which museum specimen to destructively sample next:** Given a catalog of unsequenced herbarium sheets with known dates $a_u$ and geographic locations, compute which specimen maximizes entropy reduction on rearrangement origin times $t_E$ before ever touching irreplaceable tissue.



---

## Quick Effort-vs.-Leverage Summary

| Capability | Reused Core Primitive | Marginal Engineering Effort | High-Impact Payoff |
| --- | --- | --- | --- |
| **Structure-Aware LAI** | `arrg-ls` lumpable CTMC + $\Xi^{\mathrm{jump}}$ | Very Low | Native introgression painting + feeds `rmap` Source 3. |
| **Block-Wise $\Delta_{\text{gate}}$ Scan** | `arrg-ls` `loo_ll` vector | Trivial | Free ghost-introgression, chimera, and sample-QC detector. |
| **Organellar / Contaminant Sidecar** | Frozen MPHF + residual $k$-mer stream | Low | Cleans $\nu_i$ + free plastid/mito haplotypes & cytonuclear checks. |
| **Universal `arrg liftover**` | `cbc` 12-column PAF crosswalk | Low | Painless BED/GFF3/QTL translation across all assemblies. |
| **Assay / Probe Designer** | `graphmark` CELF (Alg. 1) | Very Low | Turns internal signature selector into a wet-lab design tool. |
| **Ploidy / Aneuploidy / ROH** | `graphmark` $\GL$ + `arrg-ls` diagonal | Low | Protects cohort inference from cryptic polyploids & inbreeding. |
| **Herbarium Tip-Dating / Audit** | `arrg` dated-tip likelihood + $E_l$ | Low–Medium | Dates undated specimens; catches mislabeled museum vouchers. |
| **SV Selection / Sex Strata / TRD** | `rearrangements` + `rmap` + meiosis HMM | Low (post-hoc) | Turns ARRG output directly into publishable evolutionary scans. |
| **Unified GWAS / ARG-WAS Export** | `DS`, $Z$, $C$, $G$, `tskit` clades | Low | Bridges pangenome ARRG directly to trait/breeding applications. |

Which of these feel like they belong in the **core architecture** (because they shape table schemas early, like the organellar sidecar or block-wise $\Delta_{\text{gate}}$ outputs) versus **downstream plugin modules** you'd want to keep strictly decoupled from the core inference loop?


