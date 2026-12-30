# ARRG-Suite Reference Manual

*Coupled Inference of Sequence Ancestry and Genome Architecture — From Raw SRA Streams to Reconciled Graphs — v0.2.0*

**Author:** Christopher J. Grassa *(Corresponding Author: Semivara LLC, St. Augustine, FL, USA; `c.j.grassa@gmail.com`)*  
**License:** Free for non-commercial use with attribution; commercial licensing via Semivara LLC (see `LICENSE` and `THIRD_PARTY_NOTICES.md`).  
**AI Assistance Disclosure:** Antigravity (Google DeepMind) assisted with software implementation and documentation drafting under the author's direction; the author retains sole responsibility for all content.

## Table of Contents

- **Part I — Foundations, Dataflow & Deployment**
- [1 Two Coupled Clocks: Sequence Ancestry and Genome Architecture](#sec-intro)
- [2 From Raw Reads to Reconciled Graphs: Data and Prior Flow](#sec-dataflow)
  - [2.1 Assay Tiers and Forward Evidence Routing](#sec-dataflow-tiers)
  - [2.2 Bidirectional Prior Flow and Anti-Circularity Safeguards](#sec-dataflow-anticirc)
- [3 Installation, Quickstart & Server Deployment](#sec-install)
  - [3.1 Prerequisites and Toolchains](#sec-install-prereq)
  - [3.2 Building from Source (macOS & Linux)](#sec-install-build)
  - [3.3 End-to-End Quickstart Workflow](#sec-install-quick)
- [4 Input Formats & Cohort Manifests](#sec-inputs)
  - [4.1 Cohort Metadata, Pedigree, and Relatedness TSVs](#sec-inputs-meta)
  - [4.2 Sequencing, Archive, Database & Auxiliary Formats](#sec-inputs-seq)
- [5 Workspace Internals & Bioinformatics Exports](#sec-outputs)
  - [5.1 Workspace Layout, SQLite Registry, and Parquet Tables](#sec-outputs-internal)
  - [5.2 Automatic Flat Files and On-Demand Bulk Exports](#sec-outputs-flat)
- **Part II — Zero-Disk Acquisition & Decontamination**
- [6 Streaming Acquisition, Trimming & Taxonomic Screening (arrg-prep)](#sec-prep)
  - [6.1 One Pass from Remote Archive to Clean Evidence](#sec-prep-intro)
  - [6.2 Breaking the 20x Disk-I/O Amplification Cycle](#sec-prep-why)
  - [6.3 Remote Metadata, Trimming Kernels & Native Kraken 2 Math](#sec-prep-alg)
  - [6.4 Standalone & Integrated Command Usage](#sec-prep-usage)
  - [6.5 Relation to Existing Preprocessors & Novel Extensions](#sec-prep-comp)
- **Part III — Storage, Indexing, Graph Building & Polarization**
- [7 Persistent Storage, Embedded tskit & Exporters (arrg-store)](#sec-store)
  - [7.1 One Ledger for Evidence, Trees, and Provenance](#sec-store-intro)
  - [7.2 Why Hybrid Storage Outperforms Flat-File Relays](#sec-store-why)
  - [7.3 Deterministic Schema & Integrity Invariants](#sec-store-alg)
  - [7.4 Usage](#sec-store-usage)
  - [7.5 Relation to Existing Stores & Novel Extensions](#sec-store-comp)
- [8 K-mer Primitives, Pilot-Table MPHF & Streaming Calibration (arrg-kmer)](#sec-kmer)
  - [8.1 Compact Dictionaries Built for Single-Pass Scanning](#sec-kmer-intro)
  - [8.2 Why Frozen Static Indexing Unlocks Biobank Scale](#sec-kmer-why)
  - [8.3 Rolling Hashes, MPHF Slots, Streaming & Damage Equations](#sec-kmer-alg)
  - [8.4 Usage (Including Pipes, Zstd & Organellar Sidecars)](#sec-kmer-usage)
  - [8.5 Relation to Existing K-mer Engines & Novel Extensions](#sec-kmer-comp)
- [9 Knots, Colinear Blocks & the Split-Only Homology Axis (arrg-cbc)](#sec-cbc)
  - [9.1 Taming Repeat Tangles Without Reference Collapse](#sec-cbc-intro)
  - [9.2 Why Explicit Knot Quarantine Beats Aggressive Pruning](#sec-cbc-why)
  - [9.3 Snarl Contraction, SFS-Safe QC & Dynamic-Programming Segmentation](#sec-cbc-alg)
  - [9.4 Usage](#sec-cbc-usage)
  - [9.5 Relation to Pangenome Graph Builders & Novel Extensions](#sec-cbc-comp)
- [10 Reference-Free Marker Discovery, CELF Signatures & Dual GLs (arrg-graphmark)](#sec-graphmark)
  - [10.1 Turning Graph Bubbles into Calibrated Likelihoods](#sec-gm-intro)
  - [10.2 Why Non-Redundant Signatures Matter Across Assay Tiers](#sec-gm-why)
  - [10.3 Lazy k-Escalation, Submodular CELF & Evidence-Only GL Models](#sec-gm-alg)
  - [10.4 Usage](#sec-gm-usage)
  - [10.5 Relation to Reference-Free Genotypers & Novel Extensions](#sec-gm-comp)
- [11 Multi-Outgroup Ancestral Polarization (arrg-polarize)](#sec-polarize)
  - [11.1 Orienting Alleles and Rearrangements in Evolutionary Time](#sec-pol-intro)
  - [11.2 Why Multiple Outgroups Prevent Polarization Bias](#sec-pol-why)
  - [11.3 HKY85 Pruning, EM Empirical Bayes SFS & SV Polarity](#sec-pol-alg)
  - [11.4 Usage](#sec-pol-usage)
  - [11.5 Relation to est-sfs / est-sfs-go & Novel Extensions](#sec-pol-comp)
- **Part IV — Copying, Genealogy, Reconciliation & Recombination Maps**
- [12 Structure-Aware Copying, Pedigrees & Diploid Phasing (arrg-ls)](#sec-ls)
  - [12.1 Li-Stephens Copying That Respects Karyotypes](#sec-ls-intro)
  - [12.2 Why Karyotype Awareness Eliminates False Switches](#sec-ls-why)
  - [12.3 Lumpable CTMC Kernels, Family-LOO Gates & Dual Decomposition](#sec-ls-alg)
  - [12.4 Usage](#sec-ls-usage)
  - [12.5 Relation to Copying/Phasing Engines & Novel Extensions](#sec-ls-comp)
- [13 Local Genealogies & Cross-Block Tree Stitching (arrg-tree)](#sec-tree)
  - [13.1 Ancestral Trees Over Present-Only Leaf Sets](#sec-tree-intro)
  - [13.2 Why Stitching Beats Naive Reference-Projected ARGs](#sec-tree-why)
  - [13.3 Soft-GL Painting, Heterochronous Dating & Breakpoint MCMC](#sec-tree-alg)
  - [13.4 Usage](#sec-tree-usage)
  - [13.5 Relation to tsinfer, tsdate & SINGER](#sec-tree-comp)
- [14 Structural Reconciliation, Coordinate Liftover & Experimental Design (arrg-reconcile)](#sec-reconcile)
  - [14.1 Placing Rearrangements Onto Evolutionary Branches](#sec-rec-intro)
  - [14.2 From Posterior Uncertainty to Next-Dollar Sequencing Decisions](#sec-rec-why)
  - [14.3 Dollo/Birth-Death Pruning, DeCoSTAR DP & EIG/USD Ranking](#sec-rec-alg)
  - [14.4 Usage](#sec-rec-usage)
  - [14.5 Relation to DeCoSTAR & Structural Callers](#sec-rec-comp)
- [15 Five-Source Recombination Maps & Identifiability (arrg-rmap)](#sec-rmap)
  - [15.1 Separating Baseline Crossover Rates from Structural Suppression](#sec-rmap-intro)
  - [15.2 Why Identifiability Must Be Tracked Explicitly](#sec-rmap-why)
  - [15.3 Composite Rate Model, NCO Meiosis HMM & Schur Complements](#sec-rmap-alg)
  - [15.4 Usage](#sec-rmap-usage)
  - [15.5 Relation to pyrho, LDhat & Recombination Estimators](#sec-rmap-comp)
- **Part V — Orchestration, Interfaces & Mathematical Appendices**
- [16 Incremental Epoch Updates & Coordinate Ascent (arrg-epoch)](#sec-epoch)
  - [16.1 Growing Cohorts Without Rebuilding the World](#sec-epoch-intro)
  - [16.2 Fast-Lane Throughput With Auditable Slow-Lane Rebuilds](#sec-epoch-why)
  - [16.3 SHA-256 DAG Invalidation, KDE Admission & Split-Only AxisLedger](#sec-epoch-alg)
  - [16.4 Usage](#sec-epoch-usage)
  - [16.5 Relation to Workflow Engines & Novel Extensions](#sec-epoch-comp)
- [17 Command-Line Interface, Python SDK & Simulation Benchmarks (arrg-cli, arrg_py, sim-bench)](#sec-cli-py-sim)
  - [17.1 Three Doors Into the Same Engine](#sec-cli-intro)
  - [17.2 Reproducible Pipelines, Interactive Inspection & Ground-Truth Audits](#sec-cli-why)
  - [17.3 Python SDK & sim-bench Usage](#sec-cli-usage)
  - [17.4 Relation to Existing Population-Genomics SDKs](#sec-cli-comp)
- [Appendix A: Arrangement-Class Lumpable CTMC & Cancellation-Free Forward--Backward](#app-lumpable-ctmc)
- [Appendix B: Masked 1D Max-Plus Proof, Checkpointed Diploid Viterbi & Dual Decomposition](#app-diploid-viterbi)
- [Appendix C: Multi-Outgroup HKY85 Polarization, CELF Optimization & Dual GL Equations](#app-polarize-gl)
- [Appendix D: Recombination Likelihoods, NCO Meiosis HMM & Full Epoch Update Algorithm](#app-rmap-epoch)
- [Appendix E: Native Kraken 2 .k2d Binary Layout & Parallel HTTP Range Streaming](#app-k2d-http)
- [Bibliography](#sec-bibliography)

---

---

<a id="part-foundations"></a>
# Part I — Foundations, Dataflow & Deployment

<a id="sec-intro"></a>
## 1 Two Coupled Clocks: Sequence Ancestry and Genome Architecture

Reconstructing the evolutionary history of a population requires tracking two distinct but tightly coupled layers of genome evolution. The first layer is **sequence ancestry**---the branching pattern of coalescence, meiotic recombination, non-crossover gene conversion, and nucleotide point mutation described by coalescent theory and Ancestral Recombination Graphs (ARGs) [[Hudson, 1990](#ref-hudson1990), [Griffiths and Marjoram, 1997](#ref-griffiths1997)]. The second layer is **genome architecture**---the gain, loss, duplication, inversion, and translocation of entire genomic segments over time. In structurally dynamic organisms such as flowering plants, where transposable element (TE) turnover, whole-genome duplication (WGD) paralogs, megabase paracentric inversions, and presence/absence variation (PAV) are pervasive, treating sequence ancestry as independent of structural arrangement introduces systematic errors.

Conventional ARG inference engines such as `Relate` [[Speidel et al., 2019](#ref-speidel2019)], `tsinfer`/`tsdate` [[Kelleher et al., 2019](#ref-kelleher2019), [Wohns et al., 2022](#ref-wohns2022)], `SINGER` [[Deng et al., 2025](#ref-deng2025)], and `ARGweaver` [[Rasmussen et al., 2014](#ref-rasmussen2014)] inherit a fixed linear coordinate system from a single reference genome. On a single reference, an inversion forces reads from inverted haplotypes to produce split or clipped alignments at breakpoints; an insertion absent from the reference disappears entirely or turns into unplaced contigs; and a hemizygous deletion mimics missing data rather than a missing leaf in the local genealogy. Conversely, pangenome graph builders such as `PGGB` [[Garrison et al., 2024](#ref-garrison2024)], `Minigraph-Cactus` [[Hickey et al., 2024](#ref-hickey2024)], `GGCAT` [[Cracco and Tomescu, 2023](#ref-cracco2023)], and `Bifrost` [[Holley and Melsted, 2020](#ref-holley2020)] represent structural polymorphism natively, yet raw de Bruijn unitigs and graph bubbles lack coalescent branch lengths, calibrated low-coverage genotype likelihoods, or recombination-rate estimation.

> **Foundational Concepts in arrg-suite**
>
> - **ARG vs. ARRG**: An Ancestral Recombination Graph (ARG) records local genealogical trees along a fixed linear coordinate axis. An Ancestral Recombination and Rearrangement Graph (ARRG), written $\mathcal{A} = (\mathcal{T}, C, Z, G, \mathcal{E}, r)$, couples a sequence tree sequence $\mathcal{T}$ with integer segment copy numbers $C_{i,s}$, binary presence/absence states $Z_{i,s}$, oriented karyotypes $G_i$, branch-placed rearrangement events $\mathcal{E}$, and a structure-conditioned recombination map $r$.
> - **Split-Only Homology Axis**: Rather than pinning coordinates to one reference genome, `arrg-suite` assigns each homologous colinear block a content-derived `stable_uid` and a non-overlapping half-open interval $[\mathrm{tskit\_left}, \mathrm{tskit\_right})$ on a shared synthetic homology axis. Across releases (epochs), existing blocks may be subdivided in place or logically grouped, and novel sequence is appended at the right tail---guaranteeing that existing tree coordinates never shift.
> - **Individual (i) vs. Sample (u) vs. Library (l)**: A biological *individual* $i$ is a distinct organism with ploidy $p_i$, karyotype $G_i$, and true genotype $g_{i,m}$. A technical *sample* $u$ is a physical tissue extraction (carrying a collection age $a_u \ge 0$ for historic/herbarium specimens). A sequencing *library* $l \in \Lambda_i$ is one sequencing preparation with its own assay tier, depth $\mu_l$, error rate $e_l$, overdispersion $\phi_l$, contamination $c_l$, and post-mortem damage matrix $E_l$.
> - **Evidence-Only GL vs. Prior-Conditioned GP**: Genotype log-likelihoods ($\mathrm{GL}$), denoted $\ell_i(g) = \log P(D_i \mid g)$, summarize strictly the sequencing evidence without any population or ARG prior. Genotype posteriors ($\mathrm{GP}$), $P(g \mid D_i, \pi) \propto \exp(\ell_i(g))\pi(g)$, multiply $\mathrm{GL}$ by a swappable prior $\pi$ (flat, population, or ARRG-derived). Hard genotype calls (`GT`) are never fed back into inference.

The central organizing thesis of `arrg-suite` is therefore architectural: **sequence ancestry and genome architecture are modeled as two distinct, coupled stochastic processes joined through persistent homologous segment identities**. Layer 1 stores local genealogies in C99 `tskit` [[Kelleher et al., 2018](#ref-kelleher2018), [Wong et al., 2024](#ref-wong2024)] along the split-only homology axis, where absent segments ($Z_{i,s} = 0$) leave sample nodes cleanly isolated rather than fabricated. Layer 2 records oriented segment states, breakpoint-resolved `head`/`tail` adjacencies (including macro-syntenic `DARK_SPAN` bridges across diverged TE islands), branch-placed rearrangements bounded in age by dated herbarium tips, and structure-conditioned recombination maps $r(x, G_i, G_j) = r_0(x)\,\kappa(x; G_i, G_j)\,\eta$ in five ZSTD-compressed Apache Parquet tables.

<a id="tab:notation"></a>
**Table:** Master mathematical notation used consistently throughout all chapters and appendices.

| Symbol | Domain / Type | Definition |
| --- | --- | --- |
| $i, u, l$ | Indices | Biological individual $i$, technical sample $u$ (age $a_u$), library $l \in \Lambda_i$ |
| $p_i$ | $\mathbb{Z}_{\ge 1}$ | Nuclear ploidy of individual $i$ (supports haploid, diploid, and polyploids) |
| $\mathcal{A}$ | Tuple | Evolutionary ARRG $(\mathcal{T}, C, Z, G, \mathcal{E}, r)$ |
| $C_{i,s}, Z_{i,s}, o_{i,s}$ | Structural state | Copy number $C_{i,s} \in \mathbb{Z}_{\ge 0}$, presence $Z_{i,s} = \mathbb{I}[C_{i,s}>0]$, orientation $\{+1,-1,0\}$ |
| $G_i$ | Karyotype | Ordered sequence of oriented homologous segments $((s_1, o_1), \dots, (s_n, o_n))$ |
| $\ell_{i,l}(g), \ell_i(g)$ | $\mathbb{R}_{\le 0}$ | Prior-free evidence-only genotype log-likelihoods; $\ell_i(g) = \sum_{l \in \Lambda_i} \ell_{i,l}(g)$ |
| $\pi_i^{\mathrm{ARRG}}(g_{i,m})$ | Simplex | Emission-exclusive prior $P(g_{i,m} \mid D_{i,\setminus m}, \mathcal{H}_{-\mathrm{fam}(i)}, \mathcal{A}_{-i})$ |
| $\mathcal{H}_{-\mathrm{fam}(i)}$ | Panel subset | Leave-family-out haplotype panel excluding $i$ and 1st/2nd-degree relatives |
| $\Delta_{\mathrm{gate}}(i), \alpha_i$ | $\mathbb{R}, [0,1]$ | Standardized predictive LOO fit statistic and sigmoid reliability gate weight |
| $K_t, \Omega_t, W_t$ | CTMC lump | Number of local arrangement classes, $K_t \times K_t$ class switching rates, class weights |
| $r_0(x), \kappa(x), \eta$ | $\mathbb{R}_{\ge 0}$ | Baseline homokaryotypic rate, structural suppression modifier $[0,1]$, biological scaling |
| $\Delta M_{0,t}$ | Morgans | Baseline genetic-distance increment attached to segment or adjacency interval $\Delta_t$ |
| $\nu_l, \tau_\nu$ | $[0,1]$ | Nuclear non-catalog novelty mass of library $l$ and KDE upper-tail slow-lane cutoff |
| $\mathcal{G}_{\mathrm{dep}}$ | SHA-256 DAG | Content-addressed dependency graph driving incremental fast/slow-lane epoch updates |

<a id="sec-dataflow"></a>
## 2 From Raw Reads to Reconciled Graphs: Data and Prior Flow

A core design requirement of `arrg-suite` is that heterogeneous sequencing assays must contribute calibrated statistical evidence at their natural resolution without forcing low-coverage or damaged libraries into whole-genome assembly, and without letting inferred genealogical or structural priors silently corrupt the underlying observations. Data and priors therefore travel along two strictly separated pathways across five assay tiers.

<a id="sec-dataflow-tiers"></a>
### 2.1 Assay Tiers and Forward Evidence Routing

- **Tier 1 (Phased Assemblies,** `haplotype_assembly` **):** High-contiguity haploid or phased diploid assemblies enter the compacted colored de Bruijn graph (cDBG) with atomic haplotype colors (`ind:H1`, `ind:H2`) or locally phased block colors (`ind:PS_k:A`). They witness long-range synteny, breakpoint junctions, and repeat knots.
- **Tier 2 (Modern WGS,** `modern_wgs` **):** Medium-to-high-coverage short or long reads enter the cDBG as explicitly ambiguous unphased colors (`ind:U`) and contribute to within-library bubble discovery without premature haplotype splitting; long-read or Hi-C molecule linkage is retained separately for dual-decomposition phasing.
- **Tier 3 (Damaged Historic & Herbarium DNA,** `historic_wgs` **):** Ancient or museum herbarium libraries bypass cDBG construction completely so post-mortem cytosine deamination ($5'\,\mathrm{C}\!\to\!\mathrm{T}$ and $3'\,\mathrm{G}\!\to\!\mathrm{A}$) never pollutes graph topology. Reads stream in $O(N_{\mathrm{reads}})$ against the frozen minimal perfect hash function (MPHF) dictionary, scrubbing plastid/contaminant bycatch via the organellar sidecar and evaluating fragment-decorrelated signature-block likelihoods under a calibrated damage matrix $E_l$.
- **Tier 4 (Targeted Capture / RADseq / Amplicon,** `targeted` **):** Reduced-representation reads stream against the frozen MPHF dictionary using Beta-Binomial overdispersion $\phi_l$ or signature-block detection models.
- **Tier 5 (External Reference-Aligned VCF/gVCF,** `reference_vcf` **):** Legacy cohorts aligned to a reference genome stream through `arrg-graphmark`'s coordinate lifter using `crosswalk.paf.gz` and a callable-site BED mask. Missing sites, non-reference insertions (`SEG_ins`), and structural junctions receive strictly flat likelihoods ($\ell = 0.0$), and Tier 5 libraries are barred from triggering slow-lane graph edits.

<a id="sec-dataflow-anticirc"></a>
### 2.2 Bidirectional Prior Flow and Anti-Circularity Safeguards

Closing the loop between haplotype copying, genealogy inference, and structural reconstruction allows low-coverage Tier 3 herbarium specimens and reference-aligned Tier 5 cohorts to inherit imputed inversion karyotypes ($G_i$), segment presence ($Z_{i,s}$), and long-range phase from the Tier 1/2 pangenome panel. However, naive iterative feedback creates confirmation bias: an erroneous structural call or wrong haplotype split can reinforce itself on the next pass. `arrg-suite` prevents circular reinforcement through four interlocking mechanisms:

1. **Immutable Evidence Store:** Library-level evidence is summed into block-sorted `genotypes_gl.parquet`, which forbids prior-weighted columns or hard `GT` calls (enforced deterministically by `arrg validate`).
2. **Emission-Exclusive Priors:** In `arrg-ls`, the forward--backward pass returns $\pi_i^{\mathrm{ARRG}}(g_{i,m}) = P(g_{i,m} \mid D_{i,\setminus m}, \mathcal{H}_{-\mathrm{fam}(i)}, \mathcal{A}_{-i})$, conditioning on all flanking markers of individual $i$ except marker $m$ itself, so multiplying $\exp(\ell_i(g_{i,m}))$ by $\pi_i^{\mathrm{ARRG}}$ never double-counts marker $m$.
3. **Family-Excluded LOO Panels:** When calibrating the reliability gate $\Delta_{\mathrm{gate}}(i)$ and ARG recombination exposure in `arrg-rmap`, both individual $i$ and its first- and second-degree relatives or clonal ramets ($\phi \ge 0.088$) are excluded from $\mathcal{H}_{-\mathrm{fam}(i)}$, preventing close kin from masking panel mismatch or double-counting pedigree evidence.
4. **Smooth Reliability Gating:** Cross-fitted predictive fit $\Delta_{\mathrm{gate}}(i)$ maps to a sigmoid shrinkage weight $\alpha_i \in [0,1]$, mixing $\tilde{\pi}_i = \alpha_i \pi_i^{\mathrm{ARRG}} + (1 - \alpha_i)\pi_{\mathrm{flat}}$ so divergent, admixed, or contaminated libraries automatically fall back to flat priors. Block-wise $\Delta_{\mathrm{gate}}(i, \beta)$ further flags localized ghost introgression or chimeras.

<a id="fig:dataflow-priors"></a>
![Data and Prior Flow Diagram](figures/dataflow_priors.svg)

*Figure:* End-to-end architecture of data and prior flow across `arrg-suite`. **Cluster 1 (Inputs):** Remote SRA/ENA accessions, sequencing assays Tiers 1--5 (including Zstd FASTQ and BAM/SAM), pedigree/relatedness tables, GFF3 annotations, F2 genetic maps, and $1 \dots M$ outgroup FASTAs enter along distinct pathways. **Cluster 2 (Zero-Temp-Disk Front End, arrg-prep):** ENA/NCBI SDL metadata selects platform- and chemistry-aware presets (2-color poly-G, ancient damage preservation, PacBio HiFi/ONT chimera splitting); bounded Rayon workers trim and classify reads against read-only memory-mapped Kraken 2 `.k2d` databases, writing `.kreport.tsv`, `.qc.json`, and optional clade `.fq.zst` partitions while propagating `contam_rate` to `registry.sqlite` and passing clean endogenous reads straight in-memory to `arrg-kmer`. **Cluster 3 (Discovery & Evidence Scoring):** `arrg-kmer` builds the cDBG or streams Tier 2--4 reads against the frozen static MPHF dictionary (scrubbing plastid/microbial reads via the organellar sidecar), `arrg-cbc` contracts repeat knots and segments colinear blocks, `arrg-graphmark` scores prior-free genotype likelihoods ($\mathrm{GL}$) and ingests callable Tier 5 VCF/gVCF records, and `arrg-polarize` infers ancestral sequence and structural polarity across $1 \dots M$ outgroups. **Cluster 4 (Storage Separation):** Solid navy arrows feed strictly immutable evidence into `registry.sqlite` and `genotypes_gl.parquet`, separated from swappable posterior/phase overlays and the ARRG state bundle (`ancestry.trees` plus 5 structural Parquet tables). **Cluster 5 (Coupled Inference & Gates):** Dashed teal arrows trace bidirectional emission-exclusive priors, soft phase overlays (`color_phase_overlay.parquet`), local trees, structural states, and structure-conditioned recombination rates $r_0(x)\kappa(x)\eta$ mediated by the family-LOO and reliability gates ($\alpha_i$). Dotted amber arrows trace the SHA-256 content-addressed dependency DAG $\mathcal{G}_{\mathrm{dep}}$. **Cluster 6 (Outputs):** Every committed epoch emits lightweight flat files automatically and supports on-demand bulk exports and Bayesian EIG experimental design.

<details>
<summary>Graphviz DOT Source (dataflow_priors.dot)</summary>

```dot
digraph arrg_dataflow_priors {
  graph [
    rankdir=LR,
    splines=true,
    nodesep=0.33,
    ranksep=0.52,
    pad="0.25",
    bgcolor="white",
    fontname="Helvetica",
    fontsize=11,
    compound=true
  ];
  node [
    fontname="Helvetica",
    fontsize=10,
    shape=box,
    style="rounded,filled",
    color="#2C3E50",
    fillcolor="#F8FAFC",
    margin="0.13,0.08"
  ];
  edge [
    fontname="Helvetica",
    fontsize=8.2,
    color="#1B4F72"
  ];

  subgraph cluster_inputs {
    label="1. Multi-Tier Sequencing & Auxiliary Inputs";
    style="rounded,filled";
    color="#CBD5E1";
    fillcolor="#F8FAFC";
    fontsize=11;

    sra_remote [label="Remote SRA / ENA Runs\n(SRR / ERR / DRR via HTTPS Range\nor fasterq-dump --stdout fallback)", fillcolor="#E8F8F5", color="#0E6251"];
    t1 [label="Tier 1: Phased Assemblies\n(PanSN FASTA/GFA) + --repeat-fasta\n+ Organellar / Contaminant Sidecars", fillcolor="#EBF5FB", color="#1B4F72"];
    t24 [label="Tier 2 & 4: Modern WGS, Capture,\nPacBio HiFi / ONT & Hi-C HAIRS\n(FASTQ / .gz / .zst / BAM / SAM)", fillcolor="#EBF5FB", color="#1B4F72"];
    t3 [label="Tier 3: Damaged Herbarium Reads\n(5' C->T / 3' G->A) + Plastid Bycatch", fillcolor="#FEF9E7", color="#9A7D0A"];
    t5 [label="Tier 5: External Ref VCF/gVCF\n+ Callable BED Mask", fillcolor="#F4ECF7", color="#6C3483"];
    aux [label="Pedigrees (Self/Trio/F2), GFF3,\nF2 Genetic Maps & 1..M Outgroups", fillcolor="#EAFAF1", color="#1E8449"];
  }

  subgraph cluster_prep {
    label="2. Zero-Temp-Disk Front End (arrg-prep)";
    style="rounded,filled";
    color="#5DADE2";
    fillcolor="#EBF5FB";
    fontsize=11;

    prep_meta [label="ENA / NCBI SDL Metadata\n& Auto-Preset Resolver\n(2-color poly-G, ancient, HiFi, ONT)", fillcolor="#D6EAF8", color="#1B4F72"];
    prep_trim [label="Synthetic Trimmer & Chimera Split\nPE Overlap Trim / Ancient Merge,\nBanded Edit-Dist & Palindrome Cut", fillcolor="#D6EAF8", color="#1B4F72"];
    prep_tax [label="Native mmap Kraken2 (.k2d)\nSpaced-Seed LCA + Non-Model Safe\nDecontaminate / Multi-Bucket Router", fillcolor="#D1F2EB", color="#0E6251"];
    k2_db [shape=cylinder, label="Pre-built Kraken2 DB\nopts / taxo / hash.k2d\n(32- or 40-bit cells)", fillcolor="#E2E8F0", color="#334155"];
    prep_out [label="Front-End Sidecars & Partitions\n.kreport.tsv, .qc.json,\noptional <clade>.fq.zst", fillcolor="#FEF9E7", color="#9A7D0A"];
  }

  subgraph cluster_catalog {
    label="3. Discovery, Knot Quarantine & Evidence Scoring";
    style="rounded,filled";
    color="#93C5FD";
    fillcolor="#F0F7FF";
    fontsize=11;

    kmer [label="arrg-kmer\n2-bit cDBG (ggcat / in-mem)\n& Frozen MPHF + Streaming Scanner", fillcolor="#D6EAF8", color="#1B4F72"];
    cbc [label="arrg-cbc\nSnarl KNOT Contraction, SFS QC,\n1D DP Blocks, PAF Crosswalk & LCP", fillcolor="#D6EAF8", color="#1B4F72"];
    graphmark [label="arrg-graphmark\nLazy k-Escalation, CELF Signatures,\nBeta-Binomial & Block GL + Tier 5", fillcolor="#D6EAF8", color="#1B4F72"];
    polarize [label="arrg-polarize\n1..M Outgroup Syntenic Chain,\nHKY85 ML + EM EB-SFS & SV Polarity", fillcolor="#D1F2EB", color="#0E6251"];
    gate_adm [shape=doubleoctagon, label="Epoch Admission Gate\nKDE nu_l > tau_nu OR Junction Conflict\n(Tier 5 Slow-Lane Ban)", fillcolor="#FEF5E7", color="#B9770E"];
  }

  subgraph cluster_stores {
    label="4. Hybrid Immutable Evidence vs. Swappable Prior Stores";
    style="rounded,filled";
    color="#94A3B8";
    fillcolor="#F1F5F9";
    fontsize=11;

    sqlite [shape=cylinder, label="registry.sqlite (WAL)\nIndividuals / Samples / Libraries,\ncontam_rate, Pedigree, Epoch SHA-256", fillcolor="#E2E8F0", color="#334155"];
    gl_store [shape=cylinder, label="genotypes_gl.parquet\nStrictly Evidence-Only GLs\n(Block-Compacted, Zero Priors/GT)", fillcolor="#D4E6F1", color="#1B4F72"];
    post_store [shape=cylinder, label="Swappable Posteriors & Phase\nposteriors_{flat,pop,arrg_ls}.parquet\n+ color_phase_overlay.parquet", fillcolor="#D1F2EB", color="#0E6251"];
    arrg_store [shape=cylinder, label="ARRG State Bundle\nancestry.trees (tskit C99)\n+ 5 Structural Parquet Tables", fillcolor="#D5F5E3", color="#1E8449"];
  }

  subgraph cluster_coupled {
    label="5. Anti-Circular Bidirectional Coupling & Epoch EM Loop";
    style="rounded,filled";
    color="#6EE7B7";
    fillcolor="#ECFDF5";
    fontsize=11;

    gate_loo [shape=doubleoctagon, label="Anti-Circularity Gate\nFamily-LOO Panel H_{-fam(i)}\n& Smooth Reliability Weight alpha_i", fillcolor="#FEF5E7", color="#B9770E"];
    arrg_ls [label="arrg-ls\nLumpable CTMC FB, PBWT Pruning,\nLander-Green Trio & Dual-Decomp", fillcolor="#D1F2EB", color="#0E6251"];
    arrg_tree [label="arrg-tree\nActive Z=1 Carriers, Soft-GL Painting,\nHeterochronous Dating & MCMC", fillcolor="#D5F5E3", color="#1E8449"];
    arrg_rec [label="arrg-reconcile\nDollo/BD PAV, DeCoSTAR DP,\n& Herbarium-Bounded Event Ages", fillcolor="#D5F5E3", color="#1E8449"];
    arrg_rmap [label="arrg-rmap\n5-Source r0(x)*kappa(x)*eta Solver,\nNCO Meiosis HMM & Identifiability", fillcolor="#D5F5E3", color="#1E8449"];
    epoch_dag [label="arrg-epoch\n4-Tier SHA-256 G_dep Scheduler\n& Split-Only AxisLedger", fillcolor="#E8DAEF", color="#5B2C6F"];
  }

  subgraph cluster_outputs {
    label="6. Automated Flat Files, Bulk Exports & Downstream Design";
    style="rounded,filled";
    color="#CBD5E1";
    fillcolor="#F8FAFC";
    fontsize=11;

    flat_out [label="Automatic Flat Files\ncrosswalk.paf.gz, consensus.fa.gz/.agp,\nrate_map.hapmap.tsv, rearrangements.bedpe,\nsummary/*.tsv, epoch_manifest.json", fillcolor="#EBF5FB", color="#1B4F72"];
    bulk_out [label="On-Demand Exports & Liftover\nVCF v4.3 / BCF, GFA v1.1,\nPLINK2 GWAS + grm.bin, arrg liftover", fillcolor="#EBF5FB", color="#1B4F72"];
    design_out [label="Experimental Design & SDK\narrg design (EIG/USD & CELF Assays),\narrg_py.open_epoch, sim-bench", fillcolor="#EAFAF1", color="#1E8449"];
  }

  // Front-end zero-disk streaming edges
  sra_remote -> prep_meta [label="API JSON + HTTPS\nRange ring-buf", color="#0E6251", penwidth=1.8];
  prep_meta -> prep_trim [label="Resolved preset", color="#1B4F72", penwidth=1.6];
  t24 -> prep_trim [label="Local / stdin stream", color="#1B4F72", penwidth=1.6];
  t3 -> prep_trim [label="Ancient merge\n(no 5'/3' Q-clip)", color="#9A7D0A", penwidth=1.6];
  prep_trim -> prep_tax [label="Clean ReadBatch\n(RAM channel)", color="#1B4F72", penwidth=1.8];
  k2_db -> prep_tax [label="mmap read-only", color="#334155", style=dashed, penwidth=1.5];
  prep_tax -> prep_out [label="Non-endo clades\n& reports", color="#9A7D0A", penwidth=1.5];
  prep_tax -> sqlite [label="contam_rate", color="#0E6251", style=dashed, penwidth=1.4];
  prep_tax -> kmer [label="Endogenous stream\n(zero temp FASTQ)", color="#0E6251", penwidth=2.0];

  // Forward immutable evidence edges (solid navy)
  t1 -> kmer [label="H1/H2/PS_k colors\n+ sidecar tags", color="#1B4F72", penwidth=1.8];
  kmer -> cbc [label="Cleaned cDBG + colors", color="#1B4F72", penwidth=1.8];
  cbc -> graphmark [label="Blocks, knots, LCP & PAF", color="#1B4F72", penwidth=1.8];
  cbc -> polarize [label="LCP + CBC intervals", color="#1B4F72", penwidth=1.8];
  aux -> polarize [label="1..M Outgroups", color="#1B4F72", penwidth=1.8];
  t5 -> graphmark [label="Callable BED + PL/AD\n(0.0 outside mask)", color="#6C3483", penwidth=1.8];
  kmer -> gate_adm [label="Nuclear nu_l & junctions", color="#1B4F72", penwidth=1.8];
  t5 -> gate_adm [label="Fast-Lane only", color="#6C3483", penwidth=1.6];
  graphmark -> gl_store [label="Evidence-only GL", color="#1B4F72", penwidth=2.0];
  polarize -> gl_store [style=invis];
  polarize -> arrg_tree [label="ancestral_prob + SV polarity", color="#1B4F72", penwidth=1.6];
  aux -> sqlite [label="Pedigree & metadata", color="#1B4F72", penwidth=1.6];
  sqlite -> gate_loo [label="H_{-fam(i)} exclusion", color="#1B4F72", penwidth=1.6];

  // Coupled inference & bidirectional prior flow (dashed teal)
  gl_store -> gate_loo [label="Immutable GL", color="#1B4F72", penwidth=1.8];
  gate_loo -> arrg_ls [label="LOO panel + alpha_i", color="#0E6251", style=dashed, penwidth=1.7];
  arrg_ls -> post_store [label="Exclusive pi_ARRG, GP,\nsoft phase overlay", color="#0E6251", style=dashed, penwidth=1.8];
  post_store -> kmer [label="Mutable phase overlay\n(no cDBG rebuild)", color="#0E6251", style=dashed, penwidth=1.5];
  post_store -> arrg_tree [label="Soft dosage & phase", color="#0E6251", style=dashed, penwidth=1.6];
  arrg_tree -> arrg_store [label="Stitched .trees", color="#1E8449", penwidth=1.8];
  arrg_tree -> arrg_rec [label="Local trees + exposures", color="#1E8449", penwidth=1.6];
  gl_store -> arrg_rec [label="Depth & junction GL", color="#1B4F72", penwidth=1.5];
  arrg_rec -> arrg_store [label="Z, C, G, E_c, adj", color="#1E8449", penwidth=1.8];
  arrg_store -> arrg_ls [label="Karyotype classes G_k,\nZ_{i,s} masks", color="#0E6251", style=dashed, penwidth=1.7];
  arrg_ls -> arrg_rmap [label="LAI jumps & ROH", color="#0E6251", style=dashed, penwidth=1.6];
  arrg_tree -> arrg_rmap [label="E[N_rec], E[L_c]", color="#0E6251", style=dashed, penwidth=1.6];
  aux -> arrg_rmap [label="F2 maps & crosses", color="#1B4F72", penwidth=1.6];
  arrg_rmap -> arrg_ls [label="Rate draws r0*kappa*eta", color="#0E6251", style=dashed, penwidth=1.7];
  arrg_rmap -> arrg_tree [label="Structure-aware r(x)", color="#0E6251", style=dashed, penwidth=1.6];

  // Dependency DAG & Slow-Lane invalidation edges (dotted amber)
  gate_adm -> epoch_dag [label="Slow-Lane trigger\n(nu > tau_nu or conflict)", color="#B7791F", style=dotted, penwidth=1.9];
  epoch_dag -> cbc [label="Dirty component\nre-segment (split-only)", color="#B7791F", style=dotted, penwidth=1.7];
  epoch_dag -> arrg_ls [label="B_dirty parallel E-step", color="#B7791F", style=dotted, penwidth=1.7];
  epoch_dag -> arrg_rec [label="C_dirty bp clusters", color="#B7791F", style=dotted, penwidth=1.7];
  epoch_dag -> arrg_rmap [label="Drift > tol update", color="#B7791F", style=dotted, penwidth=1.7];

  // Outputs
  arrg_store -> flat_out [color="#1B4F72", penwidth=1.6];
  post_store -> bulk_out [color="#1B4F72", penwidth=1.6];
  arrg_store -> bulk_out [color="#1B4F72", penwidth=1.6];
  arrg_store -> design_out [color="#1B4F72", penwidth=1.6];
  arrg_rmap -> design_out [color="#1B4F72", penwidth=1.6];
}
```
</details>

<a id="sec-install"></a>
## 3 Installation, Quickstart & Server Deployment

<a id="sec-install-prereq"></a>
### 3.1 Prerequisites and Toolchains

`arrg-suite` is implemented in two languages: **Rust** (edition 2021, workspace comprising 13 crates including `arrg-prep`, plus vendored C99 `tskit` and `kastore` compiled automatically via `cc` from `vendor/tskit-c/`) for all high-throughput pipelines, and **Python 3.11+** for the `arrg_py` bundle SDK, external tree-engine adapters, and `sim_bench`.

- **Required build tools:** Rust toolchain (`rustc >= 1.80`, `cargo`), a C99 compiler (`clang` or `gcc`), and standard system headers (SQLite is bundled via `rusqlite`, TLS uses pure-Rust `rustls` via `ureq`, and Zstd compiles automatically).
- **Required Python stack (for SDK, adapters, and sim-bench):** Python $\ge 3.11$ with `tskit`, `msprime`, `pyarrow`, `pandas`, `numpy`, and `scipy` (plus optional `tsinfer` and `tsdate`).
- **Optional external binaries & pre-built databases:** Pre-built Kraken 2 `.k2d` database (e.g., `k2_pluspfp_16gb` or `k2_viral`), `minimap2` (for syntenic outgroup alignment in `arrg polarize`), `ggcat` (for large-scale external colored cDBG construction via `--use-ggcat`), and `fasterq-dump` (solely as a VDB-only SRA fallback).

<a id="sec-install-build"></a>
### 3.2 Building from Source (macOS & Linux)

**Building both release binaries and running Rust + config checks.**
```bash
# 1. Build both release binaries (arrg and arrg-prep; uses vendored vendor/tskit-c)
cd code/arrg-suite
cargo build --release --bin arrg --bin arrg-prep

# Binaries are produced at:
#   target/release/arrg
#   target/release/arrg-prep
./target/release/arrg --version
./target/release/arrg-prep --version

# 2. Verify all 13 Rust crates
cargo test --workspace

# 3. Verify server config manifests (when deployed with config/project.toml)
python3 scripts/check_config.py
```

> **Note — Environment Variables:** Set `ARRG_BIN=/path/to/arrg` if the binary is not on `PATH` or inside `target/release/arrg`. Set `ARRG_PYTHON=/path/to/python` if external tree adapters (`--engine tsinfer` or `--engine singer`) should use a custom virtual environment.

<a id="sec-install-quick"></a>
### 3.3 End-to-End Quickstart Workflow

**Minimal end-to-end CLI workflow from workspace initialization to incremental update and export.**
```bash
WS=/tmp/my_cohort.arrg

# 1. Initialize workspace & SQLite WAL registry
arrg init --workspace "$WS"

# 2. Register cohort metadata and plant pedigree
arrg register --workspace "$WS" \
  --individuals individuals.tsv \
  --samples samples.tsv \
  --libraries libraries.tsv \
  --pedigree pedigree.tsv

# 3. Run Epoch 1 (initial cDBG, knot contraction, CELF catalog, GLs, LS, trees, rmap)
arrg epoch --workspace "$WS" --k 31 --genetic-map f2_genetic_map.tsv --threads 8

# 4. Polarize SNPs and structural variants with 3 outgroups under HKY85 + EB-SFS
arrg polarize --workspace "$WS" \
  --outgroup outgroup_1.fa --outgroup outgroup_2.fa --outgroup outgroup_3.fa \
  --model hky85 --tree ladder

# 5. Stream an incremental batch (e.g. Tier 4 + Tier 5 VCF with callable BED)
arrg register --workspace "$WS" --libraries libraries_batch2.tsv
arrg epoch --workspace "$WS" --callable-bed tier5_callable.bed --threads 8

# 6. Validate invariants and export standard bioinformatics formats
arrg validate --workspace "$WS" --strict
arrg export vcf  --workspace "$WS" --output cohort.vcf.gz --prior-family arrg_ls
arrg export gfa  --workspace "$WS" --output synteny.gfa
arrg export gwas --workspace "$WS" --output-prefix cohort_gwas
```

<a id="sec-inputs"></a>
## 4 Input Formats & Cohort Manifests

Whenever possible, `arrg-suite` accepts established, streamable bioinformatics formats (FASTA, FASTQ, GFA, PAF, VCF/BCF/gVCF, BED, GFF3, HapMap genetic maps, and Newick trees) alongside simple tab-delimited (TSV) metadata sheets.

<a id="sec-inputs-meta"></a>
### 4.1 Cohort Metadata, Pedigree, and Relatedness TSVs

<a id="tab:input-tsvs"></a>
**Table:** Cohort registration TSV files accepted by arrg register.

| File / Flag | Required & Optional Columns | Purpose and Validation Rules |
| --- | --- | --- |
| `--individuals` | `individual_id`, `taxon`, `population`, `ploidy`, `sex_or_mating_type`, `is_outgroup` | Defines distinct biological organisms. `ploidy` supports $p_i \ge 1$; `is_outgroup` marks outgroup taxa. |
| `--samples` | `sample_id`, `individual_id`, `collection_age_gen`, `age_sd_gen`, `tissue`, `voucher_id` | Physical extractions linked via FK to individuals. `collection_age_gen` $> 0$ sets herbarium tip dates $a_u$. |
| `--libraries` | `library_id`, `sample_id`, `assay_tier`, `data_path`, `prep_type`, `mu_depth`, `error_rate`, `overdispersion_phi`, `contam_rate`, `is_tier5_external` | Links sequencing files to samples. Accepted tiers: `haplotype_assembly`, `modern_wgs`, `historic_wgs`, `targeted`, `reference_vcf`. |
| `--pedigree` | `offspring_id`, `parent_id`, `role`, `selfing_generations`, `prior_confidence`, `source` | Plant-ready pedigree edges supporting `maternal`, `paternal`, `self_parent` (F2/RIL/S1), and `clonal_ramet`. |
| `--relatedness` | `ind_a`, `ind_b`, `kinship_phi`, `k0`, `k1`, `k2`, `ibd_source` | Optional empirical kinship graph; pairs with $\phi \ge 0.088$ enter family-LOO exclusion $\mathcal{H}_{-\mathrm{fam}(i)}$. |

**Example plant-ready pedigree.tsv supporting trios, selfing, and clonal ramets.**
```tsv
# pedigree.tsv example (trio + F2 selfed line + clonal ramet)
offspring_id	parent_id	role	selfing_generations	prior_confidence	source
F1_01	P_std	maternal	0	0.99	recorded_cross
F1_01	P_inv	paternal	0	0.99	recorded_cross
F2_01	F1_01	self_parent	1	0.99	recorded_self
Clone_A	P_std	clonal_ramet	0	1.00	herbarium_dup
```

<a id="sec-inputs-seq"></a>
### 4.2 Sequencing, Archive, Database & Auxiliary Formats

Beyond local plain and gzipped FASTA/FASTQ files, `arrg-prep` and `arrg-kmer` natively accept Zstd-compressed FASTQ (`.fq.zst`), Unix pipes/FIFOs and standard input (`-`), SAM/BAM alignments (restoring unmapped strand orientation via `noodles`), remote SRA/ENA accessions (`SRR`/`ERR`/`DRR`) resolved via ENA Portal API and NCBI SDL v2, and stock pre-built Kraken 2 directories containing `opts.k2d`, `taxo.k2d`, and `hash.k2d`. Server deployments organize cohort inputs cleanly through `config/project.toml` paired with editable manifests (`tier1_assemblies.tsv`, `outgroups.tsv`, `sra_runs.tsv`, `local_libraries.tsv`, and `pedigree.tsv`).

<a id="tab:input-bio"></a>
**Table:** Biological data inputs across Tiers 1--5 and auxiliary modalities.

| Modality | Accepted Formats | Contents & Critical Conventions |
| --- | --- | --- |
| Tier 1 Phased Assemblies | Plain/BGZF FASTA (`.fa/.fa.gz`), GFA v1.1/1.2 | Haplotype-resolved contigs using PanSN headers (e.g. `ind1#H1#chr1`) or phase-set tags (`ind1#PS_1#ctgA`). |
| Tier 2--4 Reads | Plain or gzipped FASTQ/FASTA (`.fq/.fq.gz`) | Short/long WGS, targeted capture, RADseq, or fragmented herbarium reads. Tier 3 keeps raw damage bases intact. |
| Tier 5 Ref VCF & Mask | VCF v4.2+/BCF/gVCF + BED/BED.GZ (`--callable-bed`) | Must carry `PL`/`GL`, `AD`, or `GT:GQ` plus callable intervals (or gVCF `END`/`DP`). Missing/unmasked sites emit flat $\ell=0.0$ rather than `0/0`. |
| Repeat Library | FASTA (`--repeat-fasta`) | Representative LTR-TEs, DNA transposons, rDNA, centromeric satellites, or telomere motifs used by 2-stage knot classification. |
| Outgroups ($1 \dots M$) | FASTA (`--outgroup`), optional PAF & Newick | One or more diverged outgroup assemblies (IUPAC ambiguity codes allowed). Optional Newick tree or automatic ladder topology. |
| Annotations & Maps | GFF3 (`--gff3`), Genetic Map TSV (`--genetic-map`) | GFF3 exons/genes guide block boundaries ($\pm 5$--$20\,\mathrm{kb}$ flanks). Genetic map TSV requires `chrom`, `start`/`bin_start`, `end`/`bin_end`, `cm`/`cm_est`. |

<a id="sec-outputs"></a>
## 5 Workspace Internals & Bioinformatics Exports

To avoid spending 60--80\% of runtime serializing massive text matrices inside iterative EM loops, `arrg-suite` stores all working state inside a structured workspace directory (`<project>.arrg/`) using SQLite (WAL mode), memory-mapped binary indices, native C99 `tskit` binary tree sequences, and ZSTD-compressed Apache Parquet tables. At every epoch commit, it **automatically emits** lightweight, human-readable flat files ($<10\,\mathrm{MB}$ typical) for genome browsers and quick inspection, while offering multi-threaded on-demand `arrg export` commands for full-cohort VCF, GFA, and PLINK2/GWAS matrices.

<a id="sec-outputs-internal"></a>
### 5.1 Workspace Layout, SQLite Registry, and Parquet Tables

<a id="tab:outputs-internal"></a>
**Table:** Core files and Parquet tables inside an arrg-suite workspace directory.

| Artifact Path | Format / Engine | Contents and Schema Role |
| --- | --- | --- |
| `registry.sqlite` | SQLite 3 (WAL, FKs ON) | 13 relational tables: individuals, samples, libraries, damage_profiles, pedigree_edges, relatedness_graph, color_ontology, color_set_rollups, graph_versions, catalog_releases, epochs, dag_artifacts, dag_edges. |
| `catalog.mphf` / `catalog_meta.json` | Mmap binary + JSON | Pilot-table static MPHF with 16-bit fingerprints, 64-bit packed locus/allele/organellar payloads, and marker-to-locus map. |
| `ancestry.trees` | C99 `tskit` binary | Sorted tree sequence on the split-only homology axis; preserves heterochronous sample ages $a_u$ and leaves $Z=0$ absent tips isolated. |
| `segments.parquet` | Parquet (ZSTD-3) | Homologous blocks: `stable_uid`, `tskit_left`, `tskit_right`, `segment_class`, `knot_class`, `repeat_risk`, `consensus_order`, `group_id`. |
| `segment_states.parquet` | Parquet (ZSTD-3) | Per-haplotype copy number $C_{i,s}$, presence $Z_{i,s}$, orientation $o_{i,s}$, contig, `order_rank`, and posterior probability. |
| `adjacencies.parquet` | Parquet (ZSTD-3) | Oriented extremity joins (`head`/`tail`), `adjacency_class` (`TIGHT` vs `DARK_SPAN`), `dark_span_len_bp`, support, and derived polarity. |
| `rearrangements.parquet` | Parquet (ZSTD-3) | Branch-placed inversions, insertions, deletions, translocations, duplications with MAP age, 95\% CI, and herbarium lower bound. |
| `segment_ancestry.parquet` | Parquet (ZSTD-3) | Segment-level parent/child tree edges tracking gains, losses, duplications, and gene conversion. |
| `knots.parquet` | Parquet (ZSTD-3) | Contracted repeat tangles with `knot_class`, entry/exit portals, cyclomatic density, self-multiplicity, and depth jump. |
| `markers.parquet`, `alleles.parquet`, `signatures.parquet`, `marker_loci.parquet` | Parquet (ZSTD-3) | Marker catalog with `ancestral_allele`, `ancestral_prob_json`, `polarization_source`, `damage_confounded`, allele paths, and CELF $k$-mers. |
| `genotype_evidence/<lib>.parquet` $\to$ `genotypes_gl.parquet` | Parquet (ZSTD-3) | Library-major shards compacted into block-sorted evidence-only log-likelihoods $\ell_i(g)$ (zero priors or hard `GT` calls). |
| `posteriors_{flat,pop,arrg_ls}.parquet` & `color_phase_overlay.parquet` | Parquet (ZSTD-3) | Swappable posterior probabilities `gp`, exclusive priors `excl_prior`, dosages `dosage_ds`, `gq`, and soft epoch-mutable haplotype phase. |
| `reliability_gates.parquet` | Parquet (ZSTD-3) | Global $\Delta_{\mathrm{gate}}(i), \alpha_i$ and block-wise $\Delta_{\mathrm{gate}}(i, \beta)$ anomaly flags. |
| `rate_map.parquet` | Parquet (ZSTD-3) | Interval-wise $r_0$, SD, $\Delta M_0$, $\kappa_{\mathrm{het}}$, $\eta$, and Fisher identifiability flags. |
| `segment_lineage.parquet` / `marker_lineage.parquet` | Parquet (ZSTD-3) | Cross-epoch split/group/append provenance crosswalks. |

<a id="sec-outputs-flat"></a>
### 5.2 Automatic Flat Files and On-Demand Bulk Exports

<a id="tab:outputs-flat"></a>
**Table:** Automatic lightweight flat files and on-demand cohort exports.

| File / Command | Format | When Written & Contents |
| --- | --- | --- |
| `crosswalk.paf.gz` | 12-col PAF + SAM tags | **Automatic:** Many-to-many block alignments across Tier 1 assemblies (`id:f`, `tp:A:P/S`, `SA:Z`, `su:Z:<uid>`). |
| `consensus.fa.gz` + `.fai` | BGZF FASTA + index | **Automatic:** Linear Consensus Path (LCP) representative backbone with `N`-spacers across `DARK_SPAN`s. |
| `consensus.agp` & `consensus_segments.bed` | NCBI AGP v2.1 & BED6 | **Automatic:** Component/gap layout of LCP and genomic browser track of `cbc` blocks. |
| `rate_map.hapmap.tsv` & `rate_map.bedgraph` | PLINK/HapMap & bedGraph | **Automatic:** Baseline $r_0(x)$ and heterokaryotypic $r_0(x)\kappa(x)$ recombination profiles. |
| `rearrangements.bedpe` | BEDPE | **Automatic:** Breakpoint-pair arcs annotated with event type, support, MAP age, and 95\% CI. |
| `summary/karyotypes.tsv` & `summary/qc_gates.tsv` | TSV | **Automatic:** Individual karyotype/ploidy/ROH summaries and admission/reliability gate diagnostics. |
| `epoch_manifest.json` | JSON | **Automatic:** Complete SHA-256 DAG status (`CACHED`/`RECOMPUTED`), LOO log-likelihood trace, and validation counts. |
| `arrg export vcf` | BGZF VCF v4.3 | **On-demand:** Cohort genotypes (`GT:GL:GP:DS:GQ:PS`), `INFO/AA`, and symbolic SVs (`<INV>`, `<INS>`, `<DEL>`, `<DUP>`, `<BND>`). |
| `arrg export gfa` | GFA v1.1 | **On-demand:** Macro-synteny segment/knot graph (`S`/`L`/`P` lines) for Bandage or `odgi`. |
| `arrg export gwas` | PLINK2 + `grm.bin` | **On-demand:** Harmonized `.pvar`/`.psam`/`.dosage.tsv` (SNPs + PAVs + CNVs + inversions) and lower-triangular ARG GRM. |
| `<lib>.kreport.tsv` | 6-col Kraken 2 TSV | **Front end (arrg-prep):** Standard clade/direct read counts, rank codes, external taxIDs, and indented scientific names. |
| `<lib>.qc.json` | JSON | **Front end (arrg-prep):** ENA/SDL metadata, resolved trimming preset, adapter/poly-G/overlap/chimera counters, `contam_rate`, and throughput. |
| `<clade>.fq.zst` | Zstd FASTQ | **Front end (optional):** Partitioned endogenous or named contaminant clade reads (e.g., `viruses.fq.zst`, `bacteria.fq.zst`). |

---

<a id="part-front"></a>
# Part II — Zero-Disk Acquisition & Decontamination

<a id="sec-prep"></a>
## 6 Streaming Acquisition, Trimming & Taxonomic Screening (arrg-prep)

<a id="sec-prep-intro"></a>
### 6.1 One Pass from Remote Archive to Clean Evidence

Raw sequencing archives create an unglamorous bottleneck before evolutionary inference even begins. Conventional preprocessing chains download an SRA bundle to disk, unpack it to raw paired FASTQ files, screen adapters and low-quality tails to a second set of FASTQ files, classify contaminants into a third set, and finally read the surviving subset into the downstream genotyper. `arrg-prep` replaces that multi-stage disk relay with a single bounded-memory streaming pipeline that runs either as a standalone Unix tool or directly inside `arrg ingest`. Reads move from ENA/AWS HTTPS streams (or local plain, gzip, Zstd, BAM, and SAM files) through metadata-guided trimming, long-read chimera splitting, and native memory-mapped Kraken 2 classification straight into `arrg-kmer`'s frozen MPHF scanner without landing intermediate FASTQ files on disk.

> **Streaming Preprocessing & Taxonomic Screening**
>
> - **HTTP Range Prefetch**: Downloading a remote compressed file in parallel fixed-size byte ranges (`Range: bytes=s-e`) into a bounded in-memory reorder ring buffer, saturating network bandwidth without writing a temporary archive.
> - **2-Color Chemistry Poly-G**: On NovaSeq, NextSeq, MiniSeq, and iSeq instruments, dark cycles with no fluorescence call guanine (`G`), creating artificial trailing poly-G runs past the end of short inserts.
> - **Ancient Damage Preservation**: Suppressing 5' and 3' quality clipping on historic and herbarium reads so terminal cytosine deamination (5' C$\to$T, 3' G$\to$A) stays intact for Tier 3 damage-aware likelihood modeling.
> - **Compact Hash Table (CHT)**: Kraken 2's fixed-width probabilistic array (`hash.k2d`) packing truncated MurmurHash3 key fingerprints alongside internal taxonomy IDs in 32- or 40-bit cells, probed with double hashing.
> - **Non-Model Decontamination**: Retaining unclassified reads alongside focal-clade hits and lineage ancestors while excluding or partitioning explicit contaminant clades (Bacteria, Archaea, Fungi, Viruses, Human).

<a id="sec-prep-why"></a>
### 6.2 Breaking the 20x Disk-I/O Amplification Cycle

For a representative 20 GB compressed `.sra` WGS run (~70 GB uncompressed paired FASTQ), a classic `prefetch` $\to$ `fasterq-dump` $\to$ `bbduk.sh` $\to$ `kraken2` $\to$ genotyper chain routinely performs 350--450 GB of combined disk reads and writes. On shared HPC scratch volumes or spinning RAID arrays, disk saturation dominates wall-clock cost and forces constant temporary cleanup. By coupling bounded `crossbeam_channel` queues with Rayon worker pools and zero-copy `memmap2` Kraken 2 tables, `arrg-prep` cuts intermediate FASTQ footprint to zero during cohort ingestion---writing only compact Parquet evidence, standard 6-column `.kreport.tsv` summaries, structured `.qc.json` sidecars, and any explicitly requested partitioned `.fq.zst` buckets.

<a id="tab:prep-disk-io"></a>
**Table:** Estimated disk traffic comparison for a single ~20 GB compressed SRA WGS run (~70 GB uncompressed paired FASTQ).

| Pipeline Stage | Classic Disk Chain | arrg-prep Zero-Disk Ingest |
| --- | --- | --- |
| Archive download | ~20 GB write (`.sra`) | 0 GB (parallel HTTPS Range ring buffer) |
| FASTQ unpacking | ~40--100 GB temp + ~70 GB write | 0 GB (decompressed in RAM; `fasterq-dump --stdout` only if VDB-only) |
| Adapter / Q / chimera trim | ~70 GB read + ~60 GB write | 0 GB (Rayon batch channel) |
| Kraken 2 screening | ~60 GB read + ~60 GB write | 0 GB (native `mmap` `.k2d` + in-memory router) |
| ARRG catalog scan | ~50 GB read | 0 GB read; writes compact Parquet + `.kreport.tsv` + `.qc.json` |

<a id="sec-prep-alg"></a>
### 6.3 Remote Metadata, Trimming Kernels & Native Kraken 2 Math

**Remote Metadata & Auto-Preset Resolution.** Given an SRA/ENA accession (`SRR`, `ERR`, or `DRR`), `fetch_run_metadata` queries the ENA Portal API `filereport` endpoint for platform, instrument model, layout, strategy, selection, sample text, collection date, direct HTTPS FASTQ URLs, MD5 digests, and byte sizes, falling back to NCBI SDL v2 (`locate.ncbi.nlm.nih.gov/sdl/2/retrieve`) when ENA lacks direct links [[Woodcroft et al., 2023](#ref-woodcroft2023kingfisher)]. Preset selection runs deterministically: `PACBIO_SMRT` selects `pacbio-hifi`; `OXFORD_NANOPORE` selects `ont-longread`; herbarium, museum, or aDNA cues or collection years prior to 1990 select `ancient-herbarium`; `WXS`, hybrid-selection, RAD-seq, and amplicon runs select `capture-target`; and remaining short-read runs default to `wgs-modern`. Any NovaSeq, NextSeq, MiniSeq, or iSeq model automatically enables 2-color poly-G trimming.

**Short-Read Trimming, Ancient Merging & Long-Read Chimera Splitting.** Short reads pass through paired-end overlap detection comparing $R_1$ against $\operatorname{revcomp}(R_2)$ (trimming read-through adapters in WGS mode or collapsing overlapping fragments into consensus single reads in `ancient-herbarium` mode to prevent double-counting k-mers while disabling 5'/3' quality clipping), an exact plus 1-mismatch (`hdist=1`, partial tip `mink=11`) synthetic k-mer trimmer covering Illumina TruSeq, Nextera, SmallRNA, MGI/BGI, and custom FASTAs, optional contaminant/PhiX screen matching, 2-color poly-G tail trimming, Mott cumulative quality clipping, and symmetric trinucleotide DUST and Shannon entropy filtering [[Morgulis et al., 2006](#ref-morgulis2006dust), [Bushnell, 2014](#ref-bushnell2014bbmap), [Chen et al., 2018](#ref-chen2018fastp), [Martin, 2011](#ref-martin2011cutadapt)]. Long reads (`pacbio-hifi`, `ont-longread`) switch to $k=9$ seed-indexed banded semi-global Levenshtein alignment against SMRTbell or ONT ligation/rapid/PCR adapters---handling indels cleanly---followed by internal adapter chimera splitting and self-complementary palindromic foldback detection (`split` or `discard`).

**Native Kraken 2 Minimizers & Double-Hash Probing.** Rather than rebuilding custom taxonomic databases, `arrg-prep` maps existing `opts.k2d`, `taxo.k2d`, and `hash.k2d` files read-only via `memmap2` [[Wood et al., 2019](#ref-wood2019kraken2)]. For each canonical spaced-seed minimizer $m$ of length $\ell$ inside window $k$ (with spaced mask $M_{\mathrm{sp}}$, toggle mask $M_{\mathrm{tg}}$, and `revcom_version` matching `opts.k2d`), table lookup computes the 64-bit MurmurHash3 finalizer $h = \mathrm{fmix64}(m)$, extracts the upper $b_k$-bit fingerprint $f = h \gg (64 - b_k)$, and probes the compact cell array of capacity $C$ with double hashing:

<a id="eq:k2-double-hash"></a>
$$
i_0 = h \bmod C, \qquad s = (h \gg 8) \mid 1, \qquad i_{t+1} = (i_t + s) \bmod C.
$$

Probing terminates at the first empty cell (value 0) or matching fingerprint $f$, supporting both 32-bit `CompactHashCell` and 40-bit `CompactHashCell40` layouts and optional `minimum_acceptable_hash_value` downsampling (such as PlusPFP 16 GB indexes). Per-read taxID hits are resolved via Kraken 2's root-to-leaf weighted path scoring (`ResolveTree`) subject to minimum hit-groups $g_{\min}$ and confidence threshold $\theta_c$ (calling the deepest ancestor $\tau$ along the winning lineage with clade hit count $S(\tau) \ge \lceil \theta_c \cdot M_{\mathrm{tot}} \rceil$). Non-model-safe `decontaminate` mode protects both `--target-taxid` descendants and lineage ancestors from `--exclude-taxids`, retains unclassified reads ($\tau = 0$), and propagates the contamination fraction $c_l = N_{\mathrm{contam}} / N_{\mathrm{total}}$ directly into `registry.sqlite`.

<a id="sec-prep-usage"></a>
### 6.4 Standalone & Integrated Command Usage

**Inspecting remote metadata, running standalone streaming decontamination, and zero-disk ARRG ingestion.**
```bash
# 1. Fetch ENA/NCBI metadata and inspect the auto-resolved trimming preset
arrg-prep meta --sra ERR3239334

# 2. Standalone stream: remote SRA -> auto-trim -> Kraken 2 partition -> Zstd FASTQ
arrg-prep run --sra SRR10971019 --preset auto \
  --kraken-db /data2/db --target-taxid 3483 \
  --partition viruses=10239=./partitions/viruses.fq.zst \
  --out-endogenous ./clean.fq.zst \
  --kreport ./SRR10971019.kreport.tsv --qc-json ./SRR10971019.qc.json

# 3. Zero-temp-disk ingest straight into ARRG Parquet (no intermediate FASTQ)
arrg ingest --workspace ./ws --library-id LIB1 \
  --sra ERR3239334 --kraken-db /data2/db --target-taxid 3483 \
  --partition viruses=10239=./partitions/viruses.fq.zst \
  --kreport ./logs/LIB1.kreport.tsv --qc-json ./logs/LIB1.qc.json --threads 32

# 4. Same front end via the unified `arrg prep` subcommand
arrg prep tax --r1 - --kraken-db /data2/db --target-taxid 3483 --out /dev/null
```

<a id="sec-prep-comp"></a>
### 6.5 Relation to Existing Preprocessors & Novel Extensions

`arrg-prep` deliberately unifies ideas proven across five widely used utilities while eliminating file-handoff overhead between them. Its tiered ENA-first, NCBI-SDL-second URL resolver echoes `kingfisher` [[Woodcroft et al., 2023](#ref-woodcroft2023kingfisher)], yet streams bytes straight into a bounded parallel HTTP Range ring buffer instead of landing archives on disk (retaining `fasterq-dump --stdout` solely as a VDB fallback). Its short-read trimmer combines the k-mer/mink/Hamming-distance adapter screening of `BBDuk` [[Bushnell, 2014](#ref-bushnell2014bbmap)] and `Cutadapt` [[Martin, 2011](#ref-martin2011cutadapt)] with `fastp`'s paired-end overlap detection, 2-color poly-G trimming, and automatic Illumina chemistry awareness [[Chen et al., 2018](#ref-chen2018fastp)], while its Tier 3 preset explicitly preserves terminal deamination rather than clipping it away. For long-read runs, it extends `HiFiAdapterFilt`-style adapter filtering [[Sim et al., 2022](#ref-sim2022hifiadapterfilt)] with indel-tolerant banded semi-global alignment and palindromic foldback splitting across both PacBio HiFi and Oxford Nanopore libraries. Finally, its native `mmap` taxonomic engine reuses stock Kraken 2 `.k2d` databases bit-for-bit [[Wood et al., 2019](#ref-wood2019kraken2)] without rebuilding, adding non-model-safe lineage protection, arbitrary multi-bucket `.fq.zst` partitioning in a single pass, and direct `contam_rate` feedback into ARRG's genotype-likelihood registry.

---

<a id="part-index"></a>
# Part III — Storage, Indexing, Graph Building & Polarization

<a id="sec-store"></a>
## 7 Persistent Storage, Embedded tskit & Exporters (arrg-store)

<a id="sec-store-intro"></a>
### 7.1 One Ledger for Evidence, Trees, and Provenance

`arrg-store` is the persistence, validation, and interoperability backbone of `arrg-suite`. It binds together three complementary storage technologies behind a single typed Rust API: an embedded SQLite database for relational provenance, Apache Arrow / Parquet (ZSTD level 3) for columnar numerical tables, and the official C99 `tskit` and `kastore` libraries compiled directly into the binary via `cc::Build`.

> **Storage & Interoperability Terms**
>
> - **WAL Mode**: Write-Ahead Logging in SQLite, enabling concurrent readers while preserving ACID durability and strict foreign-key enforcement (`PRAGMA foreign_keys = ON`).
> - **Library-Major vs. Block-Major**: Streaming writes emit one Parquet shard per sequencing library (*library-major*) without lock contention; compaction then sums $\ell_i(g) = \sum_{l \in \Lambda_i} \ell_{i,l}(g)$ and sorts rows by `(stable_uid, marker_id, individual_id, dosage)` (*block-major*) for fast per-block parallel scans.
> - **Isolated Sample ($Z=0$)**: A sample node registered in `tskit`'s node table that carries zero parent/child edges across intervals where the segment is absent ($Z_{i,s} = 0$), preserving exact topology without imputing fake sequence.

<a id="sec-store-why"></a>
### 7.2 Why Hybrid Storage Outperforms Flat-File Relays

Large pangenome cohorts fail when all downstream tools parse multi-gigabyte text VCFs or when custom Python pickle/HDF5 trees drift out of sync with sample metadata. By embedding C99 `tskit` directly, every tree sequence dumped by Rust is byte-for-byte native to the Python `tskit` ecosystem. Meanwhile, deterministic workspace validation (`validate_workspace`) catches subtle scientific bugs---such as overlapping segment coordinates, non-normalized probability simplices, accidental priors inside `GL` tables, or event ages younger than carrier herbarium specimens---before an epoch is committed.

<a id="sec-store-alg"></a>
### 7.3 Deterministic Schema & Integrity Invariants

During evidence compaction, `arrg-store` verifies that every input library log-likelihood is finite (rejecting `NaN` or $\pm\infty$) and aggregates individual-level evidence strictly by summation:

<a id="eq:store-gl-sum"></a>
$$
\ell_i(g_{i,m}) \;=\; \sum_{l \in \Lambda_i} \ell_{i,l}(g_{i,m}), \qquad \ell_i(g_{i,m}) \in (-\infty, 0],
$$

The validator `arrg validate` checks six invariants: (1) SQLite foreign-key integrity, (2) mutually disjoint split-only intervals $[\mathrm{left}_s, \mathrm{right}_s) \subseteq [0, L_{\mathrm{ts}})$, (3) valid probability simplices ($\sum_g \mathrm{GP}(g) = 1$, $\sum_a P(A_m=a)=1$), (4) strict absence of prior or `GT` columns in `genotypes_gl.parquet`, (5) isolation of every $Z_{i,s}=0$ sample node over $[\mathrm{tskit\_left}_s, \mathrm{tskit\_right}_s)$, and (6) herbarium age consistency ($t_{\mathrm{MAP}} \ge \max_{u \in \mathrm{carriers}} a_u$).

<a id="sec-store-usage"></a>
### 7.4 Usage

**CLI commands backed by arrg-store.**
```bash
# Validate workspace invariants strictly before downstream analysis
arrg validate --workspace cohort.arrg --strict

# Export cohort genotypes & structural variants as BGZF VCF v4.3
arrg export vcf --workspace cohort.arrg --output cohort.vcf.gz --prior-family arrg_ls

# Export macro-synteny GFA v1.1 graph and PLINK2 GWAS + GRM bundle
arrg export gfa --workspace cohort.arrg --output synteny.gfa --version 1
arrg export gwas --workspace cohort.arrg --output-prefix cohort_gwas --prior-family arrg_ls
```

<a id="sec-store-comp"></a>
### 7.5 Relation to Existing Stores & Novel Extensions

`arrg-store` builds directly on `tskit`/`kastore` [[Kelleher et al., 2018](#ref-kelleher2018), [Wong et al., 2024](#ref-wong2024)] for genealogical storage and draws format inspiration from `HTSlib`/VCF [[Bonfield et al., 2021](#ref-bonfield2021), [Danecek et al., 2011](#ref-danecek2011)]. Unlike standalone `tskit`, however, `arrg-store` binds tree sequences to five Arrow/Parquet structural tables via persistent `stable_uid` keys, adds dual-layout library-to-block compaction, and enforces statistical anti-circularity invariants at the schema level.

<a id="sec-kmer"></a>
## 8 K-mer Primitives, Pilot-Table MPHF & Streaming Calibration (arrg-kmer)

<a id="sec-kmer-intro"></a>
### 8.1 Compact Dictionaries Built for Single-Pass Scanning

`arrg-kmer` provides the high-speed sequence indexing layer. It encodes DNA into branchless 2-bit canonical $k$-mers ($u64$ for $k \le 31$, $u128$ for $32 \le k \le 63$), computes $O(1)$ rolling `ntHash` digests, builds a memory-mapped static Minimal Perfect Hash Function (MPHF) dictionary (`FrozenCatalogDict`), detects tandem monomer periodicity, profiles ancient DNA damage on the fly, and manages compacted colored de Bruijn graphs (cDBGs).

> **K-mer Indexing & Damage Terms**
>
> - **Canonical K-mer**: For a $k$-mer $s$ and its reverse complement $\bar{s}$, $\mathrm{canon}(s) = \min(s, \bar{s})$ in 2-bit lexicographic order, making indexing strand-agnostic.
> - **MPHF (Minimal Perfect Hash Function)**: A collision-free static hash mapping a frozen set of $M$ keys bijectively onto indices $\{0, \dots, M-1\}$ in $O(1)$ lookup time using only $\sim 3$--$5$ bits per key plus a 16-bit fingerprint.
> - **Organellar Sidecar**: Tagged plastid, mitochondrial, and microbial contaminant $k$-mers embedded inside `FrozenCatalogDict` so organellar reads are separated from nuclear novelty mass $\nu_l$.

<a id="sec-kmer-why"></a>
### 8.2 Why Frozen Static Indexing Unlocks Biobank Scale

In plant WGS and herbarium sequencing, 15--40\% of reads frequently originate from chloroplast or mitochondrial genomes or endophytic fungi. Without an organellar sidecar, those abundant non-nuclear $k$-mers inflate novelty mass $\nu_l$ and trigger expensive false slow-lane graph rebuilds. At the same time, historic specimens suffer terminal $\mathrm{C}\!\to\!\mathrm{T}$ deamination that would mimic true polymorphisms if corrected blindly or ignored.

<a id="sec-kmer-alg"></a>
### 8.3 Rolling Hashes, MPHF Slots, Streaming & Damage Equations

Inspired by `PTRHash` [[Groot Koerkamp, 2025](#ref-grootkoerkamp2025)] and `PTHash` [[Pibiri and Trani, 2021](#ref-pibiri2021)], `FrozenCatalogDict` hashes canonical $k$-mers with `xxh3_128`, partitions keys into buckets sorted descending by size, and searches 8-bit pilot integers $p_b \in [0, 255]$ to place all bucket members without collision into an occupancy bitset. Each slot packs a 16-bit fingerprint alongside a 64-bit `SlotPayload` (`locus_id`, `block_idx`, `allele_idx`, and flags `IS_CORE_ANCHOR`, `IS_ORGANELLAR`, `IS_CONTAMINANT`, `IS_JUNCTION`).

During $O(N_{\mathrm{reads}})$ streaming, `CatalogStreamScanner` computes nuclear novelty mass $\nu_l$ solely from reads that fail both nuclear catalog and organellar/contaminant sidecar matches. Simultaneously, by examining base mismatches adjacent to `IS_CORE_ANCHOR` hits as a function of distance $d$ from read ends, it fits position-specific post-mortem deamination rates without needing a reference alignment:

<a id="eq:kmer-dmg"></a>
$$
p_{\mathrm{dmg}, l}(d) \;=\; \delta_0 + \delta_{\max} \exp(-\lambda_{\mathrm{dmg}}\, d),
$$

yielding both the library's nucleotide error rate $e_l$, depth $\mu_l$, Beta-Binomial overdispersion $\phi_l$, and $5'\,\mathrm{C}\!\to\!\mathrm{T}$ / $3'\,\mathrm{G}\!\to\!\mathrm{A}$ damage matrix $E_l$. For cDBG construction, `arrg-kmer` integrates the upstream `ggcat` binary [[Cracco and Tomescu, 2023](#ref-cracco2023)] (and provides a pure-Rust fallback builder for small cohorts) using a **three-layer factorized color model**: atomic sequence-origin colors (`ind:H1`, `ind:PS_k:A`, `ind:U`) inside the cDBG, an $O(1)$ `color_set_id` bitset rollup DAG in SQLite for population/taxon queries, and a mutable Parquet phase overlay so iterative phasing never triggers a graph rebuild.

<a id="sec-kmer-usage"></a>
### 8.4 Usage (Including Pipes, Zstd & Organellar Sidecars)

**Tagging sidecar FASTAs during catalog construction and streaming Zstd/stdin reads through catalog.mphf.**
```bash
# Build cDBG using external ggcat binary and tag organellar/contaminant sidecars
arrg build-catalog --workspace cohort.arrg --k 31 --use-ggcat \
  --organellar-fasta cp_mt.fa --contaminant-fasta extra_contam.fa --threads 8

# Stream reads directly from stdin, FIFO, plain, .gz, or .zst into frozen catalog.mphf
arrg-prep run --sra SRR0000001 --kraken-db /data2/db --out-endogenous - | \
  arrg ingest --workspace cohort.arrg --library-id LIB_T3_HERB1 --reads - --threads 4
```

Internally, `FastxReader::from_reader` sniffs gzip (`1f 8b`) and Zstd (`28 b5 2f fd`) magic bytes via `BufReader::fill_buf` without reopening the input, enabling zero-buffer Unix pipes, FIFOs, and `-` standard input. `CatalogStreamScanner` now provides `scan_reader`, `scan_path_or_stdin`, `process_read_with_qual` (masking low-Phred bases to `N` using a reusable scratch buffer), and `merge` so Rayon workers accumulate counts in parallel and fold cleanly without locking.

<a id="sec-kmer-comp"></a>
### 8.5 Relation to Existing K-mer Engines & Novel Extensions

`arrg-kmer` adapts the fast partitioned MPHF architecture of `PTRHash` [[Groot Koerkamp, 2025](#ref-grootkoerkamp2025)] and `PTHash` [[Pibiri and Trani, 2021](#ref-pibiri2021)], pairs with `GGCAT` [[Cracco and Tomescu, 2023](#ref-cracco2023)] (avoiding the memory overhead of storing every metadata hierarchy inside raw color bitvectors as in unfactorized `Bifrost` [[Holley and Melsted, 2020](#ref-holley2020)] or `KMC3` [[Kokot et al., 2017](#ref-kokot2017)]), and adds reference-free anchor-flank damage calibration conceptually analogous to `mapDamage2` [[Jonsson et al., 2013](#ref-jonsson2013)] plus an organellar/contaminant sidecar.

<a id="sec-cbc"></a>
## 9 Knots, Colinear Blocks & the Split-Only Homology Axis (arrg-cbc)

<a id="sec-cbc-intro"></a>
### 9.1 Taming Repeat Tangles Without Reference Collapse

Raw de Bruijn graphs of plant genomes are dense webs of short unitigs, sequencing tips, collapsed paralogs, and multi-megabase repeat tangles. `arrg-cbc` (Colinear Block Constructor) transforms a noisy colored cDBG into clean, evolutionary-scale homologous segments (`segments.parquet`), contracts unresolvable repeats into typed `KNOT` nodes, maps blocks onto every Tier 1 assembly via standard PAF, and projects macro-synteny onto a Linear Consensus Path (LCP).

> **Graph Topology & Macro-Synteny Terms**
>
> - **Snarl / Ultrabubble**: A minimal 2-connected subgraph bounded by clean entry and exit portal unitigs, isolating variation or repeat tangles from the surrounding backbone.
> - **Knot (KNOT Node)**: A contracted snarl whose internal topology exhibits a repeat singularity---caused by centromeres, rDNA arrays, or nested LTR retrotransposons.
> - **TIGHT vs. DARK_SPAN Adjacency**: A `TIGHT` edge is a base-resolved `head`/`tail` join between consecutive `cbc` blocks; a `DARK_SPAN` edge bridges two syntenic blocks across an intervening contracted knot or masked TE island while recording each haplotype's physical gap $L_{\mathrm{dark},i}$.

<a id="sec-cbc-why"></a>
### 9.2 Why Explicit Knot Quarantine Beats Aggressive Pruning

Two pitfalls plague graph-based pangenomics in plants: (1) filtering high-frequency $k$-mers before graph assembly shatters chromosomes into thousands of disconnected fragments at every transposable element, destroying syntenic order; and (2) filtering low-frequency $k$-mers by cohort count ($\mathrm{AC} \ge 2$) destroys rare singletons and skews the site frequency spectrum (SFS). `arrg-cbc` solves both: it preserves boundary portals around repeats via snarl contraction and preserves true singletons via a within-library likelihood ratio test.

<a id="sec-cbc-alg"></a>
### 9.3 Snarl Contraction, SFS-Safe QC & Dynamic-Programming Segmentation

**1. Knot Detection and 2-Stage Classification:** A snarl subgraph $H$ is contracted into a `KNOT` node whenever any of three order parameters crosses its singularity threshold: (i) exact Tier 1 haploid self-multiplicity $m_{\mathrm{self}}(u) > 1$ (a single phased chromosome traverses unitig $u$ at least twice), (ii) high cyclomatic density $(|E(H)| - |V(H)| + 1)/|H|$ or cross-chromosome color mixing, or (iii) normalized depth jump $\hat{c}(u) = d(u)/\mu_{\mathrm{hap}} > \tau_{\mathrm{copy}}$. Deduplicated knot unitigs are classified against `--repeat-fasta` by fast spaced-17 minimizer sketch + monomer periodicity detection followed by banded local alignment into `telomere`, `centromere_sat`, `rDNA`, `LTR_TE`, `DNA_TE`, or `segdup`.

**2. SFS-Safe Graph QC:** Instead of cohort frequency filtering, simple clean bubbles are retained if supported by $\ge 1$ Tier 1 haplotype or if at least one Tier 2 library passes a within-library Beta-Binomial/Poisson likelihood ratio test comparing heterozygote depth ($\mu_l/p_i$) against sequencing error ($e_l$). Conversely, collapsed paralogs are quarantined from the *upper* tail (excess total depth, severe Hardy--Weinberg heterozygote excess, or $> p_i$ read-backed haplotypes per individual), and Tier 1/2 contributors are recorded in `discovery_cohort_mask`.

**3. 1D DP Block Segmentation & LCP:** Candidate colinear blocks $\beta$ receive a six-term quality score $Q(\beta)$ rewarding path coherence, anchor consistency, assembly synteny, and graph informativeness while penalizing topological complexity and discordance (respecting optional GFF3 gene + flank boundaries). Exact 1D dynamic programming selects partition $\mathcal{B}$:

<a id="eq:cbc-dp"></a>
$$
\max_{\mathcal{B}} \left( \sum_{\beta \in \mathcal{B}} Q(\beta) \;-\; \gamma_{\mathrm{seg}} |\mathcal{B}| \right),
$$

Finally, Tier 1 walks across non-knot blocks induce weighted macro-adjacencies (`TIGHT` and `DARK_SPAN`). Solving a greedy heavy-edge + minimum-feedback-arc ordering produces the Linear Consensus Path (LCP) with polymorphic insertions placed inline at their dominant attachment junction, exported as `crosswalk.paf.gz`, `consensus.fa.gz`, `consensus.agp`, and `consensus_segments.bed`.

<a id="sec-cbc-usage"></a>
### 9.4 Usage

**Running knot contraction, SFS-safe QC, DP segmentation, PAF crosswalk, and LCP construction.**
```bash
arrg build-catalog --workspace cohort.arrg \
  --k 31 \
  --repeat-fasta repeats.fasta \
  --gff3 genes.gff3 \
  --chrom chr1 \
  --threads 8
```

<a id="sec-cbc-comp"></a>
### 9.5 Relation to Pangenome Graph Builders & Novel Extensions

Snarl decomposition in `arrg-cbc` draws directly on the superbubble/ultrabubble theory implemented in `vg` [[Paten et al., 2018](#ref-paten2018)], while path layout and coordinate translation draw from `ODGI` [[Guarracino et al., 2022](#ref-guarracino2022)], `SibeliaZ` [[Minkin and Medvedev, 2020](#ref-minkin2020)], `PGGB` [[Garrison et al., 2024](#ref-garrison2024)], `Minigraph-Cactus` [[Hickey et al., 2024](#ref-hickey2024)], and `minimap2` PAF conventions [[Li, 2018](#ref-li2018)]. Novel extensions include exact Tier 1 self-multiplicity singularity detection, the SFS-safe within-library bubble LRT + upper-tail paralog filter, and the two-scale `TIGHT`/`DARK_SPAN` macro-synteny model.

<a id="sec-graphmark"></a>
## 10 Reference-Free Marker Discovery, CELF Signatures & Dual GLs (arrg-graphmark)

<a id="sec-gm-intro"></a>
### 10.1 Turning Graph Bubbles into Calibrated Likelihoods

`arrg-graphmark` turns colinear graph blocks into a compact, statistically calibrated genotyping catalog and computes strictly evidence-only genotype log-likelihoods $\ell_{i,l}(g)$ for every assay tier---including legacy single-reference VCF cohorts (Tier 5).

> **Signature Selection & Genotyping Terms**
>
> - **Lazy $k$-Escalation**: Selectively expanding flanking $k$-mer length ($k_1 \to k_2$) only around tangled non-knot loci rather than inflating $k$ genome-wide.
> - **CELF (Cost-Effective Lazy Forward)**: A max-heap submodular optimization algorithm exploiting diminishing marginal gains to produce the exact greedy signature subset in a fraction of naive $O(|\mathcal{V}|^2)$ evaluations.
> - **Fragment-Decorrelated Blocks**: Partitioning a locus's signatures into $U$ spatial blocks separated by at least the library's upper fragment length so fragment-level presence/absence indicators are conditionally independent.

<a id="sec-gm-why"></a>
### 10.2 Why Non-Redundant Signatures Matter Across Assay Tiers

Counting every $k$-mer on every bubble arm wastes memory and introduces correlated multi-counting when multiple $k$-mers sit on the same short sequencing read. `arrg-graphmark` prunes weak candidates and uses CELF to select minimal, fragment-spaced, non-redundant signatures. For ancient/herbarium reads, explicit $4 \times 4$ damage matrices $E_l$ prevent $\mathrm{C}\!\to\!\mathrm{T}$ damage from producing false heterozygotes, while Tier 5 VCF ingestion unlocks thousands of legacy resequencing samples for structural imputation without letting reference bias infect the graph.

<a id="sec-gm-alg"></a>
### 10.3 Lazy k-Escalation, Submodular CELF & Evidence-Only GL Models

At each non-knot locus, Stage 1 filters candidates by uniqueness ($\tau_{\mathrm{uniq}}$), detectability ($\tau_{\mathrm{det}}$), and discrimination ($\tau_{\mathrm{disc}}$) (plus optional GC\% and melting-temperature $T_m$ constraints in wet-lab assay design mode). Stage 2 uses CELF lazy-greedy optimization [[Leskovec et al., 2007](#ref-leskovec2007)] to maximize the redundancy-penalized submodular objective:

<a id="eq:gm-celf"></a>
$$
F(S) \;=\; \sum_{k \in S} I(k) \;-\; \gamma_{\mathrm{red}} \sum_{\substack{\{k_a, k_b\} \subseteq S \\ k_a \neq k_b}} R(k_a, k_b), \qquad |S| \le M_{\max}.
$$

For genotyping individual $i$ (ploidy $p_i$, dosage $g \in \{0, \dots, p_i\}$), two evidence-only $\mathrm{GL}$ models (full equations in Appendix C) are available: (1) a **Beta-Binomial molecule-count model** parameterized by expected alternate observation probability $f_l(g)$ (incorporating dosage $g/p_i$, error $e_l$, allelic bias $b$, contamination $c_l$, and damage $E_l$) and overdispersion $\phi_l$; and (2) a **decorrelated signature-block detection model** summing $\sum_{u=1}^U \log P(Y_{u,l} \mid g; \mu_l, r_u, e_l, E_l, c_l, q_l)$ for low-coverage Tier 3 libraries. Combining normalized block depth with allelic balance yields a ploidy/aneuploidy LRT over $p \in \{1, 2, 3, 4\}$.

For **Tier 5 external VCF/BCF/gVCF**, records are lifted onto the reference color via `crosswalk.paf.gz`. Calling `PL`/`GL` (or `AD` with reference-bias parameter $b_{\mathrm{vcf}} = 0.53$) populates `genotype_evidence`, while uncallable regions outside `--callable-bed`, non-reference insertions (`SEG_ins`), and SV breakpoints strictly emit $\ell_{i,m}(g) = 0.0$.

<a id="sec-gm-usage"></a>
### 10.4 Usage

**Tier 5 VCF ingestion and CELF wet-lab signature design.**
```bash
# Ingest a Tier 5 single-reference VCF with explicit callable BED mask
arrg ingest --workspace cohort.arrg \
  --library-id LIB_T5_EXTERNAL \
  --vcf legacy_cohort.vcf.gz \
  --callable-bed callable_sites.bed.gz

# Run CELF wet-lab diagnostic/bait panel designer
arrg design assay --workspace cohort.arrg --max-signatures 24 --output assay_panel.json
```

<a id="sec-gm-comp"></a>
### 10.5 Relation to Reference-Free Genotypers & Novel Extensions

`arrg-graphmark` shares pangenome $k$-mer genotyping goals with `PanGenie` [[Ebler et al., 2022](#ref-ebler2022)] and probabilistic $\mathrm{GL}$ rigor with `ANGSD` [[Nielsen et al., 2011](#ref-nielsen2011), [Korneliussen et al., 2014](#ref-korneliussen2014)]. It extends both by introducing CELF submodular signature selection [[Leskovec et al., 2007](#ref-leskovec2007)], damage-aware decorrelated block likelihoods for herbarium DNA, ploidy diagnostics, and callable-masked Tier 5 VCF ingestion.

<a id="sec-polarize"></a>
## 11 Multi-Outgroup Ancestral Polarization (arrg-polarize)

<a id="sec-pol-intro"></a>
### 11.1 Orienting Alleles and Rearrangements in Evolutionary Time

Knowing whether an allele or structural variant is *ancestral* or *derived* is essential for rooting local ARGs, computing unfolded site frequency spectra (SFS), and distinguishing derived insertions from ancestral deletions. `arrg-polarize` performs both sequence and structural polarization across $1 \dots M$ outgroup genomes as a clean post-`cbc` / pre-`arrg-tree` stage.

> **Phylogenetic Polarization Terms**
>
> - **Outgroup Ambiguity Bitmask**: A 4-bit DNA mask (or $K$-bit allele mask) representing exact heterozygous or missing states at an outgroup tip, marginalized analytically by Felsenstein pruning rather than discarding sites.
> - **Unfolded SFS Prior ($\Phi_{n,k}$)**: Empirical Bayes prior probability that a polymorphism of sample size $n$ has derived allele count $k$, learned jointly across the genome via EM to shrink rare variants without relying on a flat 50:50 prior.
> - **Consensus-Allele Bias**: Error introduced when aligning an outgroup solely to a single linear reference base and scoring non-reference alleles as mismatches; prevented here by scoring the aligned outgroup slice against every candidate allele in `alleles.parquet`.

<a id="sec-pol-why"></a>
### 11.2 Why Multiple Outgroups Prevent Polarization Bias

Placing a diverged outgroup ($\sim 10\%$ sequence divergence) directly inside a $k=31$ colored de Bruijn graph shatters unitigs because $0.9^{31} \approx 3.8\%$ exact $k$-mer match survival breaks collinearity. Running outgroup integration after `cbc` aligns outgroups syntenically onto the Linear Consensus Path, rejects ancient WGD paralogs via colinear chaining, accounts for unequal plant GC content via `HKY85`, and polarizes structural inversions and PAVs at the same time.

<a id="sec-pol-alg"></a>
### 11.3 HKY85 Pruning, EM Empirical Bayes SFS & SV Polarity

Heavily inspired by `est-sfs` [[Keightley and Jackson, 2018](#ref-keightley2018)] and `est-sfs-go` [[Grassa, 2026](#ref-grassa2026)], `arrg-polarize` generalizes the 4-taxon framework to arbitrary $M \ge 1$ outgroups along either a user Newick tree or an automatic unrooted ladderized topology $(((F, O_1), O_2), \dots, O_M)$ with $2M - 1$ branches ($d_0, \dots, d_{2M-2}$):

1. **Syntenic Chaining & Unbiased Allele Scoring:** Aligns each outgroup to `consensus.fa` with `minimap2 -x asm20 --cs` [[Li, 2018](#ref-li2018)] (or ingests `AnchorWave` PAFs [[Song et al., 2022](#ref-song2022)]), chains colinearly across `cbc` blocks, and aligns each outgroup's slice locally against all candidate alleles in `alleles.parquet`.
2. **Stage 1 — ML Branch Lengths & $\kappa_{\mathrm{ts/tv}}$:** Aggregates unique site configurations over Tier 1/2 `discovery_cohort_mask` (integrating soft focal allele counts from prior-free $\mathrm{GL}$s) and optimizes $\theta = (\log d_0, \dots, \log d_{2M-2}, \log \kappa)$ via log-space Nelder--Mead simplex under exact Felsenstein pruning [[Felsenstein, 1981](#ref-felsenstein1981)] and closed-form `HKY85` [[Hasegawa et al., 1985](#ref-hasegawa1985)], `K80` [[Kimura, 1980](#ref-kimura1980)], or `JC69` [[Jukes and Cantor, 1969](#ref-jukes1969)] transition matrices (Appendix C).
3. **Stage 2 — EM Unfolded SFS Prior:** Freezes $\hat{\theta}$ and learns Empirical Bayes prior $\Phi_{n,k}$ via Expectation--Maximization [[Dempster et al., 1977](#ref-dempster1977)] with a $10^{-8}$ Dirichlet pseudocount until relative log-likelihood improvement drops below $10^{-6}$.
4. **Stage 3 — Posterior Sequence & Structural Polarization:** Computes $P(A_m = a \mid X_m, \hat{\theta}, \hat{\Phi})$ in parallel, storing `ancestral_prob_json` and `polarization_source`, and applies 2-state Felsenstein pruning over syntenic extremity pairs to classify inversions (`Std` vs `Inv`) and PAVs (derived insertion vs derived deletion). Unaligned segments retain explicit `inferred_no_outgroup` / `spatial_arg_inherited` flags.

<a id="sec-pol-usage"></a>
### 11.4 Usage

**Multi-outgroup polarization CLI options.**
```bash
# Multi-outgroup HKY85 + Empirical Bayes SFS polarization (3 outgroups)
arrg polarize --workspace cohort.arrg \
  --outgroup outgroup_1.fa --outgroup outgroup_2.fa --outgroup outgroup_3.fa \
  --model hky85 --tree ladder --threads 8

# Custom Newick topology with precomputed AnchorWave/minimap2 PAFs
arrg polarize --workspace cohort.arrg \
  --outgroups og1.fa,og2.fa,og3.fa,og4.fa \
  --paf og1.paf --paf og2.paf --paf og3.paf --paf og4.paf \
  --tree "((focal,og1),(og2,(og3,og4)));" --model hky85
```

<a id="sec-pol-comp"></a>
### 11.5 Relation to est-sfs / est-sfs-go & Novel Extensions

`arrg-polarize` adapts the exact ambiguity-marginalizing Felsenstein pruning, closed-form HKY85 matrix exponentials, log-space Nelder--Mead optimization, and EM unfolded SFS prior of `est-sfs-go` [[Grassa, 2026](#ref-grassa2026)] (itself extending `est-sfs` [[Keightley and Jackson, 2018](#ref-keightley2018)] and complementing tree-based `Ancestree`). Beyond `est-sfs-go`, `arrg-polarize` supports arbitrary $1 \dots M$ outgroup counts and Newick trees, integrates soft prior-free $\mathrm{GL}$ counts from discovery cohorts, performs unbiased multi-allele bubble scoring, and polarizes structural rearrangements and PAVs using syntenic block chains.

---

<a id="part-inference"></a>
# Part IV — Copying, Genealogy, Reconciliation & Recombination Maps

<a id="sec-ls"></a>
## 12 Structure-Aware Copying, Pedigrees & Diploid Phasing (arrg-ls)

<a id="sec-ls-intro"></a>
### 12.1 Li-Stephens Copying That Respects Karyotypes

`arrg-ls` generalizes the classical Li--Stephens haplotype copying hidden Markov model (HMM) [[Li and Stephens, 2003](#ref-li2003)] onto structurally rearranged genomes. Rather than assuming a homogeneous switching rate across all haplotypes, it models copying via an interval-integrated continuous-time Markov chain (CTMC) whose switching rates depend on structural karyotype compatibility ($\Delta M_t(G_k, G_{k'})$), exploits arrangement-class lumpability to run in $O(K_t^2 + N)$ per interval, guards against circular confirmation bias via family-excluded LOO reliability gating, and performs exact/certified diploid phasing across long reads, Hi-C contacts, and plant pedigrees.

> **Haplotype Copying & Phasing Terms**
>
> - **Arrangement Class ($\mathcal{C}_a$)**: A local structural karyotype group (e.g., Standard, Inverted, or Insertion-carrying; typically $K_t \in \{1,2,3\}$) within which all panel haplotypes share identical switching rates.
> - **Lumpable CTMC**: A Markov generator $\tilde{Q}_t = -D + U \Omega V^\top$ whose $N \times N$ matrix exponential collapses analytically to diagonal retention $e^{-d_a}$ plus a small $K_t \times K_t$ class jump kernel $M_K$.
> - **Dual Decomposition**: An optimization method splitting a hard global MAP phasing objective into Subproblem 1 (exact diploid Viterbi chain) and Subproblem 2 (panel-independent read/Hi-C/Mendelian factor graph) coupled by Lagrange multipliers $\lambda_t$, certifying global optimality when $\mathrm{gap} = 0$.

<a id="sec-ls-why"></a>
### 12.2 Why Karyotype Awareness Eliminates False Switches

Standard imputation tools (`GLIMPSE2`, `SHAPEIT5`) ignore inversion suppression, allowing a target haplotype to jump freely between Standard and Inverted panel donors and blurring low-coverage priors. In `arrg-ls`, suppressed $\Delta M_t(\mathrm{Std}, \mathrm{Inv})$ traps copying within the correct structural clade, enabling accurate imputation of inversion karyotypes and non-reference `SEG_ins` presence/absence even from $0.5\times$ skim WGS or reference-aligned Tier 5 SNPs.

<a id="sec-ls-alg"></a>
### 12.3 Lumpable CTMC Kernels, Family-LOO Gates & Dual Decomposition

On interval $\Delta_t = [x_t, x_{t+1})$, the integrated generator $\tilde{Q}_t$ has entries $\tilde{Q}_t(k, k') = \bar{\omega}_t(c(k), c(k'))\,\pi_{k'}$ ($k' \neq k$), where $\bar{\omega}_t(a, b) = \tau_{\mathrm{eff}}\,\Delta M_t(a, b)$. By Theorem A.1 (Appendix A), its exact matrix exponential is:

<a id="eq:ls-expm"></a>
$$
P_t(k, k') \;=\; e^{-d_{c(k)}}\,\delta_{k, k'} \;+\; M_{K,t}\big(c(k), c(k')\big)\,\frac{\pi_{k'}}{W_{c(k')}},
$$

computed without floating-point cancellation via uniformization plus nonnegative semigroup squaring (Appendix A, Algorithm A.1). Before running forward--backward, `pbwt_select_active_donors` prunes large panels via Positional Burrows--Wheeler Transform (PBWT) [[Durbin, 2014](#ref-durbin2014)] to the top-$N_{\mathrm{act}}$ donors while guaranteeing $\ge 2$ representatives per populated arrangement class and tilting $\pi_k$ for known relatives. A single forward--backward pass emits:

- **Emission-exclusive priors:** $\pi_i^{\mathrm{ARRG}}(g_{i,t})$ conditioned strictly on $D_{i,\setminus t}$ and $\mathcal{H}_{-\mathrm{fam}(i)}$;
- **Reliability gate:** Standardized LOO fit $\Delta_{\mathrm{gate}}(i) \to \alpha_i$ yielding $\tilde{\pi}_i = \alpha_i \pi_i^{\mathrm{ARRG}} + (1 - \alpha_i)\pi_{\mathrm{flat}}$, plus block-wise $\Delta_{\mathrm{gate}}(i, \beta)$ flagging ghost introgression or assembly chimeras;
- **LAI & ROH:** Class jump counts $\Xi_t^{\mathrm{jump}}(a,b)$ for structure-aware local ancestry inference (feeding `arrg-rmap` Source 3) and diagonal autozygosity ($k_1 = k_2$) $F_{\mathrm{ROH}}$ posteriors.

For phasing, `arrg-ls` supports three modes: (1) an exact $O(L)$ $2 \times 2$ Lander--Green meiosis-indicator HMM [[Lander and Green, 1987](#ref-lander1987)] (plus leakage state $\epsilon_{\mathrm{ped}} = 10^{-3}$) for phased-parent trios and selfed lines; (2) $\sqrt{L}$-checkpointed factored diploid Viterbi (Appendix B, Theorem B.1); and (3) Polyak dual decomposition [[Sontag et al., 2011](#ref-sontag2011)] coupling diploid Viterbi with long-read/Hi-C cis-trans factors and Mendelian trio factors $\psi_{\mathrm{Mendel}}$ to populate soft phase posteriors in `color_phase_overlay.parquet`.

<a id="sec-ls-usage"></a>
### 12.4 Usage

**Running arrg-ls independently on an ingested workspace.**
```bash
# Run structure-aware copying, family-LOO reliability gate, and phasing
arrg ls --workspace cohort.arrg --max-active-donors 32 --threads 8
```

<a id="sec-ls-comp"></a>
### 12.5 Relation to Copying/Phasing Engines & Novel Extensions

`arrg-ls` combines ideas from `Li & Stephens` [[Li and Stephens, 2003](#ref-li2003)], `PBWT` [[Durbin, 2014](#ref-durbin2014)], `GLIMPSE2` [[Rubinacci et al., 2023](#ref-rubinacci2023)], `SHAPEIT5` [[Hofmeister et al., 2023](#ref-hofmeister2023)], `HapCUT2` [[Edge et al., 2017](#ref-edge2017)], `WhatsHap` [[Martin et al., 2016](#ref-martin2016)], and `Ancestry_HMM` [[Corbett-Detig and Nielsen, 2017](#ref-corbett2017)]. Its primary novel contributions are the exact cancellation-free lumpable CTMC kernel for asymmetric structural switching, unified dual decomposition over LD + reads + plant Mendelian trios, and family-LOO reliability gating.

<a id="sec-tree"></a>
## 13 Local Genealogies & Cross-Block Tree Stitching (arrg-tree)

<a id="sec-tree-intro"></a>
### 13.1 Ancestral Trees Over Present-Only Leaf Sets

`arrg-tree` fills the local genealogy inference stage of the pipeline via a clean, pluggable `TreeEngine` interface. Its native Rust engine (`NativeArrgTreeEngine`) reuses `arrg-ls`'s lumpable forward--backward kernel to infer local genealogies directly from soft $\mathrm{GL}$ emissions over variable active-carrier leaf sets ($Z_{i,s} = 1$), dates internal nodes under heterochronous tip constraints ($a_u \ge 0$), samples local posterior topologies inside breakpoint clusters, and stitches blocks into a sorted `tskit` `ancestry.trees` file.

> **Genealogy Inference Terms**
>
> - **Active Carrier Leaf Set**: For segment $s$, only haplotypes with $P(Z_{h,s}=1) \ge 0.5$ participate in local coalescent clustering; $Z=0$ haplotypes remain isolated sample nodes.
> - **Localized Breakpoint Rethreading**: Running SINGER-style branch-and-time MCMC sampling strictly inside dirty breakpoint clusters ($\pm 3\ell_{\mathrm{out}}$) rather than over the whole genome.
> - **Block Stitching**: Reconciling shared internal nodes across adjacent `TIGHT` and `DARK_SPAN` boundaries when clade bipartitions and node times agree within coalescent tolerance.

<a id="sec-tree-why"></a>
### 13.2 Why Stitching Beats Naive Reference-Projected ARGs

External ARG tools require hard genotype calls, ignore structural switching suppression $\kappa(x)$, and choke when segments are present in only a subset of individuals. By building tree inference directly on top of `arrg-ls`, `arrg-tree` naturally honors hemizygous/PAV leaf masking, soft $\mathrm{GL}$ uncertainty, outgroup ancestral probabilities, and dated herbarium tips, while simultaneously supplying class-stratified branch exposures $\mathbb{E}[L_c(x)]$ and recombination counts $\mathbb{E}[N_{\mathrm{rec}}(x,c)]$ to `arrg-rmap`.

<a id="sec-tree-alg"></a>
### 13.3 Soft-GL Painting, Heterochronous Dating & Breakpoint MCMC

Per dirty colinear block $\beta$, `NativeArrgTreeEngine` executes five steps: (1) filter active carriers ($Z=1$); (2) run asymmetric haploid `lumpable_forward_backward_haploid` across active carriers to form an asymmetric copying distance matrix; (3) construct a rooted binary topology via heterochronous-aware agglomerative clustering enforcing $t_{\mathrm{parent}} > \max(t_a, t_b, a_u)$; (4) update internal node coalescence times via variational-Gamma Poisson mutational + coalescent updates weighted by `arrg-polarize` ancestral probabilities (propagating root-clade constraints spatially into adjacent unaligned blocks); and (5) inside dirty breakpoint clusters, run localized SINGER-style MCMC branch rethreading to estimate class exposures:

<a id="eq:tree-exposure"></a>
$$
\hat{r}(x \mid c) \;=\; \frac{\mathbb{E}[N_{\mathrm{rec}}(x, c)]}{\Delta x \, \mathbb{E}[L_c(x)]}.
$$

<a id="sec-tree-usage"></a>
### 13.4 Usage

**Running native or external TreeEngine adapters.**
```bash
# Native structure-aware engine (default)
arrg tree --workspace cohort.arrg --engine native --mcmc-samples 16 --seed 42

# External Python adapters (tsinfer+tsdate or SINGER)
arrg tree --workspace cohort.arrg --engine tsinfer
```

<a id="sec-tree-comp"></a>
### 13.5 Relation to tsinfer, tsdate & SINGER

`arrg-tree` synthesizes the asymmetric Li--Stephens tree-building paradigm of `Relate` [[Speidel et al., 2019](#ref-speidel2019)], the variational-Gamma heterochronous dating of `tsdate` [[Wohns et al., 2022](#ref-wohns2022)], and the branch-and-time MCMC rethreading of `SINGER` [[Deng et al., 2025](#ref-deng2025)] (alongside adapter support for `tsinfer` [[Kelleher et al., 2019](#ref-kelleher2019)] and `SINGER`, and conceptual kinship with `ARGweaver` [[Rasmussen et al., 2014](#ref-rasmussen2014)] and `Threads` [[Gunnarsson et al., 2024](#ref-gunnarsson2024)]). Its distinguishing extension is native coupling to structure-conditioned $\kappa(x)$, variable $Z=0/1$ leaf sets, and `DARK_SPAN` stitching.

<a id="sec-reconcile"></a>
## 14 Structural Reconciliation, Coordinate Liftover & Experimental Design (arrg-reconcile)

<a id="sec-rec-intro"></a>
### 14.1 Placing Rearrangements Onto Evolutionary Branches

`arrg-reconcile` infers Layer 2 genome architecture on top of Layer 1 local trees and powers three downstream utilities: (1) tree-reconciled PAV/copy-number inference (`segment_states.parquet`, `segment_ancestry.parquet`), (2) extremity adjacency reconciliation placing structural rearrangements onto ARG branches with herbarium-bounded origin times (`rearrangements.parquet`), and (3) multi-assembly coordinate liftover plus Expected Information Gain (EIG) experimental design.

> **Structural Reconciliation & Design Terms**
>
> - **Dollo vs. Birth--Death PAV Model**: Dollo dynamics model complex single-origin insertions that can be lost but not independently regained; reversible birth--death models integer copy-number evolution $C_{i,s} \in \{0 \dots C_{\max}\}$ for TEs and segmental duplications.
> - **Extremity Adjacency**: A link between oriented segment endpoints (e.g. `SEG_1:tail`--`SEG_3:tail`) whose evolutionary gains/losses along a tree reveal inversions, deletions, insertions, and translocations.
> - **EIG per Dollar ($U(i,a)$)**: Expected Shannon entropy reduction in structural posteriors divided by assay cost $c_a$, ranking which sample and sequencing assay (or cross or herbarium voucher) resolves the most ambiguity per USD.

<a id="sec-rec-why"></a>
### 14.2 From Posterior Uncertainty to Next-Dollar Sequencing Decisions

Calling structural variants per sample independently ignores shared ancestry and cannot place when an inversion or insertion arose. Reconciling adjacencies onto the local ARG pools weak junction evidence across related haplotypes, converts dated herbarium tips into hard minimum-age bounds on structural events, lets users lift BED/GFF3/bedGraph tracks across any pair of assemblies via `crosswalk.paf.gz`, and tells experimentalists which accession, cross, or museum voucher to sequence next.

<a id="sec-rec-alg"></a>
### 14.3 Dollo/Birth-Death Pruning, DeCoSTAR DP & EIG/USD Ranking

Under the joint PAV model $P(D_s, Z_s \mid \mathcal{T}_s, \theta) = P(D_s \mid \mathcal{T}_s, Z_s)\,P(Z_s \mid \mathcal{T}_s)$, Felsenstein upward--downward tree pruning integrates depth and junction $\mathrm{GL}$s at tips. Across breakpoint clusters, DeCoSTAR-style dynamic programming reconciles oriented `head`/`tail` extremities and assigns branch-placed events with posterior density $P(t_E \mid \mathcal{T}_c, D_c)$ truncated strictly below by $t_{\min} = \max_{u \in \mathrm{carriers}} a_u$. For experimental prioritization, `eig_design` evaluates [[Lindley, 1956](#ref-lindley1956)]:

<a id="eq:rec-eig"></a>
$$
U(i, a) \;=\; \frac{\mathrm{EIG}(i, a)}{c_a} \;=\; \frac{1}{c_a}\Big[ H(\Theta_{\mathrm{struct}} \mid D) - \mathbb{E}_{Y_{i,a} \sim P(\cdot \mid D)}\big[ H(\Theta_{\mathrm{struct}} \mid D, Y_{i,a}) \big] \Big].
$$

<a id="sec-rec-usage"></a>
### 14.4 Usage

**Reconciliation, PAF crosswalk liftover, and EIG experimental design commands.**
```bash
# Reconcile PAV/CNV states, adjacencies, and rearrangements
arrg reconcile --workspace cohort.arrg --chrom chr1

# Lift BED/GFF3/bedGraph coordinates between assemblies or homology axis
arrg liftover --workspace cohort.arrg \
  --from-asm axis --to-asm chr1 --format bed --input features.bed --output lifted.bed

# Rank sequencing assays, crosses, or herbarium specimens by EIG/USD
arrg design sequencing --workspace cohort.arrg --budget 500 --output design_seq.json
arrg design herbarium  --workspace cohort.arrg --budget 300 --output design_herb.json
```

<a id="sec-rec-comp"></a>
### 14.5 Relation to DeCoSTAR & Structural Callers

Extremity adjacency DP in `arrg-reconcile` is directly inspired by `DeCoSTAR` [[Duchemin et al., 2017](#ref-duchemin2017)], while liftover generalizes coordinate projection across pangenome crosswalks similarly to `ODGI` [[Guarracino et al., 2022](#ref-guarracino2022)]. Unlike `DeCoSTAR`, which reconciles gene trees against species trees, `arrg-reconcile` operates on recombination-aware population ARGs, enforces herbarium minimum-age bounds, and integrates Lindley-style Bayesian experimental design [[Lindley, 1956](#ref-lindley1956)].

<a id="sec-rmap"></a>
## 15 Five-Source Recombination Maps & Identifiability (arrg-rmap)

<a id="sec-rmap-intro"></a>
### 15.1 Separating Baseline Crossover Rates from Structural Suppression

`arrg-rmap` estimates structure-conditioned recombination rates directly on segment interiors and `TIGHT`/`DARK_SPAN` macro-adjacencies while explicitly separating *statistical estimation* from *structural identifiability*.

> **Recombination Map & Identifiability Terms**
>
> - **Structural Identifiability**: Whether data modalities uniquely determine each factor in $r_0(x)\,\kappa(x)\,\eta$ or leave reciprocal scaling ridges (e.g. $4N_e r_0$ from LD alone).
> - **NCO vs. Crossover**: Non-crossover gene conversion (NCO) creates short ($\sim 0.1$--$2\,\mathrm{kb}$) tract switches inside inversions that mimic double crossovers if not modeled by a transient NCO HMM state.
> - **Haldane--Waddington Transitions**: Exact multi-generation selfing probabilities over $\{AA, Aa, aa\}$ accounting for genetic map expansion in F2, S1, and RIL plant populations.

<a id="sec-rmap-why"></a>
### 15.2 Why Identifiability Must Be Tracked Explicitly

LD-based rate estimators (`LDhat`, `pyrho`) estimate only $4N_e r$, confounding baseline recombination with demography and failing across inversions where heterokaryotypes suppress crossing-over. Conversely, F2 maps measure absolute Morgans ($r_0$) but have coarse megabase bins. `arrg-rmap` fuses up to five complementary data sources into one hierarchical model and uses the Fisher information matrix to report which parameters are anchored versus confounded.

<a id="sec-rmap-alg"></a>
### 15.3 Composite Rate Model, NCO Meiosis HMM & Schur Complements

`arrg-rmap` factorizes the effective recombination rate between karyotypes $G_i, G_j$ as:

<a id="eq:rmap-main"></a>
$$
r(x, G_i, G_j) \;=\; r_0(x)\,\kappa(x; G_i, G_j)\,\eta,
$$

where $\kappa = 1$ on colinear pairs, $\kappa = 0$ across hemizygous insertions, and inside an inversion heterokaryotype:

<a id="eq:rmap-kappa"></a>
$$
\kappa(x) \;=\; \kappa_{\min} + (\kappa_{\max} - \kappa_{\min})\!\left(1 - e^{-d(x)/\ell_{\mathrm{in}}}\right),
$$

relaxing smoothly to $1$ externally over scale $\ell_{\mathrm{out}}$. Joint MAP + Laplace optimization integrates (1) PAF-lifted external genetic maps, (2) family-LOO class-stratified ARG exposure from `arrg-tree`, (3) admixture LAI switch counts from `arrg-ls`, (4) genomic/`KnotClass` covariate priors, and (5) a 4-state crossover + transient NCO meiosis HMM [[Lander and Green, 1987](#ref-lander1987)] (plus Haldane--Waddington selfing transitions [[Haldane and Waddington, 1931](#ref-haldane1931)] and Transmission Ratio Distortion $\chi^2$ scans). Schur-complement diagnostics tag every interval as `ANCHORED`, `CONFOUNDED_NE`, `CONFOUNDED_ADM_TIME`, or `PRIOR_ONLY`.

<a id="sec-rmap-usage"></a>
### 15.4 Usage

**Fitting the 5-source recombination map and emitting HapMap/BedGraph outputs.**
```bash
arrg rmap --workspace cohort.arrg \
  --genetic-map f2_genetic_map.tsv \
  --chrom chr1
```

<a id="sec-rmap-comp"></a>
### 15.5 Relation to pyrho, LDhat & Recombination Estimators

`arrg-rmap` extends fine-scale LD/ARG estimators such as `LDhat` [[McVean et al., 2004](#ref-mcvean2004)], `pyrho` [[Spence and Song, 2019](#ref-spence2019)], and `ReLERNN` [[Adrion et al., 2020](#ref-adrion2020)] by conditioning rates explicitly on structural karyotype $\kappa(x; G_i, G_j)$, attaching $\Delta M_{0,t}$ to `TIGHT`/`DARK_SPAN` homology intervals, separating NCOs from double crossovers in plant crosses, and automating Schur-complement identifiability auditing.

---

<a id="part-orch"></a>
# Part V — Orchestration, Interfaces & Mathematical Appendices

<a id="sec-epoch"></a>
## 16 Incremental Epoch Updates & Coordinate Ascent (arrg-epoch)

<a id="sec-epoch-intro"></a>
### 16.1 Growing Cohorts Without Rebuilding the World

`arrg-epoch` orchestrates incremental cohort growth across immutable releases called *epochs* ($E_1, E_2, \dots, E_n$). Instead of recomputing the entire pangenome whenever a new sequencing batch arrives, it separates fast-lane streaming from slow-lane graph updates, tracks causal dependencies via a SHA-256 directed acyclic graph ($\mathcal{G}_{\mathrm{dep}}$), enforces split-only homology coordinates (`AxisLedger`), and drives the cross-fitted generalized EM loop.

> **Incremental Epoch Terms**
>
> - **Fast Lane vs. Slow Lane**: Fast-lane libraries stream against the frozen MPHF catalog without changing graph topology; slow-lane promotion triggers local residual assembly and block re-segmentation.
> - **Novelty Mass ($\nu_l$) & KDE Gate**: Nuclear fraction of high-support non-catalog $k$-mers, compared against a boundary-reflected Gaussian KDE null of depth/damage-matched LOO samples at cutoff $\tau_\nu$.
> - **Four Parallelism Tiers**: Tier 1 streaming per library; Tier 2 embarrassingly parallel per colinear block ($\mathcal{B}_{\mathrm{dirty}}$); Tier 3 neighborhood breakpoint clusters ($\mathcal{C}_{\mathrm{dirty}}$); Tier 4 drift-gated global `arrg-rmap` updates.

<a id="sec-epoch-why"></a>
### 16.2 Fast-Lane Throughput With Auditable Slow-Lane Rebuilds

Botanical and breeding cohorts grow continuously as new accessions, skim-sequenced crosses, and herbarium vouchers are generated. Rebuilding an entire pangenome ARG from scratch on every batch is prohibitively slow and invalidates downstream coordinate references. `arrg-epoch` confines recomputation strictly to dirty descendants in $\mathcal{G}_{\mathrm{dep}}$ while preserving SHA-256-verifiable equivalence to a clean rebuild.

<a id="sec-epoch-alg"></a>
### 16.3 SHA-256 DAG Invalidation, KDE Admission & Split-Only AxisLedger

Every artifact $v \in V_{\mathrm{art}}$ carries a cryptographic digest:

<a id="eq:epoch-sha"></a>
$$
h(v) \;=\; \mathrm{SHA256}\!\left(\text{input digests},\; \text{parameters},\; \text{software version},\; \text{schema version}\right).
$$

An incoming non-Tier-5 library enters the slow lane if and only if $\nu_l > \tau_\nu$ or its junction reads contradict stored adjacencies. Affected components are updated under the **split-only coordinate rule**: existing segments subdivide in place, logical groupings update `group_id` without moving offsets, and novel sequence appends at the right tail. Cross-fitted coordinate ascent iterates over $\mathcal{B}_{\mathrm{dirty}}$ and $\mathcal{C}_{\mathrm{dirty}}$ (Appendix D, Algorithm D.1) until held-out LOO log-likelihood changes by $< \epsilon$, runs `validate_workspace`, and commits $E_n$.

<a id="sec-epoch-usage"></a>
### 16.4 Usage

**Incremental vs. clean-rebuild epoch execution.**
```bash
# Incremental epoch update (reuses cached blocks & SHA-256 digests)
arrg epoch --workspace cohort.arrg --callable-bed callable.bed --threads 8

# Force full clean rebuild for Stage D equivalence auditing
arrg epoch --workspace cohort.arrg --clean-rebuild --epoch-id epoch_clean
```

<a id="sec-epoch-comp"></a>
### 16.5 Relation to Workflow Engines & Novel Extensions

Content-addressed artifact invalidation in `arrg-epoch` parallels build systems such as Bazel or Nix, adapted specifically to statistical genomics where dependencies link graph blocks, $\mathrm{GL}$ shards, local trees, and breakpoint clusters while enforcing split-only `tskit` coordinate invariance and cross-fitted anti-circularity gates.

<a id="sec-cli-py-sim"></a>
## 17 Command-Line Interface, Python SDK & Simulation Benchmarks (arrg-cli, arrg_py, sim-bench)

<a id="sec-cli-intro"></a>
### 17.1 Three Doors Into the Same Engine

Three user-facing layers wrap the Rust engines: `arrg-cli` provides the single static binary `arrg` exposing all 16 subcommands (including `arrg prep`, complementing the standalone `arrg-prep` binary for pipeline use outside ARRG); `arrg_py` loads committed epochs directly into Python `tskit.TreeSequence` and `pyarrow.Table` / `pandas` dataframes plus `tsinfer`/`tsdate` and `SINGER` adapters; and `sim_bench` synthesizes coupled coalescent + structural ground-truth cohorts and multi-tier sequencing data.

> **SDK & Benchmark Terms**
>
> - **Stages A--E**: Benchmark stages isolating sequence-given-structure (A), decoupled structure (B), coupled inference (C), incremental vs. clean-rebuild equivalence (D), and low-coverage bidirectional imputation + LOO ablation (E).
> - **Regimes R5--R8**: Stress suites auditing panel mismatch fallback (R5), map misspecification (R6), F2/admixture identifiability (R7), and herbarium tip-age bounding under damage (R8).

<a id="sec-cli-why"></a>
### 17.2 Reproducible Pipelines, Interactive Inspection & Ground-Truth Audits

Researchers can drive reproducible pipelines from shell scripts via `arrg`, inspect trees and Parquet tables interactively in Jupyter via `arrg_py.open_epoch()`, and benchmark algorithmic changes against exact known ground truth using `sim_bench` [[Baumdicker et al., 2022](#ref-baumdicker2022), [Kendall and Colijn, 2016](#ref-kendall2016)].

<a id="sec-cli-usage"></a>
### 17.3 Python SDK & sim-bench Usage

**Loading an ARRG epoch via arrg_py and running sim_bench simulations.**
```python
from arrg_py import ArrgCli, open_epoch
from sim_bench import SimulationConfig, AssayConfig, simulate_cohort, generate_assays, run_protocol, ProtocolConfig

# 1. Inspect an existing committed workspace in Python
bundle = open_epoch("/tmp/my_cohort.arrg")
print("Epoch:", bundle.epoch_id, "Trees:", bundle.trees.num_trees)
markers_df = bundle.to_pandas("markers")
rmap_df = bundle.to_pandas("rate_map")
report = bundle.validate(strict=True)
assert report.is_valid

# 2. Simulate ground truth + multi-tier T1..T5 assays & 3 HKY85 outgroups
truth = simulate_cohort(SimulationConfig(total_length_bp=105_000, n_outgroups=3, seed=42))
assays = generate_assays(truth, "/tmp/sim_assays", AssayConfig(seed=101))

# 3. Run Stages A-E & Robustness Regimes R5-R8 with bootstrap CIs
proto = run_protocol(ProtocolConfig(n_replicates=5, seed=42))
```

<a id="sec-cli-comp"></a>
### 17.4 Relation to Existing Population-Genomics SDKs

`sim_bench` builds on `msprime` [[Baumdicker et al., 2022](#ref-baumdicker2022)] and `tskit` [[Kelleher et al., 2018](#ref-kelleher2018)] similarly to `stdpopsim`, extending standard coalescent simulation to coupled structural inversions, Dollo/recurrent insertions, reciprocal translocations, heterokaryotypic recombination suppression $\kappa(x)$, dated herbarium specimens with terminal deamination, organellar bycatch, callable-masked Tier 5 VCFs, and 3 GC-biased HKY85 outgroups evaluated via Kendall--Colijn distances [[Kendall and Colijn, 2016](#ref-kendall2016)] and proper scoring rules.

<a id="app-lumpable-ctmc"></a>
## Appendix A: Arrangement-Class Lumpable CTMC & Cancellation-Free Forward--Backward

Fix a homology-axis interval $\Delta_t = [x_t, x_{t+1})$ and active LOO panel $\mathcal{H}$ of size $N$ with positive weights $\pi_k > 0$ ($\sum_k \pi_k = 1$) partitioned into $K \ll N$ local arrangement classes $\mathcal{C}_1, \dots, \mathcal{C}_K$ via $c : \mathcal{H} \to \{1,\dots,K\}$, with class weights $W_a = \sum_{k \in \mathcal{C}_a} \pi_k > 0$ and exit rates $d_a = \sum_{b=1}^K \bar{\omega}(a,b) W_b$. Let $U_{k,a} = \mathbb{I}[c(k)=a]$, $V_{k,a} = \pi_k \mathbb{I}[c(k)=a]$, $\Omega_{a,b} = \bar{\omega}(a,b) \ge 0$, $W = \mathrm{diag}(W_1,\dots,W_K)$, $D_K = \mathrm{diag}(d_1,\dots,d_K)$, and $D = \mathrm{diag}(d_{c(1)},\dots,d_{c(N)})$. Then $\tilde{Q} = -D + U \Omega V^\top$.

**Theorem A.1 (Exact Lumpable Matrix Exponential):** Define $Q_K = -D_K + \Omega W$, $P_K = \exp(Q_K)$, and nonnegative jump kernel $M_K = P_K - \exp(-D_K) \in \mathbb{R}_{\ge 0}^{K \times K}$. Setting $\Pi = U W^{-1} V^\top$ and $\Pi^\perp = I_N - \Pi$ gives $D\Pi = \Pi D$ and $(-D\Pi^\perp)(U Q_K W^{-1} V^\top) = 0$, so $\exp(\tilde{Q}) = \exp(-D) + U M_K W^{-1} V^\top$, reducing per-interval matrix exponentiation from $O(N^3)$ to $O(K^3 \log(1+\rho) + K^2)$.

<a id="alg:app-kernel"></a>
**Algorithm A.1: ComputeClassTransitionKernel (Cancellation-Free M_K via Uniformization & Squaring)**
- *Require:* Class rate matrix $\Omega \in \mathbb{R}_{\ge 0}^{K \times K}$; class weights $W \in \mathbb{R}_{>0}^K$; tolerance $\varepsilon = 10^{-15}$.
- *Ensure:* Retention vector $e_{\mathrm{diag}} = (\exp(-d_1), \dots, \exp(-d_K))$ and nonnegative jump kernel $M_K \in \mathbb{R}_{\ge 0}^{K \times K}$.

1. $d_a \gets \sum_{b=1}^K \Omega_{a,b} W_b$ for $a=1,\dots,K$; $\rho \gets \max_a d_a$
2. If $\rho = 0$, return $(\mathbf{1}_K, \mathbf{0}_{K \times K})$
3. $m \gets \max(0, \lceil \log_2(2\rho) \rceil)$; $s \gets 2^{-m}$; $\tilde{\rho} \gets s\rho \le \frac{1}{2}$
4. $c_a \gets 1 - d_a/\rho$; $A_{\mathrm{off}} \gets \rho^{-1}\Omega W$; $B_{\mathrm{unif}} \gets \mathrm{diag}(c) + A_{\mathrm{off}}$
5. $w \gets e^{-\tilde{\rho}}\tilde{\rho}$; $w_{\mathrm{cum}} \gets e^{-\tilde{\rho}} + w$; $\Delta \gets A_{\mathrm{off}}$; $c_{\mathrm{pow}} \gets \mathbf{1}_K$; $M \gets w\Delta$; $r \gets 1$
6. While $1 - w_{\mathrm{cum}} > \varepsilon$: $r \gets r+1$; $c_{\mathrm{pow},a} \gets c_{\mathrm{pow},a} c_a$; $\Delta \gets \Delta B_{\mathrm{unif}} + \mathrm{diag}(c_{\mathrm{pow}}) A_{\mathrm{off}}$; $w \gets w(\tilde{\rho}/r)$; $w_{\mathrm{cum}} \gets w_{\mathrm{cum}} + w$; $M \gets M + w\Delta$
7. $e_{\mathrm{diag},a} \gets \exp(-s d_a)$ for $a=1,\dots,K$
8. For $\mathrm{step} = 1, \dots, m$: $M \gets \mathrm{diag}(e_{\mathrm{diag}}) M + M \mathrm{diag}(e_{\mathrm{diag}}) + M^2$; $e_{\mathrm{diag},a} \gets e_{\mathrm{diag},a}^2$
9. Return $(e_{\mathrm{diag}}, M)$

For sites $t = 1, \dots, L$ with emissions $e_t(k)$, the forward and backward updates reduce to $O(K_t^2 + N)$ gather--transform--scatter operations [[Moler and Van Loan, 2003](#ref-moler2003)]:

<a id="eq:app-a-fwd"></a>
$$
A_t(a) = \sum_{k \in \mathcal{C}_a^{(t)}} \alpha_t(k), \quad S_t(b) = \sum_{a=1}^{K_t} A_t(a) M_{K,t}(a,b), \quad \tilde{\alpha}_{t+1}(k') = e^{-d_{t,b}}\alpha_t(k') + \frac{\pi_{k'}}{W_b^{(t)}} S_t(b),
$$

<a id="eq:app-a-out"></a>
$$
Z_t^{\setminus t} = \sum_{k=1}^N \tilde{\alpha}_t(k)\beta_t(k), \quad \gamma_t^{\setminus t}(k) = \frac{\tilde{\alpha}_t(k)\beta_t(k)}{Z_t^{\setminus t}}, \quad \mathrm{loo\_ll}_t = \log z_t - \log Z_t^{\setminus t}, \quad \Xi_t^{\mathrm{jump}}(a,b) = \frac{1}{z_{t+1}} M_{K,t}(a,b) A_t(a) B_{t+1}(b).
$$

For diploids ($p_i = 2$), the Kronecker update $\tilde{F}_{t+1} = P_t^\top F_t P_t$ factors into two sequential 1D sweeps costing $O(K_t^2 N + N^2)$ per interval.

<a id="app-diploid-viterbi"></a>
## Appendix B: Masked 1D Max-Plus Proof, Checkpointed Diploid Viterbi & Dual Decomposition

Define $\ell_{\mathrm{stay}}(k) = \log\big(e^{-d_{c(k)}} + M_K(c(k), c(k))\pi_k/W_{c(k)}\big)$, $\ell_{\mathrm{jump}}(a,b) = \log M_K(a,b)$, and $\tilde{\pi}(k') = \log(\pi_{k'}/W_{c(k')})$.

**Theorem B.1 (Exact Masked 1D Max-Plus Operator):** For any log-score vector $v$ supported on active subset $\mathcal{M} \subseteq \mathcal{H}$ ($v(k) = -\infty$ outside $\mathcal{M}$), let $A(a) = \max_{k \in \mathcal{C}_a} v(k)$, $\hat{k}(a) = \arg\max_{k \in \mathcal{C}_a} v(k)$, and $S(b) = \max_a [A(a) + \ell_{\mathrm{jump}}(a,b)]$. Because $e^{-d_b} > 0$ guarantees $\ell_{\mathrm{jump}}(b,b) + \tilde{\pi}(k') < \ell_{\mathrm{stay}}(k')$, the stay branch strictly dominates any $k^\star = k'$ self-jump term, so:

<a id="eq:app-b-maxplus"></a>
$$
\max_{k \in \mathcal{H}} \big[v(k) + \log P(k, k')\big] \;=\; \max\!\Big\{ v(k') + \ell_{\mathrm{stay}}(k'),\;\; S(c(k')) + \tilde{\pi}(k') \Big\}
$$

is exact in $O(K^2 + N)$ time without tracking second-best states within any class.

Coupling adjacent read-backed cis/trans factors $\psi_{t,t+1}$ preserves exact $O(m_t^2 (K_t^2 N + N^2))$ complexity via allele-masked product partitions $\mathcal{H}_{x_1} \times \mathcal{H}_{x_2}$. Long-range linkage edges $\mathcal{E}_{\mathrm{long}}$ (long reads, Hi-C contacts) and Mendelian trio factors $\psi_{\mathrm{Mendel}}(y_{P1,t}, y_{P2,t}, y_{O,t})$ are coupled via Lagrangian dual decomposition [[Sontag et al., 2011](#ref-sontag2011)]:

<a id="eq:app-b-dual"></a>
$$
L(\lambda) = \max_{c_{1:L}}\!\left[f_{\mathrm{HMM}}(c_{1:L}) - \sum_{t \in V_{\mathrm{long}}} \lambda_t\big(g_t(c_t)\big)\right] + \max_{y}\!\left[\sum_{(u,v)\in\mathcal{E}_{\mathrm{long}}} \psi_{u,v}(y_u, y_v) + \sum_t \psi_{\mathrm{Mendel}} + \sum_{t \in V_{\mathrm{long}}} \lambda_t(y_t)\right],
$$

optimized by Polyak subgradient updates with $\lceil\sqrt{L}\rceil$ Viterbi checkpointing ($O(\sqrt{L}\,N^2)$ memory) until primal and dual bounds meet ($\mathrm{gap} = 0$).

<a id="app-polarize-gl"></a>
## Appendix C: Multi-Outgroup HKY85 Polarization, CELF Optimization & Dual GL Equations

Under the Hasegawa--Kishino--Yano (HKY85) model [[Hasegawa et al., 1985](#ref-hasegawa1985), [Grassa, 2026](#ref-grassa2026)] with empirical equilibrium frequencies $(\pi_A, \pi_C, \pi_G, \pi_T)$, purine sum $\pi_R = \pi_A + \pi_G$, pyrimidine sum $\pi_Y = \pi_C + \pi_T$, transition/transversion ratio $\kappa$, and normalization $S = 2(\pi_A\pi_G\kappa + \pi_C\pi_T\kappa + \pi_R\pi_Y)$, setting $\beta = d/S$ gives exact transition probabilities over branch length $d$:

<a id="eq:app-c-hky85"></a>
$$
P_{ij}(d) = \begin{cases} \pi_j(1 - e^{-\beta}) & \text{transversion } (i \neq j), \\ \pi_j\!\left(1 + \frac{\pi_Y}{\pi_R}e^{-\beta} - \frac{1}{\pi_R}e^{-\beta(\kappa\pi_R + \pi_Y)}\right) & \text{purine transition } (A \leftrightarrow G), \\ \pi_j\!\left(1 + \frac{\pi_R}{\pi_Y}e^{-\beta} - \frac{1}{\pi_Y}e^{-\beta(\kappa\pi_Y + \pi_R)}\right) & \text{pyrimidine transition } (C \leftrightarrow T), \end{cases}
$$

with $P_{ii}(d) = 1 - \sum_{j \neq i} P_{ij}(d)$. For $M \ge 1$ outgroups on tree $T$, Felsenstein pruning [[Felsenstein, 1981](#ref-felsenstein1981)] marginalizes internal nodes and outgroup ambiguity vectors $L_{O_r}(b)$ conditional on latent ancestral allele $A \in \{a_0, a_1, \dots\}$. Stage 1 maximizes $\sum_X \log\big(\frac{1}{|A|}\sum_a L(X \mid A=a, \theta)\big)$ in log-space via Nelder--Mead; Stage 2 freezes $\hat{\theta}$ and iterates the EM Empirical Bayes unfolded SFS update [[Keightley and Jackson, 2018](#ref-keightley2018), [Grassa, 2026](#ref-grassa2026)]:

<a id="eq:app-c-em"></a>
$$
\Phi_{n,k}^{(t+1)} \;\propto\; \epsilon_{\mathrm{lap}} + \sum_{X : n(X)=n} c(X)\,\Pr\big(\text{derived count} = k \mid X, \hat{\theta}, \Phi^{(t)}\big), \qquad \epsilon_{\mathrm{lap}} = 10^{-8}.
$$

In `arrg-graphmark`, for biallelic molecule counts $(n_A, n_B)$ at dosage $g \in \{0, \dots, p_i\}$, let $p_{\mathrm{alt}}(g)$ combine dosage $g/p_i$, sequencing error $e_l$, allelic bias $b$, contamination $(c_l, q_l)$, and $E_l$-projected deamination rates, giving Beta-Binomial shape parameters $\alpha_l(g) = p_{\mathrm{alt}}(g)\,\frac{1-\phi_l}{\phi_l}$ and $\beta_l(g) = (1 - p_{\mathrm{alt}}(g))\,\frac{1-\phi_l}{\phi_l}$. For Tier 3 fragment-decorrelated blocks $u = 1, \dots, U$ with observations $Y_{u,l} \in \{A, B, AB, 0\}$ and block sensitivity $1 - \exp(-\mu_l r_u)$, $\ell_{i,l}(g) = \sum_{u=1}^U \log P(Y_{u,l} \mid g; \mu_l, r_u, e_l, E_l, c_l, q_l)$.

<a id="app-rmap-epoch"></a>
## Appendix D: Recombination Likelihoods, NCO Meiosis HMM & Full Epoch Update Algorithm

In `arrg-rmap`, the 4-state parental meiosis HMM tracks transmitted homolog $h \in \{0, 1\}$ crossed with crossover/NCO status $\{\mathrm{CO}, \mathrm{NCO}\}$ along macro-synteny intervals (`TIGHT` and `DARK_SPAN`), with Haldane crossover probability $\theta_{j,t} = \frac{1}{2}\big(1 - \exp(-2\eta_{s_P} \kappa(x_t; G_{P,1}, G_{P,2}) \Delta M_{0,t})\big)$ and transient NCO conversion-tract stay probability $\exp(-\Delta x_t / \ell_{\mathrm{NCO}})$. For $g$-generation selfed lines (F2, S1, RIL), exact Haldane--Waddington transitions [[Haldane and Waddington, 1931](#ref-haldane1931)] over $\{AA, Aa, aa\}$ replace single-meiosis Haldane switching. Letting $H_{\mathrm{data}} = \sum_{s=1}^5 J_s^\top \mathcal{I}_s J_s$ denote the 5-source data-only Fisher information matrix over $\theta = (\log \Delta M_0, \kappa_{\mathrm{params}}, \log \eta, \log(4N_e), \text{adm})$, Schur-complement eigenvalues classify parameter identifiability against tolerance thresholds.

<a id="alg:app-epoch"></a>
**Algorithm D.1: Dependency-Driven Epoch Update & Cross-Fitted Coordinate Ascent (arrg-epoch)**
- *Require:* Parent epoch $E_{n-1}$, incoming library batch $\mathcal{L}_{\mathrm{new}}$, DAG $\mathcal{G}_{\mathrm{dep}}$, novelty cutoff $\tau_\nu$, gate cutoff $\tau_{\mathrm{gate}}$, tolerance $\epsilon$.
- *Ensure:* Committed epoch $E_n$ passing arrg validate and flat-file/Parquet export.

1. Fast Lane: stream each $l \in \mathcal{L}_{\mathrm{new}}$ against frozen MPHF catalog (or ingest Tier 5 VCF/gVCF+BED); compute $\ell_{i,l}(g)$, organellar-scrubbed $\nu_l$, and junction discordance.
2. Partition $\mathcal{L}_{\mathrm{new}}$ into $\mathcal{L}_{\mathrm{fast}}$ and $\mathcal{L}_{\mathrm{slow}}$ (slow lane iff NOT Tier 5 AND ($\nu_l > \tau_\nu$ or junction contradiction)).
3. If $\mathcal{L}_{\mathrm{slow}} \neq \emptyset$: assemble residual $k$-mers, update cDBG, re-segment affected blocks via split-only AxisLedger, refresh MPHF and polarize dirty markers.
4. Compact library-major evidence into block-major genotypes_gl.parquet; propagate SHA-256 digests in $\mathcal{G}_{\mathrm{dep}}$ to obtain $\mathcal{B}_{\mathrm{dirty}}$ and $\mathcal{C}_{\mathrm{dirty}}$.
5. Repeat until change in held-out cross-fitted LOO log-likelihood $< \epsilon$:
6.   (a) Parallel over $\beta \in \mathcal{B}_{\mathrm{dirty}}$: run arrg-ls under family-LOO $\mathcal{H}_{-\mathrm{fam}(i)}$ (plus Lander-Green trios / dual decomp) to update posteriors, $\alpha_i$, and soft phase overlays.
7.   (b) Parallel over $\beta \in \mathcal{B}_{\mathrm{dirty}}$: run arrg-tree local inference and stitch ancestry.trees across TIGHT / DARK_SPAN boundaries.
8.   (c) Over $c \in \mathcal{C}_{\mathrm{dirty}}$: run arrg-reconcile PAV/CNV pruning and extremity DP with herbarium minimum-age truncation.
9.   (d) If sufficient-statistic drift $> \mathrm{tol}$: run arrg-rmap 5-source MAP/Laplace update.
10. Run arrg validate release gate; write automatic flat files and commit epoch $E_n$ in registry.sqlite.

<a id="app-k2d-http"></a>
## Appendix E: Native Kraken 2 .k2d Binary Layout & Parallel HTTP Range Streaming

`arrg-prep` parses stock Kraken 2 v2.1.x binary database files directly on little-endian 64-bit hosts via read-only `memmap2` mappings [[Wood et al., 2019](#ref-wood2019kraken2)]. Table~\ref{tab:k2d-layout} documents the exact byte layout verified against both Kraken 2 source headers and real downloaded `k2_viral_20261022` and `k2_pluspfp_16gb_20220607` indexes.

<a id="tab:k2d-layout"></a>
**Table:** Binary layout of Kraken 2 v2.1.x database files read natively by arrg-prep.

| File | Header / Magic | Body Layout |
| --- | --- | --- |
| `opts.k2d` | None (64 B LP64 struct) | `k` (u64), `l` (u64), `spaced_seed_mask` (u64), `toggle_mask` (u64), `dna_db` (u8 + 7 B pad), `min_hash` (u64), `revcom_version` (i32), `db_version` (i32), `db_type` (i32). |
| `taxo.k2d` | `K2TAXDAT` (8 B) + 3 u64 | `node_count` 56 B BFS `TaxonomyNode` records (`parent_id`, `first_child`, `child_count`, `name_offset`, `rank_offset`, `external_id`, `godparent_id`), followed by NUL-terminated `name_data` and `rank_data`. |
| `hash.k2d` | None (32 B: 4 u64) | `capacity`, `size`, `key_bits`, `value_bits`, followed by `capacity` packed cells (4 B for 32-bit `CompactHashCell`; 5 B for 40-bit `CompactHashCell40`). Value 0 marks an empty slot. |

<a id="alg:app-range-http"></a>
**Algorithm E.1: Bounded Parallel HTTP Range Prefetching (RangeHttpReader)**
- *Require:* HTTPS URL $u$, worker count $W$ (default 4), chunk size $B = 2$ MiB, threshold $T = 4$ MiB.
- *Ensure:* In-order byte stream with bounded RAM $\le 2 W B$ and incremental MD5 digest.

1. Issue HTTP HEAD to $u$; parse Content-Length $L$ and Accept-Ranges.
2. If bytes ranges unsupported or $L \le T$ or $W = 1$: stream single HTTP GET directly through incremental MD5.
3. Partition $[0, L)$ into ordered 2 MiB byte ranges $c_0, c_1, \dots, c_{m-1}$.
4. Spawn $W$ worker threads sharing next-index counter and a bounded reorder map guarded by mutex + condvar.
5. Each worker waits while $\text{idx} \ge \text{next\_emit} + 2W$, fetches Range bytes=$s$-$e$ with exponential backoff (3 retries), inserts buffer into reorder map, and drains contiguous ready chunks into the downstream channel.
6. Consumer reads chunks in exact byte order while updating incremental MD5; optional verify_md5 compares finalized hex digest against ENA metadata at EOF.

<a id="sec-bibliography"></a>
## Bibliography

<a id="ref-hudson1990"></a>1. **Hudson, R. R.** (1990). Gene genealogies and the coalescent process. *Oxford Surveys in Evolutionary Biology, 7, 1–44*.
<a id="ref-griffiths1997"></a>2. **Griffiths, R. C. and Marjoram, P.** (1997). An ancestral recombination graph. *In Progress in Population Genetics and Human Evolution (ed. P. Donnelly and S. Tavare), IMA Vol. 87, pp. 257–270, Springer*.
<a id="ref-kelleher2018"></a>3. **Kelleher, J., Thornton, K. R., Ashander, J., and Ralph, P. L.** (2018). Efficient pedigree recording for fast population genetics simulation. *PLOS Computational Biology, 14(11), e1006581*.
<a id="ref-wong2024"></a>4. **Wong, Y., Ignatieva, A., Koskela, J., Gorjanc, G., Wohns, A. W., and Kelleher, J.** (2024). A general and efficient representation of ancestral recombination graphs. *Genetics, 228(1), iyae100*.
<a id="ref-baumdicker2022"></a>5. **Baumdicker, F., Bisschop, G., Goldstein, D., Gower, G., Ragsdale, A. P., Tsambos, G., Zhu, S., Eldon, B., Ellerman, E. C., Galloway, J. G., et al.** (2022). Efficient ancestry and mutation simulation with msprime 1.0. *Genetics, 220(3), iyab229*.
<a id="ref-kelleher2019"></a>6. **Kelleher, J., Wong, Y., Wohns, A. W., Fadil, C., Albers, P. K., and McVean, G.** (2019). Inferring whole-genome histories in large population datasets. *Nature Genetics, 51(9), 1330–1338*.
<a id="ref-wohns2022"></a>7. **Wohns, A. W., Wong, Y., Jeffery, B., Akbari, A., Mallick, S., Pinhasi, R., Patterson, N., Reich, D., Kelleher, J., and McVean, G.** (2022). A unified genealogy of modern and ancient genomes. *Science, 375(6583), eabi8264*.
<a id="ref-speidel2019"></a>8. **Speidel, L., Forest, M., Shi, S., and Myers, S. R.** (2019). A method for genome-wide genealogy estimation for thousands of samples. *Nature Genetics, 51(9), 1321–1329*.
<a id="ref-deng2025"></a>9. **Deng, Y., Nielsen, R., and Song, Y. S.** (2025). Robust and accurate Bayesian inference of genome-wide genealogies for hundreds of genomes. *Nature Genetics, 57, 2124–2135*.
<a id="ref-rasmussen2014"></a>10. **Rasmussen, M. D., Hubisz, M. J., Gronau, I., and Siepel, A.** (2014). Genome-wide inference of ancestral recombination graphs. *PLOS Genetics, 10(5), e1004342*.
<a id="ref-gunnarsson2024"></a>11. **Gunnarsson, A. F., Zhu, J., Zhang, B. C., Tsangalidou, Z., Allmont, A., and Palamara, P. F.** (2024). A scalable approach for genome-wide inference of ancestral recombination graphs. *bioRxiv / Nature Genetics (Threads)*.
<a id="ref-li2003"></a>12. **Li, N. and Stephens, M.** (2003). Modeling linkage disequilibrium and identifying recombination hotspots using single-nucleotide polymorphism data. *Genetics, 165(4), 2213–2233*.
<a id="ref-durbin2014"></a>13. **Durbin, R.** (2014). Efficient haplotype matching and storage using the positional Burrows--Wheeler transform (PBWT). *Bioinformatics, 30(9), 1266–1272*.
<a id="ref-rubinacci2023"></a>14. **Rubinacci, S., Hofmeister, R. J., Sousa da Mota, B., and Delaneau, O.** (2023). Imputation of low-coverage sequencing data from 150,119 UK Biobank genomes. *Nature Genetics, 55(7), 1088–1090 (GLIMPSE2)*.
<a id="ref-hofmeister2023"></a>15. **Hofmeister, R. J., Ribeiro, D. M., Rubinacci, S., and Delaneau, O.** (2023). Accurate rare variant phasing of whole-genome and whole-exome sequencing data in the UK Biobank. *Nature Genetics, 55(7), 1243–1249 (SHAPEIT5)*.
<a id="ref-edge2017"></a>16. **Edge, P., Bafna, V., and Bansal, V.** (2017). HapCUT2: robust and accurate haplotype assembly for diverse sequencing technologies. *Genome Research, 27(5), 801–812*.
<a id="ref-martin2016"></a>17. **Martin, M., Patterson, M., Garg, S., O Fischer, S., Pisanti, N., Klau, G. W., Schoenhuth, A., and Marschall, T.** (2016). WhatsHap: fast and accurate read-based phasing. *bioRxiv, 085050*.
<a id="ref-bonfield2021"></a>18. **Bonfield, J. K., Marshall, J., Danecek, P., Li, H., Ohan, V., Whitwham, A., Keane, T., and Davies, R. M.** (2021). HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience, 10(2), giab007*.
<a id="ref-danecek2011"></a>19. **Danecek, P., Auton, A., Abecasis, G., Albers, C. A., Banks, E., DePristo, M. A., Handsaker, R. E., Lunter, G., Marth, G. T., Sherry, S. T., et al.** (2011). The variant call format and VCFtools. *Bioinformatics, 27(15), 2156–2158*.
<a id="ref-garrison2024"></a>20. **Garrison, E., Guarracino, A., Heumos, S., Villani, F., Bao, Z., Tiatco, L., et al.** (2024). Building pangenome graphs. *Nature Methods, 21(11), 2008–2012 (PGGB)*.
<a id="ref-hickey2024"></a>21. **Hickey, G., Monlong, J., Ebler, J., Novak, A. M., Eizenga, J. M., Gao, Y., et al.** (2024). Pangenome graph construction from genome alignments with Minigraph-Cactus. *Nature Biotechnology, 42(4), 663–673*.
<a id="ref-cracco2023"></a>22. **Cracco, A. and Tomescu, A. I.** (2023). Extremely fast construction and querying of compacted and colored de Bruijn graphs with GGCAT. *Genome Research, 33(7), 1198–1207*.
<a id="ref-holley2020"></a>23. **Holley, G. and Melsted, P.** (2020). Bifrost: highly parallel construction and indexing of colored and compacted de Bruijn graphs. *Genome Biology, 21, 249*.
<a id="ref-kokot2017"></a>24. **Kokot, M., Dlugosz, M., and Deorowicz, S.** (2017). KMC 3: counting and manipulating k-mer statistics. *Bioinformatics, 33(17), 2759–2761*.
<a id="ref-ebler2022"></a>25. **Ebler, J., Ebert, P., Clarke, W. E., Rausch, T., Audano, P. A., Houwaart, T., et al.** (2022). Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes. *Nature Genetics, 54(4), 518–525 (PanGenie)*.
<a id="ref-minkin2020"></a>26. **Minkin, I. and Medvedev, P.** (2020). Scalable multiple whole-genome alignment and locally collinear block construction with SibeliaZ. *Nature Communications, 11, 6327*.
<a id="ref-pibiri2021"></a>27. **Pibiri, G. E. and Trani, R.** (2021). PTHash: Revisiting FCH minimal perfect hashing. *Proceedings of the 44th International ACM SIGIR Conference, pp. 1339–1348*.
<a id="ref-grootkoerkamp2025"></a>28. **Groot Koerkamp, R.** (2025). PTRHash: Minimal perfect hashing at RAM throughput. *arXiv / Technical Report (ETH Zurich)*.
<a id="ref-guarracino2022"></a>29. **Guarracino, A., Heumos, S., Nahnsen, S., Prins, P., and Garrison, E.** (2022). ODGI: understanding pangenome graphs. *Bioinformatics, 38(13), 3319–3326*.
<a id="ref-paten2018"></a>30. **Paten, B., Eizenga, J. M., Rosen, Y. M., Novak, A. M., Garrison, E., and Hickey, G.** (2018). Superbubbles, ultrabubbles, and cacti. *Journal of Computational Biology, 25(7), 649–663*.
<a id="ref-li2018"></a>31. **Li, H.** (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics, 34(18), 3094–3100*.
<a id="ref-song2022"></a>32. **Song, B., Marco-Sola, S., Moreto, M., Johnson, L., Buckler, E. S., and Stitzer, M. C.** (2022). AnchorWave: Sensitive alignment of genomes with high sequence diversity, extensive structural polymorphism, and whole-genome duplication. *Proceedings of the National Academy of Sciences, 119(1), e2113075119*.
<a id="ref-duchemin2017"></a>33. **Duchemin, W., Anselmetti, Y., Patterson, M., Ponty, Y., Berard, S., Chauve, C., Scornavacca, C., Daubin, V., and Tannier, E.** (2017). DeCoSTAR: Reconstructing the ancestral organization of genes or genomes using reconciled phylogenies. *Genome Biology and Evolution, 9(5), 1312–1319*.
<a id="ref-spence2019"></a>34. **Spence, J. P. and Song, Y. S.** (2019). Inference and analysis of population-specific fine-scale recombination maps across 26 diverse human populations. *Science Advances, 5(10), eaaw9206 (pyrho)*.
<a id="ref-mcvean2004"></a>35. **McVean, G. A. T., Myers, S. R., Hunt, S., Deloukas, P., Bentley, D. R., and Donnelly, P.** (2004). The fine-scale structure of recombination rate variation in the human genome. *Science, 304(5670), 581–584 (LDhat)*.
<a id="ref-adrion2020"></a>36. **Adrion, J. R., Galloway, J. G., and Kern, A. D.** (2020). Predicting the landscape of recombination using deep learning. *Molecular Biology and Evolution, 37(6), 1790–1808 (ReLERNN)*.
<a id="ref-corbett2017"></a>37. **Corbett-Detig, R. and Nielsen, R.** (2017). A hidden Markov model approach for simultaneously estimating local ancestry and admixture time using next generation sequence data in samples of arbitrary ploidy. *PLOS Genetics, 13(1), e1006529 (Ancestry_HMM)*.
<a id="ref-keightley2018"></a>38. **Keightley, P. D. and Jackson, B. C.** (2018). Inferring the probability of the derived vs. the ancestral allelic state at a polymorphic site. *Genetics, 209(3), 897–906 (est-sfs)*.
<a id="ref-grassa2026"></a>39. **Grassa, C. J.** (2026). Exact maximum likelihood and Bayesian inference of ancestral states: A novel framework and implementation (est-sfs-go). *USDA-ARS Technical Manuscript*.
<a id="ref-felsenstein1981"></a>40. **Felsenstein, J.** (1981). Evolutionary trees from DNA sequences: A maximum likelihood approach. *Journal of Molecular Evolution, 17(6), 368–376*.
<a id="ref-hasegawa1985"></a>41. **Hasegawa, M., Kishino, H., and Yano, T.** (1985). Dating of the human-ape splitting by a molecular clock of mitochondrial DNA. *Journal of Molecular Evolution, 22(2), 160–174*.
<a id="ref-kimura1980"></a>42. **Kimura, M.** (1980). A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences. *Journal of Molecular Evolution, 16(2), 111–120*.
<a id="ref-jukes1969"></a>43. **Jukes, T. H. and Cantor, C. R.** (1969). Evolution of protein molecules. *In Mammalian Protein Metabolism (ed. H. N. Munro), Vol. 3, pp. 21–132, Academic Press*.
<a id="ref-dempster1977"></a>44. **Dempster, A. P., Laird, N. M., and Rubin, D. B.** (1977). Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society, Series B, 39(1), 1–38*.
<a id="ref-leskovec2007"></a>45. **Leskovec, J., Krause, A., Guestrin, C., Faloutsos, C., VanBriesen, J., and Glance, N.** (2007). Cost-effective outbreak detection in networks. *Proceedings of the 13th ACM SIGKDD International Conference, pp. 420–429 (CELF)*.
<a id="ref-jonsson2013"></a>46. **Jonsson, H., Ginolhac, A., Schubert, M., Johnson, P. L. F., and Orlando, L.** (2013). mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters. *Bioinformatics, 29(13), 1682–1684*.
<a id="ref-lander1987"></a>47. **Lander, E. S. and Green, P.** (1987). Construction of multilocus genetic linkage maps in humans. *Proceedings of the National Academy of Sciences, 84(8), 2363–2367*.
<a id="ref-haldane1931"></a>48. **Haldane, J. B. S. and Waddington, C. H.** (1931). Inbreeding and linkage. *Genetics, 16(4), 357–374*.
<a id="ref-sontag2011"></a>49. **Sontag, D., Globerson, A., and Jaakkola, T.** (2011). Introduction to dual decomposition for inference. *In Optimization for Machine Learning (ed. S. Sra et al.), MIT Press*.
<a id="ref-moler2003"></a>50. **Moler, C. and Van Loan, C.** (2003). Nineteen dubious ways to compute the exponential of a matrix, twenty-five years later. *SIAM Review, 45(1), 3–49*.
<a id="ref-lindley1956"></a>51. **Lindley, D. V.** (1956). On a measure of the information provided by an experiment. *The Annals of Mathematical Statistics, 27(4), 986–1005*.
<a id="ref-nielsen2011"></a>52. **Nielsen, R., Paul, J. S., Albrechtsen, A., and Song, Y. S.** (2011). Genotype and SNP calling from next-generation sequencing data. *Nature Reviews Genetics, 12(6), 443–451*.
<a id="ref-korneliussen2014"></a>53. **Korneliussen, T. S., Albrechtsen, A., and Nielsen, R.** (2014). ANGSD: Analysis of next generation sequencing data. *BMC Bioinformatics, 15, 356*.
<a id="ref-kendall2016"></a>54. **Kendall, M. and Colijn, C.** (2016). Mapping phylogenetic trees to reveal distinct patterns of evolution. *Molecular Biology and Evolution, 33(10), 2735–2743*.
<a id="ref-wood2019kraken2"></a>55. **Wood, D. E., Lu, J., and Langmead, B.** (2019). Improved metagenomic analysis with Kraken 2. *Genome Biology, 20, 257*.
<a id="ref-chen2018fastp"></a>56. **Chen, S., Zhou, Y., Chen, Y., and Gu, J.** (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics, 34(17), i884–i890*.
<a id="ref-bushnell2014bbmap"></a>57. **Bushnell, B.** (2014). BBMap: A fast, accurate, splice-aware aligner (and BBDuk k-mer trimming tool). *Lawrence Berkeley National Laboratory Technical Report, LBNL-7065E*.
<a id="ref-martin2011cutadapt"></a>58. **Martin, M.** (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal, 17(1), 10–12*.
<a id="ref-morgulis2006dust"></a>59. **Morgulis, A., Gertz, E. M., Schaffer, A. A., and Agarwala, R.** (2006). A fast and symmetric DUST implementation to mask low-complexity DNA sequences. *Journal of Computational Biology, 13(5), 1028–1040*.
<a id="ref-sim2022hifiadapterfilt"></a>60. **Sim, S. B., Corpuz, R. L., Simmonds, T. J., and Geib, S. M.** (2022). HiFiAdapterFilt, a memory efficient read processing pipeline, prevents occurrence of adapter sequence in PacBio HiFi reads and their negative impacts on genome assembly. *BMC Genomics, 23, 157*.
<a id="ref-woodcroft2023kingfisher"></a>61. **Woodcroft, B. J., Cunningham, M., and Tyson, G. W.** (2023). Kingfisher: a rapid tool for downloading public sequencing data from ENA, AWS, GCP, and NCBI SRA. *Zenodo / GitHub Software Release (wwood/kingfisher-download)*.
