# File Formats

## Input Formats

- **Cohort manifests:** TSV (`individuals.tsv`, `samples.tsv`, `libraries.tsv`, `pedigree.tsv`, `relatedness.tsv`) or combined JSON/TSV `--manifest`.
- **Assemblies & reads:** FASTA, FASTQ, BAM, SAM (plain, `.gz`, `.zst`, stdin `-`), or remote SRA/ENA accessions (`SRR...`, `ERR...`, `DRR...`).
- **Auxiliary inputs:** Repeat library FASTA (`--repeat-fasta`), gene annotations (`--gff3`), organellar/contaminant FASTAs, external VCF/BCF/gVCF + callable BED/BED.GZ, precomputed PAF alignments, Newick outgroup trees, external genetic maps (TSV: `chrom, start, end, cm, [se_cm]`).
- **Taxonomic databases:** Pre-built Kraken 2 directories containing `opts.k2d`, `taxo.k2d`, and `hash.k2d`.

## Workspace Internal Artifacts (`cohort.arrg/`)

| File | Format | Contents |
|---|---|---|
| `registry.sqlite` | SQLite WAL | Individuals, samples, libraries, pedigree/relatedness, graph versions, epoch ledger |
| `epoch_manifest.json` | JSON | Committed epoch metadata, fast/slow-lane libraries, dirty blocks, EM history |
| `ancestry.trees` | Binary `tskit` / `kastore` | Local genealogies over active carriers ($Z=1$) with isolated $Z=0$ nodes |
| `segments.parquet` | ZSTD Arrow/Parquet | Canonical segments and contracted repeat knots |
| `markers.parquet` | ZSTD Arrow/Parquet | Discovered markers and ancestral probability simplices |
| `alleles.parquet` | ZSTD Arrow/Parquet | Marker allele definitions |
| `signatures.parquet` | ZSTD Arrow/Parquet | CELF-selected non-redundant k-mer signatures |
| `genotypes_gl.parquet` | ZSTD Arrow/Parquet | **Evidence-only** genotype likelihoods (no priors) |
| `posteriors_arrg_ls.parquet` | ZSTD Arrow/Parquet | Prior-informed genotype/phase posteriors |
| `reliability_gates.parquet` | ZSTD Arrow/Parquet | Family-LOO scores and $g_u$ gating weights |
| `rate_map.parquet` | ZSTD Arrow/Parquet | Estimated $r_0(x)$, $\kappa(x)$, and $\eta$ |
| `catalog.mphf` / `catalog_meta.json` | Binary / JSON | Frozen static pilot-table MPHF and catalog metadata |
| `crosswalk.paf.gz` | Gzipped PAF | Many-to-many coordinate crosswalk between assemblies and homology axis |

## Exported Bioinformatics Formats

| Format | Command / Module | Contents |
|---|---|---|
| **VCF v4.3 (BGZF)** | `arrg export vcf` | Cohort SNP & structural variant genotypes with chosen `--prior-family` |
| **GFA v1.1** | `arrg export gfa` | Macro-synteny graph and haplotype paths |
| **PLINK2 / GWAS** | `arrg export gwas` | `.pvar`, `.psam`, `.dosage.tsv`, `.grm.bin`, `.grm.id`, `.grm.N.bin` |
| **BED / GFF3 / bedGraph** | `arrg liftover` | Lifted intervals across assemblies or `axis` |
| **Kraken report & QC** | `arrg-prep`, `arrg ingest` | 6-column `.kreport.tsv`, `.qc.json`, optional Zstd/Gzip taxonomic partition FASTQs |
| **PAF, FASTA, AGP, BEDPE, HapMap** | `arrg-store` exporters | Additional standard flat files emitted by individual modules |
