# Your First Cohort

Moving from the toy quickstart to a real research cohort requires organizing individuals, samples, libraries, and optional pedigree/relatedness records into TSV manifests. ARRG-suite accepts heterogeneous assay tiers in the same cohort so modern reference-grade assemblies, low-coverage WGS, historic/herbarium DNA, targeted capture, and legacy VCFs can share one evolutionary framework.

## 1. Plan Your Assay Tiers

| Tier | `assay_tier` Example | Typical Data | Role in ARRG |
|---|---|---|---|
| **Tier 1** | `haplotype_assembly` | Phased HiFi/ONT diploid or polyploid assemblies | Defines homologous segments, knot boundaries, and high-confidence reference haplotypes |
| **Tier 2** | `modern_wgs` | Illumina paired-end WGS reads (or streamed SRA) | Contributes evidence-only genotype likelihoods, PAV/CNV signal, and phasing candidates |
| **Tier 3** | `historic_wgs` | Herbarium, museum, or ancient DNA reads (short/damaged) | Dated heterochronous samples (`collection_age_gen > 0`) with damage-aware GL modeling |
| **Tier 4** | `capture` / marker panels | Targeted enrichment, RAD/GBS, amplicon reads | Sparse high-value marker coverage across large cohorts |
| **Tier 5** | External VCF/gVCF+BED | Pre-called VCF + strict callable-region BED | Ingested via callable-masked path; quarantined from redefining the homology axis |

Include **1 to $M$ outgroups** (`is_outgroup = true` in `individuals.tsv`) for multi-outgroup ancestral polarization.

## 2. Create Cohort TSV Manifests

Prepare tab-separated files following [Cohort Configuration](../reference/configuration.md):

- `individuals.tsv`: `individual_id`, `taxon`, `population`, `ploidy`, `sex_or_mating_type`, `is_outgroup`
- `samples.tsv`: `sample_id`, `individual_id`, `collection_age_gen`, `age_sd_gen`, `tissue`, `voucher_id`
- `libraries.tsv`: `library_id`, `sample_id`, `assay_tier`, `data_path`, `prep_type`, `mu_depth`, `error_rate`, `overdispersion_phi`, `contam_rate`, `is_tier5_external`
- `pedigree.tsv` *(optional)*: `offspring_id`, `parent_id`, `role`, `selfing_generations`, `prior_confidence`, `source`
- `relatedness.tsv` *(optional)*: pairwise kinship priors

## 3. Recommended Command Sequence

```bash
# 1. Initialize workspace
arrg init --workspace ./cohort.arrg

# 2. Register metadata
arrg register --workspace ./cohort.arrg \
  --individuals individuals.tsv \
  --samples samples.tsv \
  --libraries libraries.tsv \
  --pedigree pedigree.tsv

# 3. Build cDBG, contract repeat knots, segment blocks & compile MPHF catalog
arrg build-catalog --workspace ./cohort.arrg --k 31 \
  --organellar-fasta cp_mt.fa \
  --repeat-fasta repeats.fa \
  --threads 16

# 4. Ingest local reads or stream remote SRA directly (zero temp FASTQ)
arrg ingest --workspace ./cohort.arrg --library-id LIB1 \
  --sra ERR3239334 \
  --kraken-db /path/to/kraken2_db --target-taxid 33090 \
  --kreport ./logs/LIB1.kreport.tsv \
  --qc-json ./logs/LIB1.qc.json \
  --threads 16

# 5. Polarize SNPs and structural variants with 1..M outgroups
arrg polarize --workspace ./cohort.arrg \
  --outgroup og1.fa.gz --outgroup og2.fa.gz

# 6. Run dependency-driven epoch update
arrg epoch --workspace ./cohort.arrg --threads 16

# 7. Validate invariants and inspect digests
arrg validate --workspace ./cohort.arrg --strict
arrg status --workspace ./cohort.arrg --json

# 8. Export downstream formats
arrg export vcf --workspace ./cohort.arrg --output cohort.vcf.gz --prior-family arrg_ls
arrg export gfa --workspace ./cohort.arrg --output synteny.gfa
```

## 4. Incremental Updates

When new sequencing libraries arrive later, register them and run `arrg epoch` again. The SHA-256 dependency DAG ([Execution Engine & DAG](../architecture/execution-engine.md)) classifies libraries into fast-lane (frozen catalog) or slow-lane (novelty gate triggered) updates and avoids unnecessary recomputation of unchanged blocks.

!!! tip "Start small before scaling up"
    Test your TSV formatting and Kraken 2 `--target-taxid` on one library first using `arrg-prep meta` and `arrg-prep run`, then inspect the `.qc.json` and `.kreport.tsv` summary before streaming dozens of runs.
