# Marker Discovery & Genotyping (`arrg ingest`)

`arrg ingest` maps sequencing libraries against the frozen MPHF catalog (`arrg-graphmark`) to generate **evidence-only genotype likelihoods** (`genotypes_gl.parquet`), without contaminating likelihoods with population allele-frequency or tree priors.

## Supported Ingestion Paths

### 1. Local Read Files (FASTQ / FASTA, plain / `.gz` / `.zst`)
```bash
arrg ingest --workspace ./cohort.arrg \
  --library-id LIB2 \
  --reads reads_r1.fq.zst --reads reads_r2.fq.zst \
  --trim --preset wgs-modern \
  --threads 16
```

### 2. Zero-Temp-Disk Remote SRA Stream + Kraken 2
```bash
arrg ingest --workspace ./cohort.arrg \
  --library-id LIB_SRA \
  --sra ERR3239334 --preset auto \
  --kraken-db /path/to/kraken2_db --target-taxid 33090 \
  --kreport ./logs/LIB_SRA.kreport.tsv \
  --qc-json ./logs/LIB_SRA.qc.json \
  --http-workers 4 --threads 16
```

### 3. Tier 5 External VCF / gVCF + Callable BED
Pre-called legacy VCFs are ingested strictly through a callable-region mask (`--callable-bed` or `--bed`) so uncallable positions remain missing rather than falsely homozygous-reference:

```bash
arrg ingest --workspace ./cohort.arrg \
  --library-id LIB_EXT \
  --vcf cohort_external.vcf.gz \
  --callable-bed callable_sites.bed.gz
```

Tier 5 libraries are **strictly barred** from modifying the homology axis or entering the slow-lane catalog expansion gate.

## Statistical Models Inside `arrg-graphmark`

- **Knot-quarantined lazy $k$-escalation:** Avoids repeat anchors and selectively escalates $k$ where shorter $k$-mers collide.
- **2-stage CELF signature selection:** Chooses compact, non-redundant informative marker signatures subject to GC/$T_m$/homopolymer constraints.
- **Dual GL models:** Arbitrary-ploidy Beta-Binomial likelihoods (accounting for overdispersion $\phi$ and reference bias) plus decorrelated signature-block GLs for sparse Tier 3 historic/herbarium reads.
- **Damage protection:** Protects ancient C→T transitions from spurious homozygote calls.
- **Ploidy & aneuploidy diagnostic:** Likelihood-ratio test capable of flagging triploid or hemizygous deletion patterns in synthetic unit tests.

If `--library-id` is omitted, `arrg ingest` processes all registered non-outgroup libraries.
