# Streaming Preprocessing (`arrg-prep` & `arrg prep`)

Traditional SRA preprocessing chains `prefetch` → `fasterq-dump` → `bbduk.sh` → `kraken2`, multiplying disk reads and writes by an order of magnitude. **`arrg-prep`** (also exposed as `arrg prep` and integrated directly into `arrg ingest --sra`) fuses acquisition, trimming, long-read chimera splitting, and native memory-mapped Kraken 2 taxonomic decontamination into a **single zero-temp-disk streaming pass**.

## Subcommands

`arrg-prep` provides 5 subcommands:

- `arrg-prep meta` — fetch remote ENA/NCBI run metadata and inspect the auto-selected preset.
- `arrg-prep fetch` — stream remote SRA/ENA reads directly to stdout or a compressed FASTQ (`.gz`/`.zst`).
- `arrg-prep trim` — trim synthetic adapters, poly-G tails, merge ancient PE overlaps, or split long-read chimeras.
- `arrg-prep tax` — classify and partition reads using a native read-only `mmap` Kraken 2 `.k2d` database.
- `arrg-prep run` — fused `fetch -> trim -> tax -> partitioned/stdout` pipeline.

## Auto-Selected Presets

| Preset | Target Assay | Key Behavior |
|---|---|---|
| `auto` | Remote `--sra` runs | Queries ENA/NCBI SDL metadata to pick the matching preset |
| `wgs-modern` | Illumina paired-end WGS | Adapter screening, 2-color poly-G trimming, quality trim |
| `capture-target` | Targeted capture / enrichment | Adapter & low-quality end trimming tuned for enriched libraries |
| `ancient-herbarium` | Historic, herbarium, ancient DNA | Overlap-based paired-end merging & short-fragment retention |
| `pacbio-hifi` | PacBio HiFi long reads | Long-read adapter & palindrome/chimera splitting |
| `ont-longread` | Oxford Nanopore long reads | Long-read adapter/chimera splitting |

## Standalone Example

```bash
# 1. Inspect metadata and preset without downloading reads
arrg-prep meta --sra ERR3239334

# 2. Stream, trim, decontaminate & partition viruses in one pass
arrg-prep run --sra ERR3239334 --preset auto \
  --kraken-db /path/to/kraken2_db \
  --mode decontaminate \
  --target-taxid 33090 \
  --confidence 0.05 \
  --min-hit-groups 2 \
  --partition viruses=10239=./partitions/viruses.fq.zst \
  --out-endogenous ./clean.fq.zst \
  --kreport ./run.kreport.tsv \
  --qc-json ./run.qc.json \
  --http-workers 4 --threads 16
```

## Direct Integration into `arrg ingest`

Skip writing cleaned FASTQ altogether by passing `--sra` and `--kraken-db` straight to `arrg ingest`:

```bash
arrg ingest --workspace ./cohort.arrg --library-id LIB1 \
  --sra ERR3239334 --preset auto \
  --kraken-db /path/to/kraken2_db --target-taxid 33090 \
  --partition viruses=10239=./partitions/viruses.fq.zst \
  --kreport ./logs/LIB1.kreport.tsv \
  --qc-json ./logs/LIB1.qc.json \
  --threads 16
```

The measured contamination rate from `.qc.json` is automatically propagated into the library record in `registry.sqlite`.

## Verification Status

`arrg-prep` is **Implemented (Real-Data Smoke-Tested)** — unit tests cover real `k2_viral` PhiX174/TMV classification and partitioning, and server tests exercised a 15 GB `PlusPFP` Kraken 2 database. Note that `fasterq-dump` is used only as a fallback when VDB-only SRA runs cannot be streamed via HTTPS Range requests.
