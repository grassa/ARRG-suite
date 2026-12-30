# Graph & Catalog Construction (`arrg build-catalog`)

`arrg build-catalog` compiles the cohort's homologous coordinate framework and frozen $k$-mer dictionary using `arrg-kmer` and `arrg-cbc`.

## What It Produces

1. **Colored compacted de Bruijn graph (cDBG):** Built from registered Tier 1 haplotype assemblies via the built-in pure-Rust builder (or external `ggcat` when `--use-ggcat` is passed).
2. **Repeat knot contraction:** Identifies snarls and repetitive tangles (optionally classified with `--repeat-fasta`) and quarantines them into explicit `DARK_SPAN` knots.
3. **SFS-safe bubble QC & paralog quarantine:** Retains rare population singletons while removing error tips and isolating collapsed paralogs.
4. **Colinear block segmentation:** Uses 1D dynamic programming (optionally respecting `--gff3` gene boundaries) to partition unique homology into canonical segments (`segments.parquet`).
5. **Crosswalk & macro-synteny:** Emits `crosswalk.paf.gz` and computes the deterministic Linear Consensus Path (LCP).
6. **Frozen static MPHF catalog & sidecars:** Compiles a PTRHash-inspired pilot-table minimal perfect hash function (`catalog.mphf`) plus optional `IS_ORGANELLAR` and `IS_CONTAMINANT` sidecar indices.

## Command Usage

```bash
arrg build-catalog --workspace ./cohort.arrg \
  --k 31 \
  --chrom chr1 \
  --repeat-fasta repeats.fa \
  --gff3 annotations.gff3 \
  --organellar-fasta cp_mt.fa \
  --contaminant-fasta contam.fa \
  --threads 16
```

## Key Options

| Flag | Default | Purpose |
|---|---|---|
| `--k` | `31` | Primary cDBG/MPHF $k$-mer size ($\le 31$ for canonical `u64` MPHF) |
| `--repeat-fasta` | none | Repeat library FASTA for 2-stage knot classification |
| `--gff3` | none | Gene annotations for boundary-aware segmentation |
| `--organellar-fasta` | none | Plastid/mitochondrial FASTA(s) tagged `IS_ORGANELLAR` |
| `--contaminant-fasta` | none | Contaminant FASTA(s) tagged `IS_CONTAMINANT` |
| `--use-ggcat` | `false` | Invoke external `ggcat` binary instead of pure-Rust cDBG builder |
| `--chrom` | `chr1` | Default chromosome label |

!!! note "Catalog freezing"
    Once compiled, `catalog.mphf` enables fast single-pass streaming read ingestion in the fast lane. Adding substantially divergent assemblies triggers the slow-lane novelty gate inside `arrg epoch`, using split-only segment updates so existing UIDs remain traceable.
