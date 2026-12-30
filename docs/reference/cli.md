# CLI Reference

Complete subcommand reference verified against live `arrg 0.2.0 --help` and `arrg-prep 0.2.0 --help`.

## `arrg` (16 Subcommands)

| Subcommand | Purpose | Key Options |
|---|---|---|
| `init` | Initialize an ARRG workspace directory and SQLite registry | `[WORKSPACE]`, `--workspace`, `--force` |
| `prep` | Embedded `arrg-prep` front end (`meta`, `fetch`, `trim`, `tax`, `run`) | See `arrg-prep` below |
| `register` | Register individuals, samples, libraries, and pedigree/relatedness records | `--workspace`, `--individuals`, `--samples`, `--libraries`, `--pedigree`, `--relatedness`, `--manifest` |
| `build-catalog` | Build cDBG, contract knots, segment colinear blocks, and compile MPHF catalog | `--workspace`, `--k` (`31`), `--repeat-fasta`, `--gff3`, `--organellar-fasta`, `--contaminant-fasta`, `--threads`, `--use-ggcat`, `--chrom` (`chr1`) |
| `ingest` | Stream reads against frozen MPHF catalog or ingest Tier 5 VCF/gVCF+BED | `--workspace`, `--library-id`, `--reads`, `--vcf`, `--callable-bed`/`--bed`, `--sra`, `--trim`, `--preset` (`auto`), `--adapters`, `--screen-fasta`, `--kraken-db`, `--mode` (`decontaminate`), `--target-taxid`, `--exclude-taxids`, `--confidence` (`0.05`), `--min-hit-groups` (`2`), `--out-endogenous`, `--partition`, `--kreport`, `--qc-json`, `--http-workers` (`4`), `--threads` |
| `polarize` | Run 1..M multi-outgroup HKY85 + EM Empirical Bayes SFS & SV polarization | `--workspace`, `--outgroup` (repeatable), `--outgroups` (comma-separated), `--paf`, `--tree` (`ladder`), `--model` (`hky85`/`k80`/`jc69`), `--threads` |
| `ls` | Run structure-aware Li–Stephens copying, family-LOO gate & dual-decomp. phasing | `--workspace`, `--threads`, `--max-active-donors` (`32`) |
| `tree` | Infer local block genealogies and stitch sorted `tskit` `.trees` file | `--workspace`, `--engine` (`native`/`tsinfer`/`singer`), `--mcmc-samples` (`16`), `--seed` (`20261215`), `--threads` |
| `reconcile` | Reconcile PAV/CNV states, extremity adjacencies & branch-placed rearrangements | `--workspace`, `--chrom` (`chr1`) |
| `rmap` | Fit 5-source structure-conditioned recombination map & identifiability matrix | `--workspace`, `--genetic-map`, `--chrom` (`chr1`) |
| `epoch` | Execute dependency-driven fast/slow-lane epoch update & cross-fitted EM | `--workspace`, `--epoch-id`, `--engine` (`native`), `--mcmc-samples` (`16`), `--seed` (`20261215`), `--clean-rebuild`, `--k` (`31`), `--genetic-map`, `--callable-bed`, `--threads`, `--chrom` (`chr1`) |
| `liftover` | Project BED/GFF3/bedGraph intervals via `crosswalk.paf.gz` | `--workspace`, `--from-epoch`, `--to-epoch`, `--from-asm`, `--to-asm`, `--format`, `--input`, `--output`, `--min-mapq` (`0`), `--primary-only` |
| `design` | Rank sequencing, crosses, herbarium vouchers, or CELF assay panels by EIG/USD | Subcommands: `sequencing`, `crosses`, `herbarium`, `assay`; or `--workspace`, `--mode`, `--budget`, `--output`, `--input`, `--max-signatures` (`8`) |
| `export` | Export cohort genotypes, macro-synteny GFA, or PLINK2/GWAS matrices | Subcommands: `vcf` (`--workspace`, `--output`, `--prior-family`), `gfa` (`--workspace`, `--output`, `--version`), `gwas` (`--workspace`, `--output-prefix`, `--prior-family`) |
| `validate` | Deterministically validate schema, probabilities, data-only GLs & `tskit` trees | `--workspace`, `--strict` |
| `status` | Display cohort, epoch & content-addressed SHA-256 artifact digest summary | `--workspace`, `--json` |

## `arrg-prep` (5 Subcommands)

| Subcommand | Purpose | Key Options |
|---|---|---|
| `meta` | Fetch remote ENA/NCBI run metadata & show auto-selected preset | `--sra` |
| `fetch` | Stream remote SRA/ENA reads to stdout or compressed FASTQ | `--sra`, `--out` (`-`), `--out-r2`, `--http-workers` (`4`) |
| `trim` | Trim adapters, merge PE overlaps (ancient), or split long-read chimeras | `--r1` (`-`), `--r2`, `--preset` (`auto`), `--adapters`, `--screen-fasta`, `--out` (`-`), `--out-r2`, `--qc-json`, `--threads` |
| `tax` | Classify & partition reads using native `mmap` Kraken 2 `.k2d` database | `--r1` (`-`), `--r2`, `--kraken-db`, `--mode` (`decontaminate`/`retain-clade`), `--target-taxid`, `--exclude-taxids`, `--confidence` (`0.05`), `--min-hit-groups` (`2`), `--partition`, `--out` (`-`), `--out-r2`, `--kreport`, `--qc-json`, `--threads` |
| `run` | Run fused streaming pipeline (`fetch -> trim -> tax -> outputs`) | `--sra` or `--r1`/`--r2`, `--preset` (`auto`), `--adapters`, `--screen-fasta`, `--kraken-db`, `--mode`, `--target-taxid`, `--exclude-taxids`, `--confidence`, `--min-hit-groups`, `--partition`, `--out-endogenous` (`-`), `--out-endogenous-r2`, `--kreport`, `--qc-json`, `--http-workers` (`4`), `--threads` |

Allowed `--preset` values: `auto`, `wgs-modern`, `capture-target`, `ancient-herbarium`, `pacbio-hifi`, `ont-longread`.

Allowed `--mode` values: `decontaminate`, `retain-clade`.
