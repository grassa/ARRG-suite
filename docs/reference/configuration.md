# Cohort Configuration & TSV Schemas

`arrg register` ingests tab-separated metadata tables into `registry.sqlite`. Example files matching every schema below are provided in [`examples/mini_cohort/data/`](https://github.com/grassa/ARRG-suite/tree/main/examples/mini_cohort/data).

## `individuals.tsv`

| Column | Type | Required | Description |
|---|---|---|---|
| `individual_id` | string | Yes | Unique individual identifier |
| `taxon` | string | Yes | Species or taxon label |
| `population` | string | Yes | Population / group label |
| `ploidy` | int | Yes | Biological ploidy (`1`, `2`, `3`, `4`, ...) |
| `sex_or_mating_type` | string | No | Optional sex/mating-type annotation (may be blank) |
| `is_outgroup` | bool | Yes | `true` for polarization outgroups, `false` for ingroup individuals |

## `samples.tsv`

| Column | Type | Required | Description |
|---|---|---|---|
| `sample_id` | string | Yes | Unique biological sample ID |
| `individual_id` | string | Yes | Foreign key to `individuals.tsv` |
| `collection_age_gen` | float | Yes | Sampling age in generations before present (`0.0` for modern) |
| `age_sd_gen` | float | Yes | Standard deviation of sampling age (`0.0` if exact) |
| `tissue` | string | No | Tissue type (e.g., `leaf`, `herbarium`) |
| `voucher_id` | string | No | Museum / herbarium voucher identifier |

## `libraries.tsv`

| Column | Type | Required | Description |
|---|---|---|---|
| `library_id` | string | Yes | Unique sequencing library ID |
| `sample_id` | string | Yes | Foreign key to `samples.tsv` |
| `assay_tier` | string | Yes | e.g., `haplotype_assembly`, `modern_wgs`, `historic_wgs`, `capture`, `external_vcf` |
| `data_path` | string | Yes | Path to FASTA/FASTQ/VCF (or placeholder when streaming with `--sra`) |
| `prep_type` | string | Yes | e.g., `hifi`, `illumina`, `aDNA`, `ref` |
| `mu_depth` | float | No | Expected mean sequencing depth |
| `error_rate` | float | No | Baseline per-base sequencing error rate |
| `overdispersion_phi` | float | No | Beta-Binomial overdispersion parameter |
| `contam_rate` | float | No | Baseline contamination fraction (updated automatically by `arrg ingest --qc-json`) |
| `is_tier5_external` | bool | Yes | `true` for external VCFs barred from modifying the homology axis |

## `pedigree.tsv` *(optional)*

| Column | Type | Description |
|---|---|---|
| `offspring_id` | string | Child `individual_id` |
| `parent_id` | string | Parent `individual_id` |
| `role` | string | `maternal`, `paternal`, or `parent` |
| `selfing_generations` | int | Number of intervening selfing generations |
| `prior_confidence` | float | Confidence weight in `[0, 1]` |
| `source` | string | Provenance (e.g., `recorded`, `inferred`) |

## Environment Variables

| Variable | Purpose |
|---|---|
| `ARRG_BIN` | Override path to `arrg` binary in `examples/mini_cohort/run_example.sh` and `arrg_py.ArrgCli` |
| `PYTHONPATH` | Include `code/arrg-suite/python` to import `arrg_py` and `sim_bench` |
