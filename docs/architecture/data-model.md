# Data Model

ARRG-suite models a cohort around strict entity separation so multiple samples (e.g., modern leaf and dated voucher tissue) and multiple sequencing libraries (e.g., HiFi, Illumina WGS, targeted capture) can map cleanly to one biological individual without leaking lineage identity.

## Biological & Experimental Hierarchy

```text
Individual (ploidy, population, taxon, is_outgroup)
  ├── Pedigree Edge (offspring_id, parent_id, role, selfing_generations, prior_confidence)
  └── Sample (collection_age_gen, age_sd_gen, tissue, voucher_id)
        └── Library (assay_tier, prep_type, mu_depth, error_rate, overdispersion_phi, contam_rate, is_tier5_external)
```

- **Individuals** represent biological organisms and carry ploidy, population label, and outgroup status.
- **Samples** carry temporal information (`collection_age_gen` and uncertainty `age_sd_gen`) and voucher metadata.
- **Libraries** carry assay-tier provenance, sequencing error/overdispersion/contamination rates, and the strict `is_tier5_external` flag preventing legacy VCFs from redefining the homology axis.

## Genomic & Evolutionary Entities

| Entity | Identifier / Table | Description |
|---|---|---|
| **Segment / Knot** | `uid_seg_*`, `uid_knot_*` (`segments.parquet`) | Canonical homologous interval or quarantined repeat knot on the split-only axis |
| **Marker & Signature** | `uid_mrkj_*` (`markers.parquet`, `signatures.parquet`) | Graph-derived SNP/SV loci and CELF-selected non-redundant k-mer signature sets |
| **Evidence GL** | `genotypes_gl.parquet` | Immutable data-only likelihoods indexed by library and marker |
| **Posterior Simplex** | `posteriors_arrg_ls.parquet` | Prior-informed posteriors tagged by prior family (`arrg_ls`, etc.) |
| **Local Genealogy** | `ancestry.trees` | `tskit` tree sequence connecting active carriers ($Z=1$) and isolating absent carriers ($Z=0$) |
| **Recombination Map** | `rate_map.parquet` | Estimated $r_0(x)$, suppression factor $\kappa(x)$, and scaling $\eta$ |
| **Reliability Gate** | `reliability_gates.parquet` | Family-LOO scores and $g_u$ gating weights |
| **Epoch** | `epoch_NNNN` (`epoch_manifest.json`) | Immutable committed snapshot tying all digests together |
