# Example Dataset (`examples/mini_cohort/`)

The repository includes a minimal, version-controlled synthetic cohort at `examples/mini_cohort/` to verify installation and demonstrate workspace layout, validation, and export formats.

## Inputs

| File | Role | Key Contents |
|---|---|---|
| `data/ind1.fa` | Tier 1 diploid assembly | Two 72 bp phased contigs (`ind1#H1#chr1`, `ind1#H2#chr1`) differing at 1 SNP |
| `data/ind2.fa` | Tier 1 diploid assembly | Two 72 bp homozygous contigs (`ind2#H1#chr1`, `ind2#H2#chr1`) |
| `data/ind3_herbarium.fa` | Tier 3 historic WGS | Four 72 bp reads carrying the alternate allele, dated at `120.0 ± 5.0` generations |
| `data/og1.fa` | Haploid outgroup | One 72 bp sequence matching the ancestral/reference allele |
| `data/individuals.tsv` | Cohort individuals | `ind1`, `ind2`, `ind3` (diploid ingroup) + `og1` (haploid outgroup) |
| `data/samples.tsv` | Sample ages & vouchers | `s1`, `s2`, `s_og1` at age `0`; `s3` at `120.0` generations (`herbarium`) |
| `data/libraries.tsv` | Library metadata | Relative paths rewritten to absolute paths by `run_example.sh` |
| `data/pedigree.tsv` | Pedigree edge | `ind3` maternal parent `ind1`, prior confidence `0.99` |
| `data/features.bed` | Liftover test input | Two BED intervals (`locus_a`, `locus_b`) on `chr1` |

## Interpreting the Output

Running `./examples/mini_cohort/run_example.sh /tmp/arrg_mini_cohort_out` produces:

- **`cohort.arrg/epoch_manifest.json`** — Records `epoch_0001`, fast-lane libraries (`lib1`, `lib2`, `lib_og1`), slow-lane libraries (`lib3`), dirty blocks (`uid_knot_7c3e3fefe072`, `uid_seg_2b259a9834c3`), EM iterations (`2`), leave-one-out log-likelihood history (`[-17.501, -17.501]`), and `validation_passed: true`.
- **`cohort.arrg/ancestry.trees`** — Binary `tskit` tree sequence for the committed epoch (openable via Python `tskit.load` or `arrg_py.open_epoch`).
- **`status.json`** — Entity counts and SHA-256 digests for all 13 workspace artifacts.
- **`cohort.vcf.gz`** — Bgzip-compressed VCF v4.3 containing genotypes using the `arrg_ls` prior family (4 records).
- **`synteny.gfa`** — GFA v1.1 macro-synteny graph (2 records).
- **`gwas.*`** — PLINK2-compatible `.pvar`/`.psam`, dosage TSV, and binary GRM files.
- **`design.json`** — EIG/USD follow-up recommendations under a `$200` budget (selecting `ind3` and `ind2` `pav_capture`, `$180` spent).
- **`lifted.bed`** — Empty with diagnostics reporting `pav_absent: 2` because this toy fixture has no `chr1` PAF alignments in `crosswalk.paf.gz`.

## Runtime & Resource Footprint

- **Measured wall-clock time:** `0.079 s` (`arrg 0.2.0` release binary, macOS arm64, 2 threads).
- **Output disk footprint:** < 1 MB total.

## Scope & Caveats

This fixture is a **functional CLI smoke test only**. Its 72 bp repetitive sequence does not exercise realistic pangenome complexity, large structural rearrangements, multi-outgroup HKY85 branch estimation, or streaming SRA/Kraken 2 classification. See [Simulation Design](../validation/simulation-design.md) for the multi-segment rearrangement benchmark generator (`sim_bench`).
