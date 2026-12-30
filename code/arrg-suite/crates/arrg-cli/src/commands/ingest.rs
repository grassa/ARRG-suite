use crate::common::{
    build_sample_ind_map, configure_threads, open_registry, read_opt_parquet,
    CatalogMetadataCache,
};
use anyhow::{bail, ensure, Result};
use arrg_core::{
    AssayTier, IndividualRecord, LibraryEvidenceRecord, LibraryId, LibraryRecord, MarkerId,
};
use arrg_graphmark::{
    aggregate_signature_blocks, compute_beta_binomial_evidence, compute_decorrelated_block_evidence,
    ingest_tier5_variants, CallableBedMask, DamageMatrix, LibraryGlParams, ReferenceCrosswalk,
    Tier5Config, Tier5SampleSpec,
};
use arrg_kmer::{CatalogStreamScanner, FrozenCatalogDict, StreamCatalogSummary, StreamConfig};
use arrg_prep::cli::{parse_partition_specs, parse_taxid_list};
use arrg_prep::{run_prep_pipeline, FilterMode, InputSpec, PartitionPolicy, PrepConfig, PresetKind};
use arrg_store::{
    alleles_path, compact_workspace_evidence, genotype_evidence_path, markers_path, read_alleles,
    read_markers, read_segments, read_signatures, segments_path, signatures_path,
    write_library_evidence,
};
use clap::Args;
use serde::Serialize;
use std::collections::{BTreeSet, HashMap};
use std::fs;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct IngestArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Specific library ID to ingest (if omitted, ingests all non-outgroup libraries).
    #[arg(long)]
    pub library_id: Option<String>,

    /// Explicit FASTQ/FASTA read files (overrides RegistryDb data_path for --library-id).
    #[arg(long)]
    pub reads: Vec<PathBuf>,

    /// Explicit Tier 5 VCF/BCF/gVCF file.
    #[arg(long)]
    pub vcf: Option<PathBuf>,

    /// Alias for --callable-bed (matching arrg_py.runner).
    #[arg(long)]
    pub bed: Option<PathBuf>,

    /// Tier 5 callable sites BED / BED.GZ mask.
    #[arg(long)]
    pub callable_bed: Option<PathBuf>,

    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,

    /// Remote SRA/ENA run accession streamed directly into MPHF catalog with zero temp FASTQ.
    #[arg(long)]
    pub sra: Option<String>,

    /// Enable streaming adapter/quality/chimera trimming on local reads even without `--sra`/`--kraken-db`.
    #[arg(long)]
    pub trim: bool,

    /// Trimming preset (`auto` inspects ENA metadata when `--sra` is provided).
    #[arg(long, value_enum, default_value_t = PresetKind::Auto)]
    pub preset: PresetKind,

    /// Custom adapters FASTA appended to built-in panels.
    #[arg(long)]
    pub adapters: Option<PathBuf>,

    /// Optional contaminant/PhiX screen FASTA.
    #[arg(long)]
    pub screen_fasta: Option<PathBuf>,

    /// Path to pre-built Kraken2 database directory (`opts.k2d`, `taxo.k2d`, `hash.k2d`).
    #[arg(long)]
    pub kraken_db: Option<PathBuf>,

    /// Taxonomic filtering mode.
    #[arg(long, value_enum, default_value_t = FilterMode::Decontaminate)]
    pub mode: FilterMode,

    /// Focal NCBI taxID (e.g. 3483 for Cannabis sativa, 33090 for Viridiplantae).
    #[arg(long)]
    pub target_taxid: Option<u64>,

    /// Comma-separated NCBI taxIDs to exclude in `decontaminate` mode.
    #[arg(long)]
    pub exclude_taxids: Option<String>,

    /// Kraken2 confidence score threshold (`0.0`..`1.0`).
    #[arg(long, default_value_t = 0.05)]
    pub confidence: f64,

    /// Minimum distinct minimizer hit groups for Kraken2 calls.
    #[arg(long, default_value_t = 2)]
    pub min_hit_groups: u32,

    /// Optional path to save cleaned endogenous reads (`.fq.zst`, `.fq.gz`, or `-`).
    #[arg(long)]
    pub out_endogenous: Option<PathBuf>,

    /// Named taxonomic partition bucket (`NAME=TAX1,TAX2=PATH`, repeatable).
    #[arg(long)]
    pub partition: Vec<String>,

    /// Optional standard 6-column Kraken2 `.kreport.tsv` output path.
    #[arg(long)]
    pub kreport: Option<PathBuf>,

    /// Optional front-end QC JSON summary output path.
    #[arg(long)]
    pub qc_json: Option<PathBuf>,

    /// Parallel HTTP Range prefetch workers for `--sra`.
    #[arg(long, default_value_t = 4)]
    pub http_workers: usize,
}

#[derive(Debug, Serialize)]
struct IngestSummary {
    workspace: String,
    libraries_ingested: usize,
    evidence_records: usize,
    compacted_gl_records: usize,
}

pub fn run(args: IngestArgs) -> Result<()> {
    configure_threads(args.threads);
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let individuals = db.list_individuals()?;
    let samples = db.list_samples()?;
    let libraries = db.list_libraries()?;
    let sample_to_ind = build_sample_ind_map(&samples, &individuals)?;

    let mphf_path = ws.join("catalog.mphf");
    let meta_path = ws.join("catalog_meta.json");
    ensure!(
        mphf_path.exists() && meta_path.exists(),
        "catalog.mphf / catalog_meta.json missing; run `arrg build-catalog` first"
    );
    let dict = FrozenCatalogDict::open_mmap(&mphf_path)?;
    let cat_meta: CatalogMetadataCache = serde_json::from_str(&fs::read_to_string(&meta_path)?)?;

    let segments = read_opt_parquet(segments_path(ws), read_segments)?;
    let markers = read_opt_parquet(markers_path(ws), read_markers)?;
    let alleles = read_opt_parquet(alleles_path(ws), read_alleles)?;
    let signatures = read_opt_parquet(signatures_path(ws), read_signatures)?;

    let bed_path = args.callable_bed.as_ref().or(args.bed.as_ref());
    let callable_mask = match bed_path {
        Some(p) if p.exists() => Some(CallableBedMask::from_bed_file(p, false, None)?),
        _ => None,
    };

    let selected: Vec<LibraryRecord> = if let Some(ref lid) = args.library_id {
        let target = LibraryId::new(lid.clone());
        let found: Vec<LibraryRecord> = libraries
            .into_iter()
            .filter(|l| l.library_id == target)
            .collect();
        ensure!(!found.is_empty(), "library '{}' not found in RegistryDb", lid);
        found
    } else {
        libraries
            .into_iter()
            .filter(|l| {
                sample_to_ind
                    .get(&l.sample_id)
                    .map(|i| !i.is_outgroup)
                    .unwrap_or(false)
            })
            .collect()
    };

    let mut total_ev = 0usize;
    let mut libs_done = 0usize;

    for mut lib in selected {
        let ind = *sample_to_ind
            .get(&lib.sample_id)
            .ok_or_else(|| anyhow::anyhow!("missing sample '{}'", lib.sample_id))?;

        if let Some(ref vcf_path) = args.vcf {
            let crosswalk =
                ReferenceCrosswalk::build(&segments, &cat_meta.crosswalk_paf, &markers, &alleles);
            let t5_out = ingest_tier5_variants(
                vcf_path,
                &crosswalk,
                vec![Tier5SampleSpec {
                    vcf_sample_name: ind.individual_id.as_str().to_string(),
                    individual_id: ind.individual_id.clone(),
                    library_id: lib.library_id.clone(),
                    ploidy: ind.ploidy,
                }],
                callable_mask.as_ref(),
                Tier5Config::default(),
            )?;
            write_library_evidence(genotype_evidence_path(ws, &lib.library_id), &t5_out.evidence)?;
            total_ev += t5_out.evidence.len();
            libs_done += 1;
            continue;
        }

        if lib.assay_tier == AssayTier::T5RefVcf || lib.is_tier5_external {
            if !lib.data_path.is_empty() && PathBuf::from(&lib.data_path).exists() {
                let crosswalk =
                    ReferenceCrosswalk::build(&segments, &cat_meta.crosswalk_paf, &markers, &alleles);
                let t5_out = ingest_tier5_variants(
                    &lib.data_path,
                    &crosswalk,
                    vec![Tier5SampleSpec {
                        vcf_sample_name: ind.individual_id.as_str().to_string(),
                        individual_id: ind.individual_id.clone(),
                        library_id: lib.library_id.clone(),
                        ploidy: ind.ploidy,
                    }],
                    callable_mask.as_ref(),
                    Tier5Config::default(),
                )?;
                write_library_evidence(
                    genotype_evidence_path(ws, &lib.library_id),
                    &t5_out.evidence,
                )?;
                total_ev += t5_out.evidence.len();
            } else {
                write_library_evidence(genotype_evidence_path(ws, &lib.library_id), &[])?;
            }
            libs_done += 1;
            continue;
        }

        let use_prep = args.sra.is_some() || args.kraken_db.is_some() || args.trim;
        let (summary, frontend_contam_rate) = if use_prep {
            let input = if let Some(ref acc) = args.sra {
                InputSpec::Sra {
                    accession: acc.clone(),
                    workers: args.http_workers,
                }
            } else {
                let read_paths = if !args.reads.is_empty() {
                    args.reads.clone()
                } else if !lib.data_path.is_empty() {
                    vec![PathBuf::from(&lib.data_path)]
                } else {
                    bail!("library '{}' has no data_path and no --reads/--sra provided", lib.library_id);
                };
                InputSpec::Local {
                    r1: read_paths[0].clone(),
                    r2: read_paths.get(1).cloned(),
                    interleaved: false,
                }
            };
            let (rules, part_outputs) = parse_partition_specs(&args.partition)?;
            let policy = PartitionPolicy {
                mode: args.mode,
                target_taxid: args.target_taxid,
                exclude_taxids: parse_taxid_list(&args.exclude_taxids)?,
                keep_unclassified: args.mode == FilterMode::Decontaminate,
                confidence: args.confidence,
                min_hit_groups: args.min_hit_groups,
                rules,
            };
            let trim_ov = if args.adapters.is_some() || args.screen_fasta.is_some() {
                let mut t = arrg_prep::TrimConfig::for_preset(args.preset);
                t.adapters_fasta = args.adapters.clone();
                t.screen_fasta = args.screen_fasta.clone();
                Some(t)
            } else {
                None
            };
            let prep_cfg = PrepConfig {
                input,
                preset: args.preset,
                trim_override: trim_ov,
                enable_trim: args.trim || args.sra.is_some(),
                kraken_db: args.kraken_db.clone(),
                partition_policy: policy,
                out_endogenous: args.out_endogenous.clone(),
                partition_outputs: part_outputs,
                kreport_path: args.kreport.clone(),
                qc_json_path: args.qc_json.clone(),
                library_id: lib.library_id.as_str().to_string(),
                threads: args.threads,
                ..Default::default()
            };
            let (prep_sum, arrg_sum_opt) = run_prep_pipeline(
                &prep_cfg,
                Some((&dict, StreamConfig::default(), cat_meta.organellar_registry.as_ref())),
            )?;
            let arrg_sum = arrg_sum_opt.expect("direct ARRG scanner summary expected");
            (arrg_sum, Some(prep_sum.contam_rate))
        } else {
            let read_paths = if !args.reads.is_empty() {
                args.reads.clone()
            } else if !lib.data_path.is_empty() {
                vec![PathBuf::from(&lib.data_path)]
            } else {
                bail!("library '{}' has no data_path and no --reads provided", lib.library_id);
            };
            let mut scanner = CatalogStreamScanner::new(&dict, StreamConfig::default())?;
            for rp in &read_paths {
                scanner.scan_path_or_stdin(rp)?;
            }
            (
                scanner.finish(lib.library_id.clone(), cat_meta.organellar_registry.as_ref()),
                None,
            )
        };

        lib.mu_depth = summary.nuisance.mu_depth.max(0.1);
        lib.error_rate = summary.nuisance.error_rate.clamp(1e-5, 0.25);
        lib.overdispersion_phi = summary.nuisance.overdispersion_phi.clamp(0.0, 0.5);
        lib.contam_rate = frontend_contam_rate
            .map(|fe| fe.max(summary.nuisance.contam_rate))
            .unwrap_or(summary.nuisance.contam_rate)
            .clamp(0.0, 0.5);
        db.upsert_library(&lib)?;
        db.upsert_damage_profile(&summary.damage_record)?;

        let ev = score_library_evidence(
            &lib,
            ind,
            &markers,
            &alleles,
            &signatures,
            &cat_meta.marker_to_locus_id,
            &summary,
        )?;
        total_ev += ev.len();
        write_library_evidence(genotype_evidence_path(ws, &lib.library_id), &ev)?;
        libs_done += 1;
    }

    let compacted = compact_workspace_evidence(ws)?;
    let out = IngestSummary {
        workspace: ws.display().to_string(),
        libraries_ingested: libs_done,
        evidence_records: total_ev,
        compacted_gl_records: compacted,
    };
    println!("{}", serde_json::to_string_pretty(&out)?);
    Ok(())
}

fn score_library_evidence(
    lib: &LibraryRecord,
    ind: &IndividualRecord,
    markers: &[arrg_core::MarkerRecord],
    alleles: &[arrg_core::AlleleRecord],
    signatures: &[arrg_core::SignatureRecord],
    marker_to_locus_id: &HashMap<MarkerId, u32>,
    summary: &StreamCatalogSummary,
) -> Result<Vec<LibraryEvidenceRecord>> {
    let mut alleles_by_m: HashMap<&MarkerId, Vec<&arrg_core::AlleleRecord>> = HashMap::new();
    for a in alleles {
        alleles_by_m.entry(&a.marker_id).or_default().push(a);
    }
    for v in alleles_by_m.values_mut() {
        v.sort_by_key(|a| a.allele_idx);
    }
    let mut sig_blocks_by_m: HashMap<&MarkerId, Vec<u16>> = HashMap::new();
    for s in signatures {
        sig_blocks_by_m.entry(&s.marker_id).or_default().push(s.block_index);
    }

    let damage_matrix =
        DamageMatrix::from_damage_record(&summary.damage_record, lib.error_rate, 5);
    let gl_params = LibraryGlParams {
        mu_depth: lib.mu_depth.max(0.1),
        error_rate: lib.error_rate.clamp(1e-6, 0.45),
        overdispersion_phi: lib.overdispersion_phi.max(0.0),
        allelic_bias: 0.5,
        contam_rate: lib.contam_rate.clamp(0.0, 0.5),
        contam_alt_freq: 0.0,
        damage_matrix,
    };

    let mut out = Vec::new();
    for m in markers {
        let Some(al) = alleles_by_m.get(&m.marker_id) else {
            continue;
        };
        if al.len() < 2 {
            continue;
        }
        let loc_id = marker_to_locus_id.get(&m.marker_id).copied().unwrap_or(0);
        let c0 = summary.allele_counts.get(&(loc_id, 0)).copied().unwrap_or(0);
        let c1 = summary.allele_counts.get(&(loc_id, 1)).copied().unwrap_or(0);
        if c0 == 0 && c1 == 0 {
            continue;
        }
        let blocks: BTreeSet<u16> = sig_blocks_by_m
            .get(&m.marker_id)
            .map(|v| v.iter().copied().collect())
            .unwrap_or_default();
        if lib.assay_tier == AssayTier::T3HistoricWgs && blocks.len() > 1 {
            let all_b: Vec<u16> = blocks.into_iter().collect();
            let obs = aggregate_signature_blocks(&[(0, 0, c0), (0, 1, c1)], &all_b);
            out.extend(compute_decorrelated_block_evidence(
                &lib.library_id,
                &ind.individual_id,
                &m.stable_uid,
                &m.marker_id,
                ind.ploidy,
                &al[0].sequence,
                &al[1].sequence,
                &obs,
                &gl_params,
            )?);
        } else {
            out.extend(compute_beta_binomial_evidence(
                &lib.library_id,
                &ind.individual_id,
                &m.stable_uid,
                &m.marker_id,
                ind.ploidy,
                &al[0].sequence,
                &al[1].sequence,
                c0,
                c1,
                &gl_params,
            )?);
        }
    }
    Ok(out)
}
