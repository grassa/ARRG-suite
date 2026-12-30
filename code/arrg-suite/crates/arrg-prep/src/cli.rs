//! Shared CLI command definitions used by both `arrg-prep` standalone binary and `arrg prep`.

use crate::fetch::InputSpec;
use crate::kraken::{FilterMode, PartitionPolicy, PartitionRule, DEFAULT_EXCLUDE_TAXIDS};
use crate::metadata::{fetch_run_metadata, resolve_preset, PresetKind};
use crate::pipeline::{run_prep_pipeline, PrepConfig};
use anyhow::{bail, Result};
use clap::{Args, Subcommand};
use std::collections::HashMap;
use std::path::PathBuf;

#[derive(Debug, Subcommand)]
pub enum PrepCommand {
    /// Fetch remote ENA/NCBI run metadata and show auto-selected trimming preset.
    Meta(MetaArgs),
    /// Stream remote SRA/ENA reads directly to stdout or a compressed FASTQ file.
    Fetch(FetchArgs),
    /// Trim synthetic adapters, merge PE overlaps (ancient), or split long-read chimeras.
    Trim(TrimArgs),
    /// Classify and partition reads using a native memory-mapped Kraken2 `.k2d` database.
    Tax(TaxArgs),
    /// Run the fused streaming pipeline (fetch -> trim -> tax -> partitioned/stdout outputs).
    Run(RunArgs),
}

#[derive(Debug, Args)]
pub struct MetaArgs {
    /// SRA/ENA run accession (e.g. SRR..., ERR..., DRR...).
    #[arg(long)]
    pub sra: String,
}

#[derive(Debug, Args)]
pub struct FetchArgs {
    /// SRA/ENA run accession.
    #[arg(long)]
    pub sra: String,
    /// Output FASTQ path (`.gz`, `.zst`, plain, or `-` for stdout).
    #[arg(long, default_value = "-")]
    pub out: PathBuf,
    /// Optional R2 output path for paired-end runs.
    #[arg(long)]
    pub out_r2: Option<PathBuf>,
    /// Parallel HTTP Range prefetch workers.
    #[arg(long, default_value_t = 4)]
    pub http_workers: usize,
}

#[derive(Debug, Args)]
pub struct TrimArgs {
    /// Input R1 FASTQ/FASTA/BAM/SAM path (or `-` for stdin).
    #[arg(long, default_value = "-")]
    pub r1: PathBuf,
    /// Optional input R2 path for paired-end trimming.
    #[arg(long)]
    pub r2: Option<PathBuf>,
    /// Preset (`auto`, `wgs-modern`, `capture-target`, `ancient-herbarium`, `pacbio-hifi`, `ont-longread`).
    #[arg(long, value_enum, default_value_t = PresetKind::Auto)]
    pub preset: PresetKind,
    /// Custom adapters FASTA to append to built-in panels.
    #[arg(long)]
    pub adapters: Option<PathBuf>,
    /// Optional contaminant/PhiX screen FASTA.
    #[arg(long)]
    pub screen_fasta: Option<PathBuf>,
    /// Output cleaned FASTQ path (`.gz`, `.zst`, plain, or `-` for stdout).
    #[arg(long, default_value = "-")]
    pub out: PathBuf,
    /// Optional R2 output path.
    #[arg(long)]
    pub out_r2: Option<PathBuf>,
    /// QC JSON summary output path.
    #[arg(long)]
    pub qc_json: Option<PathBuf>,
    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,
}

#[derive(Debug, Args)]
pub struct TaxArgs {
    /// Input R1 FASTQ/FASTA/BAM/SAM path (or `-` for stdin).
    #[arg(long, default_value = "-")]
    pub r1: PathBuf,
    /// Optional input R2 path for paired-end classification.
    #[arg(long)]
    pub r2: Option<PathBuf>,
    /// Path to pre-built Kraken2 database directory (`opts.k2d`, `taxo.k2d`, `hash.k2d`).
    #[arg(long)]
    pub kraken_db: PathBuf,
    /// Filtering mode.
    #[arg(long, value_enum, default_value_t = FilterMode::Decontaminate)]
    pub mode: FilterMode,
    /// Focal taxon NCBI taxID (e.g. 3483 for Cannabis sativa, 33090 for Viridiplantae).
    #[arg(long)]
    pub target_taxid: Option<u64>,
    /// Comma-separated NCBI taxIDs to exclude in `decontaminate` mode.
    #[arg(long)]
    pub exclude_taxids: Option<String>,
    /// Kraken2 confidence score threshold (`0.0`..`1.0`).
    #[arg(long, default_value_t = 0.05)]
    pub confidence: f64,
    /// Minimum distinct minimizer hit groups required to call a taxon.
    #[arg(long, default_value_t = 2)]
    pub min_hit_groups: u32,
    /// Named partition bucket rule (`NAME=TAX1,TAX2=PATH`, repeatable).
    #[arg(long)]
    pub partition: Vec<String>,
    /// Output endogenous FASTQ path (`.gz`, `.zst`, plain, or `-` for stdout).
    #[arg(long, default_value = "-")]
    pub out: PathBuf,
    /// Optional R2 output path for endogenous pairs.
    #[arg(long)]
    pub out_r2: Option<PathBuf>,
    /// Standard 6-column Kraken2 `.kreport.tsv` output path.
    #[arg(long)]
    pub kreport: Option<PathBuf>,
    /// QC JSON summary output path.
    #[arg(long)]
    pub qc_json: Option<PathBuf>,
    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,
}

#[derive(Debug, Args)]
pub struct RunArgs {
    /// Remote SRA/ENA accession (mutually exclusive with `--r1`).
    #[arg(long)]
    pub sra: Option<String>,
    /// Local R1 FASTQ/FASTA/BAM/SAM path (or `-` for stdin).
    #[arg(long)]
    pub r1: Option<PathBuf>,
    /// Optional local R2 path.
    #[arg(long)]
    pub r2: Option<PathBuf>,
    /// Preset (`auto` fetches ENA metadata when `--sra` is given).
    #[arg(long, value_enum, default_value_t = PresetKind::Auto)]
    pub preset: PresetKind,
    /// Custom adapters FASTA.
    #[arg(long)]
    pub adapters: Option<PathBuf>,
    /// Optional contaminant/PhiX screen FASTA.
    #[arg(long)]
    pub screen_fasta: Option<PathBuf>,
    /// Path to pre-built Kraken2 database directory.
    #[arg(long)]
    pub kraken_db: Option<PathBuf>,
    /// Filtering mode (`decontaminate` or `retain-clade`).
    #[arg(long, value_enum, default_value_t = FilterMode::Decontaminate)]
    pub mode: FilterMode,
    /// Focal taxon NCBI taxID.
    #[arg(long)]
    pub target_taxid: Option<u64>,
    /// Comma-separated excluded NCBI taxIDs.
    #[arg(long)]
    pub exclude_taxids: Option<String>,
    /// Kraken2 confidence threshold.
    #[arg(long, default_value_t = 0.05)]
    pub confidence: f64,
    /// Minimum distinct minimizer hit groups.
    #[arg(long, default_value_t = 2)]
    pub min_hit_groups: u32,
    /// Named partition bucket rule (`NAME=TAX1,TAX2=PATH`, repeatable).
    #[arg(long)]
    pub partition: Vec<String>,
    /// Output endogenous FASTQ path (`.gz`, `.zst`, plain, or `-` for stdout).
    #[arg(long, default_value = "-")]
    pub out_endogenous: PathBuf,
    /// Optional R2 output path for endogenous pairs.
    #[arg(long)]
    pub out_endogenous_r2: Option<PathBuf>,
    /// Standard 6-column Kraken2 `.kreport.tsv` output path.
    #[arg(long)]
    pub kreport: Option<PathBuf>,
    /// QC JSON summary output path.
    #[arg(long)]
    pub qc_json: Option<PathBuf>,
    /// Parallel HTTP Range prefetch workers.
    #[arg(long, default_value_t = 4)]
    pub http_workers: usize,
    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,
}

/// Parse repeatable `NAME=TAX1,TAX2=PATH` specs into `PartitionRule`s + output path map.
pub fn parse_partition_specs(specs: &[String]) -> Result<(Vec<PartitionRule>, HashMap<String, PathBuf>)> {
    let mut rules = Vec::new();
    let mut outputs = HashMap::new();
    for raw in specs {
        let parts: Vec<&str> = raw.splitn(3, '=').collect();
        if parts.len() != 3 {
            bail!("invalid --partition spec '{raw}' (expected NAME=TAXID1,TAXID2=PATH)");
        }
        let name = parts[0].trim().to_string();
        let taxids: Vec<u64> = parts[1]
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<u64>())
            .collect::<std::result::Result<Vec<_>, _>>()
            .map_err(|e| anyhow::anyhow!("invalid taxid in --partition '{raw}': {e}"))?;
        let path = PathBuf::from(parts[2].trim());
        rules.push(PartitionRule {
            name: name.clone(),
            external_taxids: taxids,
        });
        outputs.insert(name, path);
    }
    Ok((rules, outputs))
}

pub fn parse_taxid_list(raw: &Option<String>) -> Result<Vec<u64>> {
    let Some(s) = raw else {
        return Ok(DEFAULT_EXCLUDE_TAXIDS.to_vec());
    };
    s.split(',')
        .map(str::trim)
        .filter(|t| !t.is_empty())
        .map(|t| t.parse::<u64>().map_err(|e| anyhow::anyhow!("invalid taxid '{t}': {e}")))
        .collect()
}

pub fn dispatch(cmd: PrepCommand) -> Result<()> {
    match cmd {
        PrepCommand::Meta(args) => {
            let meta = fetch_run_metadata(&args.sra)?;
            let preset = resolve_preset(Some(&meta), PresetKind::Auto);
            let out = serde_json::json!({
                "metadata": meta,
                "resolved_preset": preset,
            });
            println!("{}", serde_json::to_string_pretty(&out)?);
            Ok(())
        }
        PrepCommand::Fetch(args) => {
            let cfg = PrepConfig {
                input: InputSpec::Sra {
                    accession: args.sra,
                    workers: args.http_workers,
                },
                enable_trim: false,
                out_endogenous: Some(args.out),
                out_endogenous_r2: args.out_r2,
                ..Default::default()
            };
            let (summary, _) = run_prep_pipeline(&cfg, None)?;
            eprintln!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        PrepCommand::Trim(args) => {
            let mut trim_ov = if args.adapters.is_some() || args.screen_fasta.is_some() {
                let mut t = crate::trim::TrimConfig::for_preset(args.preset);
                t.adapters_fasta = args.adapters;
                t.screen_fasta = args.screen_fasta;
                Some(t)
            } else {
                None
            };
            let cfg = PrepConfig {
                input: InputSpec::Local {
                    r1: args.r1,
                    r2: args.r2,
                    interleaved: false,
                },
                preset: args.preset,
                trim_override: trim_ov.take(),
                enable_trim: true,
                out_endogenous: Some(args.out),
                out_endogenous_r2: args.out_r2,
                qc_json_path: args.qc_json,
                threads: args.threads,
                ..Default::default()
            };
            let (summary, _) = run_prep_pipeline(&cfg, None)?;
            eprintln!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        PrepCommand::Tax(args) => {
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
            let cfg = PrepConfig {
                input: InputSpec::Local {
                    r1: args.r1,
                    r2: args.r2,
                    interleaved: false,
                },
                enable_trim: false,
                kraken_db: Some(args.kraken_db),
                partition_policy: policy,
                out_endogenous: Some(args.out),
                out_endogenous_r2: args.out_r2,
                partition_outputs: part_outputs,
                kreport_path: args.kreport,
                qc_json_path: args.qc_json,
                threads: args.threads,
                ..Default::default()
            };
            let (summary, _) = run_prep_pipeline(&cfg, None)?;
            eprintln!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
        PrepCommand::Run(args) => {
            let input = match (args.sra, args.r1) {
                (Some(acc), None) => InputSpec::Sra {
                    accession: acc,
                    workers: args.http_workers,
                },
                (None, Some(r1)) => InputSpec::Local {
                    r1,
                    r2: args.r2,
                    interleaved: false,
                },
                _ => bail!("specify exactly one of --sra <ACC> or --r1 <PATH>"),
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
                let mut t = crate::trim::TrimConfig::for_preset(args.preset);
                t.adapters_fasta = args.adapters;
                t.screen_fasta = args.screen_fasta;
                Some(t)
            } else {
                None
            };
            let cfg = PrepConfig {
                input,
                preset: args.preset,
                trim_override: trim_ov,
                enable_trim: true,
                kraken_db: args.kraken_db,
                partition_policy: policy,
                out_endogenous: Some(args.out_endogenous),
                out_endogenous_r2: args.out_endogenous_r2,
                partition_outputs: part_outputs,
                kreport_path: args.kreport,
                qc_json_path: args.qc_json,
                threads: args.threads,
                ..Default::default()
            };
            let (summary, _) = run_prep_pipeline(&cfg, None)?;
            eprintln!("{}", serde_json::to_string_pretty(&summary)?);
            Ok(())
        }
    }
}
