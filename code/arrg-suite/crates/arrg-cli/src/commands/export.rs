use crate::common::{open_registry, parse_prior_family, read_opt_parquet};
use anyhow::Result;
use arrg_core::IndividualId;
use arrg_store::{
    adjacencies_path, alleles_path, export_gfa, export_plink2_gwas, export_vcf_gz,
    genotypes_gl_path, markers_path, posteriors_path, read_adjacencies, read_alleles,
    read_genotypes_gl, read_markers, read_posteriors, read_rearrangements, read_segment_states,
    read_segments, rearrangements_path, segment_states_path, segments_path,
};
use clap::{Args, Subcommand};
use serde::Serialize;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct ExportArgs {
    #[command(subcommand)]
    pub command: ExportSubcommand,
}

#[derive(Debug, Subcommand)]
pub enum ExportSubcommand {
    /// Export genotypes + SVs as BGZF VCF v4.3.
    Vcf(ExportVcfArgs),
    /// Export macro-synteny graph + haplotype paths as GFA.
    Gfa(ExportGfaArgs),
    /// Export PLINK2 / GWAS dosage + lower-triangular GRM bundle.
    Gwas(ExportGwasArgs),
}

#[derive(Debug, Args)]
pub struct ExportVcfArgs {
    #[arg(long)]
    pub workspace: PathBuf,
    #[arg(long)]
    pub output: PathBuf,
    #[arg(long, default_value = "arrg_ls")]
    pub prior_family: String,
}

#[derive(Debug, Args)]
pub struct ExportGfaArgs {
    #[arg(long)]
    pub workspace: PathBuf,
    #[arg(long)]
    pub output: PathBuf,
    #[arg(long, default_value_t = 1)]
    pub version: u8,
}

#[derive(Debug, Args)]
pub struct ExportGwasArgs {
    #[arg(long)]
    pub workspace: PathBuf,
    #[arg(long)]
    pub output_prefix: PathBuf,
    #[arg(long, default_value = "arrg_ls")]
    pub prior_family: String,
}

#[derive(Debug, Serialize)]
struct ExportSummary {
    format: &'static str,
    output: String,
    records: usize,
}

pub fn run(args: ExportArgs) -> Result<()> {
    match args.command {
        ExportSubcommand::Vcf(a) => {
            let pf = parse_prior_family(&a.prior_family)?;
            let db = open_registry(&a.workspace)?;
            let inds: Vec<IndividualId> = db
                .list_individuals()?
                .into_iter()
                .filter(|i| !i.is_outgroup)
                .map(|i| i.individual_id)
                .collect();
            let markers = read_opt_parquet(markers_path(&a.workspace), read_markers)?;
            let alleles = read_opt_parquet(alleles_path(&a.workspace), read_alleles)?;
            let gls = read_opt_parquet(genotypes_gl_path(&a.workspace), read_genotypes_gl)?;
            let posteriors =
                read_opt_parquet(posteriors_path(&a.workspace, pf), read_posteriors)?;
            let rearrangements =
                read_opt_parquet(rearrangements_path(&a.workspace), read_rearrangements)?;
            export_vcf_gz(
                &a.output,
                &markers,
                &alleles,
                &gls,
                &posteriors,
                &rearrangements,
                &inds,
            )?;
            let sum = ExportSummary {
                format: "vcf",
                output: a.output.display().to_string(),
                records: markers.len() + rearrangements.len(),
            };
            println!("{}", serde_json::to_string_pretty(&sum)?);
            Ok(())
        }
        ExportSubcommand::Gfa(a) => {
            let _ = a.version;
            let segments = read_opt_parquet(segments_path(&a.workspace), read_segments)?;
            let adjacencies = read_opt_parquet(adjacencies_path(&a.workspace), read_adjacencies)?;
            let states = read_opt_parquet(segment_states_path(&a.workspace), read_segment_states)?;
            export_gfa(&a.output, &segments, &adjacencies, &states)?;
            let sum = ExportSummary {
                format: "gfa",
                output: a.output.display().to_string(),
                records: segments.len() + adjacencies.len(),
            };
            println!("{}", serde_json::to_string_pretty(&sum)?);
            Ok(())
        }
        ExportSubcommand::Gwas(a) => {
            let pf = parse_prior_family(&a.prior_family)?;
            let db = open_registry(&a.workspace)?;
            let inds: Vec<IndividualId> = db
                .list_individuals()?
                .into_iter()
                .filter(|i| !i.is_outgroup)
                .map(|i| i.individual_id)
                .collect();
            let markers = read_opt_parquet(markers_path(&a.workspace), read_markers)?;
            let alleles = read_opt_parquet(alleles_path(&a.workspace), read_alleles)?;
            let posteriors =
                read_opt_parquet(posteriors_path(&a.workspace, pf), read_posteriors)?;
            export_plink2_gwas(&a.output_prefix, &markers, &alleles, &posteriors, &inds)?;
            let sum = ExportSummary {
                format: "gwas",
                output: a.output_prefix.display().to_string(),
                records: markers.len(),
            };
            println!("{}", serde_json::to_string_pretty(&sum)?);
            Ok(())
        }
    }
}
