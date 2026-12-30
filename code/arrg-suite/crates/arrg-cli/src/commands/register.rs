use crate::common::open_registry;
use anyhow::{bail, Context, Result};
use arrg_core::{
    AssayTier, IndividualId, IndividualRecord, LibraryId, LibraryRecord, PedigreeEdgeRecord,
    PedigreeRole, RelatednessRecord, SampleId, SampleRecord,
};
use clap::Args;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Debug, Args)]
pub struct RegisterArgs {
    /// Workspace directory containing registry.sqlite.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Individuals TSV file.
    #[arg(long)]
    pub individuals: Option<PathBuf>,

    /// Samples TSV file.
    #[arg(long)]
    pub samples: Option<PathBuf>,

    /// Libraries TSV file.
    #[arg(long)]
    pub libraries: Option<PathBuf>,

    /// Pedigree edges TSV file.
    #[arg(long)]
    pub pedigree: Option<PathBuf>,

    /// Empirical relatedness TSV file.
    #[arg(long)]
    pub relatedness: Option<PathBuf>,

    /// Combined manifest file (JSON or TSV sample sheet).
    #[arg(long)]
    pub manifest: Option<PathBuf>,
}

#[derive(Debug, Default, Deserialize)]
struct JsonManifest {
    #[serde(default)]
    individuals: Vec<IndividualRecord>,
    #[serde(default)]
    samples: Vec<SampleRecord>,
    #[serde(default)]
    libraries: Vec<LibraryRecord>,
    #[serde(default, alias = "pedigree")]
    pedigree_edges: Vec<PedigreeEdgeRecord>,
    #[serde(default)]
    relatedness: Vec<RelatednessRecord>,
    individuals_tsv: Option<PathBuf>,
    samples_tsv: Option<PathBuf>,
    libraries_tsv: Option<PathBuf>,
    pedigree_tsv: Option<PathBuf>,
    relatedness_tsv: Option<PathBuf>,
}

#[derive(Debug, Default)]
struct ParsedBatch {
    individuals: Vec<IndividualRecord>,
    samples: Vec<SampleRecord>,
    libraries: Vec<LibraryRecord>,
    pedigree_edges: Vec<PedigreeEdgeRecord>,
    relatedness: Vec<RelatednessRecord>,
}

#[derive(Debug, Serialize)]
struct RegisterSummary {
    workspace: String,
    individuals_upserted: usize,
    samples_upserted: usize,
    libraries_upserted: usize,
    pedigree_edges_upserted: usize,
    relatedness_upserted: usize,
}

fn parse_bool(s: &str) -> bool {
    matches!(
        s.trim().to_ascii_lowercase().as_str(),
        "1" | "true" | "yes" | "y" | "t"
    )
}

fn read_tsv_rows(path: &Path) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read TSV '{}'", path.display()))?;
    let mut lines = text
        .lines()
        .map(|l| l.trim_end_matches(&['\r', '\n'][..]))
        .filter(|l| {
            let t = l.trim();
            !t.is_empty() && !t.starts_with('#')
        });
    let Some(hdr_line) = lines.next() else {
        return Ok((Vec::new(), Vec::new()));
    };
    let headers: Vec<String> = hdr_line
        .split('\t')
        .map(|h| h.trim().to_ascii_lowercase())
        .collect();
    let rows: Vec<Vec<String>> = lines
        .map(|line| line.split('\t').map(|c| c.trim().to_string()).collect())
        .collect();
    Ok((headers, rows))
}

fn col_lookup<'a>(headers: &[String], row: &'a [String], aliases: &[&str]) -> Option<&'a str> {
    for alias in aliases {
        if let Some(idx) = headers.iter().position(|h| h == alias) {
            if let Some(val) = row.get(idx) {
                let t = val.trim();
                if !t.is_empty() && t != "." && t != "NA" && t != "NULL" {
                    return Some(t);
                }
            }
        }
    }
    None
}

fn parse_individuals_tsv(path: &Path) -> Result<Vec<IndividualRecord>> {
    let (headers, rows) = read_tsv_rows(path)?;
    if headers.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        let ind_id = col_lookup(&headers, row, &["individual_id", "ind_id", "iid", "id"])
            .ok_or_else(|| {
                anyhow::anyhow!("{}: row {} missing individual_id", path.display(), i + 1)
            })?;
        let taxon = col_lookup(&headers, row, &["taxon", "species"])
            .unwrap_or("unknown")
            .to_string();
        let population = col_lookup(&headers, row, &["population", "pop"])
            .unwrap_or("pop0")
            .to_string();
        let ploidy: u8 = col_lookup(&headers, row, &["ploidy"])
            .map(|v| v.parse())
            .transpose()
            .with_context(|| format!("{}: row {} invalid ploidy", path.display(), i + 1))?
            .unwrap_or(2)
            .max(1);
        let sex_or_mating_type =
            col_lookup(&headers, row, &["sex_or_mating_type", "sex", "mating_type"])
                .map(|s| s.to_string());
        let is_outgroup = col_lookup(&headers, row, &["is_outgroup", "outgroup"])
            .map(parse_bool)
            .unwrap_or(false);
        out.push(IndividualRecord {
            individual_id: IndividualId::new(ind_id),
            taxon,
            population,
            ploidy,
            sex_or_mating_type,
            is_outgroup,
        });
    }
    Ok(out)
}

fn parse_samples_tsv(path: &Path) -> Result<Vec<SampleRecord>> {
    let (headers, rows) = read_tsv_rows(path)?;
    if headers.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        let sample_id = col_lookup(&headers, row, &["sample_id", "sid"])
            .ok_or_else(|| anyhow::anyhow!("{}: row {} missing sample_id", path.display(), i + 1))?;
        let individual_id =
            col_lookup(&headers, row, &["individual_id", "ind_id", "iid"]).ok_or_else(|| {
                anyhow::anyhow!("{}: row {} missing individual_id", path.display(), i + 1)
            })?;
        let collection_age_gen: f64 = col_lookup(
            &headers,
            row,
            &["collection_age_gen", "age_gen", "sample_age_gen", "age"],
        )
        .map(|v| v.parse())
        .transpose()
        .with_context(|| format!("{}: row {} invalid collection_age_gen", path.display(), i + 1))?
        .unwrap_or(0.0);
        let age_sd_gen: f64 = col_lookup(&headers, row, &["age_sd_gen", "age_sd"])
            .map(|v| v.parse())
            .transpose()
            .with_context(|| format!("{}: row {} invalid age_sd_gen", path.display(), i + 1))?
            .unwrap_or(0.0);
        let tissue = col_lookup(&headers, row, &["tissue"]).map(|s| s.to_string());
        let voucher_id =
            col_lookup(&headers, row, &["voucher_id", "voucher"]).map(|s| s.to_string());
        out.push(SampleRecord {
            sample_id: SampleId::new(sample_id),
            individual_id: IndividualId::new(individual_id),
            collection_age_gen,
            age_sd_gen,
            tissue,
            voucher_id,
        });
    }
    Ok(out)
}

fn parse_libraries_tsv(path: &Path) -> Result<Vec<LibraryRecord>> {
    let (headers, rows) = read_tsv_rows(path)?;
    if headers.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        let library_id = col_lookup(&headers, row, &["library_id", "lib_id"]).ok_or_else(|| {
            anyhow::anyhow!("{}: row {} missing library_id", path.display(), i + 1)
        })?;
        let sample_id = col_lookup(&headers, row, &["sample_id", "sid"]).ok_or_else(|| {
            anyhow::anyhow!("{}: row {} missing sample_id", path.display(), i + 1)
        })?;
        let assay_tier = col_lookup(&headers, row, &["assay_tier", "tier"])
            .map(AssayTier::from_str_lossy)
            .unwrap_or(AssayTier::T2ModernWgs);
        let data_path = col_lookup(&headers, row, &["data_path", "reads", "vcf", "path"])
            .unwrap_or("")
            .to_string();
        let prep_type = col_lookup(&headers, row, &["prep_type", "prep"])
            .unwrap_or("wgs")
            .to_string();
        let mu_depth: f64 = col_lookup(&headers, row, &["mu_depth", "depth"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(10.0);
        let error_rate: f64 = col_lookup(&headers, row, &["error_rate"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.002);
        let overdispersion_phi: f64 = col_lookup(&headers, row, &["overdispersion_phi", "phi"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.01);
        let contam_rate: f64 = col_lookup(&headers, row, &["contam_rate"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.0);
        let is_tier5_external = col_lookup(&headers, row, &["is_tier5_external", "tier5"])
            .map(parse_bool)
            .unwrap_or(assay_tier == AssayTier::T5RefVcf);

        out.push(LibraryRecord {
            library_id: LibraryId::new(library_id),
            sample_id: SampleId::new(sample_id),
            assay_tier,
            data_path,
            prep_type,
            mu_depth,
            error_rate,
            overdispersion_phi,
            contam_rate,
            is_tier5_external,
        });
    }
    Ok(out)
}

fn parse_pedigree_tsv(path: &Path) -> Result<Vec<PedigreeEdgeRecord>> {
    let (headers, rows) = read_tsv_rows(path)?;
    if headers.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        let offspring_id =
            col_lookup(&headers, row, &["offspring_id", "child_id", "offspring"]).ok_or_else(
                || anyhow::anyhow!("{}: row {} missing offspring_id", path.display(), i + 1),
            )?;
        let parent_id =
            col_lookup(&headers, row, &["parent_id", "parent"]).ok_or_else(|| {
                anyhow::anyhow!("{}: row {} missing parent_id", path.display(), i + 1)
            })?;
        let role = col_lookup(&headers, row, &["role", "parent_role"])
            .map(PedigreeRole::from_str_lossy)
            .unwrap_or(PedigreeRole::Unknown);
        let selfing_generations: u16 =
            col_lookup(&headers, row, &["selfing_generations", "self_gen"])
                .map(|v| v.parse())
                .transpose()?
                .unwrap_or(0);
        let prior_confidence: f64 =
            col_lookup(&headers, row, &["prior_confidence", "confidence"])
                .map(|v| v.parse())
                .transpose()?
                .unwrap_or(1.0);
        let source = col_lookup(&headers, row, &["source"])
            .unwrap_or("pedigree")
            .to_string();
        out.push(PedigreeEdgeRecord {
            offspring_id: IndividualId::new(offspring_id),
            parent_id: IndividualId::new(parent_id),
            role,
            selfing_generations,
            prior_confidence,
            source,
        });
    }
    Ok(out)
}

fn parse_relatedness_tsv(path: &Path) -> Result<Vec<RelatednessRecord>> {
    let (headers, rows) = read_tsv_rows(path)?;
    if headers.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(rows.len());
    for (i, row) in rows.iter().enumerate() {
        let ind_a = col_lookup(&headers, row, &["ind_a", "id1"])
            .ok_or_else(|| anyhow::anyhow!("{}: row {} missing ind_a", path.display(), i + 1))?;
        let ind_b = col_lookup(&headers, row, &["ind_b", "id2"])
            .ok_or_else(|| anyhow::anyhow!("{}: row {} missing ind_b", path.display(), i + 1))?;
        let kinship_phi: f64 = col_lookup(&headers, row, &["kinship_phi", "phi", "kinship"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.0);
        let k0: f64 = col_lookup(&headers, row, &["k0"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(1.0);
        let k1: f64 = col_lookup(&headers, row, &["k1"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.0);
        let k2: f64 = col_lookup(&headers, row, &["k2"])
            .map(|v| v.parse())
            .transpose()?
            .unwrap_or(0.0);
        let ibd_source = col_lookup(&headers, row, &["ibd_source", "source"])
            .unwrap_or("empirical")
            .to_string();
        out.push(RelatednessRecord {
            ind_a: IndividualId::new(ind_a),
            ind_b: IndividualId::new(ind_b),
            kinship_phi,
            k0,
            k1,
            k2,
            ibd_source,
        });
    }
    Ok(out)
}

fn resolve_rel(base: &Path, p: &Path) -> PathBuf {
    if p.is_absolute() {
        p.to_path_buf()
    } else {
        base.parent()
            .map(|d| d.join(p))
            .unwrap_or_else(|| p.to_path_buf())
    }
}

fn parse_manifest(path: &Path) -> Result<ParsedBatch> {
    let raw = fs::read_to_string(path)
        .with_context(|| format!("failed to read manifest '{}'", path.display()))?;
    let trimmed = raw.trim();
    if trimmed.starts_with('{') || trimmed.starts_with('[') {
        let mut batch = ParsedBatch::default();
        if trimmed.starts_with('{') {
            let jm: JsonManifest = serde_json::from_str(trimmed)
                .with_context(|| format!("invalid JSON manifest '{}'", path.display()))?;
            batch.individuals.extend(jm.individuals);
            batch.samples.extend(jm.samples);
            batch.libraries.extend(jm.libraries);
            batch.pedigree_edges.extend(jm.pedigree_edges);
            batch.relatedness.extend(jm.relatedness);
            if let Some(p) = jm.individuals_tsv {
                batch
                    .individuals
                    .extend(parse_individuals_tsv(&resolve_rel(path, &p))?);
            }
            if let Some(p) = jm.samples_tsv {
                batch
                    .samples
                    .extend(parse_samples_tsv(&resolve_rel(path, &p))?);
            }
            if let Some(p) = jm.libraries_tsv {
                batch
                    .libraries
                    .extend(parse_libraries_tsv(&resolve_rel(path, &p))?);
            }
            if let Some(p) = jm.pedigree_tsv {
                batch
                    .pedigree_edges
                    .extend(parse_pedigree_tsv(&resolve_rel(path, &p))?);
            }
            if let Some(p) = jm.relatedness_tsv {
                batch
                    .relatedness
                    .extend(parse_relatedness_tsv(&resolve_rel(path, &p))?);
            }
        } else {
            let inds: Vec<IndividualRecord> = serde_json::from_str(trimmed)
                .with_context(|| format!("invalid JSON array manifest '{}'", path.display()))?;
            batch.individuals.extend(inds);
        }
        return Ok(batch);
    }

    // Unified TSV manifest (can carry individual + sample + library + pedigree columns in one file)
    let (headers, rows) = read_tsv_rows(path)?;
    if headers.is_empty() {
        return Ok(ParsedBatch::default());
    }
    let mut batch = ParsedBatch::default();
    let mut seen_inds: HashSet<String> = HashSet::new();
    let mut seen_samples: HashSet<String> = HashSet::new();
    let mut seen_libs: HashSet<String> = HashSet::new();

    for (i, row) in rows.iter().enumerate() {
        if let Some(ind_id) = col_lookup(&headers, row, &["individual_id", "ind_id", "iid"]) {
            if seen_inds.insert(ind_id.to_string()) {
                let taxon = col_lookup(&headers, row, &["taxon", "species"])
                    .unwrap_or("unknown")
                    .to_string();
                let population = col_lookup(&headers, row, &["population", "pop"])
                    .unwrap_or("pop0")
                    .to_string();
                let ploidy: u8 = col_lookup(&headers, row, &["ploidy"])
                    .map(|v| v.parse())
                    .transpose()
                    .with_context(|| format!("{}: row {} invalid ploidy", path.display(), i + 1))?
                    .unwrap_or(2)
                    .max(1);
                let sex_or_mating_type =
                    col_lookup(&headers, row, &["sex_or_mating_type", "sex", "mating_type"])
                        .map(|s| s.to_string());
                let is_outgroup = col_lookup(&headers, row, &["is_outgroup", "outgroup"])
                    .map(parse_bool)
                    .unwrap_or(false);
                batch.individuals.push(IndividualRecord {
                    individual_id: IndividualId::new(ind_id),
                    taxon,
                    population,
                    ploidy,
                    sex_or_mating_type,
                    is_outgroup,
                });
            }

            let explicit_sid = col_lookup(&headers, row, &["sample_id", "sid"]);
            let has_sample_fields = explicit_sid.is_some()
                || col_lookup(
                    &headers,
                    row,
                    &[
                        "collection_age_gen",
                        "age_gen",
                        "tissue",
                        "voucher_id",
                        "library_id",
                        "data_path",
                        "assay_tier",
                    ],
                )
                .is_some();

            if has_sample_fields {
                let sid_owned = explicit_sid
                    .map(|s| s.to_string())
                    .unwrap_or_else(|| format!("s_{ind_id}"));
                if seen_samples.insert(sid_owned.clone()) {
                    let collection_age_gen: f64 = col_lookup(
                        &headers,
                        row,
                        &["collection_age_gen", "age_gen", "sample_age_gen", "age"],
                    )
                    .map(|v| v.parse())
                    .transpose()?
                    .unwrap_or(0.0);
                    let age_sd_gen: f64 = col_lookup(&headers, row, &["age_sd_gen", "age_sd"])
                        .map(|v| v.parse())
                        .transpose()?
                        .unwrap_or(0.0);
                    let tissue = col_lookup(&headers, row, &["tissue"]).map(|s| s.to_string());
                    let voucher_id =
                        col_lookup(&headers, row, &["voucher_id", "voucher"]).map(|s| s.to_string());
                    batch.samples.push(SampleRecord {
                        sample_id: SampleId::new(sid_owned.clone()),
                        individual_id: IndividualId::new(ind_id),
                        collection_age_gen,
                        age_sd_gen,
                        tissue,
                        voucher_id,
                    });
                }

                let explicit_lid = col_lookup(&headers, row, &["library_id", "lib_id"]);
                let has_lib_fields = explicit_lid.is_some()
                    || col_lookup(&headers, row, &["data_path", "reads", "vcf", "assay_tier"])
                        .is_some();
                if has_lib_fields {
                    let lid_owned = explicit_lid
                        .map(|s| s.to_string())
                        .unwrap_or_else(|| format!("lib_{sid_owned}"));
                    if seen_libs.insert(lid_owned.clone()) {
                        let assay_tier = col_lookup(&headers, row, &["assay_tier", "tier"])
                            .map(AssayTier::from_str_lossy)
                            .unwrap_or(AssayTier::T2ModernWgs);
                        let data_path =
                            col_lookup(&headers, row, &["data_path", "reads", "vcf", "path"])
                                .unwrap_or("")
                                .to_string();
                        let prep_type = col_lookup(&headers, row, &["prep_type", "prep"])
                            .unwrap_or("wgs")
                            .to_string();
                        let mu_depth: f64 = col_lookup(&headers, row, &["mu_depth", "depth"])
                            .map(|v| v.parse())
                            .transpose()?
                            .unwrap_or(10.0);
                        let error_rate: f64 = col_lookup(&headers, row, &["error_rate"])
                            .map(|v| v.parse())
                            .transpose()?
                            .unwrap_or(0.002);
                        let overdispersion_phi: f64 =
                            col_lookup(&headers, row, &["overdispersion_phi", "phi"])
                                .map(|v| v.parse())
                                .transpose()?
                                .unwrap_or(0.01);
                        let contam_rate: f64 = col_lookup(&headers, row, &["contam_rate"])
                            .map(|v| v.parse())
                            .transpose()?
                            .unwrap_or(0.0);
                        let is_tier5_external =
                            col_lookup(&headers, row, &["is_tier5_external", "tier5"])
                                .map(parse_bool)
                                .unwrap_or(assay_tier == AssayTier::T5RefVcf);
                        batch.libraries.push(LibraryRecord {
                            library_id: LibraryId::new(lid_owned),
                            sample_id: SampleId::new(sid_owned),
                            assay_tier,
                            data_path,
                            prep_type,
                            mu_depth,
                            error_rate,
                            overdispersion_phi,
                            contam_rate,
                            is_tier5_external,
                        });
                    }
                }
            }
        }

        if let (Some(offspring), Some(parent)) = (
            col_lookup(&headers, row, &["offspring_id", "child_id"]),
            col_lookup(&headers, row, &["parent_id"]),
        ) {
            let role = col_lookup(&headers, row, &["role", "parent_role"])
                .map(PedigreeRole::from_str_lossy)
                .unwrap_or(PedigreeRole::Unknown);
            let selfing_generations: u16 =
                col_lookup(&headers, row, &["selfing_generations", "self_gen"])
                    .map(|v| v.parse())
                    .transpose()?
                    .unwrap_or(0);
            let prior_confidence: f64 =
                col_lookup(&headers, row, &["prior_confidence", "confidence"])
                    .map(|v| v.parse())
                    .transpose()?
                    .unwrap_or(1.0);
            let source = col_lookup(&headers, row, &["source"])
                .unwrap_or("manifest")
                .to_string();
            batch.pedigree_edges.push(PedigreeEdgeRecord {
                offspring_id: IndividualId::new(offspring),
                parent_id: IndividualId::new(parent),
                role,
                selfing_generations,
                prior_confidence,
                source,
            });
        }
    }
    Ok(batch)
}

pub fn run(args: RegisterArgs) -> Result<()> {
    if args.individuals.is_none()
        && args.samples.is_none()
        && args.libraries.is_none()
        && args.pedigree.is_none()
        && args.relatedness.is_none()
        && args.manifest.is_none()
    {
        bail!("nothing to register: pass --manifest and/or --individuals/--samples/--libraries/--pedigree/--relatedness");
    }

    let mut batch = ParsedBatch::default();
    if let Some(ref p) = args.manifest {
        let m = parse_manifest(p)?;
        batch.individuals.extend(m.individuals);
        batch.samples.extend(m.samples);
        batch.libraries.extend(m.libraries);
        batch.pedigree_edges.extend(m.pedigree_edges);
        batch.relatedness.extend(m.relatedness);
    }
    if let Some(ref p) = args.individuals {
        batch.individuals.extend(parse_individuals_tsv(p)?);
    }
    if let Some(ref p) = args.samples {
        batch.samples.extend(parse_samples_tsv(p)?);
    }
    if let Some(ref p) = args.libraries {
        batch.libraries.extend(parse_libraries_tsv(p)?);
    }
    if let Some(ref p) = args.pedigree {
        batch.pedigree_edges.extend(parse_pedigree_tsv(p)?);
    }
    if let Some(ref p) = args.relatedness {
        batch.relatedness.extend(parse_relatedness_tsv(p)?);
    }

    let db = open_registry(&args.workspace)?;
    for rec in &batch.individuals {
        db.upsert_individual(rec)?;
    }
    for rec in &batch.samples {
        db.upsert_sample(rec)?;
    }
    for rec in &batch.libraries {
        db.upsert_library(rec)?;
    }
    for rec in &batch.pedigree_edges {
        db.upsert_pedigree_edge(rec)?;
    }
    for rec in &batch.relatedness {
        db.upsert_relatedness(rec)?;
    }

    let summary = RegisterSummary {
        workspace: args.workspace.display().to_string(),
        individuals_upserted: batch.individuals.len(),
        samples_upserted: batch.samples.len(),
        libraries_upserted: batch.libraries.len(),
        pedigree_edges_upserted: batch.pedigree_edges.len(),
        relatedness_upserted: batch.relatedness.len(),
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}
