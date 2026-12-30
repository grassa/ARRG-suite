use crate::common::{find_or_default_registry, open_registry};
use anyhow::Result;
use arrg_core::{EpochRecord, Sha256Digest};
use clap::Args;
use serde::Serialize;
use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct StatusArgs {
    /// Workspace directory to inspect.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Emit machine-readable JSON output.
    #[arg(long)]
    pub json: bool,
}

#[derive(Debug, Serialize)]
struct LatestEpochInfo {
    epoch_id: String,
    parent_epoch_id: Option<String>,
    catalog_release_id: String,
    status: String,
    trees_sha256: String,
    rmap_sha256: String,
}

#[derive(Debug, Serialize)]
struct StatusReport {
    workspace: String,
    registry_path: String,
    counts: RegistryCounts,
    latest_epoch: Option<LatestEpochInfo>,
    artifact_digests: BTreeMap<String, String>,
}

#[derive(Debug, Serialize)]
struct RegistryCounts {
    individuals: usize,
    outgroups: usize,
    samples: usize,
    libraries: usize,
    pedigree_edges: usize,
    relatedness_pairs: usize,
    graph_versions: usize,
    epochs: usize,
}

pub fn run(args: StatusArgs) -> Result<()> {
    let ws = &args.workspace;
    let reg_path = find_or_default_registry(ws);
    let db = open_registry(ws)?;

    let individuals = db.list_individuals()?;
    let samples = db.list_samples()?;
    let libraries = db.list_libraries()?;
    let pedigree = db.list_pedigree_edges()?;
    let relatedness = db.list_relatedness()?;
    let graph_versions = db.list_graph_versions()?;
    let epochs = db.list_epochs()?;

    let outgroups = individuals.iter().filter(|i| i.is_outgroup).count();
    let latest: Option<&EpochRecord> = epochs
        .iter()
        .rev()
        .find(|e| e.status.eq_ignore_ascii_case("committed"))
        .or_else(|| epochs.last());

    let latest_epoch = latest.map(|e| LatestEpochInfo {
        epoch_id: e.epoch_id.as_str().to_string(),
        parent_epoch_id: e
            .parent_epoch_id
            .as_ref()
            .map(|p| p.as_str().to_string()),
        catalog_release_id: e.catalog_release_id.clone(),
        status: e.status.clone(),
        trees_sha256: e.trees_sha256.as_str().to_string(),
        rmap_sha256: e.rmap_sha256.as_str().to_string(),
    });

    let candidate_files = [
        "catalog.mphf",
        "catalog_meta.json",
        "segments.parquet",
        "markers.parquet",
        "alleles.parquet",
        "signatures.parquet",
        "genotypes_gl.parquet",
        "posteriors_arrg_ls.parquet",
        "reliability_gates.parquet",
        "rate_map.parquet",
        "ancestry.trees",
        "crosswalk.paf.gz",
        "epoch_manifest.json",
    ];
    let mut artifact_digests = BTreeMap::new();
    for fname in candidate_files {
        let p = ws.join(fname);
        if p.is_file() {
            let bytes = fs::read(&p)?;
            artifact_digests.insert(fname.to_string(), Sha256Digest::from_bytes(&bytes).0);
        }
    }

    let report = StatusReport {
        workspace: ws.display().to_string(),
        registry_path: reg_path.display().to_string(),
        counts: RegistryCounts {
            individuals: individuals.len(),
            outgroups,
            samples: samples.len(),
            libraries: libraries.len(),
            pedigree_edges: pedigree.len(),
            relatedness_pairs: relatedness.len(),
            graph_versions: graph_versions.len(),
            epochs: epochs.len(),
        },
        latest_epoch,
        artifact_digests,
    };

    if args.json {
        println!("{}", serde_json::to_string_pretty(&report)?);
    } else {
        println!("ARRG Workspace: {}", report.workspace);
        println!("Registry:       {}", report.registry_path);
        println!(
            "Cohort:         {} individuals ({} outgroups), {} samples, {} libraries, {} pedigree edges",
            report.counts.individuals,
            report.counts.outgroups,
            report.counts.samples,
            report.counts.libraries,
            report.counts.pedigree_edges
        );
        match &report.latest_epoch {
            Some(ep) => println!(
                "Latest Epoch:   {} (status={}, parent={})",
                ep.epoch_id,
                ep.status,
                ep.parent_epoch_id.as_deref().unwrap_or("none")
            ),
            None => println!("Latest Epoch:   none ({} total epochs)", report.counts.epochs),
        }
        println!("Artifacts ({}):", report.artifact_digests.len());
        for (name, sha) in &report.artifact_digests {
            println!("  {name}: {}", &sha[..16.min(sha.len())]);
        }
    }
    Ok(())
}
