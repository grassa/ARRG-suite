use anyhow::{bail, Context, Result};
use arrg_store::RegistryDb;
use clap::Args;
use serde::Serialize;
use std::fs;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct InitArgs {
    /// Workspace directory to initialize.
    #[arg(long)]
    pub workspace: Option<PathBuf>,

    /// Optional positional workspace directory (alternative to --workspace).
    #[arg(value_name = "WORKSPACE")]
    pub positional_workspace: Option<PathBuf>,

    /// Re-initialize workspace even if registry.sqlite already exists.
    #[arg(long)]
    pub force: bool,
}

#[derive(Debug, Serialize)]
struct InitSummary {
    status: &'static str,
    workspace: String,
    registry: String,
    directories: Vec<String>,
}

pub fn run(args: InitArgs) -> Result<()> {
    let ws = match (args.workspace, args.positional_workspace) {
        (Some(w), _) => w,
        (None, Some(p)) => p,
        (None, None) => bail!("missing workspace directory: provide --workspace <dir> or <dir>"),
    };

    fs::create_dir_all(&ws)
        .with_context(|| format!("failed to create workspace directory '{}'", ws.display()))?;

    let reg_path = ws.join("registry.sqlite");
    if reg_path.exists() {
        if !args.force {
            bail!(
                "workspace already initialized at '{}' (pass --force to reinitialize)",
                reg_path.display()
            );
        }
        let _ = fs::remove_file(&reg_path);
        let _ = fs::remove_file(ws.join("registry.sqlite-wal"));
        let _ = fs::remove_file(ws.join("registry.sqlite-shm"));
    }

    let subdirs = ["epochs", "evidence", "genotype_evidence", "graphs", "catalog", "summary"];
    for d in &subdirs {
        fs::create_dir_all(ws.join(d))
            .with_context(|| format!("failed to create subdirectory '{}/{}'", ws.display(), d))?;
    }

    let _db = RegistryDb::open(&reg_path)?;

    let summary = InitSummary {
        status: "initialized",
        workspace: ws.display().to_string(),
        registry: reg_path.display().to_string(),
        directories: subdirs.iter().map(|s| (*s).to_string()).collect(),
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}
