use crate::common::open_registry;
use anyhow::Result;
use arrg_store::{rate_map_path, segments_path, validate_workspace};
use clap::Args;
use serde::Serialize;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct ValidateArgs {
    /// Workspace directory to validate.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Enforce strict release checks (committed epoch, segments.parquet, rate_map.parquet).
    #[arg(long)]
    pub strict: bool,
}

#[derive(Debug, Serialize)]
struct ValidateOutput {
    workspace: String,
    strict: bool,
    valid: bool,
    sqlite_checked: bool,
    trees_checked: bool,
    segments_checked: usize,
    gl_records_checked: usize,
    posterior_simplices_checked: usize,
    rearrangements_checked: usize,
    z0_checks_passed: usize,
    violations: Vec<String>,
}

pub fn run(args: ValidateArgs) -> Result<()> {
    let mut violations = Vec::new();
    let report = match validate_workspace(&args.workspace) {
        Ok(r) => {
            violations.extend(r.violations.clone());
            r
        }
        Err(e) => {
            violations.push(e.to_string());
            arrg_store::ValidationReport {
                violations: violations.clone(),
                ..Default::default()
            }
        }
    };

    if args.strict {
        if !segments_path(&args.workspace).exists() {
            violations.push("strict check: missing segments.parquet".to_string());
        }
        if !rate_map_path(&args.workspace).exists() {
            violations.push("strict check: missing rate_map.parquet".to_string());
        }
        if let Ok(db) = open_registry(&args.workspace) {
            if let Ok(epochs) = db.list_epochs() {
                if !epochs.iter().any(|e| {
                    e.status.eq_ignore_ascii_case("committed")
                        || e.status.eq_ignore_ascii_case("completed")
                }) {
                    violations.push("strict check: no committed epoch recorded in RegistryDb".to_string());
                }
            }
        }
    }

    let valid = violations.is_empty();
    let out = ValidateOutput {
        workspace: args.workspace.display().to_string(),
        strict: args.strict,
        valid,
        sqlite_checked: report.sqlite_checked,
        trees_checked: report.trees_checked,
        segments_checked: report.segments_checked,
        gl_records_checked: report.gl_records_checked,
        posterior_simplices_checked: report.posterior_simplices_checked,
        rearrangements_checked: report.rearrangements_checked,
        z0_checks_passed: report.z0_checks_passed,
        violations: violations.clone(),
    };
    println!("{}", serde_json::to_string_pretty(&out)?);
    if !valid {
        anyhow::bail!(
            "workspace validation failed with {} violation(s): {}",
            violations.len(),
            violations.join("; ")
        );
    }
    Ok(())
}
