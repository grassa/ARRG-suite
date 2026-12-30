use anyhow::{bail, Context, Result};
use arrg_core::CrosswalkPafRecord;
use arrg_graphmark::read_crosswalk_paf;
use arrg_reconcile::{
    format_lifted_bed, format_lifted_bedgraph, format_lifted_gff3, parse_bed, parse_bedgraph,
    parse_gff3, CrosswalkLiftover, LiftoverDirection, LiftoverStatus,
};
use clap::Args;
use serde::Serialize;
use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Debug, Args)]
pub struct LiftoverArgs {
    /// Workspace directory containing crosswalk.paf.gz.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Optional source epoch ID (for epoch-scoped crosswalk lookup).
    #[arg(long)]
    pub from_epoch: Option<String>,

    /// Optional target epoch ID.
    #[arg(long)]
    pub to_epoch: Option<String>,

    /// Source assembly / coordinate frame name (or 'axis').
    #[arg(long)]
    pub from_asm: Option<String>,

    /// Target assembly / coordinate frame name (or 'axis').
    #[arg(long)]
    pub to_asm: Option<String>,

    /// Input interval format (bed, gff3, bedgraph). Auto-detected from extension if omitted.
    #[arg(long)]
    pub format: Option<String>,

    /// Input BED/GFF3/bedGraph file to lift.
    #[arg(long)]
    pub input: Option<PathBuf>,

    /// Output file path for lifted intervals.
    #[arg(long)]
    pub output: Option<PathBuf>,

    /// Minimum PAF MAPQ threshold.
    #[arg(long, default_value_t = 0)]
    pub min_mapq: u8,

    /// Use only primary ('P') alignments in crosswalk.paf.gz.
    #[arg(long)]
    pub primary_only: bool,
}

#[derive(Debug, Serialize)]
struct LiftoverSummary {
    workspace: String,
    from_epoch: Option<String>,
    to_epoch: Option<String>,
    from_asm: Option<String>,
    to_asm: Option<String>,
    format: String,
    paf_records: usize,
    total_features: usize,
    mapped: usize,
    partial: usize,
    split: usize,
    pav_absent: usize,
    output: Option<String>,
    diagnostics: Vec<String>,
}

fn find_crosswalk_paf(ws: &Path, from_epoch: Option<&str>, to_epoch: Option<&str>) -> Result<PathBuf> {
    if let Some(ep) = from_epoch {
        let ep_paf = ws.join("epochs").join(ep).join("crosswalk.paf.gz");
        if ep_paf.exists() {
            return Ok(ep_paf);
        }
    }
    if let Some(ep) = to_epoch {
        let ep_paf = ws.join("epochs").join(ep).join("crosswalk.paf.gz");
        if ep_paf.exists() {
            return Ok(ep_paf);
        }
    }
    for name in ["crosswalk.paf.gz", "crosswalk.paf"] {
        let p = ws.join(name);
        if p.exists() {
            return Ok(p);
        }
    }
    bail!(
        "could not find crosswalk.paf.gz in workspace '{}'",
        ws.display()
    );
}

fn detect_format(fmt_arg: Option<&str>, input: Option<&Path>) -> Result<String> {
    if let Some(f) = fmt_arg {
        let norm = f.trim().to_ascii_lowercase();
        return match norm.as_str() {
            "bed" => Ok("bed".to_string()),
            "gff" | "gff3" => Ok("gff3".to_string()),
            "bedgraph" | "bg" => Ok("bedgraph".to_string()),
            other => bail!("unsupported liftover format '{}' (expected bed, gff3, or bedgraph)", other),
        };
    }
    if let Some(p) = input {
        let ext = p
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.to_ascii_lowercase())
            .unwrap_or_default();
        return match ext.as_str() {
            "gff" | "gff3" => Ok("gff3".to_string()),
            "bedgraph" | "bg" => Ok("bedgraph".to_string()),
            _ => Ok("bed".to_string()),
        };
    }
    Ok("bed".to_string())
}

fn is_axis_name(name: &str) -> bool {
    matches!(
        name.trim().to_ascii_lowercase().as_str(),
        "axis" | "homology" | "homology_axis" | "lcp"
    )
}

fn tally_status(status: LiftoverStatus, mapped: &mut usize, partial: &mut usize, split: &mut usize, absent: &mut usize) {
    match status {
        LiftoverStatus::Mapped => *mapped += 1,
        LiftoverStatus::Partial { .. } => *partial += 1,
        LiftoverStatus::Split { .. } => *split += 1,
        LiftoverStatus::PavAbsent => *absent += 1,
    }
}

pub fn run(args: LiftoverArgs) -> Result<()> {
    let paf_path = find_crosswalk_paf(
        &args.workspace,
        args.from_epoch.as_deref(),
        args.to_epoch.as_deref(),
    )?;
    let paf_records: Vec<CrosswalkPafRecord> = read_crosswalk_paf(&paf_path)?;
    let format = detect_format(args.format.as_deref(), args.input.as_deref())?;

    let Some(ref input_path) = args.input else {
        let summary = LiftoverSummary {
            workspace: args.workspace.display().to_string(),
            from_epoch: args.from_epoch,
            to_epoch: args.to_epoch,
            from_asm: args.from_asm,
            to_asm: args.to_asm,
            format,
            paf_records: paf_records.len(),
            total_features: 0,
            mapped: 0,
            partial: 0,
            split: 0,
            pav_absent: 0,
            output: args.output.map(|p| p.display().to_string()),
            diagnostics: Vec::new(),
        };
        println!("{}", serde_json::to_string_pretty(&summary)?);
        return Ok(());
    };

    let raw_in = fs::read_to_string(input_path)
        .with_context(|| format!("failed to read liftover input '{}'", input_path.display()))?;

    let qnames: HashSet<&str> = paf_records.iter().map(|r| r.qname.as_str()).collect();
    let chained = match (args.from_asm.as_deref(), args.to_asm.as_deref()) {
        (Some(fa), Some(ta)) if !is_axis_name(fa) && !is_axis_name(ta) && fa != ta => {
            let src_recs: Vec<CrosswalkPafRecord> = paf_records
                .iter()
                .filter(|r| r.tname == fa || r.tname.starts_with(&format!("{fa}:")))
                .cloned()
                .collect();
            let dst_recs: Vec<CrosswalkPafRecord> = paf_records
                .iter()
                .filter(|r| r.tname == ta || r.tname.starts_with(&format!("{ta}:")))
                .cloned()
                .collect();
            let s_use = if src_recs.is_empty() { &paf_records } else { &src_recs };
            let d_use = if dst_recs.is_empty() { &paf_records } else { &dst_recs };
            Some((
                CrosswalkLiftover::new(s_use, LiftoverDirection::TargetToQuery, args.min_mapq, args.primary_only),
                CrosswalkLiftover::new(d_use, LiftoverDirection::QueryToTarget, args.min_mapq, args.primary_only),
            ))
        }
        _ => None,
    };

    let mut mapped = 0usize;
    let mut partial = 0usize;
    let mut split = 0usize;
    let mut absent = 0usize;

    let (rendered, diagnostics, total_features) = match format.as_str() {
        "bed" => {
            let recs = parse_bed(&raw_in)?;
            let lifted: Vec<_> = if let Some((ref s2a, ref a2d)) = chained {
                recs.iter()
                    .map(|r| {
                        let res = CrosswalkLiftover::lift_interval_chained(
                            s2a, a2d, &r.chrom, r.start, r.end, r.strand,
                        );
                        (r.clone(), res)
                    })
                    .collect()
            } else {
                let dir = match (args.from_asm.as_deref(), args.to_asm.as_deref()) {
                    (Some(fa), _) if !is_axis_name(fa) => LiftoverDirection::TargetToQuery,
                    (_, Some(ta)) if !is_axis_name(ta) => LiftoverDirection::QueryToTarget,
                    _ => {
                        if recs.iter().any(|r| qnames.contains(r.chrom.as_str())) {
                            LiftoverDirection::QueryToTarget
                        } else {
                            LiftoverDirection::TargetToQuery
                        }
                    }
                };
                let lo = CrosswalkLiftover::new(&paf_records, dir, args.min_mapq, args.primary_only);
                lo.lift_bed(&recs)
            };
            for (_, res) in &lifted {
                tally_status(res.status, &mut mapped, &mut partial, &mut split, &mut absent);
            }
            let n = lifted.len();
            let (out, diag) = format_lifted_bed(&lifted);
            (out, diag, n)
        }
        "gff3" => {
            let recs = parse_gff3(&raw_in)?;
            let lifted: Vec<_> = if let Some((ref s2a, ref a2d)) = chained {
                recs.iter()
                    .map(|r| {
                        let res = CrosswalkLiftover::lift_interval_chained(
                            s2a, a2d, &r.seqid, r.start0, r.end0, r.strand,
                        );
                        (r.clone(), res)
                    })
                    .collect()
            } else {
                let dir = match (args.from_asm.as_deref(), args.to_asm.as_deref()) {
                    (Some(fa), _) if !is_axis_name(fa) => LiftoverDirection::TargetToQuery,
                    (_, Some(ta)) if !is_axis_name(ta) => LiftoverDirection::QueryToTarget,
                    _ => {
                        if recs.iter().any(|r| qnames.contains(r.seqid.as_str())) {
                            LiftoverDirection::QueryToTarget
                        } else {
                            LiftoverDirection::TargetToQuery
                        }
                    }
                };
                let lo = CrosswalkLiftover::new(&paf_records, dir, args.min_mapq, args.primary_only);
                lo.lift_gff3(&recs)
            };
            for (_, res) in &lifted {
                tally_status(res.status, &mut mapped, &mut partial, &mut split, &mut absent);
            }
            let n = lifted.len();
            let (out, diag) = format_lifted_gff3(&lifted);
            (out, diag, n)
        }
        "bedgraph" => {
            let recs = parse_bedgraph(&raw_in)?;
            let lifted: Vec<_> = if let Some((ref s2a, ref a2d)) = chained {
                recs.iter()
                    .map(|r| {
                        let res = CrosswalkLiftover::lift_interval_chained(
                            s2a, a2d, &r.chrom, r.start, r.end, '.',
                        );
                        (r.clone(), res)
                    })
                    .collect()
            } else {
                let dir = match (args.from_asm.as_deref(), args.to_asm.as_deref()) {
                    (Some(fa), _) if !is_axis_name(fa) => LiftoverDirection::TargetToQuery,
                    (_, Some(ta)) if !is_axis_name(ta) => LiftoverDirection::QueryToTarget,
                    _ => {
                        if recs.iter().any(|r| qnames.contains(r.chrom.as_str())) {
                            LiftoverDirection::QueryToTarget
                        } else {
                            LiftoverDirection::TargetToQuery
                        }
                    }
                };
                let lo = CrosswalkLiftover::new(&paf_records, dir, args.min_mapq, args.primary_only);
                lo.lift_bedgraph(&recs)
            };
            for (_, res) in &lifted {
                tally_status(res.status, &mut mapped, &mut partial, &mut split, &mut absent);
            }
            let n = lifted.len();
            let (out, diag) = format_lifted_bedgraph(&lifted);
            (out, diag, n)
        }
        _ => unreachable!(),
    };

    if let Some(ref out_path) = args.output {
        if let Some(parent) = out_path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        fs::write(out_path, &rendered)?;
    }

    let summary = LiftoverSummary {
        workspace: args.workspace.display().to_string(),
        from_epoch: args.from_epoch,
        to_epoch: args.to_epoch,
        from_asm: args.from_asm,
        to_asm: args.to_asm,
        format,
        paf_records: paf_records.len(),
        total_features,
        mapped,
        partial,
        split,
        pav_absent: absent,
        output: args.output.map(|p| p.display().to_string()),
        diagnostics,
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}
