use anyhow::{bail, ensure, Result};
use arrg_core::CrosswalkPafRecord;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Direction of a coordinate liftover across `CrosswalkPafRecord`s.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum LiftoverDirection {
    /// Query (`qname`, e.g. split-only homology axis / segment UID) -> Target (`tname`, assembly contig).
    QueryToTarget,
    /// Target (`tname`, assembly contig) -> Query (`qname`, split-only homology axis / segment UID).
    TargetToQuery,
}

/// Classification of how an input feature lifted over the crosswalk.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum LiftoverStatus {
    /// Entire feature mapped contiguously in one block.
    Mapped,
    /// Single contiguous piece mapped, with some portion unmapped (PAV / alignment gap).
    Partial { mapped_bp: u64, unmapped_bp: u64 },
    /// Feature broke across multiple alignment blocks / segments / contigs.
    Split { num_pieces: usize, unmapped_bp: u64 },
    /// Zero overlap with any crosswalk alignment (PAV-absent).
    PavAbsent,
}

/// Single lifted interval piece in 0-based half-open coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LiftedInterval {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub strand: char,
    pub src_start: u64,
    pub src_end: u64,
    pub block_strand: char,
    pub mapq: u8,
}

/// Result of lifting a single genomic feature.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LiftoverFeatureResult {
    pub original_chrom: String,
    pub original_start: u64,
    pub original_end: u64,
    pub original_strand: char,
    pub status: LiftoverStatus,
    pub pieces: Vec<LiftedInterval>,
}

/// Parsed BED record (0-based half-open `[start, end)`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BedRecord {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub name: Option<String>,
    pub score: Option<String>,
    pub strand: char,
    pub extra_fields: Vec<String>,
}

/// Parsed GFF3 record (1-based inclusive `[start, end]` externally; converted to 0-based `[start0, end0)`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Gff3Record {
    pub seqid: String,
    pub source: String,
    pub feature_type: String,
    pub start0: u64,
    pub end0: u64,
    pub score: String,
    pub strand: char,
    pub phase: String,
    pub attributes: String,
}

/// Parsed bedGraph record (0-based half-open `[start, end)` + `f64` value).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BedGraphRecord {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub value: f64,
}

#[derive(Debug, Clone)]
struct CrosswalkBlock {
    src_start: u64,
    src_end: u64,
    dst_name: String,
    dst_start: u64,
    dst_end: u64,
    strand: char,
    mapq: u8,
    alignment_role: char,
}

/// Deterministic coordinate liftover index built from `CrosswalkPafRecord`s.
#[derive(Debug, Clone)]
pub struct CrosswalkLiftover {
    blocks_by_src: HashMap<String, Vec<CrosswalkBlock>>,
    min_mapq: u8,
    primary_only: bool,
}

impl CrosswalkLiftover {
    pub fn new(
        records: &[CrosswalkPafRecord],
        direction: LiftoverDirection,
        min_mapq: u8,
        primary_only: bool,
    ) -> Self {
        let mut blocks_by_src: HashMap<String, Vec<CrosswalkBlock>> = HashMap::new();
        for r in records {
            if r.mapq < min_mapq {
                continue;
            }
            if primary_only && r.alignment_role != 'P' {
                continue;
            }
            let (src_name, src_start, src_end, dst_name, dst_start, dst_end) = match direction {
                LiftoverDirection::QueryToTarget => (
                    r.qname.as_str().to_string(),
                    r.qstart,
                    r.qend,
                    r.tname.clone(),
                    r.tstart,
                    r.tend,
                ),
                LiftoverDirection::TargetToQuery => (
                    r.tname.clone(),
                    r.tstart,
                    r.tend,
                    r.qname.as_str().to_string(),
                    r.qstart,
                    r.qend,
                ),
            };
            if src_start >= src_end || dst_start >= dst_end {
                continue;
            }
            blocks_by_src.entry(src_name).or_default().push(CrosswalkBlock {
                src_start,
                src_end,
                dst_name,
                dst_start,
                dst_end,
                strand: if r.strand == '-' { '-' } else { '+' },
                mapq: r.mapq,
                alignment_role: r.alignment_role,
            });
        }
        for blks in blocks_by_src.values_mut() {
            blks.sort_by(|a, b| {
                a.src_start
                    .cmp(&b.src_start)
                    .then_with(|| a.src_end.cmp(&b.src_end))
                    .then_with(|| b.alignment_role.cmp(&a.alignment_role))
                    .then_with(|| b.mapq.cmp(&a.mapq))
                    .then_with(|| a.dst_name.cmp(&b.dst_name))
            });
        }
        Self {
            blocks_by_src,
            min_mapq,
            primary_only,
        }
    }

    pub fn min_mapq(&self) -> u8 {
        self.min_mapq
    }

    pub fn primary_only(&self) -> bool {
        self.primary_only
    }

    /// Lifts a 0-based half-open interval `[start, end)` deterministically.
    pub fn lift_interval(
        &self,
        chrom: &str,
        start: u64,
        end: u64,
        strand: char,
    ) -> LiftoverFeatureResult {
        if start >= end {
            return LiftoverFeatureResult {
                original_chrom: chrom.to_string(),
                original_start: start,
                original_end: end,
                original_strand: strand,
                status: LiftoverStatus::PavAbsent,
                pieces: Vec::new(),
            };
        }

        let Some(blocks) = self.blocks_by_src.get(chrom) else {
            return LiftoverFeatureResult {
                original_chrom: chrom.to_string(),
                original_start: start,
                original_end: end,
                original_strand: strand,
                status: LiftoverStatus::PavAbsent,
                pieces: Vec::new(),
            };
        };

        let mut pieces = Vec::new();
        let mut covered_src_intervals: Vec<(u64, u64)> = Vec::new();

        for blk in blocks {
            let ov_start = start.max(blk.src_start);
            let ov_end = end.min(blk.src_end);
            if ov_start >= ov_end {
                continue;
            }
            let (dst_a, dst_b) = project_coords(
                ov_start,
                ov_end,
                blk.src_start,
                blk.src_end,
                blk.dst_start,
                blk.dst_end,
                blk.strand,
            );
            if dst_a < dst_b {
                let lifted_strand = flip_strand(strand, blk.strand);
                pieces.push(LiftedInterval {
                    chrom: blk.dst_name.clone(),
                    start: dst_a,
                    end: dst_b,
                    strand: lifted_strand,
                    src_start: ov_start,
                    src_end: ov_end,
                    block_strand: blk.strand,
                    mapq: blk.mapq,
                });
                covered_src_intervals.push((ov_start, ov_end));
            }
        }

        let total_len = end - start;
        let mapped_bp = union_interval_length(&mut covered_src_intervals);
        let unmapped_bp = total_len.saturating_sub(mapped_bp);

        let status = if pieces.is_empty() || mapped_bp == 0 {
            LiftoverStatus::PavAbsent
        } else if pieces.len() == 1 && unmapped_bp == 0 {
            LiftoverStatus::Mapped
        } else if pieces.len() == 1 {
            LiftoverStatus::Partial {
                mapped_bp,
                unmapped_bp,
            }
        } else {
            LiftoverStatus::Split {
                num_pieces: pieces.len(),
                unmapped_bp,
            }
        };

        LiftoverFeatureResult {
            original_chrom: chrom.to_string(),
            original_start: start,
            original_end: end,
            original_strand: strand,
            status,
            pieces,
        }
    }

    /// Lifts across Assembly A -> LCP/Homology Axis -> Assembly B by chaining two liftover maps.
    pub fn lift_interval_chained(
        src_to_axis: &CrosswalkLiftover,
        axis_to_dst: &CrosswalkLiftover,
        chrom: &str,
        start: u64,
        end: u64,
        strand: char,
    ) -> LiftoverFeatureResult {
        let step1 = src_to_axis.lift_interval(chrom, start, end, strand);
        if step1.pieces.is_empty() {
            return step1;
        }
        let mut final_pieces = Vec::new();
        let mut covered_src = Vec::new();

        for p1 in &step1.pieces {
            let step2 = axis_to_dst.lift_interval(&p1.chrom, p1.start, p1.end, p1.strand);
            for mut p2 in step2.pieces {
                // Map axis overlap back proportionally onto original source span
                let (orig_s, orig_e) = project_coords(
                    p2.src_start,
                    p2.src_end,
                    p1.start,
                    p1.end,
                    p1.src_start,
                    p1.src_end,
                    p1.block_strand,
                );
                p2.src_start = orig_s;
                p2.src_end = orig_e;
                if orig_s < orig_e {
                    covered_src.push((orig_s, orig_e));
                }
                final_pieces.push(p2);
            }
        }

        let total_len = end - start;
        let mapped_bp = union_interval_length(&mut covered_src);
        let unmapped_bp = total_len.saturating_sub(mapped_bp);
        let status = if final_pieces.is_empty() || mapped_bp == 0 {
            LiftoverStatus::PavAbsent
        } else if final_pieces.len() == 1 && unmapped_bp == 0 {
            LiftoverStatus::Mapped
        } else if final_pieces.len() == 1 {
            LiftoverStatus::Partial {
                mapped_bp,
                unmapped_bp,
            }
        } else {
            LiftoverStatus::Split {
                num_pieces: final_pieces.len(),
                unmapped_bp,
            }
        };

        LiftoverFeatureResult {
            original_chrom: chrom.to_string(),
            original_start: start,
            original_end: end,
            original_strand: strand,
            status,
            pieces: final_pieces,
        }
    }

    pub fn lift_bed(&self, records: &[BedRecord]) -> Vec<(BedRecord, LiftoverFeatureResult)> {
        records
            .iter()
            .map(|r| {
                let res = self.lift_interval(&r.chrom, r.start, r.end, r.strand);
                (r.clone(), res)
            })
            .collect()
    }

    pub fn lift_gff3(&self, records: &[Gff3Record]) -> Vec<(Gff3Record, LiftoverFeatureResult)> {
        records
            .iter()
            .map(|r| {
                let res = self.lift_interval(&r.seqid, r.start0, r.end0, r.strand);
                (r.clone(), res)
            })
            .collect()
    }

    pub fn lift_bedgraph(
        &self,
        records: &[BedGraphRecord],
    ) -> Vec<(BedGraphRecord, LiftoverFeatureResult)> {
        records
            .iter()
            .map(|r| {
                let res = self.lift_interval(&r.chrom, r.start, r.end, '.');
                (r.clone(), res)
            })
            .collect()
    }
}

/// Projects `[ov_start, ov_end)` inside `[src_start, src_end)` onto `[dst_start, dst_end)`
/// with clean coordinate inversion when `strand == '-'`.
fn project_coords(
    ov_start: u64,
    ov_end: u64,
    src_start: u64,
    src_end: u64,
    dst_start: u64,
    dst_end: u64,
    strand: char,
) -> (u64, u64) {
    let src_len = (src_end - src_start).max(1);
    let dst_len = (dst_end - dst_start).max(1);
    let off_a = ov_start - src_start;
    let off_b = ov_end - src_start;

    let scale = |off: u64| -> u64 {
        if src_len == dst_len {
            off
        } else {
            ((off as u128 * dst_len as u128 + (src_len as u128 / 2)) / src_len as u128) as u64
        }
    };

    let sa = scale(off_a).min(dst_len);
    let sb = scale(off_b).min(dst_len);

    if strand == '-' {
        let d_start = dst_end.saturating_sub(sb);
        let d_end = dst_end.saturating_sub(sa);
        (d_start, d_end.max(d_start))
    } else {
        let d_start = dst_start + sa;
        let d_end = dst_start + sb;
        (d_start, d_end.max(d_start))
    }
}

fn flip_strand(feature_strand: char, block_strand: char) -> char {
    if block_strand != '-' {
        return feature_strand;
    }
    match feature_strand {
        '+' => '-',
        '-' => '+',
        other => other,
    }
}

fn union_interval_length(intervals: &mut [(u64, u64)]) -> u64 {
    if intervals.is_empty() {
        return 0;
    }
    intervals.sort_unstable();
    let mut total = 0u64;
    let mut cur_s = intervals[0].0;
    let mut cur_e = intervals[0].1;
    for &(s, e) in &intervals[1..] {
        if s <= cur_e {
            cur_e = cur_e.max(e);
        } else {
            total += cur_e - cur_s;
            cur_s = s;
            cur_e = e;
        }
    }
    total + (cur_e - cur_s)
}

/// Parses BED text (BED3..BED12) deterministically.
pub fn parse_bed(text: &str) -> Result<Vec<BedRecord>> {
    let mut out = Vec::new();
    for (line_no, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        ensure!(
            cols.len() >= 3,
            "BED line {} has < 3 tab-separated columns",
            line_no + 1
        );
        let start: u64 = cols[1].parse()?;
        let end: u64 = cols[2].parse()?;
        ensure!(start < end, "BED line {} has start {} >= end {}", line_no + 1, start, end);
        let name = cols.get(3).map(|s| (*s).to_string());
        let score = cols.get(4).map(|s| (*s).to_string());
        let strand = cols
            .get(5)
            .and_then(|s| s.chars().next())
            .unwrap_or('.');
        let extra_fields = if cols.len() > 6 {
            cols[6..].iter().map(|s| (*s).to_string()).collect()
        } else {
            Vec::new()
        };
        out.push(BedRecord {
            chrom: cols[0].to_string(),
            start,
            end,
            name,
            score,
            strand,
            extra_fields,
        });
    }
    Ok(out)
}

/// Formats lifted BED records + a summary report of split / PAV-absent records.
pub fn format_lifted_bed(lifted: &[(BedRecord, LiftoverFeatureResult)]) -> (String, Vec<String>) {
    let mut out = String::new();
    let mut diagnostics = Vec::new();
    for (rec, res) in lifted {
        match res.status {
            LiftoverStatus::PavAbsent => {
                diagnostics.push(format!(
                    "PAV_ABSENT\t{}\t{}\t{}\t{}",
                    rec.chrom,
                    rec.start,
                    rec.end,
                    rec.name.as_deref().unwrap_or(".")
                ));
            }
            LiftoverStatus::Partial { mapped_bp, unmapped_bp } => {
                diagnostics.push(format!(
                    "PARTIAL\t{}\t{}\t{}\t{}\tmapped={}\tunmapped={}",
                    rec.chrom,
                    rec.start,
                    rec.end,
                    rec.name.as_deref().unwrap_or("."),
                    mapped_bp,
                    unmapped_bp
                ));
            }
            LiftoverStatus::Split { num_pieces, unmapped_bp } => {
                diagnostics.push(format!(
                    "SPLIT\t{}\t{}\t{}\t{}\tpieces={}\tunmapped={}",
                    rec.chrom,
                    rec.start,
                    rec.end,
                    rec.name.as_deref().unwrap_or("."),
                    num_pieces,
                    unmapped_bp
                ));
            }
            LiftoverStatus::Mapped => {}
        }
        for (idx, p) in res.pieces.iter().enumerate() {
            let name = match (&rec.name, res.pieces.len() > 1) {
                (Some(n), true) => format!("{}_part{}", n, idx + 1),
                (Some(n), false) => n.clone(),
                (None, true) => format!("feature_part{}", idx + 1),
                (None, false) => ".".to_string(),
            };
            let score = rec.score.as_deref().unwrap_or("0");
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                p.chrom, p.start, p.end, name, score, p.strand
            ));
            for ef in &rec.extra_fields {
                out.push('\t');
                out.push_str(ef);
            }
            out.push('\n');
        }
    }
    (out, diagnostics)
}

/// Parses GFF3 text (1-based inclusive `[start, end]`).
pub fn parse_gff3(text: &str) -> Result<Vec<Gff3Record>> {
    let mut out = Vec::new();
    for (line_no, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        ensure!(
            cols.len() == 9,
            "GFF3 line {} has {} columns (expected 9)",
            line_no + 1,
            cols.len()
        );
        let start1: u64 = cols[3].parse()?;
        let end1: u64 = cols[4].parse()?;
        ensure!(
            start1 >= 1 && start1 <= end1,
            "GFF3 line {} has invalid 1-based coordinates [{}, {}]",
            line_no + 1,
            start1,
            end1
        );
        let strand = cols[6].chars().next().unwrap_or('.');
        out.push(Gff3Record {
            seqid: cols[0].to_string(),
            source: cols[1].to_string(),
            feature_type: cols[2].to_string(),
            start0: start1 - 1,
            end0: end1,
            score: cols[5].to_string(),
            strand,
            phase: cols[7].to_string(),
            attributes: cols[8].to_string(),
        });
    }
    Ok(out)
}

/// Formats lifted GFF3 records back into 1-based closed GFF3 + diagnostics for split / PAV-absent features.
pub fn format_lifted_gff3(lifted: &[(Gff3Record, LiftoverFeatureResult)]) -> (String, Vec<String>) {
    let mut out = String::from("##gff-version 3\n");
    let mut diagnostics = Vec::new();
    for (rec, res) in lifted {
        match res.status {
            LiftoverStatus::PavAbsent => {
                diagnostics.push(format!(
                    "PAV_ABSENT\t{}\t{}\t{}\t{}",
                    rec.seqid,
                    rec.start0 + 1,
                    rec.end0,
                    rec.attributes
                ));
            }
            LiftoverStatus::Partial { mapped_bp, unmapped_bp } => {
                diagnostics.push(format!(
                    "PARTIAL\t{}\t{}\t{}\tmapped={}\tunmapped={}",
                    rec.seqid,
                    rec.start0 + 1,
                    rec.end0,
                    mapped_bp,
                    unmapped_bp
                ));
            }
            LiftoverStatus::Split { num_pieces, unmapped_bp } => {
                diagnostics.push(format!(
                    "SPLIT\t{}\t{}\t{}\tpieces={}\tunmapped={}",
                    rec.seqid,
                    rec.start0 + 1,
                    rec.end0,
                    num_pieces,
                    unmapped_bp
                ));
            }
            LiftoverStatus::Mapped => {}
        }
        for (idx, p) in res.pieces.iter().enumerate() {
            let attrs = if res.pieces.len() > 1 {
                format!("{};liftover_split_part={}", rec.attributes, idx + 1)
            } else {
                rec.attributes.clone()
            };
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                p.chrom,
                rec.source,
                rec.feature_type,
                p.start + 1,
                p.end,
                rec.score,
                p.strand,
                rec.phase,
                attrs
            ));
        }
    }
    (out, diagnostics)
}

/// Parses bedGraph text (0-based half-open `[start, end)` + numeric value).
pub fn parse_bedgraph(text: &str) -> Result<Vec<BedGraphRecord>> {
    let mut out = Vec::new();
    for (line_no, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let cols: Vec<&str> = line.split_whitespace().collect();
        ensure!(
            cols.len() == 4,
            "bedGraph line {} has {} columns (expected 4)",
            line_no + 1,
            cols.len()
        );
        let start: u64 = cols[1].parse()?;
        let end: u64 = cols[2].parse()?;
        let value: f64 = cols[3].parse()?;
        if !value.is_finite() {
            bail!("bedGraph line {} has non-finite value {}", line_no + 1, value);
        }
        ensure!(start < end, "bedGraph line {} has start {} >= end {}", line_no + 1, start, end);
        out.push(BedGraphRecord {
            chrom: cols[0].to_string(),
            start,
            end,
            value,
        });
    }
    Ok(out)
}

/// Formats lifted bedGraph records + diagnostics for split / PAV-absent intervals.
pub fn format_lifted_bedgraph(
    lifted: &[(BedGraphRecord, LiftoverFeatureResult)],
) -> (String, Vec<String>) {
    let mut out = String::from("track type=bedGraph name=\"arrg_lifted\"\n");
    let mut diagnostics = Vec::new();
    for (rec, res) in lifted {
        match res.status {
            LiftoverStatus::PavAbsent => {
                diagnostics.push(format!("PAV_ABSENT\t{}\t{}\t{}", rec.chrom, rec.start, rec.end));
            }
            LiftoverStatus::Partial { mapped_bp, unmapped_bp } => {
                diagnostics.push(format!(
                    "PARTIAL\t{}\t{}\t{}\tmapped={}\tunmapped={}",
                    rec.chrom, rec.start, rec.end, mapped_bp, unmapped_bp
                ));
            }
            LiftoverStatus::Split { num_pieces, unmapped_bp } => {
                diagnostics.push(format!(
                    "SPLIT\t{}\t{}\t{}\tpieces={}\tunmapped={}",
                    rec.chrom, rec.start, rec.end, num_pieces, unmapped_bp
                ));
            }
            LiftoverStatus::Mapped => {}
        }
        for p in &res.pieces {
            out.push_str(&format!("{}\t{}\t{}\t{:.6}\n", p.chrom, p.start, p.end, rec.value));
        }
    }
    (out, diagnostics)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::StableUid;

    fn paf(
        qname: &str,
        qlen: u64,
        qstart: u64,
        qend: u64,
        strand: char,
        tname: &str,
        tlen: u64,
        tstart: u64,
        tend: u64,
    ) -> CrosswalkPafRecord {
        CrosswalkPafRecord {
            qname: StableUid::new(qname),
            qlen,
            qstart,
            qend,
            strand,
            tname: tname.to_string(),
            tlen,
            tstart,
            tend,
            nmatch: qend - qstart,
            alen: qend - qstart,
            mapq: 60,
            identity: 0.999,
            alignment_role: 'P',
            sa_tag: None,
        }
    }

    #[test]
    fn test_minus_strand_coordinate_inversion_and_gff3_bed_bedgraph() {
        // Segment uid_inv [0, 1000) aligns in '-' strand onto asm_chr1 [5000, 6000)
        let recs = vec![paf("uid_inv", 1000, 0, 1000, '-', "asm_chr1", 10_000, 5000, 6000)];
        let lo = CrosswalkLiftover::new(&recs, LiftoverDirection::QueryToTarget, 0, true);

        // BED [100, 250) on '+' -> 6000 - 250 = 5750, 6000 - 100 = 5900, strand '-'
        let bed = parse_bed("uid_inv\t100\t250\tgeneA\t100\t+\n").unwrap();
        let lifted_bed = lo.lift_bed(&bed);
        let (bed_txt, bed_diag) = format_lifted_bed(&lifted_bed);
        assert!(bed_diag.is_empty());
        assert_eq!(bed_txt.trim(), "asm_chr1\t5750\t5900\tgeneA\t100\t-");

        // GFF3 1-based [101, 250] == 0-based [100, 250) -> 1-based [5751, 5900]
        let gff = parse_gff3("uid_inv\tannot\texon\t101\t250\t.\t+\t0\tID=e1\n").unwrap();
        let lifted_gff = lo.lift_gff3(&gff);
        let (gff_txt, gff_diag) = format_lifted_gff3(&lifted_gff);
        assert!(gff_diag.is_empty());
        assert!(gff_txt.contains("asm_chr1\tannot\texon\t5751\t5900\t.\t-\t0\tID=e1"));

        // bedGraph
        let bg = parse_bedgraph("uid_inv\t0\t100\t12.5\n").unwrap();
        let lifted_bg = lo.lift_bedgraph(&bg);
        let (bg_txt, _) = format_lifted_bedgraph(&lifted_bg);
        assert!(bg_txt.contains("asm_chr1\t5900\t6000\t12.500000"));
    }

    #[test]
    fn test_split_and_pav_absent_and_assembly_to_assembly_chain() {
        // Assembly A contigA [0, 500) -> axis uid_seg1 [0, 500) (+), [500, 1000) -> uid_seg2 [0, 500) (-)
        let a_to_axis = vec![
            paf("uid_seg1", 500, 0, 500, '+', "contigA", 1000, 0, 500),
            paf("uid_seg2", 500, 0, 500, '-', "contigA", 1000, 500, 1000),
        ];
        // Axis uid_seg1 -> Assembly B contigB [2000, 2500) (+); uid_seg2 is PAV-absent in Assembly B!
        let axis_to_b = vec![paf("uid_seg1", 500, 0, 500, '+', "contigB", 5000, 2000, 2500)];

        let lo_a_to_ax = CrosswalkLiftover::new(&a_to_axis, LiftoverDirection::TargetToQuery, 0, true);
        let lo_ax_to_b = CrosswalkLiftover::new(&axis_to_b, LiftoverDirection::QueryToTarget, 0, true);

        // Feature spanning breakpoint [400, 600) in A -> split at axis, partial in B (only [400, 500) maps)
        let res_split =
            CrosswalkLiftover::lift_interval_chained(&lo_a_to_ax, &lo_ax_to_b, "contigA", 400, 600, '+');
        assert_eq!(
            res_split.status,
            LiftoverStatus::Partial {
                mapped_bp: 100,
                unmapped_bp: 100
            }
        );
        assert_eq!(res_split.pieces.len(), 1);
        assert_eq!(res_split.pieces[0].chrom, "contigB");
        assert_eq!(res_split.pieces[0].start, 2400);
        assert_eq!(res_split.pieces[0].end, 2500);

        // Feature wholly inside uid_seg2 [600, 800) in A -> PAV-absent in B
        let res_pav =
            CrosswalkLiftover::lift_interval_chained(&lo_a_to_ax, &lo_ax_to_b, "contigA", 600, 800, '+');
        assert_eq!(res_pav.status, LiftoverStatus::PavAbsent);
        assert!(res_pav.pieces.is_empty());

        // Direct split in A->axis across [400, 600) -> Split into 2 pieces!
        let res_ax_split = lo_a_to_ax.lift_interval("contigA", 400, 600, '+');
        assert_eq!(
            res_ax_split.status,
            LiftoverStatus::Split {
                num_pieces: 2,
                unmapped_bp: 0
            }
        );
        assert_eq!(res_ax_split.pieces.len(), 2);
    }
}
