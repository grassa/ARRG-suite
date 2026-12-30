use crate::subst::{fill_tip_likelihood_from_mask, iupac_to_dna_mask, DnaBase};
use anyhow::{bail, Context, Result};
use arrg_core::ids::MarkerId;
use arrg_core::schema::{AlleleRecord, CrosswalkPafRecord, MarkerRecord, SegmentRecord};
use arrg_core::types::SegmentClass;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Command;

pub const DEFAULT_MINIMAP2_BIN: &str = "minimap2";

fn resolve_default_minimap2() -> PathBuf {
    let local_refs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../arrg_refs/bin/minimap2");
    if local_refs.exists() {
        local_refs
    } else {
        PathBuf::from(DEFAULT_MINIMAP2_BIN)
    }
}

/// Configuration for invoking minimap2 (`-x asm20 --cs`) against `consensus.fa`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Minimap2Config {
    pub minimap2_bin: PathBuf,
    pub preset: String,
    pub threads: usize,
    pub long_cs: bool,
}

impl Default for Minimap2Config {
    fn default() -> Self {
        Self {
            minimap2_bin: resolve_default_minimap2(),
            preset: "asm20".to_string(),
            threads: 4,
            long_cs: false,
        }
    }
}

/// Parameters controlling colinear chaining across `cbc` segments and paralog rejection.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChainingConfig {
    pub min_mapq: u8,
    pub min_aln_len: u64,
    pub min_identity: f64,
    pub max_target_gap: i64,
    pub max_query_gap: i64,
    pub max_overlap: i64,
    pub gap_diff_penalty: f64,
    pub gap_open_penalty: f64,
    pub cbc_colinear_bonus: f64,
    /// Secondary chains overlapping a better chain on the target with score ratio below this are rejected as WGD paralogs.
    pub paralog_reject_score_ratio: f64,
    /// Secondary chains whose weighted identity trails the primary chain by more than this are rejected as WGD paralogs.
    pub paralog_reject_identity_drop: f64,
}

impl Default for ChainingConfig {
    fn default() -> Self {
        Self {
            min_mapq: 0,
            min_aln_len: 100,
            min_identity: 0.60,
            max_target_gap: 250_000,
            max_query_gap: 250_000,
            max_overlap: 2_000,
            gap_diff_penalty: 0.05,
            gap_open_penalty: 0.005,
            cbc_colinear_bonus: 500.0,
            paralog_reject_score_ratio: 0.85,
            paralog_reject_identity_drop: 0.05,
        }
    }
}

/// Configuration for local allele-level scoring across candidate `AlleleRecord`s.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlleleScoringConfig {
    pub flank_bp: usize,
    pub match_score: i32,
    pub mismatch_penalty: i32,
    pub gap_open_penalty: i32,
    pub gap_extend_penalty: i32,
    /// Candidate alleles within this score difference from the best-scoring allele are kept in the ambiguity bitmask.
    pub tie_tolerance: i32,
}

impl Default for AlleleScoringConfig {
    fn default() -> Self {
        Self {
            flank_bp: 15,
            match_score: 2,
            mismatch_penalty: 4,
            gap_open_penalty: 6,
            gap_extend_penalty: 1,
            tie_tolerance: 0,
        }
    }
}

/// Parsed PAF alignment record (compatible with minimap2 `--cs` and AnchorWave PAF).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OutgroupPafRecord {
    pub qname: String,
    pub qlen: u64,
    pub qstart: u64,
    pub qend: u64,
    pub strand: char,
    pub tname: String,
    pub tlen: u64,
    pub tstart: u64,
    pub tend: u64,
    pub nmatch: u64,
    pub alen: u64,
    pub mapq: u8,
    pub identity: f64,
    pub alignment_role: char,
    pub cs_tag: Option<String>,
    pub cg_tag: Option<String>,
    pub aln_score: Option<i64>,
}

impl OutgroupPafRecord {
    pub fn from_paf_line(line: &str) -> Result<Self> {
        let fields: Vec<&str> = line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
        if fields.len() < 12 {
            bail!("PAF line has fewer than 12 tab-separated fields: '{}'", line);
        }
        let qname = fields[0].to_string();
        let qlen: u64 = fields[1].parse().context("invalid PAF qlen")?;
        let qstart: u64 = fields[2].parse().context("invalid PAF qstart")?;
        let qend: u64 = fields[3].parse().context("invalid PAF qend")?;
        let strand = fields[4].chars().next().unwrap_or('+');
        if strand != '+' && strand != '-' {
            bail!("invalid PAF strand '{}'", fields[4]);
        }
        let tname = fields[5].to_string();
        let tlen: u64 = fields[6].parse().context("invalid PAF tlen")?;
        let tstart: u64 = fields[7].parse().context("invalid PAF tstart")?;
        let tend: u64 = fields[8].parse().context("invalid PAF tend")?;
        let nmatch: u64 = fields[9].parse().context("invalid PAF nmatch")?;
        let alen: u64 = fields[10].parse().context("invalid PAF alen")?;
        let mapq: u8 = fields[11].parse().unwrap_or(0);

        let mut alignment_role = 'P';
        let mut cs_tag = None;
        let mut cg_tag = None;
        let mut aln_score = None;

        for tag in &fields[12..] {
            if let Some(val) = tag.strip_prefix("tp:A:") {
                alignment_role = val.chars().next().unwrap_or('P');
            } else if let Some(val) = tag.strip_prefix("cs:Z:") {
                cs_tag = Some(val.to_string());
            } else if let Some(val) = tag.strip_prefix("cg:Z:") {
                cg_tag = Some(val.to_string());
            } else if let Some(val) = tag.strip_prefix("AS:i:") {
                aln_score = val.parse::<i64>().ok();
            }
        }

        let identity = if alen > 0 {
            (nmatch as f64 / alen as f64).clamp(0.0, 1.0)
        } else {
            0.0
        };

        Ok(Self {
            qname,
            qlen,
            qstart,
            qend,
            strand,
            tname,
            tlen,
            tstart,
            tend,
            nmatch,
            alen,
            mapq,
            identity,
            alignment_role,
            cs_tag,
            cg_tag,
            aln_score,
        })
    }

    pub fn from_crosswalk(rec: &CrosswalkPafRecord) -> Self {
        Self {
            qname: rec.qname.0.clone(),
            qlen: rec.qlen,
            qstart: rec.qstart,
            qend: rec.qend,
            strand: rec.strand,
            tname: rec.tname.clone(),
            tlen: rec.tlen,
            tstart: rec.tstart,
            tend: rec.tend,
            nmatch: rec.nmatch,
            alen: rec.alen,
            mapq: rec.mapq,
            identity: rec.identity,
            alignment_role: rec.alignment_role,
            cs_tag: None,
            cg_tag: None,
            aln_score: None,
        }
    }
}

/// Parses a PAF string (ignoring blank lines and `#` comment lines).
pub fn parse_paf_str(contents: &str) -> Result<Vec<OutgroupPafRecord>> {
    let mut records = Vec::new();
    for (idx, line) in contents.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let rec = OutgroupPafRecord::from_paf_line(trimmed)
            .with_context(|| format!("failed parsing PAF line {}", idx + 1))?;
        records.push(rec);
    }
    Ok(records)
}

/// Reads a precomputed AnchorWave or minimap2 PAF file from disk.
pub fn read_paf_file(path: &Path) -> Result<Vec<OutgroupPafRecord>> {
    let contents = std::fs::read_to_string(path)
        .with_context(|| format!("failed reading PAF file '{}'", path.display()))?;
    parse_paf_str(&contents)
}

/// Runs `minimap2 -x asm20 --cs` against `consensus.fa`.
pub fn run_minimap2_alignment(
    consensus_fa: &Path,
    outgroup_fa: &Path,
    cfg: &Minimap2Config,
) -> Result<Vec<OutgroupPafRecord>> {
    if !cfg.minimap2_bin.exists() {
        bail!(
            "minimap2 binary not found at '{}'",
            cfg.minimap2_bin.display()
        );
    }
    if !consensus_fa.exists() {
        bail!(
            "consensus FASTA not found at '{}'",
            consensus_fa.display()
        );
    }
    if !outgroup_fa.exists() {
        bail!("outgroup FASTA not found at '{}'", outgroup_fa.display());
    }

    let cs_arg = if cfg.long_cs { "--cs=long" } else { "--cs" };
    let output = Command::new(&cfg.minimap2_bin)
        .arg("-x")
        .arg(&cfg.preset)
        .arg(cs_arg)
        .arg("-t")
        .arg(cfg.threads.max(1).to_string())
        .arg(consensus_fa)
        .arg(outgroup_fa)
        .output()
        .with_context(|| format!("failed executing minimap2 at '{}'", cfg.minimap2_bin.display()))?;

    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        bail!(
            "minimap2 exited with status {}: {}",
            output.status,
            stderr.trim()
        );
    }

    let stdout = String::from_utf8(output.stdout).context("minimap2 stdout was not valid UTF-8")?;
    parse_paf_str(&stdout)
}

/// Reads a plain FASTA file into a `contig_name -> uppercase ASCII bytes` map.
pub fn read_fasta_map(path: &Path) -> Result<HashMap<String, Vec<u8>>> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("failed reading FASTA '{}'", path.display()))?;
    Ok(parse_fasta_str(&text))
}

pub fn parse_fasta_str(text: &str) -> HashMap<String, Vec<u8>> {
    let mut map = HashMap::new();
    let mut current_name: Option<String> = None;
    let mut current_seq = Vec::new();
    for line in text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(name) = current_name.take() {
                map.insert(name, std::mem::take(&mut current_seq));
            }
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            current_name = Some(name);
        } else if current_name.is_some() {
            current_seq.extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(name) = current_name {
        map.insert(name, current_seq);
    }
    map
}

/// Target coordinate interval for a `cbc` segment on the Linear Consensus Path.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CbcSegmentInterval {
    pub stable_uid: String,
    pub tname: String,
    pub tstart: u64,
    pub tend: u64,
    pub consensus_order: u32,
    pub segment_class: SegmentClass,
}

impl CbcSegmentInterval {
    /// Extracts target intervals from `arrg_core::schema::SegmentRecord`s.
    /// Parses `asm_coord_primary` formatted as `"chrom:start-end"` (0-based or 1-based),
    /// falling back to `group_id` + `(tskit_left, tskit_right)`.
    pub fn from_segment_records(segments: &[SegmentRecord]) -> Vec<Self> {
        let mut out = Vec::with_capacity(segments.len());
        for (idx, seg) in segments.iter().enumerate() {
            let (tname, tstart, tend) = parse_asm_coord(&seg.asm_coord_primary).unwrap_or_else(|| {
                let chr = seg
                    .group_id
                    .clone()
                    .unwrap_or_else(|| "consensus".to_string());
                (
                    chr,
                    seg.tskit_left.max(0.0) as u64,
                    seg.tskit_right.max(seg.tskit_left + 1.0) as u64,
                )
            });
            out.push(Self {
                stable_uid: seg.stable_uid.0.clone(),
                tname,
                tstart,
                tend,
                consensus_order: seg.consensus_order.unwrap_or(idx as u32),
                segment_class: seg.segment_class,
            });
        }
        out.sort_by_key(|s| (s.tname.clone(), s.tstart, s.consensus_order));
        out
    }
}

fn parse_asm_coord(coord: &str) -> Option<(String, u64, u64)> {
    let (chr, range) = coord.split_once(':')?;
    let (s, e) = range.split_once('-')?;
    let start: u64 = s.trim().parse().ok()?;
    let end: u64 = e.trim().parse().ok()?;
    if end > start {
        Some((chr.trim().to_string(), start, end))
    } else {
        None
    }
}

/// A colinearly chained syntenic alignment block accepted after paralog rejection.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntenicChain {
    pub chain_id: usize,
    pub tname: String,
    pub qname: String,
    pub strand: char,
    pub tstart: u64,
    pub tend: u64,
    pub qstart: u64,
    pub qend: u64,
    pub chain_score: f64,
    pub mean_identity: f64,
    pub spanned_cbc_segments: Vec<String>,
    pub alignments: Vec<OutgroupPafRecord>,
}

/// Chains PAF alignments colinearly across `cbc` segments and rejects ancient WGD paralogs.
pub fn chain_syntenic_alignments(
    pafs: &[OutgroupPafRecord],
    cbc_segments: &[CbcSegmentInterval],
    cfg: &ChainingConfig,
) -> Vec<SyntenicChain> {
    let mut segs_by_tname: HashMap<&str, Vec<&CbcSegmentInterval>> = HashMap::new();
    for seg in cbc_segments {
        segs_by_tname.entry(seg.tname.as_str()).or_default().push(seg);
    }
    for list in segs_by_tname.values_mut() {
        list.sort_by_key(|s| (s.tstart, s.consensus_order));
    }

    // Group filtered alignments by (tname, qname, strand)
    let mut groups: HashMap<(&str, &str, char), Vec<&OutgroupPafRecord>> = HashMap::new();
    for rec in pafs {
        if rec.mapq < cfg.min_mapq || rec.alen < cfg.min_aln_len || rec.identity < cfg.min_identity {
            continue;
        }
        groups
            .entry((rec.tname.as_str(), rec.qname.as_str(), rec.strand))
            .or_default()
            .push(rec);
    }

    let mut raw_chains: Vec<SyntenicChain> = Vec::new();
    for ((tname, qname, strand), mut items) in groups {
        items.sort_by_key(|a| (a.tstart, a.tend));
        let segs = segs_by_tname.get(tname).map(|v| v.as_slice()).unwrap_or(&[]);
        let mut used = vec![false; items.len()];

        loop {
            let remaining: Vec<usize> = (0..items.len()).filter(|&i| !used[i]).collect();
            if remaining.is_empty() {
                break;
            }
            let m = remaining.len();
            let mut dp = vec![0.0f64; m];
            let mut prev = vec![None::<usize>; m];
            let mut block_segs: Vec<Vec<usize>> = vec![Vec::new(); m];

            for (ii, &orig_i) in remaining.iter().enumerate() {
                let a = items[orig_i];
                for (s_idx, seg) in segs.iter().enumerate() {
                    if a.tstart < seg.tend && seg.tstart < a.tend {
                        block_segs[ii].push(s_idx);
                    }
                }
                let base_score = (a.nmatch as f64) * a.identity
                    + if block_segs[ii].is_empty() {
                        0.0
                    } else {
                        cfg.cbc_colinear_bonus * (block_segs[ii].len() as f64).min(3.0)
                    };
                dp[ii] = base_score;

                for jj in 0..ii {
                    let b = items[remaining[jj]];
                    let t_gap = a.tstart as i64 - b.tend as i64;
                    if t_gap < -cfg.max_overlap || t_gap > cfg.max_target_gap {
                        continue;
                    }
                    let q_gap = if strand == '+' {
                        a.qstart as i64 - b.qend as i64
                    } else {
                        b.qstart as i64 - a.qend as i64
                    };
                    if q_gap < -cfg.max_overlap || q_gap > cfg.max_query_gap {
                        continue;
                    }

                    let gap_pen = cfg.gap_diff_penalty * (t_gap - q_gap).abs() as f64
                        + cfg.gap_open_penalty * (t_gap.max(0).min(q_gap.max(0)) as f64);

                    // Bonus when adjacent blocks step colinearly across consecutive CBC segments
                    let colinear_seg_bonus = match (block_segs[jj].last(), block_segs[ii].first()) {
                        (Some(&sj), Some(&si)) if si >= sj && si <= sj + 2 => cfg.cbc_colinear_bonus,
                        _ => 0.0,
                    };

                    let cand = dp[jj] + base_score + colinear_seg_bonus - gap_pen;
                    if cand > dp[ii] {
                        dp[ii] = cand;
                        prev[ii] = Some(jj);
                    }
                }
            }

            let mut best_ii = 0;
            for ii in 1..m {
                if dp[ii] > dp[best_ii] {
                    best_ii = ii;
                }
            }
            if dp[best_ii] <= 0.0 {
                break;
            }

            let mut chosen_orig = Vec::new();
            let mut cur = Some(best_ii);
            while let Some(ii) = cur {
                let orig = remaining[ii];
                used[orig] = true;
                chosen_orig.push(orig);
                cur = prev[ii];
            }
            chosen_orig.reverse();

            let alignments: Vec<OutgroupPafRecord> =
                chosen_orig.iter().map(|&idx| items[idx].clone()).collect();
            let tstart = alignments.iter().map(|a| a.tstart).min().unwrap_or(0);
            let tend = alignments.iter().map(|a| a.tend).max().unwrap_or(0);
            let qstart = alignments.iter().map(|a| a.qstart).min().unwrap_or(0);
            let qend = alignments.iter().map(|a| a.qend).max().unwrap_or(0);
            let total_nmatch: u64 = alignments.iter().map(|a| a.nmatch).sum();
            let total_alen: u64 = alignments.iter().map(|a| a.alen).sum();
            let mean_identity = if total_alen > 0 {
                total_nmatch as f64 / total_alen as f64
            } else {
                0.0
            };

            let mut spanned = Vec::new();
            for seg in segs {
                if alignments
                    .iter()
                    .any(|a| a.tstart < seg.tend && seg.tstart < a.tend)
                {
                    spanned.push(seg.stable_uid.clone());
                }
            }

            raw_chains.push(SyntenicChain {
                chain_id: raw_chains.len(),
                tname: tname.to_string(),
                qname: qname.to_string(),
                strand,
                tstart,
                tend,
                qstart,
                qend,
                chain_score: dp[best_ii],
                mean_identity,
                spanned_cbc_segments: spanned,
                alignments,
            });
        }
    }

    // Paralog rejection: sort chains descending by (chain_score, mean_identity) and filter out
    // overlapping lower-scoring/lower-identity chains on the same target interval (WGD paralogs).
    raw_chains.sort_by(|a, b| {
        b.chain_score
            .partial_cmp(&a.chain_score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                b.mean_identity
                    .partial_cmp(&a.mean_identity)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });

    let mut accepted: Vec<SyntenicChain> = Vec::new();
    for mut cand in raw_chains {
        let mut is_paralog = false;
        for best in &accepted {
            if best.tname != cand.tname {
                continue;
            }
            let overlap = cand.tend.min(best.tend).saturating_sub(cand.tstart.max(best.tstart));
            let cand_span = (cand.tend - cand.tstart).max(1);
            if overlap as f64 / cand_span as f64 > 0.25 {
                let score_ratio = cand.chain_score / best.chain_score.max(1e-9);
                let id_drop = best.mean_identity - cand.mean_identity;
                if score_ratio < cfg.paralog_reject_score_ratio
                    || id_drop > cfg.paralog_reject_identity_drop
                {
                    is_paralog = true;
                    break;
                }
            }
        }
        if !is_paralog {
            cand.chain_id = accepted.len();
            accepted.push(cand);
        }
    }
    accepted
}

/// Parsed `--cs` operation in target-forward orientation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CsOp {
    MatchLen(usize),
    MatchSeq(Vec<u8>),
    Subst { ref_base: u8, qry_base: u8 },
    Insertion(Vec<u8>),
    Deletion(Vec<u8>),
    Intron(usize),
}

/// Parses minimap2 `--cs` (short or `--cs=long`) string into `CsOp`s.
pub fn parse_cs_tag(cs: &str) -> Result<Vec<CsOp>> {
    let bytes = cs.as_bytes();
    let mut pos = 0;
    let mut ops = Vec::new();
    while pos < bytes.len() {
        let tag = bytes[pos];
        pos += 1;
        match tag {
            b':' => {
                let start = pos;
                while pos < bytes.len() && bytes[pos].is_ascii_digit() {
                    pos += 1;
                }
                let len: usize = std::str::from_utf8(&bytes[start..pos])?
                    .parse()
                    .context("invalid :len in cs tag")?;
                ops.push(CsOp::MatchLen(len));
            }
            b'=' => {
                let start = pos;
                while pos < bytes.len()
                    && !matches!(bytes[pos], b':' | b'=' | b'*' | b'+' | b'-' | b'~')
                {
                    pos += 1;
                }
                ops.push(CsOp::MatchSeq(
                    bytes[start..pos].iter().map(|b| b.to_ascii_uppercase()).collect(),
                ));
            }
            b'*' => {
                if pos + 2 > bytes.len() {
                    bail!("truncated '*' op in cs tag");
                }
                let ref_base = bytes[pos].to_ascii_uppercase();
                let qry_base = bytes[pos + 1].to_ascii_uppercase();
                pos += 2;
                ops.push(CsOp::Subst { ref_base, qry_base });
            }
            b'+' => {
                let start = pos;
                while pos < bytes.len()
                    && !matches!(bytes[pos], b':' | b'=' | b'*' | b'+' | b'-' | b'~')
                {
                    pos += 1;
                }
                ops.push(CsOp::Insertion(
                    bytes[start..pos].iter().map(|b| b.to_ascii_uppercase()).collect(),
                ));
            }
            b'-' => {
                let start = pos;
                while pos < bytes.len()
                    && !matches!(bytes[pos], b':' | b'=' | b'*' | b'+' | b'-' | b'~')
                {
                    pos += 1;
                }
                ops.push(CsOp::Deletion(
                    bytes[start..pos].iter().map(|b| b.to_ascii_uppercase()).collect(),
                ));
            }
            b'~' => {
                // e.g. ~gt120ag
                while pos < bytes.len() && !bytes[pos].is_ascii_digit() {
                    pos += 1;
                }
                let start = pos;
                while pos < bytes.len() && bytes[pos].is_ascii_digit() {
                    pos += 1;
                }
                let ilen: usize = if start < pos {
                    std::str::from_utf8(&bytes[start..pos])?.parse().unwrap_or(0)
                } else {
                    0
                };
                while pos < bytes.len()
                    && !matches!(bytes[pos], b':' | b'=' | b'*' | b'+' | b'-' | b'~')
                {
                    pos += 1;
                }
                ops.push(CsOp::Intron(ilen));
            }
            other => bail!("unexpected cs tag operator '{}'", other as char),
        }
    }
    Ok(ops)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CigarOp {
    Match(usize),
    Eq(usize),
    Diff(usize),
    Ins(usize),
    Del(usize),
    Skip(usize),
}

pub fn parse_cigar(cg: &str) -> Result<Vec<CigarOp>> {
    let bytes = cg.as_bytes();
    let mut pos = 0;
    let mut ops = Vec::new();
    while pos < bytes.len() {
        let start = pos;
        while pos < bytes.len() && bytes[pos].is_ascii_digit() {
            pos += 1;
        }
        if pos >= bytes.len() || pos == start {
            bail!("invalid CIGAR string '{}'", cg);
        }
        let len: usize = std::str::from_utf8(&bytes[start..pos])?.parse()?;
        let op = match bytes[pos] {
            b'M' => CigarOp::Match(len),
            b'=' => CigarOp::Eq(len),
            b'X' => CigarOp::Diff(len),
            b'I' => CigarOp::Ins(len),
            b'D' => CigarOp::Del(len),
            b'N' => CigarOp::Skip(len),
            other => bail!("unsupported CIGAR op '{}'", other as char),
        };
        pos += 1;
        ops.push(op);
    }
    Ok(ops)
}

#[inline]
fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        _ => b'N',
    }
}

/// Extracts the aligned outgroup nucleotide slice spanning target `[slice_start, slice_end)`.
///
/// Prefers `cs:Z:` (which directly carries aligned bases in target-forward orientation) and falls
/// back to `cg:Z:` using `outgroup_seq` (with reverse-complementing on `-` strand).
pub fn extract_outgroup_slice(
    aln: &OutgroupPafRecord,
    slice_start: u64,
    slice_end: u64,
    consensus_seq: Option<&[u8]>,
    outgroup_seq: Option<&[u8]>,
) -> Result<Option<Vec<u8>>> {
    if slice_end <= slice_start || slice_start < aln.tstart || slice_end > aln.tend {
        return Ok(None);
    }

    if let Some(cs) = &aln.cs_tag {
        let ops = parse_cs_tag(cs)?;
        let mut tpos = aln.tstart;
        let mut out = Vec::new();
        let mut covered = false;

        for op in ops {
            match op {
                CsOp::MatchLen(len) => {
                    let op_end = tpos + len as u64;
                    let ov_s = tpos.max(slice_start);
                    let ov_e = op_end.min(slice_end);
                    if ov_e > ov_s {
                        covered = true;
                        let cseq = consensus_seq.with_context(|| {
                            "consensus sequence required to reconstruct short `--cs` :len matches"
                        })?;
                        let s = ov_s as usize;
                        let e = (ov_e as usize).min(cseq.len());
                        out.extend(cseq[s..e].iter().map(|b| b.to_ascii_uppercase()));
                    }
                    tpos = op_end;
                }
                CsOp::MatchSeq(seq) => {
                    let op_end = tpos + seq.len() as u64;
                    let ov_s = tpos.max(slice_start);
                    let ov_e = op_end.min(slice_end);
                    if ov_e > ov_s {
                        covered = true;
                        let off_s = (ov_s - tpos) as usize;
                        let off_e = (ov_e - tpos) as usize;
                        out.extend_from_slice(&seq[off_s..off_e]);
                    }
                    tpos = op_end;
                }
                CsOp::Subst { qry_base, .. } => {
                    if tpos >= slice_start && tpos < slice_end {
                        covered = true;
                        out.push(qry_base);
                    }
                    tpos += 1;
                }
                CsOp::Insertion(seq) => {
                    // Insertion in query sits between target bases; include if strictly inside [slice_start, slice_end]
                    if tpos > slice_start && tpos < slice_end {
                        out.extend_from_slice(&seq);
                    }
                }
                CsOp::Deletion(seq) => {
                    let op_end = tpos + seq.len() as u64;
                    if op_end > slice_start && tpos < slice_end {
                        covered = true;
                        // Query has a deletion over these target bases; no bases pushed
                    }
                    tpos = op_end;
                }
                CsOp::Intron(len) => {
                    tpos += len as u64;
                }
            }
            if tpos >= slice_end {
                break;
            }
        }
        return Ok(if covered { Some(out) } else { None });
    }

    if let (Some(cg), Some(qseq)) = (&aln.cg_tag, outgroup_seq) {
        let ops = parse_cigar(cg)?;
        let mut tpos = aln.tstart;
        // For '+' strand, query advances forward from qstart; for '-' strand, query moves backward from qend.
        let mut qoff = 0usize;
        let qspan_len = (aln.qend - aln.qstart) as usize;
        if aln.qend as usize > qseq.len() {
            bail!(
                "outgroup contig '{}' length {} < PAF qend {}",
                aln.qname,
                qseq.len(),
                aln.qend
            );
        }
        let get_qbase = |offset: usize| -> u8 {
            if aln.strand == '+' {
                qseq[aln.qstart as usize + offset].to_ascii_uppercase()
            } else {
                // Reverse-complement from qend downward
                let idx = aln.qend as usize - 1 - offset;
                complement_base(qseq[idx])
            }
        };

        let mut out = Vec::new();
        let mut covered = false;
        for op in ops {
            match op {
                CigarOp::Match(len) | CigarOp::Eq(len) | CigarOp::Diff(len) => {
                    let op_end = tpos + len as u64;
                    let ov_s = tpos.max(slice_start);
                    let ov_e = op_end.min(slice_end);
                    if ov_e > ov_s {
                        covered = true;
                        let start_delta = (ov_s - tpos) as usize;
                        let end_delta = (ov_e - tpos) as usize;
                        for d in start_delta..end_delta {
                            if qoff + d < qspan_len {
                                out.push(get_qbase(qoff + d));
                            }
                        }
                    }
                    tpos = op_end;
                    qoff += len;
                }
                CigarOp::Ins(len) => {
                    if tpos > slice_start && tpos < slice_end {
                        for d in 0..len {
                            if qoff + d < qspan_len {
                                out.push(get_qbase(qoff + d));
                            }
                        }
                    }
                    qoff += len;
                }
                CigarOp::Del(len) | CigarOp::Skip(len) => {
                    let op_end = tpos + len as u64;
                    if op_end > slice_start && tpos < slice_end {
                        covered = true;
                    }
                    tpos = op_end;
                }
            }
            if tpos >= slice_end {
                break;
            }
        }
        return Ok(if covered { Some(out) } else { None });
    }

    Ok(None)
}

/// IUPAC-aware Needleman-Wunsch global alignment score between `qry` and `cand`.
pub fn iupac_global_align_score(qry: &[u8], cand: &[u8], cfg: &AlleleScoringConfig) -> i32 {
    let n = qry.len();
    let m = cand.len();
    if n == 1 && m == 1 {
        let qm = iupac_to_dna_mask(qry[0] as char);
        let cm = iupac_to_dna_mask(cand[0] as char);
        return if (qm & cm) != 0 {
            cfg.match_score
        } else {
            -cfg.mismatch_penalty
        };
    }

    let neg_inf = i32::MIN / 4;
    let cols = m + 1;
    let mut m_mat = vec![neg_inf; (n + 1) * cols];
    let mut ix = vec![neg_inf; (n + 1) * cols];
    let mut iy = vec![neg_inf; (n + 1) * cols];

    m_mat[0] = 0;
    for i in 1..=n {
        ix[i * cols] = -(cfg.gap_open_penalty + (i as i32 - 1) * cfg.gap_extend_penalty);
    }
    for j in 1..=m {
        iy[j] = -(cfg.gap_open_penalty + (j as i32 - 1) * cfg.gap_extend_penalty);
    }

    for i in 1..=n {
        let q_mask = iupac_to_dna_mask(qry[i - 1] as char);
        for j in 1..=m {
            let c_mask = iupac_to_dna_mask(cand[j - 1] as char);
            let sub = if (q_mask & c_mask) != 0 {
                cfg.match_score
            } else {
                -cfg.mismatch_penalty
            };
            let idx = i * cols + j;
            let prev_diag = (i - 1) * cols + (j - 1);
            let prev_best = m_mat[prev_diag].max(ix[prev_diag]).max(iy[prev_diag]);
            m_mat[idx] = prev_best + sub;

            let up = (i - 1) * cols + j;
            ix[idx] = (m_mat[up] - cfg.gap_open_penalty).max(ix[up] - cfg.gap_extend_penalty);

            let left = i * cols + (j - 1);
            iy[idx] = (m_mat[left] - cfg.gap_open_penalty).max(iy[left] - cfg.gap_extend_penalty);
        }
    }

    let last = n * cols + m;
    m_mat[last].max(ix[last]).max(iy[last])
}

/// Outgroup observation at a marker bubble produced by local allele-level scoring.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OutgroupAlleleCall {
    pub outgroup_name: String,
    pub marker_id: MarkerId,
    /// Bitmask over candidate alleles sorted by `allele_idx` (bit `i` = allele `i`).
    pub allele_mask: u64,
    /// 4-state DNA IUPAC mask (`A=1, C=2, G=4, T=8`, `0x0F` = missing) when applicable.
    pub dna_mask: Option<u8>,
    /// Felsenstein tip likelihood vector `L_{O_r}(b)` over candidate states.
    pub tip_likelihood: Vec<f64>,
    pub is_missing: bool,
    pub is_ambiguous: bool,
    pub observed_slice: Option<String>,
}

/// Scores a single outgroup's syntenic chains against ALL candidate `AlleleRecord`s of a marker.
///
/// Eliminates single-reference consensus bias by constructing each candidate haplotype
/// `left_flank + allele.sequence + right_flank` and aligning the extracted outgroup slice locally
/// against every candidate allele, emitting exact ambiguity bitmasks and Felsenstein tip vectors.
pub fn score_outgroup_at_marker(
    outgroup_name: &str,
    marker: &MarkerRecord,
    alleles: &[AlleleRecord],
    chains: &[SyntenicChain],
    consensus_seqs: &HashMap<String, Vec<u8>>,
    outgroup_seqs: Option<&HashMap<String, Vec<u8>>>,
    scoring_cfg: &AlleleScoringConfig,
) -> Result<OutgroupAlleleCall> {
    let mut sorted_alleles: Vec<&AlleleRecord> = alleles.iter().collect();
    sorted_alleles.sort_by_key(|a| a.allele_idx);
    let k = sorted_alleles.len().max(1);
    let full_mask = if k >= 64 { u64::MAX } else { (1u64 << k) - 1 };

    let ref_len = sorted_alleles
        .iter()
        .find(|a| a.is_reference)
        .map(|a| a.sequence.len())
        .or_else(|| sorted_alleles.first().map(|a| a.sequence.len()))
        .unwrap_or(1)
        .max(1) as u64;

    let cseq = consensus_seqs.get(&marker.ref_chrom).map(|v| v.as_slice());
    let chrom_len = cseq.map(|s| s.len() as u64).unwrap_or(u64::MAX);
    let flank = scoring_cfg.flank_bp as u64;
    let slice_start = marker.ref_pos.saturating_sub(flank);
    let slice_end = (marker.ref_pos + ref_len + flank).min(chrom_len);

    // Collect slices across all covering alignments in accepted syntenic chains
    let mut matching_slices: Vec<Vec<u8>> = Vec::new();
    let mut best_chain_start = slice_start;
    let mut best_chain_end = slice_end;
    for chain in chains {
        if chain.tname != marker.ref_chrom {
            continue;
        }
        for aln in &chain.alignments {
            if aln.tstart <= marker.ref_pos && aln.tend >= marker.ref_pos + ref_len {
                let s0 = slice_start.max(aln.tstart);
                let s1 = slice_end.min(aln.tend);
                let qseq = outgroup_seqs.and_then(|m| m.get(&aln.qname).map(|v| v.as_slice()));
                if let Some(slice) = extract_outgroup_slice(aln, s0, s1, cseq, qseq)? {
                    if !slice.is_empty() {
                        best_chain_start = s0;
                        best_chain_end = s1;
                        matching_slices.push(slice);
                    }
                }
            }
        }
    }

    if matching_slices.is_empty() {
        let mut tip = vec![1.0; k];
        fill_tip_likelihood_from_mask(full_mask, k, &mut tip);
        return Ok(OutgroupAlleleCall {
            outgroup_name: outgroup_name.to_string(),
            marker_id: marker.marker_id.clone(),
            allele_mask: full_mask,
            dna_mask: Some(0x0F),
            tip_likelihood: tip,
            is_missing: true,
            is_ambiguous: true,
            observed_slice: None,
        });
    }

    let left_flank: &[u8] = match cseq {
        Some(seq) if (best_chain_start as usize) < (marker.ref_pos as usize) && (marker.ref_pos as usize) <= seq.len() => {
            &seq[best_chain_start as usize..marker.ref_pos as usize]
        }
        _ => &[],
    };
    let right_start = (marker.ref_pos + ref_len) as usize;
    let right_flank: &[u8] = match cseq {
        Some(seq) if right_start < (best_chain_end as usize) && (best_chain_end as usize) <= seq.len() => {
            &seq[right_start..best_chain_end as usize]
        }
        _ => &[],
    };

    let all_single_dna = sorted_alleles
        .iter()
        .all(|a| a.sequence.len() == 1 && DnaBase::from_char(a.sequence.chars().next().unwrap_or('N')).is_some());

    let mut combined_allele_mask = 0u64;
    let mut combined_dna_mask = 0u8;

    for slice in &matching_slices {
        // Fast exact-flank SNP path if all alleles are 1bp and slice length == flank + 1 + flank
        if all_single_dna
            && slice.len() == left_flank.len() + 1 + right_flank.len()
            && !slice.is_empty()
        {
            let center = slice[left_flank.len()] as char;
            let q_dna = iupac_to_dna_mask(center);
            combined_dna_mask |= q_dna;
            for (idx, allele) in sorted_alleles.iter().enumerate() {
                let abase = allele.sequence.chars().next().unwrap_or('N');
                let a_dna = iupac_to_dna_mask(abase);
                if (q_dna & a_dna) != 0 && idx < 64 {
                    combined_allele_mask |= 1u64 << idx;
                }
            }
            continue;
        }

        // General allele-level scoring across ALL candidate alleles
        let mut scores = Vec::with_capacity(sorted_alleles.len());
        let mut best_score = i32::MIN;
        for allele in &sorted_alleles {
            let mut cand = Vec::with_capacity(left_flank.len() + allele.sequence.len() + right_flank.len());
            cand.extend_from_slice(left_flank);
            cand.extend(allele.sequence.bytes().map(|b| b.to_ascii_uppercase()));
            cand.extend_from_slice(right_flank);
            let sc = iupac_global_align_score(slice, &cand, scoring_cfg);
            if sc > best_score {
                best_score = sc;
            }
            scores.push(sc);
        }

        for (idx, &sc) in scores.iter().enumerate() {
            if best_score - sc <= scoring_cfg.tie_tolerance && idx < 64 {
                combined_allele_mask |= 1u64 << idx;
                if all_single_dna {
                    let abase = sorted_alleles[idx].sequence.chars().next().unwrap_or('N');
                    combined_dna_mask |= iupac_to_dna_mask(abase);
                }
            }
        }
    }

    if combined_allele_mask == 0 {
        combined_allele_mask = full_mask;
    }
    let is_missing = (combined_allele_mask & full_mask) == full_mask && k > 1;
    let is_ambiguous = combined_allele_mask.count_ones() > 1;

    let mut tip = vec![0.0; k];
    fill_tip_likelihood_from_mask(combined_allele_mask, k, &mut tip);

    Ok(OutgroupAlleleCall {
        outgroup_name: outgroup_name.to_string(),
        marker_id: marker.marker_id.clone(),
        allele_mask: combined_allele_mask,
        dna_mask: if all_single_dna {
            Some(if combined_dna_mask == 0 { 0x0F } else { combined_dna_mask })
        } else {
            None
        },
        tip_likelihood: tip,
        is_missing,
        is_ambiguous,
        observed_slice: matching_slices
            .first()
            .map(|s| String::from_utf8_lossy(s).into_owned()),
    })
}

/// Combines multiple haplotype calls for the same outgroup taxon (e.g., diploid phased haplotypes)
/// into a single exact ambiguity-bitmask `OutgroupAlleleCall`.
pub fn merge_outgroup_haplotypes(calls: &[OutgroupAlleleCall]) -> Option<OutgroupAlleleCall> {
    let first = calls.first()?;
    let k = first.tip_likelihood.len().max(1);
    let full_mask = if k >= 64 { u64::MAX } else { (1u64 << k) - 1 };
    let mut allele_mask = 0u64;
    let mut dna_mask: Option<u8> = first.dna_mask.map(|_| 0u8);
    let mut all_missing = true;

    for call in calls {
        if !call.is_missing {
            all_missing = false;
            allele_mask |= call.allele_mask;
            if let (Some(acc), Some(dm)) = (&mut dna_mask, call.dna_mask) {
                *acc |= dm;
            }
        }
    }
    if all_missing || allele_mask == 0 {
        allele_mask = full_mask;
        dna_mask = dna_mask.map(|_| 0x0F);
    }
    let mut tip = vec![0.0; k];
    fill_tip_likelihood_from_mask(allele_mask, k, &mut tip);
    Some(OutgroupAlleleCall {
        outgroup_name: first.outgroup_name.clone(),
        marker_id: first.marker_id.clone(),
        allele_mask,
        dna_mask,
        tip_likelihood: tip,
        is_missing: all_missing,
        is_ambiguous: allele_mask.count_ones() > 1,
        observed_slice: first.observed_slice.clone(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::ids::{AlleleId, StableUid};
    use arrg_core::types::PolarizationSource;

    #[test]
    fn test_colinear_chaining_rejects_wgd_paralog() {
        // Two CBC colinear segments on chr1: [0, 5000) and [5000, 10000)
        let cbc = vec![
            CbcSegmentInterval {
                stable_uid: "seg1".into(),
                tname: "chr1".into(),
                tstart: 0,
                tend: 5000,
                consensus_order: 0,
                segment_class: SegmentClass::Colinear,
            },
            CbcSegmentInterval {
                stable_uid: "seg2".into(),
                tname: "chr1".into(),
                tstart: 5000,
                tend: 10000,
                consensus_order: 1,
                segment_class: SegmentClass::Colinear,
            },
        ];

        // Orthologous outgroup contig og_chr1 chains colinearly across seg1 & seg2 at 96% identity
        // Ancient WGD paralog og_chr7 aligns with ~78% identity and shorter fragmented hits
        let paf = "\
og_chr1\t20000\t100\t4900\t+\tchr1\t10000\t100\t4900\t4610\t4800\t60\ttp:A:P\tcs:Z::4800\n\
og_chr1\t20000\t5100\t9900\t+\tchr1\t10000\t5100\t9900\t4608\t4800\t60\ttp:A:P\tcs:Z::4800\n\
og_chr7_wgd\t20000\t200\t4800\t+\tchr1\t10000\t200\t4800\t3588\t4600\t20\ttp:A:S\tcs:Z::4600\n\
og_chr7_wgd\t20000\t5200\t9800\t+\tchr1\t10000\t5200\t9800\t3542\t4600\t20\ttp:A:S\tcs:Z::4600\n";

        let records = parse_paf_str(paf).unwrap();
        let chains = chain_syntenic_alignments(&records, &cbc, &ChainingConfig::default());
        assert_eq!(chains.len(), 1);
        assert_eq!(chains[0].qname, "og_chr1");
        assert_eq!(chains[0].spanned_cbc_segments, vec!["seg1", "seg2"]);
        assert!(chains[0].mean_identity > 0.95);
    }

    #[test]
    fn test_allele_level_scoring_snp_and_indel_no_ref_bias() {
        // Consensus has 'A' at pos 10, surrounded by flanks; outgroup has 'G' (the ALT allele!)
        // plus an insertion/deletion bubble test.
        let mut consensus = b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        consensus[10] = b'A';
        let mut cons_map = HashMap::new();
        cons_map.insert("chr1".to_string(), consensus);

        let marker_snp = MarkerRecord {
            marker_id: MarkerId::new("m_snp"),
            stable_uid: StableUid::new("seg1"),
            tskit_pos: 10.0,
            ref_chrom: "chr1".to_string(),
            ref_pos: 10,
            ancestral_allele: None,
            ancestral_prob_json: None,
            polarization_source: PolarizationSource::InferredNoOutgroup,
            damage_confounded: false,
            is_structural_junction: false,
        };
        let alleles_snp = vec![
            AlleleRecord {
                allele_id: AlleleId::new("a0"),
                marker_id: MarkerId::new("m_snp"),
                allele_idx: 0,
                sequence: "A".to_string(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a1"),
                marker_id: MarkerId::new("m_snp"),
                allele_idx: 1,
                sequence: "G".to_string(),
                is_reference: false,
            },
        ];

        // Outgroup differs from consensus at pos 10 (*ag -> query has G)
        let paf = "og1\t32\t0\t32\t+\tchr1\t32\t0\t32\t31\t32\t60\tcs:Z::10*ag:21\n";
        let records = parse_paf_str(paf).unwrap();
        let chains = chain_syntenic_alignments(
            &records,
            &[],
            &ChainingConfig {
                min_aln_len: 10,
                ..Default::default()
            },
        );
        let call = score_outgroup_at_marker(
            "O1",
            &marker_snp,
            &alleles_snp,
            &chains,
            &cons_map,
            None,
            &AlleleScoringConfig {
                flank_bp: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(call.allele_mask, 0b10); // allele_idx 1 ('G')
        assert_eq!(call.dna_mask, Some(0b0100)); // 'G'
        assert!(!call.is_missing);
        assert!(!call.is_ambiguous);

        // Now test heterozygous outgroup: hap1='A', hap2='G' -> bitmask 0b11
        let paf_hap1 = "og1_h1\t32\t0\t32\t+\tchr1\t32\t0\t32\t32\t32\t60\tcs:Z::32\n";
        let c1 = chain_syntenic_alignments(
            &parse_paf_str(paf_hap1).unwrap(),
            &[],
            &ChainingConfig {
                min_aln_len: 10,
                ..Default::default()
            },
        );
        let call1 = score_outgroup_at_marker(
            "O1",
            &marker_snp,
            &alleles_snp,
            &c1,
            &cons_map,
            None,
            &AlleleScoringConfig {
                flank_bp: 5,
                ..Default::default()
            },
        )
        .unwrap();
        let merged = merge_outgroup_haplotypes(&[call1, call]).unwrap();
        assert_eq!(merged.allele_mask, 0b11);
        assert_eq!(merged.dna_mask, Some(0b0101)); // R = {A, G}
        assert!(merged.is_ambiguous);
        assert!(!merged.is_missing);

        // Test indel bubble scoring: ref allele "AC" vs alt allele "ACTTT" where outgroup has +TTT
        // Put flanking sequence GGGGGGGGGG [AC] CCCCCCCCC
        let cons2 = b"GGGGGGGGGGACCCCCCCCCCC".to_vec();
        let mut cons2_map = HashMap::new();
        cons2_map.insert("chr1".to_string(), cons2);
        let marker_indel = MarkerRecord {
            marker_id: MarkerId::new("m_indel"),
            stable_uid: StableUid::new("seg1"),
            tskit_pos: 10.0,
            ref_chrom: "chr1".to_string(),
            ref_pos: 10,
            ancestral_allele: None,
            ancestral_prob_json: None,
            polarization_source: PolarizationSource::InferredNoOutgroup,
            damage_confounded: false,
            is_structural_junction: false,
        };
        let alleles_indel = vec![
            AlleleRecord {
                allele_id: AlleleId::new("i0"),
                marker_id: MarkerId::new("m_indel"),
                allele_idx: 0,
                sequence: "AC".to_string(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("i1"),
                marker_id: MarkerId::new("m_indel"),
                allele_idx: 1,
                sequence: "ACTTT".to_string(),
                is_reference: false,
            },
        ];
        // Outgroup has insertion +ttt right after AC (at tpos 12)
        let paf_indel = "og_ind\t25\t0\t25\t+\tchr1\t22\t0\t22\t22\t25\t60\tcs:Z::12+ttt:10\n";
        let chains_indel = chain_syntenic_alignments(
            &parse_paf_str(paf_indel).unwrap(),
            &[],
            &ChainingConfig {
                min_aln_len: 10,
                ..Default::default()
            },
        );
        let call_indel = score_outgroup_at_marker(
            "O1",
            &marker_indel,
            &alleles_indel,
            &chains_indel,
            &cons2_map,
            None,
            &AlleleScoringConfig {
                flank_bp: 5,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(call_indel.allele_mask, 0b10); // selects ACTTT
    }

    #[test]
    fn test_minimap2_driver_and_end_to_end_allele_scoring() {
        let bin = resolve_default_minimap2();
        if bin.is_absolute() && !bin.exists() {
            return;
        }
        if !bin.is_absolute() && Command::new(&bin).arg("--version").output().is_err() {
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let cons_fa = dir.path().join("consensus.fa");
        let og_fa = dir.path().join("outgroup.fa");

        // Build a 2000bp non-repetitive deterministic sequence with a single SNP at position 1000 (G in consensus, A in outgroup)
        let mut state: u64 = 0x5EED_CAFE_BABE_1234;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut cons_seq: Vec<u8> = (0..2000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                bases[(state & 3) as usize]
            })
            .collect();
        cons_seq[1000] = b'G';
        let mut og_seq = cons_seq.clone();
        og_seq[1000] = b'A';

        std::fs::write(
            &cons_fa,
            format!(">chr1\n{}\n", String::from_utf8_lossy(&cons_seq)),
        )
        .unwrap();
        std::fs::write(
            &og_fa,
            format!(">og_ctg1\n{}\n", String::from_utf8_lossy(&og_seq)),
        )
        .unwrap();

        let pafs = run_minimap2_alignment(&cons_fa, &og_fa, &Minimap2Config::default()).unwrap();
        assert!(!pafs.is_empty());

        let cbc = vec![CbcSegmentInterval {
            stable_uid: "uid_cbc_1".into(),
            tname: "chr1".into(),
            tstart: 0,
            tend: 2000,
            consensus_order: 0,
            segment_class: SegmentClass::Colinear,
        }];
        let chains = chain_syntenic_alignments(&pafs, &cbc, &ChainingConfig::default());
        assert_eq!(chains.len(), 1);

        let cons_map = read_fasta_map(&cons_fa).unwrap();
        let og_map = read_fasta_map(&og_fa).unwrap();
        let marker = MarkerRecord {
            marker_id: MarkerId::new("m_mm2"),
            stable_uid: StableUid::new("uid_cbc_1"),
            tskit_pos: 1000.0,
            ref_chrom: "chr1".into(),
            ref_pos: 1000,
            ancestral_allele: None,
            ancestral_prob_json: None,
            polarization_source: PolarizationSource::InferredNoOutgroup,
            damage_confounded: false,
            is_structural_junction: false,
        };
        let alleles = vec![
            AlleleRecord {
                allele_id: AlleleId::new("a0"),
                marker_id: MarkerId::new("m_mm2"),
                allele_idx: 0,
                sequence: "G".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a1"),
                marker_id: MarkerId::new("m_mm2"),
                allele_idx: 1,
                sequence: "A".into(),
                is_reference: false,
            },
        ];
        let call = score_outgroup_at_marker(
            "O1",
            &marker,
            &alleles,
            &chains,
            &cons_map,
            Some(&og_map),
            &AlleleScoringConfig::default(),
        )
        .unwrap();
        assert_eq!(call.allele_mask, 0b10); // outgroup carries 'A' (allele_idx=1)
        assert_eq!(call.dna_mask, Some(0b0001));
    }
}
