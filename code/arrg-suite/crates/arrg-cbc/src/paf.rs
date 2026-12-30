//! Section 2.3: Many-to-Many 12-Column + SAM-Tag Crosswalk PAF Generator.
//!
//! Aligns `cbc` blocks against Tier 1 haplotype assemblies (both `+` and `-` strands)
//! using minimizer/k-mer seeding and exact/banded verification to emit many-to-many
//! [`CrosswalkPafRecord`]s with `id:f`, `tp:A:P/S`, `SA:Z`, and `su:Z` tags.

use crate::knots::banded_local_align;
use crate::segmenter::SegmentedBlock;
use anyhow::Result;
use arrg_core::{CrosswalkPafRecord, SegmentClass};
use arrg_kmer::{extract_minimizers, revcomp_seq};
use flate2::write::GzEncoder;
use flate2::Compression as FlateCompression;
use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

/// A Tier 1 phased assembly contig used as target in the many-to-many PAF crosswalk.
#[derive(Debug, Clone)]
pub struct Tier1AssemblyContig {
    pub haplotype_id: String,
    pub contig_name: String,
    pub sequence: Vec<u8>,
}

/// Configuration for many-to-many crosswalk PAF generation.
#[derive(Debug, Clone)]
pub struct CrosswalkPafConfig {
    /// Minimizer window size $w$.
    pub minimizer_w: usize,
    /// Minimizer k-mer size $k$.
    pub minimizer_k: usize,
    /// Minimum alignment identity (`nmatch / alen`) to emit a PAF hit.
    pub min_identity: f64,
    /// Minimum aligned query fraction (`alen / qlen`) to emit a PAF hit.
    pub min_query_coverage: f64,
    /// Band half-width for sequence verification when anchor length differs slightly.
    pub band_half_width: usize,
    /// Whether to include `Knot` blocks in the crosswalk (default `false` — non-knot `cbc` blocks).
    pub include_knots: bool,
}

impl Default for CrosswalkPafConfig {
    fn default() -> Self {
        Self {
            minimizer_w: 5,
            minimizer_k: 11,
            min_identity: 0.75,
            min_query_coverage: 0.65,
            band_half_width: 16,
            include_knots: false,
        }
    }
}

#[derive(Debug, Clone)]
struct CandidateHit {
    target_idx: usize,
    tname: String,
    tlen: u64,
    strand: char,
    qstart: u64,
    qend: u64,
    tstart: u64,
    tend: u64,
    nmatch: u64,
    alen: u64,
    identity: f64,
    score: i64,
}

/// Generate many-to-many [`CrosswalkPafRecord`]s mapping segmented `cbc` blocks onto
/// Tier 1 assembly contigs.
pub fn build_crosswalk_paf(
    blocks: &[SegmentedBlock],
    contigs: &[Tier1AssemblyContig],
    cfg: &CrosswalkPafConfig,
) -> Vec<CrosswalkPafRecord> {
    if blocks.is_empty() || contigs.is_empty() {
        return Vec::new();
    }

    // Index minimizers across all Tier 1 contigs (canonical hash -> Vec<(contig_idx, pos)>)
    let mut min_index: HashMap<u64, Vec<(usize, usize)>> = HashMap::new();
    for (c_idx, contig) in contigs.iter().enumerate() {
        if contig.sequence.len() >= cfg.minimizer_k {
            let mins = extract_minimizers(
                &contig.sequence,
                cfg.minimizer_w.min(contig.sequence.len()),
                cfg.minimizer_k,
            );
            for m in mins {
                min_index.entry(m.hash).or_default().push((c_idx, m.pos));
            }
        }
    }

    let mut all_records = Vec::new();

    for blk in blocks {
        if !cfg.include_knots && blk.record.segment_class == SegmentClass::Knot {
            continue;
        }
        let qseq = &blk.sequence;
        let qlen = qseq.len() as u64;
        if qlen == 0 {
            continue;
        }
        let q_rc = revcomp_seq(qseq);

        let mut hits: Vec<CandidateHit> = Vec::new();

        // 1. Seeded candidate locations via minimizers (handles long sequences efficiently)
        let mut seed_windows: BTreeMap<(usize, char, usize), usize> = BTreeMap::new();
        if qseq.len() >= cfg.minimizer_k {
            let q_mins = extract_minimizers(qseq, cfg.minimizer_w.min(qseq.len()), cfg.minimizer_k);
            for qm in q_mins {
                if let Some(t_locs) = min_index.get(&qm.hash) {
                    for &(c_idx, t_pos) in t_locs {
                        let tseq = &contigs[c_idx].sequence;
                        // Determine forward vs reverse-complement seed orientation
                        let k = cfg.minimizer_k;
                        let q_slice = &qseq[qm.pos..qm.pos + k];
                        let t_slice = &tseq[t_pos..t_pos + k];
                        if q_slice.eq_ignore_ascii_case(t_slice) {
                            let est_start = t_pos.saturating_sub(qm.pos);
                            // Bucket by 16bp window to merge nearby seeds into single locus candidate
                            let bucket = est_start / 16;
                            *seed_windows.entry((c_idx, '+', bucket)).or_insert(0) += 1;
                        }
                        if revcomp_seq(q_slice).eq_ignore_ascii_case(t_slice) {
                            let q_rc_pos = qseq.len() - k - qm.pos;
                            let est_start = t_pos.saturating_sub(q_rc_pos);
                            let bucket = est_start / 16;
                            *seed_windows.entry((c_idx, '-', bucket)).or_insert(0) += 1;
                        }
                    }
                }
            }
        }

        // Fallback exact/short scan when query is shorter than minimizer window or unseeded
        if seed_windows.is_empty() && qseq.len() <= 200 {
            for (c_idx, contig) in contigs.iter().enumerate() {
                if contig.sequence.len() >= qseq.len() {
                    for pos in 0..=contig.sequence.len() - qseq.len() {
                        if contig.sequence[pos..pos + qseq.len()].eq_ignore_ascii_case(qseq) {
                            seed_windows.insert((c_idx, '+', pos / 16), 10);
                        }
                        if contig.sequence[pos..pos + qseq.len()].eq_ignore_ascii_case(&q_rc) {
                            seed_windows.insert((c_idx, '-', pos / 16), 10);
                        }
                    }
                }
            }
        }

        // Deduplicate nearby buckets per (c_idx, strand) and verify alignment
        let mut verified_spans: HashMap<(usize, char), Vec<(u64, u64)>> = HashMap::new();
        let mut ranked_seeds: Vec<((usize, char, usize), usize)> =
            seed_windows.into_iter().collect();
        ranked_seeds.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

        for ((c_idx, strand, bucket), _) in ranked_seeds {
            let contig = &contigs[c_idx];
            let tlen = contig.sequence.len() as u64;
            let est_start = (bucket * 16).saturating_sub(cfg.band_half_width);
            let est_end = (bucket * 16 + qseq.len() + cfg.band_half_width * 2)
                .min(contig.sequence.len());
            if est_end <= est_start {
                continue;
            }
            let target_win = &contig.sequence[est_start..est_end];
            let oriented_q = if strand == '+' { qseq } else { &q_rc };

            // Exact substring fast-path
            let (tstart, tend, nmatch, alen, score) = if let Some(rel_pos) =
                find_exact_ci(target_win, oriented_q)
            {
                let ts = (est_start + rel_pos) as u64;
                let te = ts + qlen;
                (ts, te, qlen, qlen, (qlen * 2) as i64)
            } else {
                let (sw_score, sw_alen, sw_id) =
                    banded_local_align(oriented_q, target_win, cfg.band_half_width);
                if sw_alen == 0 {
                    continue;
                }
                let nmatch = ((sw_alen as f64) * sw_id).round() as u64;
                let ts = est_start as u64;
                let te = (est_start + sw_alen).min(contig.sequence.len()) as u64;
                (ts, te, nmatch, sw_alen as u64, sw_score as i64)
            };

            let identity = nmatch as f64 / alen.max(1) as f64;
            let cov = alen as f64 / qlen as f64;
            if identity < cfg.min_identity || cov < cfg.min_query_coverage {
                continue;
            }

            // Skip overlapping duplicate hit on same contig & strand
            let existing = verified_spans.entry((c_idx, strand)).or_default();
            if existing
                .iter()
                .any(|&(s, e)| tstart < e && s < tend)
            {
                continue;
            }
            existing.push((tstart, tend));

            let tname = format!("{}:{}", contig.haplotype_id, contig.contig_name);
            hits.push(CandidateHit {
                target_idx: c_idx,
                tname,
                tlen,
                strand,
                qstart: 0,
                qend: qlen.min(alen),
                tstart,
                tend,
                nmatch,
                alen,
                identity,
                score,
            });
        }

        if hits.is_empty() {
            continue;
        }

        // Sort best-scoring placement first -> Primary ('P'); remaining -> Secondary/Supplementary ('S')
        hits.sort_by(|a, b| {
            b.score
                .cmp(&a.score)
                .then_with(|| b.nmatch.cmp(&a.nmatch))
                .then_with(|| a.target_idx.cmp(&b.target_idx))
                .then_with(|| a.tstart.cmp(&b.tstart))
        });

        let n_hits = hits.len();
        let mapq_primary: u8 = if n_hits == 1 {
            60
        } else {
            let s0 = hits[0].score;
            let s1 = hits[1].score;
            if s0 > s1 {
                (((s0 - s1).min(40)) as u8).max(3)
            } else {
                0
            }
        };

        for (h_idx, hit) in hits.iter().enumerate() {
            let role = if h_idx == 0 { 'P' } else { 'S' };
            let mapq = if h_idx == 0 { mapq_primary } else { 0 };

            // Build SA:Z tag listing other placements when multi-mapped
            let sa_tag = if n_hits > 1 {
                let entries: Vec<String> = hits
                    .iter()
                    .enumerate()
                    .filter(|&(j, _)| j != h_idx)
                    .map(|(j, other)| {
                        let o_mapq = if j == 0 { mapq_primary } else { 0 };
                        let nm = other.alen.saturating_sub(other.nmatch);
                        format!(
                            "{},{},{},{}M,{},{}",
                            other.tname,
                            other.tstart + 1,
                            other.strand,
                            other.alen,
                            o_mapq,
                            nm
                        )
                    })
                    .collect();
                Some(format!("{};", entries.join(";")))
            } else {
                None
            };

            all_records.push(CrosswalkPafRecord {
                qname: blk.record.stable_uid.clone(),
                qlen,
                qstart: hit.qstart,
                qend: hit.qend,
                strand: hit.strand,
                tname: hit.tname.clone(),
                tlen: hit.tlen,
                tstart: hit.tstart,
                tend: hit.tend,
                nmatch: hit.nmatch,
                alen: hit.alen,
                mapq,
                identity: hit.identity,
                alignment_role: role,
                sa_tag,
            });
        }
    }

    all_records
}

fn find_exact_ci(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    haystack
        .windows(needle.len())
        .position(|w| w.eq_ignore_ascii_case(needle))
}

/// Format a [`CrosswalkPafRecord`] as a 12-column PAF line with SAM tags:
/// `tp:A:{P|S}`, `id:f:{identity}`, `su:Z:{stable_uid}`, and optional `SA:Z:{sa}`.
pub fn format_crosswalk_paf_line(r: &CrosswalkPafRecord) -> String {
    let mut line = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttp:A:{}\tid:f:{:.6}\tsu:Z:{}",
        r.qname,
        r.qlen,
        r.qstart,
        r.qend,
        r.strand,
        r.tname,
        r.tlen,
        r.tstart,
        r.tend,
        r.nmatch,
        r.alen,
        r.mapq,
        r.alignment_role,
        r.identity,
        r.qname
    );
    if let Some(ref sa) = r.sa_tag {
        line.push_str(&format!("\tSA:Z:{}", sa));
    }
    line
}

/// Write gzipped 12-column + SAM-tag (`tp:A`, `id:f`, `su:Z`, `SA:Z`) PAF crosswalk (`*.paf.gz`).
pub fn write_crosswalk_paf_tagged_gz(
    path: impl AsRef<Path>,
    records: &[CrosswalkPafRecord],
) -> Result<()> {
    let path = path.as_ref();
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let file = File::create(path)?;
    let enc = GzEncoder::new(BufWriter::new(file), FlateCompression::default());
    let mut w = BufWriter::new(enc);
    for r in records {
        writeln!(w, "{}", format_crosswalk_paf_line(r))?;
    }
    w.flush()?;
    let enc = w.into_inner().map_err(|e| e.into_error())?;
    enc.finish()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::knots::{trace_sequence_on_cdbg, HaploidUnitigWalk};
    use crate::segmenter::{segment_cdbg, SegmenterConfig};
    use arrg_kmer::build_cdbg_in_memory;
    use flate2::read::GzDecoder;
    use std::io::Read;
    use tempfile::tempdir;

    #[test]
    fn test_many_to_many_crosswalk_paf_with_sam_tags() {
        // Block sequence repeated on hap1 (+ strand) and duplicated on hap2 (+ and - strands)
        let block_a = b"GCTAGCTAGCATCGATCGATCGATAGCATCGATCGATCGATCG".to_vec();
        let flank_l = b"AAAAAAAAAACCCCCCCCCC";
        let flank_r = b"GGGGGGGGGGTTTTTTTTTT";

        let mut hap1_chr1 = Vec::new();
        hap1_chr1.extend_from_slice(flank_l);
        hap1_chr1.extend_from_slice(&block_a);
        hap1_chr1.extend_from_slice(flank_r);

        // hap2 has 2 copies of block_a (one + and one inverted -) -> many-to-many alignments
        let mut hap2_chr1 = Vec::new();
        hap2_chr1.extend_from_slice(flank_l);
        hap2_chr1.extend_from_slice(&block_a);
        hap2_chr1.extend_from_slice(b"ATATATATATATATATATAT");
        hap2_chr1.extend_from_slice(&revcomp_seq(&block_a));
        hap2_chr1.extend_from_slice(flank_r);

        let cdbg = build_cdbg_in_memory(
            11,
            &[(0, vec![hap1_chr1.clone()]), (1, vec![hap2_chr1.clone()])],
            vec!["ind1:H1".into(), "ind2:H1".into()],
        )
        .unwrap();
        let walks = vec![HaploidUnitigWalk {
            haplotype_id: "ind1:H1".into(),
            chrom_label: "chr1".into(),
            steps: trace_sequence_on_cdbg(&cdbg, &hap1_chr1),
        }];
        let seg_res = segment_cdbg(&cdbg, &walks, None, None, &[], &SegmenterConfig::default());

        let contigs = vec![
            Tier1AssemblyContig {
                haplotype_id: "ind1:H1".into(),
                contig_name: "chr1".into(),
                sequence: hap1_chr1,
            },
            Tier1AssemblyContig {
                haplotype_id: "ind2:H1".into(),
                contig_name: "chr1".into(),
                sequence: hap2_chr1,
            },
        ];

        let paf = build_crosswalk_paf(&seg_res.blocks, &contigs, &CrosswalkPafConfig::default());
        assert!(paf.len() >= 3, "expected >=3 many-to-many hits, got {}", paf.len());

        let has_primary = paf.iter().any(|r| r.alignment_role == 'P');
        let has_secondary = paf.iter().any(|r| r.alignment_role == 'S');
        let has_minus = paf.iter().any(|r| r.strand == '-');
        let has_sa = paf.iter().any(|r| r.sa_tag.is_some());
        assert!(has_primary);
        assert!(has_secondary);
        assert!(has_minus);
        assert!(has_sa);

        let line = format_crosswalk_paf_line(&paf[0]);
        let cols: Vec<&str> = line.split('\t').collect();
        assert!(cols.len() >= 15);
        assert!(line.contains("tp:A:P") || line.contains("tp:A:S"));
        assert!(line.contains("id:f:"));
        assert!(line.contains("su:Z:uid_seg_"));
        assert!(line.contains("SA:Z:"));

        let dir = tempdir().unwrap();
        let paf_gz = dir.path().join("crosswalk.paf.gz");
        write_crosswalk_paf_tagged_gz(&paf_gz, &paf).unwrap();
        let mut decoded = String::new();
        GzDecoder::new(File::open(&paf_gz).unwrap())
            .read_to_string(&mut decoded)
            .unwrap();
        assert!(decoded.contains("su:Z:"));
    }
}
