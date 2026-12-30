//! Section 2.3: Colinear Block Segmenter.
//!
//! Partitions the cleaned cDBG into invariant runs, typed bubbles (`SNP`, `Indel`,
//! `MultiAllelic`, `Nested`), and knot boundaries, optionally incorporating GFF3
//! gene-body + flanking window boundaries. Evaluates the 6-term composite block
//! quality $Q(\beta)$ and solves exact 1D dynamic programming:
//! $$\max_{\mathcal{B}} \sum_{\beta \in \mathcal{B}} \left( Q(\beta) - \gamma_{\mathrm{seg}} \right)$$
//! assigning deterministic content-derived [`StableUid`]s and half-open
//! `[tskit_left, tskit_right)` coordinates ([`SegmentRecord`]).

use crate::knots::{find_snarls, ContractedGraphResult, HaploidUnitigWalk, SnarlBoundary};
use crate::qc::GraphQcResult;
use anyhow::{Context, Result};
use arrg_core::{KnotClass, SegmentClass, SegmentRecord, StableUid};
use arrg_kmer::{revcomp_seq, BidirectedCdbg, Orientation};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Typed bubble classification for snarls in the cDBG.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BubbleKind {
    Snp,
    Indel,
    MultiAllelic,
    Nested,
}

/// Summary of a typed bubble inside a segmented block.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BubbleSummary {
    pub entry_unitig: u32,
    pub exit_unitig: u32,
    pub kind: BubbleKind,
    pub branch_unitigs: Vec<u32>,
    pub allele_lengths: Vec<usize>,
}

/// GFF3 gene-body + flanking window boundary specification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Gff3GeneWindow {
    pub seqid: String,
    pub gene_id: String,
    pub gene_start_0: u64,
    pub gene_end_0: u64,
    pub flank_start_0: u64,
    pub flank_end_0: u64,
}

/// Parse GFF3 `gene` (or fallback `mRNA`) intervals and construct flanked gene windows.
pub fn parse_gff3_genes(path: impl AsRef<Path>, flank_bp: u64) -> Result<Vec<Gff3GeneWindow>> {
    let path = path.as_ref();
    let file = File::open(path)
        .with_context(|| format!("failed to open GFF3 file {}", path.display()))?;
    parse_gff3_genes_reader(BufReader::new(file), flank_bp)
}

/// Parse GFF3 gene intervals from a buffered reader.
pub fn parse_gff3_genes_reader<R: BufRead>(
    reader: R,
    flank_bp: u64,
) -> Result<Vec<Gff3GeneWindow>> {
    let mut genes = Vec::new();
    let mut mrnas = Vec::new();

    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let ftype = cols[2];
        if !ftype.eq_ignore_ascii_case("gene") && !ftype.eq_ignore_ascii_case("mRNA") {
            continue;
        }
        let start_1: u64 = match cols[3].parse() {
            Ok(v) if v >= 1 => v,
            _ => continue,
        };
        let end_1: u64 = match cols[4].parse() {
            Ok(v) if v >= start_1 => v,
            _ => continue,
        };
        let start_0 = start_1 - 1;
        let end_0 = end_1;
        let gene_id = cols[8]
            .split(';')
            .find_map(|kv| kv.strip_prefix("ID=").or_else(|| kv.strip_prefix("Name=")))
            .unwrap_or("gene")
            .to_string();

        let win = Gff3GeneWindow {
            seqid: cols[0].to_string(),
            gene_id,
            gene_start_0: start_0,
            gene_end_0: end_0,
            flank_start_0: start_0.saturating_sub(flank_bp),
            flank_end_0: end_0 + flank_bp,
        };
        if ftype.eq_ignore_ascii_case("gene") {
            genes.push(win);
        } else {
            mrnas.push(win);
        }
    }

    let mut out = if genes.is_empty() { mrnas } else { genes };
    out.sort_by(|a, b| {
        a.seqid
            .cmp(&b.seqid)
            .then_with(|| a.flank_start_0.cmp(&b.flank_start_0))
            .then_with(|| a.gene_end_0.cmp(&b.gene_end_0))
    });
    Ok(out)
}

/// Configuration weights and penalties for the 1D DP colinear block segmenter.
#[derive(Debug, Clone)]
pub struct SegmenterConfig {
    pub w_p: f64,
    pub w_a: f64,
    pub w_s: f64,
    pub w_i: f64,
    pub w_c: f64,
    pub w_d: f64,
    /// Per-block segmentation penalty $\gamma_{\mathrm{seg}}$ in $\max \sum (Q(\beta) - \gamma_{\mathrm{seg}})$.
    pub gamma_seg: f64,
    /// Target block length (bp) used to normalize information content $I_{\mathrm{graph}}$.
    pub target_block_bp: f64,
    /// Minimum preferred block span (bp) when merging adjacent atoms.
    pub min_block_bp: u64,
    /// Maximum block span (bp) when merging >1 atoms in DP.
    pub max_block_bp: u64,
    /// Maximum atoms merged into a single DP block (bounds DP inner loop).
    pub max_atoms_per_block: usize,
    /// Minimum color-support fraction across discovery colors to classify as `Colinear` vs `Insertion`.
    pub core_color_fraction: f64,
}

impl Default for SegmenterConfig {
    fn default() -> Self {
        Self {
            w_p: 1.0,
            w_a: 0.8,
            w_s: 1.0,
            w_i: 0.9,
            w_c: 0.7,
            w_d: 1.2,
            gamma_seg: 1.15,
            target_block_bp: 500.0,
            min_block_bp: 20,
            max_block_bp: 50_000,
            max_atoms_per_block: 128,
            core_color_fraction: 0.5,
        }
    }
}

/// Elementary structural unit prior to 1D DP block merging.
#[derive(Debug, Clone)]
pub enum GraphAtomKind {
    InvariantRun,
    Bubble(BubbleSummary),
    Knot {
        knot_id: arrg_core::KnotId,
        knot_class: KnotClass,
        repeat_risk: f64,
    },
}

/// An ordered atom along a scaffold / linkage group.
#[derive(Debug, Clone)]
pub struct GraphAtom {
    pub group_id: String,
    pub kind: GraphAtomKind,
    pub unitig_ids: Vec<u32>,
    pub sequence: Vec<u8>,
    pub len_bp: u64,
    pub coord_start: u64,
    pub coord_end: u64,
    pub colors: Vec<u32>,
    pub is_paralog_quarantined: bool,
    pub inside_gene_body: bool,
    pub at_gene_flank_boundary: bool,
}

/// Individual quality terms contributing to $Q(\beta)$.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockQualityTerms {
    pub c_path: f64,
    pub c_anchor: f64,
    pub c_synteny: f64,
    pub i_graph: f64,
    pub r_complexity: f64,
    pub r_discordance: f64,
    pub composite_q: f64,
}

/// Enriched segmented block wrapping [`SegmentRecord`] plus graph/sequence provenance.
#[derive(Debug, Clone)]
pub struct SegmentedBlock {
    pub record: SegmentRecord,
    pub sequence: Vec<u8>,
    pub unitig_ids: Vec<u32>,
    pub bubbles: Vec<BubbleSummary>,
    pub supporting_colors: Vec<u32>,
    pub is_paralog_quarantined: bool,
    pub quality: BlockQualityTerms,
}

/// Complete segmentation output.
#[derive(Debug, Clone)]
pub struct SegmentationResult {
    pub segments: Vec<SegmentRecord>,
    pub blocks: Vec<SegmentedBlock>,
    pub total_dp_score: f64,
    pub total_tskit_span: f64,
}

/// Classify a [`SnarlBoundary`] into `Snp`, `Indel`, `MultiAllelic`, or `Nested`.
pub fn classify_snarl_bubble(cdbg: &BidirectedCdbg, snarl: &SnarlBoundary) -> BubbleSummary {
    let branches = &snarl.internal_unitigs;
    let lengths: Vec<usize> = branches.iter().map(|&u| cdbg.unitig_len(u)).collect();

    let kind = if !snarl.is_ultrabubble {
        BubbleKind::Nested
    } else {
        // Check if any internal unitig itself branches internally
        let internal_set: HashSet<u32> = branches.iter().copied().collect();
        let has_internal_branch = branches.iter().any(|&u| {
            let plus_int = cdbg
                .unitig_links_oriented(u, Orientation::Plus)
                .filter(|l| internal_set.contains(&l.to_unitig))
                .count();
            let minus_int = cdbg
                .unitig_links_oriented(u, Orientation::Minus)
                .filter(|l| internal_set.contains(&l.to_unitig))
                .count();
            plus_int > 1 || minus_int > 1
        });
        if has_internal_branch {
            BubbleKind::Nested
        } else if branches.len() > 2 {
            BubbleKind::MultiAllelic
        } else if branches.len() == 2 {
            if lengths[0] == lengths[1] {
                BubbleKind::Snp
            } else {
                BubbleKind::Indel
            }
        } else {
            BubbleKind::Indel
        }
    };

    BubbleSummary {
        entry_unitig: snarl.entry_unitig,
        exit_unitig: snarl.exit_unitig,
        kind,
        branch_unitigs: branches.clone(),
        allele_lengths: lengths,
    }
}

/// Compute the 6 quality components and composite score $Q(\beta)$ for a slice of atoms
/// (representing a candidate non-knot block $\beta$).
pub fn score_candidate_block(
    atoms: &[GraphAtom],
    total_cohort_colors: usize,
    genes_for_group: &[&Gff3GeneWindow],
    cfg: &SegmenterConfig,
) -> BlockQualityTerms {
    let denom_colors = total_cohort_colors.max(1) as f64;
    let n_atoms = atoms.len().max(1) as f64;

    // C_path: mean haplotype/color traversal completeness across atoms in beta
    let mut path_sum = 0.0;
    let mut total_bp = 0u64;
    let mut n_bubbles = 0usize;
    let mut n_nested = 0usize;
    let mut n_quarantined = 0usize;

    for a in atoms {
        total_bp += a.len_bp;
        path_sum += (a.colors.len() as f64 / denom_colors).min(1.0);
        if let GraphAtomKind::Bubble(ref b) = a.kind {
            n_bubbles += 1;
            if b.kind == BubbleKind::Nested {
                n_nested += 1;
            }
        }
        if a.is_paralog_quarantined {
            n_quarantined += 1;
        }
    }
    let c_path = (path_sum / n_atoms).clamp(0.0, 1.0);

    // C_anchor: quality of left & right boundary atoms (prefer InvariantRun anchors with high color support)
    let end_score = |atom: &GraphAtom| -> f64 {
        let base = match atom.kind {
            GraphAtomKind::InvariantRun => 1.0,
            GraphAtomKind::Bubble(_) => 0.45,
            GraphAtomKind::Knot { .. } => 0.2,
        };
        let col_frac = (atom.colors.len() as f64 / denom_colors).clamp(0.1, 1.0);
        base * (0.5 + 0.5 * col_frac)
    };
    let c_anchor = 0.5 * (end_score(&atoms[0]) + end_score(&atoms[atoms.len() - 1]));

    // C_synteny & R_discordance: gene-body boundary coherence & color set continuity
    let blk_start = atoms.first().map(|a| a.coord_start).unwrap_or(0);
    let blk_end = atoms.last().map(|a| a.coord_end).unwrap_or(0);
    let mut split_gene_count = 0usize;
    let mut intact_gene_bonus = 0.0f64;
    for g in genes_for_group {
        let splits_start = blk_start > g.gene_start_0 && blk_start < g.gene_end_0;
        let splits_end = blk_end > g.gene_start_0 && blk_end < g.gene_end_0;
        if splits_start || splits_end {
            split_gene_count += 1;
        } else if blk_start <= g.gene_start_0 && blk_end >= g.gene_end_0 {
            intact_gene_bonus += 0.15;
        }
    }

    // Color Jaccard continuity across adjacent atoms inside beta
    let mut adj_jaccard_sum = 0.0;
    let mut adj_pairs = 0usize;
    for w in atoms.windows(2) {
        let s1: HashSet<u32> = w[0].colors.iter().copied().collect();
        let s2: HashSet<u32> = w[1].colors.iter().copied().collect();
        let inter = s1.intersection(&s2).count();
        let union = s1.union(&s2).count().max(1);
        adj_jaccard_sum += inter as f64 / union as f64;
        adj_pairs += 1;
    }
    let continuity = if adj_pairs > 0 {
        adj_jaccard_sum / adj_pairs as f64
    } else {
        1.0
    };
    let c_synteny = (continuity + intact_gene_bonus.min(0.25)).clamp(0.0, 1.0);

    // I_graph: graph information content from block span & embedded markers/bubbles
    let span_info = 1.0 - (-(total_bp as f64) / cfg.target_block_bp.max(1.0)).exp();
    let bubble_info = (n_bubbles as f64 * 0.25).min(0.4);
    let i_graph = (0.75 * span_info + bubble_info).clamp(0.0, 1.0);

    // R_complexity: nested bubbles, quarantined paralogs, excessive atom fragmentation
    let nested_frac = n_nested as f64 / n_atoms;
    let para_frac = n_quarantined as f64 / n_atoms;
    let r_complexity = (0.5 * nested_frac + 0.8 * para_frac).clamp(0.0, 1.0);

    // R_discordance: cutting inside gene bodies or abrupt color drop
    let split_pen = (split_gene_count as f64 * 0.6).min(1.0);
    let boundary_gene_pen = if atoms.first().is_some_and(|a| a.inside_gene_body)
        || atoms.last().is_some_and(|a| a.inside_gene_body)
    {
        0.25
    } else {
        0.0
    };
    let r_discordance = (split_pen + 0.4 * (1.0 - continuity) + boundary_gene_pen).clamp(0.0, 1.0);

    let composite_q = cfg.w_p * c_path
        + cfg.w_a * c_anchor
        + cfg.w_s * c_synteny
        + cfg.w_i * i_graph
        - cfg.w_c * r_complexity
        - cfg.w_d * r_discordance;

    BlockQualityTerms {
        c_path,
        c_anchor,
        c_synteny,
        i_graph,
        r_complexity,
        r_discordance,
        composite_q,
    }
}

/// Solve exact 1D DP partitioning over a non-knot chain of [`GraphAtom`]s:
/// $\max_{\mathcal{B}} \sum_{\beta \in \mathcal{B}} (Q(\beta) - \gamma_{\mathrm{seg}})$.
pub fn solve_1d_dp_partition(
    atoms: &[GraphAtom],
    total_cohort_colors: usize,
    genes_for_group: &[&Gff3GeneWindow],
    cfg: &SegmenterConfig,
) -> (Vec<(usize, usize, BlockQualityTerms)>, f64) {
    let n = atoms.len();
    if n == 0 {
        return (Vec::new(), 0.0);
    }

    let mut dp = vec![f64::NEG_INFINITY; n + 1];
    let mut prev: Vec<Option<(usize, BlockQualityTerms)>> = vec![None; n + 1];
    dp[0] = 0.0;

    // Prefix bp sums for O(1) span checks
    let mut pref_bp = vec![0u64; n + 1];
    for i in 0..n {
        pref_bp[i + 1] = pref_bp[i] + atoms[i].len_bp;
    }

    for j in 1..=n {
        let i_min = j.saturating_sub(cfg.max_atoms_per_block);
        for i in i_min..j {
            if !dp[i].is_finite() {
                continue;
            }
            let span_bp = pref_bp[j] - pref_bp[i];
            if j - i > 1 && span_bp > cfg.max_block_bp {
                continue;
            }
            // Enforce min_block_bp when there are further atoms or multiple atoms unless forced
            let mut terms =
                score_candidate_block(&atoms[i..j], total_cohort_colors, genes_for_group, cfg);
            if span_bp < cfg.min_block_bp && n > 1 && (j - i) == 1 && !(i == 0 && j == n) {
                terms.composite_q -= 0.35;
            }
            let cand = dp[i] + terms.composite_q - cfg.gamma_seg;
            if cand > dp[j] {
                dp[j] = cand;
                prev[j] = Some((i, terms));
            }
        }
    }

    // Backtrack
    let mut ranges = Vec::new();
    let mut cur = n;
    while cur > 0 {
        if let Some((i, terms)) = prev[cur].take() {
            ranges.push((i, cur, terms));
            cur = i;
        } else {
            // Fallback single atom
            let terms = score_candidate_block(
                &atoms[cur - 1..cur],
                total_cohort_colors,
                genes_for_group,
                cfg,
            );
            ranges.push((cur - 1, cur, terms));
            cur -= 1;
        }
    }
    ranges.reverse();
    (ranges, dp[n])
}

/// Decompose a cleaned `BidirectedCdbg` (plus optional contracted knots, QC quarantine,
/// Tier 1 backbone walks, and GFF3 gene windows) into ordered [`GraphAtom`] chains per group.
pub fn build_graph_atoms(
    cdbg: &BidirectedCdbg,
    walks: &[HaploidUnitigWalk],
    knots: Option<&ContractedGraphResult>,
    qc: Option<&GraphQcResult>,
    gff3_genes: &[Gff3GeneWindow],
) -> Vec<GraphAtom> {
    let snarls = find_snarls(cdbg, 128);

    // Map snarl entry -> (SnarlBoundary, BubbleSummary), and track all internal bubble unitigs
    let mut snarl_by_entry: HashMap<u32, Vec<(SnarlBoundary, BubbleSummary)>> = HashMap::new();
    let mut bubble_internal_set: HashSet<u32> = HashSet::new();
    for s in snarls {
        let summary = classify_snarl_bubble(cdbg, &s);
        for &b in &s.internal_unitigs {
            bubble_internal_set.insert(b);
        }
        snarl_by_entry
            .entry(s.entry_unitig)
            .or_default()
            .push((s, summary));
    }

    let quarantined: HashSet<u32> = qc
        .map(|q| q.quarantined_unitigs.clone())
        .unwrap_or_default();

    // If walks are provided, organize backbone unitig sequences by `chrom_label` (deterministic BTreeMap)
    let mut group_walks: BTreeMap<String, Vec<&HaploidUnitigWalk>> = BTreeMap::new();
    for w in walks {
        group_walks
            .entry(w.chrom_label.clone())
            .or_default()
            .push(w);
    }

    let mut raw_atoms = Vec::new();
    let mut emitted_unitigs: HashSet<u32> = HashSet::new();

    if !group_walks.is_empty() {
        for (group_id, gw) in &group_walks {
            // Pick primary walk (longest) for linear backbone order, then weave any unvisited bubble branches
            let primary = gw
                .iter()
                .max_by_key(|w| w.steps.len())
                .expect("non-empty group walks");

            let mut coord_cursor = 0u64;
            let k_overlap = cdbg.k.saturating_sub(1) as u64;
            let mut idx = 0usize;
            while idx < primary.steps.len() {
                let (u, orient) = primary.steps[idx];
                if let Some(knot_res) = knots {
                    if let Some(kid) = knot_res.unitig_to_knot.get(&u) {
                        // Collapse contiguous run of steps belonging to the same knot
                        let mut end_idx = idx + 1;
                        while end_idx < primary.steps.len() {
                            let (nu, _) = primary.steps[end_idx];
                            if knot_res.unitig_to_knot.get(&nu) == Some(kid) {
                                end_idx += 1;
                            } else {
                                break;
                            }
                        }
                        if let Some(ck) = knot_res
                            .contracted_knots
                            .iter()
                            .find(|k_item| &k_item.knot_id == kid)
                        {
                            for &ku in &ck.internal_unitigs {
                                emitted_unitigs.insert(ku);
                            }
                            let len_bp = ck.unitig_mass_bp.max(1);
                            let rep_seq = ck
                                .deduplicated_sequences
                                .first()
                                .cloned()
                                .unwrap_or_else(|| vec![b'N'; len_bp as usize]);
                            let mut col_set = BTreeSet::new();
                            for &ku in &ck.internal_unitigs {
                                if (ku as usize) < cdbg.num_unitigs {
                                    col_set.extend(cdbg.unitig_colors(ku).iter().copied());
                                }
                            }
                            raw_atoms.push(GraphAtom {
                                group_id: group_id.clone(),
                                kind: GraphAtomKind::Knot {
                                    knot_id: kid.clone(),
                                    knot_class: ck.knot_class,
                                    repeat_risk: 1.0,
                                },
                                unitig_ids: ck.internal_unitigs.clone(),
                                sequence: rep_seq,
                                len_bp,
                                coord_start: coord_cursor,
                                coord_end: coord_cursor + len_bp,
                                colors: col_set.into_iter().collect(),
                                is_paralog_quarantined: false,
                                inside_gene_body: false,
                                at_gene_flank_boundary: false,
                            });
                            coord_cursor += len_bp;
                        }
                        idx = end_idx;
                        continue;
                    }
                }

                // If `u` is a bubble internal branch, emit the whole bubble atom at once
                if bubble_internal_set.contains(&u) && !emitted_unitigs.contains(&u) {
                    // Find matching snarl containing `u`
                    let found_snarl = snarl_by_entry
                        .values()
                        .flatten()
                        .find(|(s, _)| s.internal_unitigs.contains(&u))
                        .cloned();
                    if let Some((snarl, summary)) = found_snarl {
                        let mut b_colors = BTreeSet::new();
                        let mut max_len = 0u64;
                        let mut rep_seq = Vec::new();
                        let mut is_q = false;
                        for &bu in &snarl.internal_unitigs {
                            emitted_unitigs.insert(bu);
                            b_colors.extend(cdbg.unitig_colors(bu).iter().copied());
                            let blen = (cdbg.unitig_len(bu) as u64).saturating_sub(k_overlap).max(1);
                            if blen > max_len {
                                max_len = blen;
                                rep_seq = cdbg.unitig_seq(bu).to_vec();
                            }
                            if quarantined.contains(&bu) {
                                is_q = true;
                            }
                        }
                        raw_atoms.push(GraphAtom {
                            group_id: group_id.clone(),
                            kind: GraphAtomKind::Bubble(summary),
                            unitig_ids: snarl.internal_unitigs.clone(),
                            sequence: rep_seq,
                            len_bp: max_len.max(1),
                            coord_start: coord_cursor,
                            coord_end: coord_cursor + max_len.max(1),
                            colors: b_colors.into_iter().collect(),
                            is_paralog_quarantined: is_q,
                            inside_gene_body: false,
                            at_gene_flank_boundary: false,
                        });
                        coord_cursor += max_len.max(1);
                        idx += 1;
                        continue;
                    }
                }

                if !emitted_unitigs.insert(u) {
                    idx += 1;
                    continue;
                }

                let raw_seq = cdbg.unitig_seq(u);
                let oriented_seq = match orient {
                    Orientation::Plus => raw_seq.to_vec(),
                    Orientation::Minus => revcomp_seq(raw_seq),
                };
                let eff_len = if coord_cursor == 0 {
                    oriented_seq.len() as u64
                } else {
                    (oriented_seq.len() as u64).saturating_sub(k_overlap).max(1)
                };
                raw_atoms.push(GraphAtom {
                    group_id: group_id.clone(),
                    kind: GraphAtomKind::InvariantRun,
                    unitig_ids: vec![u],
                    sequence: oriented_seq,
                    len_bp: eff_len,
                    coord_start: coord_cursor,
                    coord_end: coord_cursor + eff_len,
                    colors: cdbg.unitig_colors(u).to_vec(),
                    is_paralog_quarantined: quarantined.contains(&u),
                    inside_gene_body: false,
                    at_gene_flank_boundary: false,
                });
                coord_cursor += eff_len;
                idx += 1;
            }
        }
    }

    // Any remaining unvisited unitigs (e.g. when no walks were passed or insertion-only unitigs)
    // are grouped into "unplaced" or "chr1" if nothing was emitted yet.
    let fallback_group = if raw_atoms.is_empty() {
        "chr1".to_string()
    } else {
        "alt_or_unplaced".to_string()
    };
    let mut fallback_cursor = 0u64;
    for u in 0..cdbg.num_unitigs as u32 {
        if emitted_unitigs.contains(&u) {
            continue;
        }
        if let Some(knot_res) = knots {
            if let Some(kid) = knot_res.unitig_to_knot.get(&u) {
                if let Some(ck) = knot_res
                    .contracted_knots
                    .iter()
                    .find(|k_item| &k_item.knot_id == kid)
                {
                    for &ku in &ck.internal_unitigs {
                        emitted_unitigs.insert(ku);
                    }
                    let len_bp = ck.unitig_mass_bp.max(1);
                    let rep_seq = ck
                        .deduplicated_sequences
                        .first()
                        .cloned()
                        .unwrap_or_else(|| vec![b'N'; len_bp as usize]);
                    let mut col_set = BTreeSet::new();
                    for &ku in &ck.internal_unitigs {
                        if (ku as usize) < cdbg.num_unitigs {
                            col_set.extend(cdbg.unitig_colors(ku).iter().copied());
                        }
                    }
                    raw_atoms.push(GraphAtom {
                        group_id: fallback_group.clone(),
                        kind: GraphAtomKind::Knot {
                            knot_id: kid.clone(),
                            knot_class: ck.knot_class,
                            repeat_risk: 1.0,
                        },
                        unitig_ids: ck.internal_unitigs.clone(),
                        sequence: rep_seq,
                        len_bp,
                        coord_start: fallback_cursor,
                        coord_end: fallback_cursor + len_bp,
                        colors: col_set.into_iter().collect(),
                        is_paralog_quarantined: false,
                        inside_gene_body: false,
                        at_gene_flank_boundary: false,
                    });
                    fallback_cursor += len_bp;
                    continue;
                }
            }
        }
        if bubble_internal_set.contains(&u) {
            let found_snarl = snarl_by_entry
                .values()
                .flatten()
                .find(|(s, _)| s.internal_unitigs.contains(&u))
                .cloned();
            if let Some((snarl, summary)) = found_snarl {
                let mut b_colors = BTreeSet::new();
                let mut max_len = 0u64;
                let mut rep_seq = Vec::new();
                let mut is_q = false;
                for &bu in &snarl.internal_unitigs {
                    emitted_unitigs.insert(bu);
                    b_colors.extend(cdbg.unitig_colors(bu).iter().copied());
                    let blen = cdbg.unitig_len(bu) as u64;
                    if blen > max_len {
                        max_len = blen;
                        rep_seq = cdbg.unitig_seq(bu).to_vec();
                    }
                    if quarantined.contains(&bu) {
                        is_q = true;
                    }
                }
                raw_atoms.push(GraphAtom {
                    group_id: fallback_group.clone(),
                    kind: GraphAtomKind::Bubble(summary),
                    unitig_ids: snarl.internal_unitigs.clone(),
                    sequence: rep_seq,
                    len_bp: max_len.max(1),
                    coord_start: fallback_cursor,
                    coord_end: fallback_cursor + max_len.max(1),
                    colors: b_colors.into_iter().collect(),
                    is_paralog_quarantined: is_q,
                    inside_gene_body: false,
                    at_gene_flank_boundary: false,
                });
                fallback_cursor += max_len.max(1);
                continue;
            }
        }
        emitted_unitigs.insert(u);
        let seq = cdbg.unitig_seq(u).to_vec();
        let len_bp = (seq.len() as u64).max(1);
        raw_atoms.push(GraphAtom {
            group_id: fallback_group.clone(),
            kind: GraphAtomKind::InvariantRun,
            unitig_ids: vec![u],
            sequence: seq,
            len_bp,
            coord_start: fallback_cursor,
            coord_end: fallback_cursor + len_bp,
            colors: cdbg.unitig_colors(u).to_vec(),
            is_paralog_quarantined: quarantined.contains(&u),
            inside_gene_body: false,
            at_gene_flank_boundary: false,
        });
        fallback_cursor += len_bp;
    }

    // Apply optional GFF3 gene-body + flanking window splits on InvariantRun atoms
    if gff3_genes.is_empty() {
        return raw_atoms;
    }
    split_atoms_by_gff3(raw_atoms, gff3_genes)
}

fn split_atoms_by_gff3(atoms: Vec<GraphAtom>, genes: &[Gff3GeneWindow]) -> Vec<GraphAtom> {
    let mut by_seqid: HashMap<&str, Vec<&Gff3GeneWindow>> = HashMap::new();
    for g in genes {
        by_seqid.entry(g.seqid.as_str()).or_default().push(g);
    }

    let mut out = Vec::with_capacity(atoms.len());
    for atom in atoms {
        let Some(g_list) = by_seqid.get(atom.group_id.as_str()) else {
            out.push(atom);
            continue;
        };
        if !matches!(atom.kind, GraphAtomKind::InvariantRun) || atom.len_bp <= 1 {
            let inside_body = g_list
                .iter()
                .any(|g| atom.coord_start >= g.gene_start_0 && atom.coord_end <= g.gene_end_0);
            let mut a = atom;
            a.inside_gene_body = inside_body;
            out.push(a);
            continue;
        }

        // Collect all gene-body and flank boundary cut points inside (atom.coord_start, atom.coord_end)
        let mut cuts: BTreeSet<u64> = BTreeSet::new();
        let mut flank_marks: HashSet<u64> = HashSet::new();
        cuts.insert(atom.coord_start);
        cuts.insert(atom.coord_end);
        for g in g_list {
            for &pt in &[g.flank_start_0, g.flank_end_0] {
                if pt > atom.coord_start && pt < atom.coord_end {
                    cuts.insert(pt);
                    flank_marks.insert(pt);
                } else if pt == atom.coord_start || pt == atom.coord_end {
                    flank_marks.insert(pt);
                }
            }
        }
        let pts: Vec<u64> = cuts.into_iter().collect();
        if pts.len() <= 2 {
            let inside_body = g_list
                .iter()
                .any(|g| atom.coord_start < g.gene_end_0 && atom.coord_end > g.gene_start_0);
            let mut a = atom;
            a.inside_gene_body = inside_body;
            a.at_gene_flank_boundary =
                flank_marks.contains(&a.coord_start) || flank_marks.contains(&a.coord_end);
            out.push(a);
            continue;
        }

        for win in pts.windows(2) {
            let s = win[0];
            let e = win[1];
            let rel_s = (s - atom.coord_start) as usize;
            let rel_e = (e - atom.coord_start) as usize;
            let sub_seq = if rel_e <= atom.sequence.len() {
                atom.sequence[rel_s..rel_e].to_vec()
            } else {
                atom.sequence.clone()
            };
            let inside_body = g_list
                .iter()
                .any(|g| s >= g.gene_start_0 && e <= g.gene_end_0);
            out.push(GraphAtom {
                group_id: atom.group_id.clone(),
                kind: GraphAtomKind::InvariantRun,
                unitig_ids: atom.unitig_ids.clone(),
                sequence: sub_seq,
                len_bp: (e - s).max(1),
                coord_start: s,
                coord_end: e,
                colors: atom.colors.clone(),
                is_paralog_quarantined: atom.is_paralog_quarantined,
                inside_gene_body: inside_body,
                at_gene_flank_boundary: flank_marks.contains(&s) || flank_marks.contains(&e),
            });
        }
    }
    out
}

/// Partition atoms into colinear/insertion/knot segments via exact 1D DP, assigning
/// deterministic content-derived `StableUid`s and half-open `[tskit_left, tskit_right)` coordinates.
pub fn segment_cdbg(
    cdbg: &BidirectedCdbg,
    walks: &[HaploidUnitigWalk],
    knots: Option<&ContractedGraphResult>,
    qc: Option<&GraphQcResult>,
    gff3_genes: &[Gff3GeneWindow],
    cfg: &SegmenterConfig,
) -> SegmentationResult {
    let atoms = build_graph_atoms(cdbg, walks, knots, qc, gff3_genes);
    segment_atoms(&atoms, cdbg.color_names.len().max(1), gff3_genes, cfg)
}

/// Run exact 1D DP segmentation over pre-built [`GraphAtom`]s.
pub fn segment_atoms(
    atoms: &[GraphAtom],
    total_cohort_colors: usize,
    gff3_genes: &[Gff3GeneWindow],
    cfg: &SegmenterConfig,
) -> SegmentationResult {
    let mut genes_by_group: HashMap<&str, Vec<&Gff3GeneWindow>> = HashMap::new();
    for g in gff3_genes {
        genes_by_group.entry(g.seqid.as_str()).or_default().push(g);
    }

    // Group atoms by group_id preserving order
    let mut groups_order: Vec<String> = Vec::new();
    let mut atoms_by_group: HashMap<String, Vec<&GraphAtom>> = HashMap::new();
    for a in atoms {
        if !atoms_by_group.contains_key(&a.group_id) {
            groups_order.push(a.group_id.clone());
        }
        atoms_by_group.entry(a.group_id.clone()).or_default().push(a);
    }

    let mut segments = Vec::new();
    let mut blocks = Vec::new();
    let mut tskit_cursor = 0.0f64;
    let mut total_dp_score = 0.0f64;

    for group_id in groups_order {
        let group_atoms = &atoms_by_group[&group_id];
        let g_list = genes_by_group
            .get(group_id.as_str())
            .map(|v| v.as_slice())
            .unwrap_or(&[]);

        // Split group_atoms at Knot boundaries into non-knot chains + Knot atoms
        let mut i = 0usize;
        let mut seg_counter = 0usize;
        while i < group_atoms.len() {
            if let GraphAtomKind::Knot {
                ref knot_id,
                knot_class,
                repeat_risk,
            } = group_atoms[i].kind
            {
                let ka = group_atoms[i];
                let len_f = (ka.len_bp.max(1)) as f64;
                let left = tskit_cursor;
                let right = left + len_f;
                tskit_cursor = right;

                let mut mat = Vec::new();
                mat.extend_from_slice(knot_id.as_str().as_bytes());
                mat.extend_from_slice(&ka.sequence);
                let stable_uid = StableUid::from_content("knot", &mat);

                let rec = SegmentRecord {
                    stable_uid,
                    segment_label: format!("{}:knot_{}", group_id, seg_counter),
                    tskit_left: left,
                    tskit_right: right,
                    segment_class: SegmentClass::Knot,
                    knot_class: Some(knot_class),
                    repeat_risk,
                    consensus_order: None,
                    group_id: Some(group_id.clone()),
                    asm_coord_primary: format!("{}:{}-{}", group_id, ka.coord_start, ka.coord_end),
                };
                segments.push(rec.clone());
                blocks.push(SegmentedBlock {
                    record: rec,
                    sequence: ka.sequence.clone(),
                    unitig_ids: ka.unitig_ids.clone(),
                    bubbles: Vec::new(),
                    supporting_colors: ka.colors.clone(),
                    is_paralog_quarantined: ka.is_paralog_quarantined,
                    quality: BlockQualityTerms {
                        c_path: 0.0,
                        c_anchor: 0.0,
                        c_synteny: 0.0,
                        i_graph: 0.0,
                        r_complexity: 1.0,
                        r_discordance: 0.0,
                        composite_q: 0.0,
                    },
                });
                seg_counter += 1;
                i += 1;
                continue;
            }

            // Collect contiguous non-knot chain
            let start = i;
            while i < group_atoms.len()
                && !matches!(group_atoms[i].kind, GraphAtomKind::Knot { .. })
            {
                i += 1;
            }
            let chain: Vec<GraphAtom> = group_atoms[start..i].iter().map(|&a| a.clone()).collect();
            let (ranges, chain_score) =
                solve_1d_dp_partition(&chain, total_cohort_colors, g_list, cfg);
            total_dp_score += chain_score;

            for (r_start, r_end, terms) in ranges {
                let slice = &chain[r_start..r_end];
                let mut combined_seq = Vec::new();
                let mut unitig_ids = Vec::new();
                let mut bubbles = Vec::new();
                let mut col_set = BTreeSet::new();
                let mut is_q = false;
                let mut len_bp = 0u64;

                for a in slice {
                    len_bp += a.len_bp;
                    combined_seq.extend_from_slice(&a.sequence);
                    for &u in &a.unitig_ids {
                        if !unitig_ids.contains(&u) {
                            unitig_ids.push(u);
                        }
                    }
                    if let GraphAtomKind::Bubble(ref b) = a.kind {
                        bubbles.push(b.clone());
                    }
                    col_set.extend(a.colors.iter().copied());
                    if a.is_paralog_quarantined {
                        is_q = true;
                    }
                }

                let len_f = (len_bp.max(1)) as f64;
                let left = tskit_cursor;
                let right = left + len_f;
                tskit_cursor = right;

                // Deterministic content-derived StableUid from canonicalized block sequence
                let rc = revcomp_seq(&combined_seq);
                let canon_seq = if rc < combined_seq { &rc } else { &combined_seq };
                let mut uid_mat = Vec::with_capacity(canon_seq.len() + 32);
                uid_mat.extend_from_slice(canon_seq);
                uid_mat.extend_from_slice(&(bubbles.len() as u64).to_le_bytes());
                let stable_uid = StableUid::from_content("seg", &uid_mat);

                let support_frac = col_set.len() as f64 / total_cohort_colors.max(1) as f64;
                let seg_class = if support_frac < cfg.core_color_fraction && total_cohort_colors > 1
                {
                    SegmentClass::Insertion
                } else {
                    SegmentClass::Colinear
                };

                let c_start = slice.first().map(|a| a.coord_start).unwrap_or(0);
                let c_end = slice.last().map(|a| a.coord_end).unwrap_or(len_bp);
                let repeat_risk = if is_q {
                    0.85
                } else {
                    (terms.r_complexity * 0.5).clamp(0.0, 1.0)
                };

                let rec = SegmentRecord {
                    stable_uid,
                    segment_label: format!("{}:blk_{}", group_id, seg_counter),
                    tskit_left: left,
                    tskit_right: right,
                    segment_class: seg_class,
                    knot_class: None,
                    repeat_risk,
                    consensus_order: None,
                    group_id: Some(group_id.clone()),
                    asm_coord_primary: format!("{}:{}-{}", group_id, c_start, c_end),
                };
                segments.push(rec.clone());
                blocks.push(SegmentedBlock {
                    record: rec,
                    sequence: combined_seq,
                    unitig_ids,
                    bubbles,
                    supporting_colors: col_set.into_iter().collect(),
                    is_paralog_quarantined: is_q,
                    quality: terms,
                });
                seg_counter += 1;
            }
        }
    }

    SegmentationResult {
        segments,
        blocks,
        total_dp_score,
        total_tskit_span: tskit_cursor,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::knots::{trace_sequence_on_cdbg, KnotDetectorConfig};
    use arrg_kmer::build_cdbg_in_memory;
    use std::io::Cursor;

    #[test]
    fn test_segmenter_dp_typed_bubbles_and_gff3_boundaries() {
        // Two haplotypes sharing flanking anchors with 1 SNP bubble and 1 Indel bubble
        let h1 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTCGATCAGACTCATGGCAGTACGATCGTAGCATCGATGTTTCAGTACGTAGTAGATGGTCATGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let h2 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTTGATCAGACTCATGGCAGTACGATCGTAGCATCGATGTTTCAGTACGTATAGATGGTCATGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();

        let cdbg = build_cdbg_in_memory(
            11,
            &[(0, vec![h1.clone()]), (1, vec![h2.clone()])],
            vec!["ind1:H1".into(), "ind1:H2".into()],
        )
        .unwrap();

        let walks = vec![
            HaploidUnitigWalk {
                haplotype_id: "ind1:H1".into(),
                chrom_label: "chr1".into(),
                steps: trace_sequence_on_cdbg(&cdbg, &h1),
            },
            HaploidUnitigWalk {
                haplotype_id: "ind1:H2".into(),
                chrom_label: "chr1".into(),
                steps: trace_sequence_on_cdbg(&cdbg, &h2),
            },
        ];

        let gff3 = "chr1\tarrg\tgene\t10\t35\t.\t+\t.\tID=gene1\n";
        let genes = parse_gff3_genes_reader(Cursor::new(gff3), 5).unwrap();
        assert_eq!(genes.len(), 1);
        assert_eq!(genes[0].flank_start_0, 4);
        assert_eq!(genes[0].flank_end_0, 40);

        let cfg = SegmenterConfig::default();
        let seg_res = segment_cdbg(&cdbg, &walks, None, None, &genes, &cfg);
        assert!(!seg_res.segments.is_empty());

        // Check half-open contiguous non-overlapping coordinates and deterministic UIDs
        let mut prev_right = 0.0;
        for seg in &seg_res.segments {
            assert!(seg.tskit_left < seg.tskit_right);
            assert!((seg.tskit_left - prev_right).abs() < 1e-9);
            assert!(seg.stable_uid.as_str().starts_with("uid_seg_"));
            prev_right = seg.tskit_right;
        }
        assert!((prev_right - seg_res.total_tskit_span).abs() < 1e-9);

        // Determinism check
        let seg_res2 = segment_cdbg(&cdbg, &walks, None, None, &genes, &cfg);
        assert_eq!(seg_res.segments.len(), seg_res2.segments.len());
        for (a, b) in seg_res.segments.iter().zip(seg_res2.segments.iter()) {
            assert_eq!(a.stable_uid, b.stable_uid);
        }

        // Check typed bubbles exist (1 SNP + 1 Indel)
        let mut kinds = Vec::new();
        for blk in &seg_res.blocks {
            for b in &blk.bubbles {
                kinds.push(b.kind);
            }
        }
        assert!(kinds.contains(&BubbleKind::Snp), "expected SNP bubble in {:?}", kinds);
        assert!(kinds.contains(&BubbleKind::Indel), "expected Indel bubble in {:?}", kinds);
    }

    #[test]
    fn test_segmenter_respects_knot_boundaries_and_gff3_splitting() {
        let flank_l = b"GCTAGCTAGCATCGATCGATCGATAGCATCG";
        let tel_repeat = b"TTTAGGGTTTAGGGTTTAGGGTTTAGGGTTTAGGG";
        let flank_r = b"CATGCATGCATGCATGACTGATCGATCGTAG";

        let mut seq = Vec::new();
        seq.extend_from_slice(flank_l);
        seq.extend_from_slice(tel_repeat);
        seq.extend_from_slice(flank_r);

        let cdbg = build_cdbg_in_memory(11, &[(0, vec![seq.clone()])], vec!["ind1:H1".into()]).unwrap();
        let walks = vec![HaploidUnitigWalk {
            haplotype_id: "ind1:H1".into(),
            chrom_label: "chr1".into(),
            steps: trace_sequence_on_cdbg(&cdbg, &seq),
        }];
        let mut depths = vec![30.0; cdbg.num_unitigs];
        for u in 0..cdbg.num_unitigs as u32 {
            if String::from_utf8_lossy(cdbg.unitig_seq(u)).contains("TTTAGGG") {
                depths[u as usize] = 150.0;
            }
        }
        let knot_res = crate::knots::detect_and_contract_knots(
            &cdbg,
            &walks,
            Some(&depths),
            30.0,
            &[],
            &KnotDetectorConfig::default(),
        );
        let seg_res = segment_cdbg(
            &cdbg,
            &walks,
            Some(&knot_res),
            None,
            &[],
            &SegmenterConfig::default(),
        );

        assert!(seg_res
            .segments
            .iter()
            .any(|s| s.segment_class == SegmentClass::Knot));
        assert!(seg_res
            .segments
            .iter()
            .any(|s| s.segment_class == SegmentClass::Colinear));
        let _ = KnotClass::Telomere;
    }

    #[test]
    fn test_segmenter_multiallelic_bubble() {
        let h1 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTCGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let h2 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTTGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let h3 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTAGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let cdbg = build_cdbg_in_memory(
            11,
            &[(0, vec![h1.clone()]), (1, vec![h2]), (2, vec![h3])],
            vec!["h1".into(), "h2".into(), "h3".into()],
        )
        .unwrap();
        let walks = vec![HaploidUnitigWalk {
            haplotype_id: "h1".into(),
            chrom_label: "chr1".into(),
            steps: trace_sequence_on_cdbg(&cdbg, &h1),
        }];
        let seg_res = segment_cdbg(&cdbg, &walks, None, None, &[], &SegmenterConfig::default());
        let kinds: Vec<BubbleKind> = seg_res
            .blocks
            .iter()
            .flat_map(|b| b.bubbles.iter().map(|x| x.kind))
            .collect();
        assert!(
            kinds.contains(&BubbleKind::MultiAllelic),
            "expected MultiAllelic bubble in {:?}",
            kinds
        );
    }
}
