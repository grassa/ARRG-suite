//! Locus discovery on non-knot `BidirectedCdbg` components:
//! - Unique low-repeat flanking anchor extraction (skipping `KNOT`-quarantined k-mers)
//! - Bounded local path enumeration and lazy $k$-escalation ($k_1 \to k_2$)
//! - Standard & inverted anchored path recovery, bubble allele extraction, and cross-$k$ reconciliation
//! - Compilation of selected signatures, core anchors, and organellar/contaminant sidecars into `FrozenCatalogDict`.

use anyhow::{bail, Context, Result};
use arrg_core::{
    AlleleId, AlleleRecord, MarkerId, MarkerRecord, PolarizationSource, SignatureRecord, StableUid,
};
use arrg_kmer::{
    build_cdbg_in_memory, canonical_u128, canonical_u64, decode_kmer_u128, encode_kmer_u128,
    encode_kmer_u64, revcomp_seq, sketch_repeats_spaced17, BidirectedCdbg, ColorBitset,
    FrozenCatalogDict, KmerIterU128, KmerIterU64, OrganellarCatalogBuilder, OrganellarCompartment,
    OrganellarRegistry, Orientation, SharedKmerPolicy, SlotPayload, IS_CORE_ANCHOR, IS_JUNCTION,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// Canonical k-mer and unitig quarantine set for `KNOT`-classified repeats.
///
/// Lazy $k$-escalation and `graphmark` path enumeration skip all quarantined unitigs
/// and k-mers so megabase repeats (centromeres, rDNA, nested LTRs) never cause blowup.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct KnotQuarantine {
    pub kmers_u64: HashSet<u64>,
    pub kmers_u128: HashSet<u128>,
    pub unitig_ids: HashSet<u32>,
}

impl KnotQuarantine {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_kmers_u64(kmers: impl IntoIterator<Item = u64>) -> Self {
        Self {
            kmers_u64: kmers.into_iter().collect(),
            ..Default::default()
        }
    }

    pub fn from_kmers_u128(kmers: impl IntoIterator<Item = u128>) -> Self {
        Self {
            kmers_u128: kmers.into_iter().collect(),
            ..Default::default()
        }
    }

    /// Populate quarantine k-mers from repeat/knot sequences at scale `k`.
    pub fn from_sequences<'a>(k: usize, seqs: impl IntoIterator<Item = &'a [u8]>) -> Self {
        let mut q = Self::new();
        for seq in seqs {
            q.add_sequence(k, seq);
        }
        q
    }

    pub fn add_sequence(&mut self, k: usize, seq: &[u8]) {
        if (1..=31).contains(&k) {
            for hit in KmerIterU64::new(seq, k) {
                self.kmers_u64.insert(hit.canonical);
                self.kmers_u128.insert(hit.canonical as u128);
            }
        } else if (32..=63).contains(&k) {
            for hit in KmerIterU128::new(seq, k) {
                self.kmers_u128.insert(hit.canonical);
            }
        }
    }

    pub fn add_unitig(&mut self, unitig_id: u32) {
        self.unitig_ids.insert(unitig_id);
    }

    #[inline]
    pub fn contains_kmer_u128(&self, canonical: u128, k: usize) -> bool {
        if self.kmers_u128.contains(&canonical) {
            return true;
        }
        if k <= 31 && canonical <= u64::MAX as u128 {
            return self.kmers_u64.contains(&(canonical as u64));
        }
        false
    }

    /// Returns `true` if `u` is explicitly quarantined or contains any quarantined k-mer.
    pub fn is_unitig_quarantined(&self, cdbg: &BidirectedCdbg, u: u32) -> bool {
        if self.unitig_ids.contains(&u) {
            return true;
        }
        if self.kmers_u64.is_empty() && self.kmers_u128.is_empty() {
            return false;
        }
        let seq = cdbg.unitig_seq(u);
        for hit in KmerIterU128::new(seq, cdbg.k) {
            if self.contains_kmer_u128(hit.canonical, cdbg.k) {
                return true;
            }
        }
        false
    }

    /// Returns `true` if a sequence contains any quarantined k-mer at scale `k` (or any k-mer in `kmers_u64`).
    pub fn sequence_hits_quarantine(&self, seq: &[u8], k: usize) -> bool {
        if self.kmers_u64.is_empty() && self.kmers_u128.is_empty() {
            return false;
        }
        if k <= 63 {
            for hit in KmerIterU128::new(seq, k) {
                if self.contains_kmer_u128(hit.canonical, k) {
                    return true;
                }
            }
        }
        false
    }
}

/// Configuration for anchor extraction, bounded path enumeration, and lazy $k$-escalation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnchorConfig {
    pub min_unitig_len: usize,
    pub min_kmer_uniqueness: f64,
    pub max_repeat_risk: f64,
    pub max_locus_span_bp: usize,
    pub max_branching_nodes: usize,
    pub max_paths_per_pair: usize,
    pub max_clean_paths: usize,
    pub beam_width: usize,
    pub min_anchor_kmers: usize,
    pub k2_escalation: Option<usize>,
}

impl Default for AnchorConfig {
    fn default() -> Self {
        Self {
            min_unitig_len: 31,
            min_kmer_uniqueness: 0.95,
            max_repeat_risk: 0.30,
            max_locus_span_bp: 5_000,
            max_branching_nodes: 32,
            max_paths_per_pair: 16,
            max_clean_paths: 8,
            beam_width: 16,
            min_anchor_kmers: 1,
            k2_escalation: Some(61),
        }
    }
}

/// A unique, low-repeat flanking anchor unitig extracted from a non-knot cDBG component.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FlankingAnchor {
    pub anchor_id: String,
    pub unitig_id: u32,
    pub orientation: Orientation,
    pub sequence: Vec<u8>,
    pub core_kmers_u64: Vec<u64>,
    pub core_kmers_u128: Vec<u128>,
    pub repeat_risk: f64,
    pub uniqueness: f64,
    pub color_set_id: u32,
}

/// An anchored path connecting two flanking anchors across a local cDBG neighborhood.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AnchoredPath {
    pub left_anchor: u32,
    pub left_orient: Orientation,
    pub right_anchor: u32,
    pub right_orient: Orientation,
    pub is_inverted: bool,
    pub unitigs: Vec<(u32, Orientation)>,
    pub sequence: Vec<u8>,
    pub color_intersection: ColorBitset,
    pub resolved_at_k: usize,
}

/// A discovered homologous locus with reconciled markers, alleles, and paths.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiscoveredLocus {
    pub stable_uid: StableUid,
    pub left_anchor_uid: String,
    pub right_anchor_uid: String,
    pub resolved_at_k: usize,
    pub was_escalated: bool,
    pub paths: Vec<AnchoredPath>,
    pub markers: Vec<MarkerRecord>,
    pub alleles: Vec<AlleleRecord>,
}

/// Extract low-repeat unique flanking anchors on non-knot `BidirectedCdbg` components.
pub fn extract_unique_anchors(
    cdbg: &BidirectedCdbg,
    quarantine: &KnotQuarantine,
    cfg: &AnchorConfig,
) -> Vec<FlankingAnchor> {
    let k = cdbg.k;
    let mut quarantined_flags = Vec::with_capacity(cdbg.num_unitigs);
    let mut kmer_counts: HashMap<u128, u32> = HashMap::new();

    for u in 0..cdbg.num_unitigs as u32 {
        let is_q = quarantine.is_unitig_quarantined(cdbg, u);
        quarantined_flags.push(is_q);
        if is_q {
            continue;
        }
        let seq = cdbg.unitig_seq(u);
        for hit in KmerIterU128::new(seq, k) {
            *kmer_counts.entry(hit.canonical).or_insert(0) += 1;
        }
    }

    let mut anchors = Vec::new();
    for u in 0..cdbg.num_unitigs as u32 {
        if quarantined_flags[u as usize] {
            continue;
        }
        let seq = cdbg.unitig_seq(u);
        if seq.len() < cfg.min_unitig_len.max(k) {
            continue;
        }

        let mut total_kmers = 0usize;
        let mut unique_kmers = 0usize;
        let mut kmers_u128 = Vec::new();
        let mut kmers_u64 = Vec::new();

        for hit in KmerIterU128::new(seq, k) {
            total_kmers += 1;
            if kmer_counts.get(&hit.canonical).copied().unwrap_or(0) == 1 {
                unique_kmers += 1;
            }
            kmers_u128.push(hit.canonical);
            if k <= 31 {
                kmers_u64.push(hit.canonical as u64);
            }
        }

        if total_kmers < cfg.min_anchor_kmers {
            continue;
        }

        let uniqueness = unique_kmers as f64 / total_kmers as f64;
        if uniqueness < cfg.min_kmer_uniqueness {
            continue;
        }

        let repeat_risk = if seq.len() >= 17 {
            sketch_repeats_spaced17(seq).repeat_fraction
        } else {
            0.0
        };
        if repeat_risk > cfg.max_repeat_risk {
            continue;
        }

        let anchor_id = StableUid::from_content("anc", seq).0;
        anchors.push(FlankingAnchor {
            anchor_id,
            unitig_id: u,
            orientation: Orientation::Plus,
            sequence: seq.to_vec(),
            core_kmers_u64: kmers_u64,
            core_kmers_u128: kmers_u128,
            repeat_risk,
            uniqueness,
            color_set_id: cdbg.unitig_color_set_ids[u as usize],
        });
    }

    anchors
}

#[inline]
fn oriented_seq(cdbg: &BidirectedCdbg, u: u32, orient: Orientation) -> Vec<u8> {
    let raw = cdbg.unitig_seq(u);
    match orient {
        Orientation::Plus => raw.to_vec(),
        Orientation::Minus => revcomp_seq(raw),
    }
}

#[derive(Debug, Clone)]
struct PathSearchResult {
    paths: Vec<AnchoredPath>,
    tangled: bool,
}

#[derive(Debug, Clone)]
struct BeamState {
    unitigs: Vec<(u32, Orientation)>,
    seq: Vec<u8>,
    visited_oriented: HashSet<(u32, Orientation)>,
    color_intersection: ColorBitset,
    branch_count: usize,
}

fn bitset_and(a: &ColorBitset, b: &ColorBitset) -> ColorBitset {
    let len = a.words.len().min(b.words.len());
    let mut words = Vec::with_capacity(len);
    for i in 0..len {
        words.push(a.words[i] & b.words[i]);
    }
    while words.last() == Some(&0) {
        words.pop();
    }
    ColorBitset { words }
}

/// Bounded beam/BFS path search from `(start_u, start_o)` to any other anchor unitig,
/// skipping all `KnotQuarantine` unitigs and flagging tangles for lazy $k$-escalation.
fn search_paths_from_anchor(
    cdbg: &BidirectedCdbg,
    start_u: u32,
    start_o: Orientation,
    anchor_set: &HashSet<u32>,
    quarantine: &KnotQuarantine,
    cfg: &AnchorConfig,
) -> PathSearchResult {
    let k = cdbg.k;
    let start_seq = oriented_seq(cdbg, start_u, start_o);
    let mut visited0 = HashSet::new();
    visited0.insert((start_u, start_o));

    let init = BeamState {
        unitigs: vec![(start_u, start_o)],
        seq: start_seq,
        visited_oriented: visited0,
        color_intersection: cdbg.unitig_color_set(start_u).bitset.clone(),
        branch_count: 0,
    };

    let mut frontier: Vec<BeamState> = vec![init];
    let mut paths_by_target: BTreeMap<(u32, Orientation), Vec<AnchoredPath>> = BTreeMap::new();
    let mut tangled = false;
    let mut total_branch_events = 0usize;

    for _step in 0..(cfg.max_branching_nodes * 2 + 4) {
        if frontier.is_empty() {
            break;
        }
        let mut next_frontier: Vec<BeamState> = Vec::new();

        for state in frontier {
            let &(cur_u, cur_o) = state.unitigs.last().unwrap();
            let outgoing: Vec<_> = cdbg
                .unitig_links_oriented(cur_u, cur_o)
                .filter(|link| !quarantine.is_unitig_quarantined(cdbg, link.to_unitig))
                .collect();

            if outgoing.len() > 1 {
                total_branch_events += 1;
            }
            if total_branch_events > cfg.max_branching_nodes {
                tangled = true;
                break;
            }

            for link in outgoing {
                let next_u = link.to_unitig;
                let next_o = link.to_orient;

                // Cycle / repeat revisit check: forbid revisiting same oriented unitig;
                // flag tangle if a non-anchor unitig is visited in opposite orientations
                // (e.g., inverted repeat flanking a locus).
                if state.visited_oriented.contains(&(next_u, next_o)) {
                    tangled = true;
                    continue;
                }
                if !anchor_set.contains(&next_u)
                    && state.unitigs.iter().any(|&(u, _)| u == next_u)
                {
                    tangled = true;
                }

                let next_seq_part = oriented_seq(cdbg, next_u, next_o);
                let append_start = k.saturating_sub(1).min(next_seq_part.len());
                let new_len = state.seq.len() + (next_seq_part.len() - append_start);
                if new_len > cfg.max_locus_span_bp {
                    continue;
                }

                let mut new_seq = Vec::with_capacity(new_len);
                new_seq.extend_from_slice(&state.seq);
                new_seq.extend_from_slice(&next_seq_part[append_start..]);

                let new_colors = bitset_and(
                    &state.color_intersection,
                    &cdbg.unitig_color_set(next_u).bitset,
                );

                let mut new_unitigs = state.unitigs.clone();
                new_unitigs.push((next_u, next_o));

                if anchor_set.contains(&next_u) && next_u != start_u {
                    let is_inverted = start_o != next_o;
                    let entry = paths_by_target.entry((next_u, next_o)).or_default();
                    if entry.len() < cfg.max_paths_per_pair {
                        entry.push(AnchoredPath {
                            left_anchor: start_u,
                            left_orient: start_o,
                            right_anchor: next_u,
                            right_orient: next_o,
                            is_inverted,
                            unitigs: new_unitigs,
                            sequence: new_seq,
                            color_intersection: new_colors,
                            resolved_at_k: k,
                        });
                    } else {
                        tangled = true;
                    }
                    continue;
                }

                let mut new_visited = state.visited_oriented.clone();
                new_visited.insert((next_u, next_o));

                next_frontier.push(BeamState {
                    unitigs: new_unitigs,
                    seq: new_seq,
                    visited_oriented: new_visited,
                    color_intersection: new_colors,
                    branch_count: state.branch_count + usize::from(cdbg.unitig_links_oriented(cur_u, cur_o).count() > 1),
                });
            }
        }

        if next_frontier.len() > cfg.beam_width {
            tangled = true;
            // Beam prune deterministically by shortest sequence then color support
            next_frontier.sort_by(|a, b| {
                a.seq
                    .len()
                    .cmp(&b.seq.len())
                    .then_with(|| a.unitigs.cmp(&b.unitigs))
            });
            next_frontier.truncate(cfg.beam_width);
        }
        frontier = next_frontier;
    }

    let mut all_paths = Vec::new();
    for (_target, mut pvec) in paths_by_target {
        if pvec.len() > cfg.max_clean_paths {
            tangled = true;
        }
        all_paths.append(&mut pvec);
    }

    // Also flag tangle if two different paths share an internal non-anchor unitig that appears
    // in both standard and inverted orientations across paths, or if path count is zero when
    // outgoing branches existed.
    if all_paths.is_empty() && total_branch_events > 0 {
        tangled = true;
    } else {
        let mut internal_orients: HashMap<u32, HashSet<Orientation>> = HashMap::new();
        for p in &all_paths {
            if p.unitigs.len() > 2 {
                for &(u, o) in &p.unitigs[1..p.unitigs.len() - 1] {
                    internal_orients.entry(u).or_default().insert(o);
                }
            }
        }
        if internal_orients.values().any(|s| s.len() > 1) {
            tangled = true;
        }
    }

    PathSearchResult {
        paths: all_paths,
        tangled,
    }
}

/// Checks if two allele sequences represent a C<->T or G<->A transition (damage-confounded in Tier 3).
pub fn is_damage_confounded_pair(seq_a: &[u8], seq_b: &[u8]) -> bool {
    if seq_a.len() != 1 || seq_b.len() != 1 {
        return false;
    }
    let a = seq_a[0].to_ascii_uppercase();
    let b = seq_b[0].to_ascii_uppercase();
    matches!(
        (a, b),
        (b'C', b'T') | (b'T', b'C') | (b'G', b'A') | (b'A', b'G')
    )
}

/// Trims longest common prefix and suffix from a set of paths between shared anchors,
/// keeping at least 1 base when an allele would otherwise become empty (VCF-style indel anchor).
fn extract_bubble_alleles_from_paths(
    paths: &[AnchoredPath],
    stable_uid: &StableUid,
    k: usize,
) -> Vec<(MarkerRecord, Vec<AlleleRecord>)> {
    if paths.len() < 2 {
        return Vec::new();
    }

    // Separate standard vs inverted paths
    let std_paths: Vec<&AnchoredPath> = paths.iter().filter(|p| !p.is_inverted).collect();
    let inv_paths: Vec<&AnchoredPath> = paths.iter().filter(|p| p.is_inverted).collect();

    let mut out = Vec::new();

    // 1. Standard (colinear) bubble extraction
    if std_paths.len() >= 2 {
        // Deduplicate sequences deterministically
        let mut unique_seqs: Vec<Vec<u8>> = Vec::new();
        for p in &std_paths {
            if !unique_seqs.contains(&p.sequence) {
                unique_seqs.push(p.sequence.clone());
            }
        }
        if unique_seqs.len() >= 2 {
            let min_len = unique_seqs.iter().map(|s| s.len()).min().unwrap_or(0);
            let mut lcp = 0usize;
            while lcp < min_len {
                let b = unique_seqs[0][lcp];
                if unique_seqs.iter().all(|s| s[lcp] == b) {
                    lcp += 1;
                } else {
                    break;
                }
            }
            let mut lcs = 0usize;
            while lcs + lcp < min_len {
                let b = unique_seqs[0][unique_seqs[0].len() - 1 - lcs];
                if unique_seqs.iter().all(|s| s[s.len() - 1 - lcs] == b) {
                    lcs += 1;
                } else {
                    break;
                }
            }
            // If indel makes one allele empty, back off 1 base on LCP
            if unique_seqs.iter().any(|s| s.len() <= lcp + lcs) && lcp > 0 {
                lcp -= 1;
            }

            let trimmed: Vec<String> = unique_seqs
                .iter()
                .map(|s| {
                    let end = s.len().saturating_sub(lcs);
                    let start = lcp.min(end);
                    String::from_utf8_lossy(&s[start..end]).into_owned()
                })
                .collect();

            let mut dedup_alleles = Vec::new();
            for t in trimmed {
                if !t.is_empty() && !dedup_alleles.contains(&t) {
                    dedup_alleles.push(t);
                }
            }

            if dedup_alleles.len() >= 2 {
                let mut mat = Vec::new();
                mat.extend_from_slice(stable_uid.as_str().as_bytes());
                mat.extend_from_slice(&(lcp as u64).to_le_bytes());
                for a in &dedup_alleles {
                    mat.extend_from_slice(a.as_bytes());
                    mat.push(b'|');
                }
                let marker_id = MarkerId::new(StableUid::from_content("mrk", &mat).0);
                let damage_confounded = dedup_alleles.len() == 2
                    && is_damage_confounded_pair(
                        dedup_alleles[0].as_bytes(),
                        dedup_alleles[1].as_bytes(),
                    );

                let marker = MarkerRecord {
                    marker_id: marker_id.clone(),
                    stable_uid: stable_uid.clone(),
                    tskit_pos: lcp as f64,
                    ref_chrom: "graph".to_string(),
                    ref_pos: lcp as u64,
                    ancestral_allele: None,
                    ancestral_prob_json: None,
                    polarization_source: PolarizationSource::InferredNoOutgroup,
                    damage_confounded,
                    is_structural_junction: false,
                };

                let allele_recs: Vec<AlleleRecord> = dedup_alleles
                    .iter()
                    .enumerate()
                    .map(|(idx, seq_s)| {
                        let aid_mat = format!("{}:{}:{}", marker_id, idx, seq_s);
                        AlleleRecord {
                            allele_id: AlleleId::new(
                                StableUid::from_content("all", aid_mat.as_bytes()).0,
                            ),
                            marker_id: marker_id.clone(),
                            allele_idx: idx as u16,
                            sequence: seq_s.clone(),
                            is_reference: idx == 0,
                        }
                    })
                    .collect();

                out.push((marker, allele_recs));
            }
        }
    }

    // 2. Inverted / structural junction marker when inverted path(s) exist
    if !inv_paths.is_empty() {
        let mut junc_seqs: Vec<String> = Vec::new();
        if let Some(std_p) = std_paths.first() {
            // Locate first divergence point between standard and inverted paths to center
            // a 2k-bp junction window across the actual structural breakpoint.
            let inv_ref = inv_paths[0];
            let min_l = std_p.sequence.len().min(inv_ref.sequence.len());
            let mut div_pos = 0usize;
            while div_pos < min_l && std_p.sequence[div_pos] == inv_ref.sequence[div_pos] {
                div_pos += 1;
            }
            let win_start = div_pos.saturating_sub(k);
            let std_end = (div_pos + k).min(std_p.sequence.len());
            if std_end > win_start {
                junc_seqs.push(
                    String::from_utf8_lossy(&std_p.sequence[win_start..std_end]).into_owned(),
                );
            }
            for inv_p in &inv_paths {
                let inv_end = (div_pos + k).min(inv_p.sequence.len());
                if inv_end > win_start {
                    let s =
                        String::from_utf8_lossy(&inv_p.sequence[win_start..inv_end]).into_owned();
                    if !junc_seqs.contains(&s) {
                        junc_seqs.push(s);
                    }
                }
            }
        } else {
            for inv_p in &inv_paths {
                let take_len = inv_p.sequence.len().min(2 * k);
                let s = String::from_utf8_lossy(&inv_p.sequence[..take_len]).into_owned();
                if !junc_seqs.contains(&s) {
                    junc_seqs.push(s);
                }
            }
        }
        if junc_seqs.len() >= 2 {
            let mut mat = Vec::new();
            mat.extend_from_slice(stable_uid.as_str().as_bytes());
            mat.extend_from_slice(b"JUNCTION");
            for s in &junc_seqs {
                mat.extend_from_slice(s.as_bytes());
            }
            let marker_id = MarkerId::new(StableUid::from_content("mrkj", &mat).0);
            let marker = MarkerRecord {
                marker_id: marker_id.clone(),
                stable_uid: stable_uid.clone(),
                tskit_pos: 0.0,
                ref_chrom: "graph".to_string(),
                ref_pos: 0,
                ancestral_allele: None,
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: false,
                is_structural_junction: true,
            };
            let allele_recs = junc_seqs
                .iter()
                .enumerate()
                .map(|(idx, s)| AlleleRecord {
                    allele_id: AlleleId::new(
                        StableUid::from_content("allj", format!("{}:{}", marker_id, idx).as_bytes())
                            .0,
                    ),
                    marker_id: marker_id.clone(),
                    allele_idx: idx as u16,
                    sequence: s.clone(),
                    is_reference: idx == 0,
                })
                .collect();
            out.push((marker, allele_recs));
        }
    }

    out
}

/// Canonical representation of an allele string (`min(seq, revcomp(seq))`).
fn canonical_allele_str(seq: &str) -> String {
    let up = seq.to_ascii_uppercase();
    let rc = String::from_utf8_lossy(&revcomp_seq(up.as_bytes())).into_owned();
    if up <= rc {
        up
    } else {
        rc
    }
}

/// Check k-mer overlap Jaccard between two allele sets using k-mer size `k_overlap`.
fn allele_kmer_overlap(a: &[AlleleRecord], b: &[AlleleRecord], k_overlap: usize) -> f64 {
    let k_use = k_overlap.max(1).min(31);
    let mut set_a: HashSet<u64> = HashSet::new();
    let mut set_b: HashSet<u64> = HashSet::new();
    for rec in a {
        if rec.sequence.len() >= k_use {
            for hit in KmerIterU64::new(rec.sequence.as_bytes(), k_use) {
                set_a.insert(hit.canonical);
            }
        }
    }
    for rec in b {
        if rec.sequence.len() >= k_use {
            for hit in KmerIterU64::new(rec.sequence.as_bytes(), k_use) {
                set_b.insert(hit.canonical);
            }
        }
    }
    if set_a.is_empty() && set_b.is_empty() {
        return 0.0;
    }
    let inter = set_a.intersection(&set_b).count();
    let union = set_a.union(&set_b).count();
    if union == 0 {
        0.0
    } else {
        inter as f64 / union as f64
    }
}

/// Reconcile markers & alleles discovered across multiple $k$ resolutions by:
/// 1) canonical sequence identity,
/// 2) anchor/locus context, and
/// 3) $k$-mer overlap.
/// Higher-$k$ entries take precedence when reconciling identical loci.
pub fn reconcile_markers_across_k(
    candidates_by_k: &[(usize, MarkerRecord, Vec<AlleleRecord>)],
    k_overlap: usize,
) -> Vec<(MarkerRecord, Vec<AlleleRecord>)> {
    // Sort descending by k so escalated higher-k markers are retained preferentially.
    let mut sorted: Vec<&(usize, MarkerRecord, Vec<AlleleRecord>)> = candidates_by_k.iter().collect();
    sorted.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| a.1.stable_uid.cmp(&b.1.stable_uid))
            .then_with(|| a.1.marker_id.cmp(&b.1.marker_id))
    });

    let mut kept: Vec<(usize, MarkerRecord, Vec<AlleleRecord>, BTreeSet<String>)> = Vec::new();

    for &(k_val, ref marker, ref alleles) in sorted {
        let canon_set: BTreeSet<String> = alleles
            .iter()
            .map(|a| canonical_allele_str(&a.sequence))
            .collect();

        let is_dup = kept.iter().any(|(_, km, ka, k_canon)| {
            if km.is_structural_junction != marker.is_structural_junction {
                return false;
            }
            if km.stable_uid == marker.stable_uid && *k_canon == canon_set {
                return true;
            }
            if *k_canon == canon_set && !canon_set.is_empty() && canon_set.iter().all(|s| s.len() > 1) {
                return true;
            }
            if km.stable_uid == marker.stable_uid {
                let jaccard = allele_kmer_overlap(ka, alleles, k_overlap);
                if jaccard >= 0.5 {
                    return true;
                }
            }
            false
        });

        if !is_dup {
            kept.push((k_val, marker.clone(), alleles.clone(), canon_set));
        }
    }

    kept.into_iter().map(|(_, m, a, _)| (m, a)).collect()
}

/// Filter Tier 1/2 colored sequences to substrings overlapping either anchor sequence (outside knots),
/// build a local `BidirectedCdbg` at `k2`, and re-resolve anchored paths.
fn escalate_local_tangle_k2(
    k1: usize,
    k2: usize,
    left_anchor: &FlankingAnchor,
    right_anchor: &FlankingAnchor,
    colored_sequences: &[(u32, Vec<Vec<u8>>)],
    color_names: &[String],
    quarantine: &KnotQuarantine,
    cfg: &AnchorConfig,
) -> Result<Vec<AnchoredPath>> {
    if !(2..=63).contains(&k2) || k2 <= k1 {
        bail!("invalid escalation k2={} (must satisfy {} < k2 <= 63)", k2, k1);
    }
    if left_anchor.sequence.len() < k1 || right_anchor.sequence.len() < k1 {
        return Ok(Vec::new());
    }

    let left_k1_set: HashSet<u128> = KmerIterU128::new(&left_anchor.sequence, k1)
        .map(|h| h.canonical)
        .collect();
    let right_k1_set: HashSet<u128> = KmerIterU128::new(&right_anchor.sequence, k1)
        .map(|h| h.canonical)
        .collect();

    // Extract local haplotype segments spanning [left_anchor .. right_anchor]
    let mut local_colored: Vec<(u32, Vec<Vec<u8>>)> = Vec::new();
    for (cid, seqs) in colored_sequences {
        let mut matched_seqs = Vec::new();
        for seq in seqs {
            if seq.len() < k2 {
                continue;
            }
            let mut left_positions = Vec::new();
            let mut right_positions = Vec::new();
            for hit in KmerIterU128::new(seq, k1) {
                if left_k1_set.contains(&hit.canonical) {
                    left_positions.push(hit.pos);
                }
                if right_k1_set.contains(&hit.canonical) {
                    right_positions.push(hit.pos);
                }
            }
            if left_positions.is_empty() && right_positions.is_empty() {
                continue;
            }
            let min_pos = left_positions
                .iter()
                .chain(right_positions.iter())
                .copied()
                .min()
                .unwrap_or(0);
            let max_pos = left_positions
                .iter()
                .chain(right_positions.iter())
                .copied()
                .max()
                .unwrap_or(0);
            let start = min_pos.saturating_sub(k2);
            let end = (max_pos + k1 + k2).min(seq.len());
            if end.saturating_sub(start) >= k2 && end.saturating_sub(start) <= cfg.max_locus_span_bp * 2 {
                let slice = &seq[start..end];
                if !quarantine.sequence_hits_quarantine(slice, k1) {
                    matched_seqs.push(slice.to_vec());
                }
            }
        }
        if !matched_seqs.is_empty() {
            local_colored.push((*cid, matched_seqs));
        }
    }

    if local_colored.is_empty() {
        return Ok(Vec::new());
    }

    let cdbg_k2 = build_cdbg_in_memory(k2, &local_colored, color_names.to_vec())
        .context("failed to build local escalated k2 cDBG")?;

    // Find k2 unitigs corresponding to left and right anchors by maximum k1-mer overlap
    let mut left_hits: Vec<(u32, usize)> = Vec::new();
    let mut right_hits: Vec<(u32, usize)> = Vec::new();
    for u in 0..cdbg_k2.num_unitigs as u32 {
        let seq = cdbg_k2.unitig_seq(u);
        if seq.len() < k1 {
            continue;
        }
        let mut l_hits = 0usize;
        let mut r_hits = 0usize;
        for hit in KmerIterU128::new(seq, k1) {
            if left_k1_set.contains(&hit.canonical) {
                l_hits += 1;
            }
            if right_k1_set.contains(&hit.canonical) {
                r_hits += 1;
            }
        }
        if l_hits > 0 {
            left_hits.push((u, l_hits));
        }
        if r_hits > 0 {
            right_hits.push((u, r_hits));
        }
    }

    let max_l = left_hits.iter().map(|x| x.1).max().unwrap_or(0);
    let max_r = right_hits.iter().map(|x| x.1).max().unwrap_or(0);
    let left_u2s: Vec<u32> = left_hits
        .into_iter()
        .filter(|&(_, c)| c == max_l)
        .map(|(u, _)| u)
        .collect();
    let right_u2s: Vec<u32> = right_hits
        .into_iter()
        .filter(|&(_, c)| c == max_r)
        .map(|(u, _)| u)
        .collect();

    let mut anchor_set_k2: HashSet<u32> = HashSet::new();
    anchor_set_k2.extend(left_u2s.iter().copied());
    anchor_set_k2.extend(right_u2s.iter().copied());
    let right_set_k2: HashSet<u32> = right_u2s.iter().copied().collect();

    let mut resolved = Vec::new();
    for &lu in &left_u2s {
        for start_o in [Orientation::Plus, Orientation::Minus] {
            let res = search_paths_from_anchor(
                &cdbg_k2,
                lu,
                start_o,
                &anchor_set_k2,
                quarantine,
                cfg,
            );
            for p in res.paths {
                if right_set_k2.contains(&p.right_anchor) {
                    resolved.push(p);
                }
            }
        }
    }

    Ok(resolved)
}

/// Normalize `is_inverted` relative to the locus's reference/majority anchor-pair orientation
/// (independent of arbitrary lexicographic canonical strand choices in `BidirectedCdbg`).
fn normalize_locus_inversion_flags(paths: &mut [AnchoredPath]) {
    if paths.is_empty() {
        return;
    }
    // Reference orientation: prefer path supporting physical color 0, else highest color count,
    // deterministically breaking ties by shortest/lexicographic sequence.
    let ref_idx = paths
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| {
            let a_c0 = a.color_intersection.contains(0);
            let b_c0 = b.color_intersection.contains(0);
            a_c0.cmp(&b_c0)
                .then_with(|| {
                    a.color_intersection
                        .to_color_ids()
                        .len()
                        .cmp(&b.color_intersection.to_color_ids().len())
                })
                .then_with(|| b.sequence.len().cmp(&a.sequence.len()))
        })
        .map(|(i, _)| i)
        .unwrap_or(0);

    let ref_same_sign = paths[ref_idx].left_orient == paths[ref_idx].right_orient;
    for p in paths.iter_mut() {
        let same_sign = p.left_orient == p.right_orient;
        p.is_inverted = same_sign != ref_same_sign;
    }
}

/// Discover anchored loci, perform lazy $k$-escalation ($k_1 \to k_2$) only on tangled
/// non-knot neighborhoods, and reconcile bubble alleles and structural junction markers across $k$.
pub fn discover_loci_with_lazy_escalation(
    cdbg_k1: &BidirectedCdbg,
    quarantine: &KnotQuarantine,
    cfg: &AnchorConfig,
    escalation_sequences: Option<&[(u32, Vec<Vec<u8>>)]>,
) -> Result<Vec<DiscoveredLocus>> {
    let anchors = extract_unique_anchors(cdbg_k1, quarantine, cfg);
    let anchor_by_u: HashMap<u32, &FlankingAnchor> =
        anchors.iter().map(|a| (a.unitig_id, a)).collect();
    let anchor_set: HashSet<u32> = anchor_by_u.keys().copied().collect();

    // Group paths by canonical unordered anchor pair (min_u, max_u)
    #[derive(Default)]
    struct PairBucket {
        paths_k1: Vec<AnchoredPath>,
        tangled: bool,
    }
    let mut buckets: BTreeMap<(u32, u32), PairBucket> = BTreeMap::new();

    for anchor in &anchors {
        for start_o in [Orientation::Plus, Orientation::Minus] {
            let res = search_paths_from_anchor(
                cdbg_k1,
                anchor.unitig_id,
                start_o,
                &anchor_set,
                quarantine,
                cfg,
            );
            for p in res.paths {
                let key = if p.left_anchor < p.right_anchor {
                    (p.left_anchor, p.right_anchor)
                } else {
                    (p.right_anchor, p.left_anchor)
                };
                let b = buckets.entry(key).or_default();
                // Keep canonical direction (left < right) to avoid mirror duplicates
                if p.left_anchor < p.right_anchor {
                    b.paths_k1.push(p);
                }
                if res.tangled {
                    b.tangled = true;
                }
            }
            if res.tangled {
                // Mark any adjacent anchor pairs touched by this anchor as potentially tangled
                for b in buckets.values_mut() {
                    if b.paths_k1.iter().any(|p| {
                        p.left_anchor == anchor.unitig_id || p.right_anchor == anchor.unitig_id
                    }) {
                        b.tangled = true;
                    }
                }
            }
        }
    }

    // If a bucket was tangled at k1 or had no clean resolution yet, trigger local k2 escalation
    // ONLY on that locus neighborhood.
    let mut loci = Vec::new();

    for ((lu, ru), bucket) in buckets {
        let left_anc = anchor_by_u[&lu];
        let right_anc = anchor_by_u[&ru];

        // Deduplicate k1 paths by sequence + orientation
        let mut paths_k1 = Vec::new();
        let mut seen_k1: HashSet<(bool, Vec<u8>)> = HashSet::new();
        for p in bucket.paths_k1 {
            if seen_k1.insert((p.is_inverted, p.sequence.clone())) {
                paths_k1.push(p);
            }
        }

        // Also detect tangle if standard paths exceed max_clean_paths or if a short internal
        // repeat unitig was traversed across incompatible colors/orientations
        let needs_escalation = bucket.tangled
            || paths_k1.len() > cfg.max_clean_paths
            || paths_k1
                .iter()
                .any(|p| p.unitigs.len() >= 4 && p.color_intersection.to_color_ids().is_empty());

        let mut paths_k2 = Vec::new();
        let mut was_escalated = false;

        if needs_escalation {
            if let (Some(k2), Some(seqs)) = (cfg.k2_escalation, escalation_sequences) {
                if k2 > cdbg_k1.k {
                    if let Ok(esc) = escalate_local_tangle_k2(
                        cdbg_k1.k,
                        k2,
                        left_anc,
                        right_anc,
                        seqs,
                        &cdbg_k1.color_names,
                        quarantine,
                        cfg,
                    ) {
                        let mut seen_k2: HashSet<(bool, Vec<u8>)> = HashSet::new();
                        for p in esc {
                            if seen_k2.insert((p.is_inverted, p.sequence.clone())) {
                                paths_k2.push(p);
                            }
                        }
                        if !paths_k2.is_empty() {
                            was_escalated = true;
                        }
                    }
                }
            }
        }

        let mut uid_mat = Vec::new();
        uid_mat.extend_from_slice(left_anc.anchor_id.as_bytes());
        uid_mat.extend_from_slice(b"::");
        uid_mat.extend_from_slice(right_anc.anchor_id.as_bytes());
        let stable_uid = StableUid::from_content("loc", &uid_mat);

        normalize_locus_inversion_flags(&mut paths_k1);
        let mut cand_records = Vec::new();
        for (m, a) in extract_bubble_alleles_from_paths(&paths_k1, &stable_uid, cdbg_k1.k) {
            cand_records.push((cdbg_k1.k, m, a));
        }
        if was_escalated {
            let k2 = cfg.k2_escalation.unwrap();
            normalize_locus_inversion_flags(&mut paths_k2);
            for (m, a) in extract_bubble_alleles_from_paths(&paths_k2, &stable_uid, k2) {
                cand_records.push((k2, m, a));
            }
        }

        let reconciled = reconcile_markers_across_k(&cand_records, cdbg_k1.k.min(19));
        let mut markers = Vec::with_capacity(reconciled.len());
        let mut alleles = Vec::new();
        for (m, mut als) in reconciled {
            markers.push(m);
            alleles.append(&mut als);
        }

        let final_paths = if was_escalated { paths_k2 } else { paths_k1 };
        let resolved_at_k = if was_escalated {
            cfg.k2_escalation.unwrap()
        } else {
            cdbg_k1.k
        };

        loci.push(DiscoveredLocus {
            stable_uid,
            left_anchor_uid: left_anc.anchor_id.clone(),
            right_anchor_uid: right_anc.anchor_id.clone(),
            resolved_at_k,
            was_escalated,
            paths: final_paths,
            markers,
            alleles,
        });
    }

    Ok(loci)
}

/// Optional organellar or contaminant sidecar sequence for MPHF catalog compilation.
#[derive(Debug, Clone)]
pub struct SidecarSequence {
    pub compartment: OrganellarCompartment,
    pub haplotype_name: String,
    pub allele_idx: u8,
    pub sequence: Vec<u8>,
}

/// Compile selected catalog signatures + core anchors + optional junction k-mers +
/// optional organellar/contaminant sidecars into `arrg_kmer::FrozenCatalogDict`.
pub fn compile_catalog_mphf(
    kmer_len: u8,
    signatures: &[SignatureRecord],
    core_anchors: &[FlankingAnchor],
    junction_marker_ids: &HashSet<MarkerId>,
    marker_to_locus_id: &HashMap<MarkerId, u32>,
    sidecars: &[SidecarSequence],
    shared_policy: SharedKmerPolicy,
) -> Result<(FrozenCatalogDict, Option<OrganellarRegistry>)> {
    let k = kmer_len as usize;
    if !(1..=63).contains(&k) {
        bail!("compile_catalog_mphf requires 1 <= k <= 63, got {}", k);
    }

    if k <= 31 {
        let mut entries_map: HashMap<u64, SlotPayload> = HashMap::new();

        // 1. Core anchors
        for (anc_idx, anc) in core_anchors.iter().enumerate() {
            let loc_id = anc_idx as u32;
            for hit in KmerIterU64::new(&anc.sequence, k) {
                entries_map
                    .entry(hit.canonical)
                    .and_modify(|p| p.flags |= IS_CORE_ANCHOR)
                    .or_insert_with(|| SlotPayload::new(loc_id, 0, 0, IS_CORE_ANCHOR));
            }
        }

        // 2. Selected catalog signatures
        for sig in signatures {
            if sig.kmer_len != kmer_len {
                continue;
            }
            if let Some(fwd) = encode_kmer_u64(sig.kmer_seq.as_bytes()) {
                let canon = canonical_u64(fwd, k);
                let locus_id = marker_to_locus_id
                    .get(&sig.marker_id)
                    .copied()
                    .unwrap_or(0);
                let mut flags = 0u8;
                if sig.is_core_anchor {
                    flags |= IS_CORE_ANCHOR;
                }
                if junction_marker_ids.contains(&sig.marker_id) {
                    flags |= IS_JUNCTION;
                }
                let allele_u8 = sig.allele_idx.min(u8::MAX as u16) as u8;
                entries_map
                    .entry(canon)
                    .and_modify(|p| p.flags |= flags)
                    .or_insert_with(|| {
                        SlotPayload::new(locus_id, allele_u8, sig.block_index, flags)
                    });
            }
        }

        let nuclear_entries: Vec<(u64, SlotPayload)> = entries_map.into_iter().collect();

        if sidecars.is_empty() {
            let dict = FrozenCatalogDict::build(kmer_len, &nuclear_entries)?;
            Ok((dict, None))
        } else {
            let max_nuc_locus = nuclear_entries
                .iter()
                .map(|(_, p)| p.locus_id)
                .max()
                .unwrap_or(0);
            let mut org_builder = OrganellarCatalogBuilder::new(kmer_len, max_nuc_locus + 1000);
            for sc in sidecars {
                org_builder.add_sequence(
                    sc.compartment,
                    &sc.haplotype_name,
                    sc.allele_idx,
                    &sc.sequence,
                );
            }
            let (dict, reg) = org_builder.merge_into_catalog(&nuclear_entries, shared_policy)?;
            Ok((dict, Some(reg)))
        }
    } else {
        if !sidecars.is_empty() {
            bail!("organellar sidecars via OrganellarCatalogBuilder require k <= 31");
        }
        let mut entries_map: HashMap<u128, SlotPayload> = HashMap::new();
        for (anc_idx, anc) in core_anchors.iter().enumerate() {
            let loc_id = anc_idx as u32;
            for hit in KmerIterU128::new(&anc.sequence, k) {
                entries_map
                    .entry(hit.canonical)
                    .and_modify(|p| p.flags |= IS_CORE_ANCHOR)
                    .or_insert_with(|| SlotPayload::new(loc_id, 0, 0, IS_CORE_ANCHOR));
            }
        }
        for sig in signatures {
            if sig.kmer_len != kmer_len {
                continue;
            }
            if let Some(fwd) = encode_kmer_u128(sig.kmer_seq.as_bytes()) {
                let canon = canonical_u128(fwd, k);
                let locus_id = marker_to_locus_id
                    .get(&sig.marker_id)
                    .copied()
                    .unwrap_or(0);
                let mut flags = 0u8;
                if sig.is_core_anchor {
                    flags |= IS_CORE_ANCHOR;
                }
                if junction_marker_ids.contains(&sig.marker_id) {
                    flags |= IS_JUNCTION;
                }
                let allele_u8 = sig.allele_idx.min(u8::MAX as u16) as u8;
                entries_map
                    .entry(canon)
                    .and_modify(|p| p.flags |= flags)
                    .or_insert_with(|| {
                        SlotPayload::new(locus_id, allele_u8, sig.block_index, flags)
                    });
            }
        }
        let entries: Vec<(u128, SlotPayload)> = entries_map.into_iter().collect();
        let dict = FrozenCatalogDict::build_u128(kmer_len, &entries)?;
        Ok((dict, None))
    }
}

/// Helper to materialize `k`-mer candidate strings from an `AlleleRecord` for downstream CELF selection.
pub fn extract_allele_kmers(allele: &AlleleRecord, flank_left: &[u8], flank_right: &[u8], k: usize) -> Vec<String> {
    let mut full = Vec::with_capacity(flank_left.len() + allele.sequence.len() + flank_right.len());
    full.extend_from_slice(flank_left);
    full.extend_from_slice(allele.sequence.as_bytes());
    full.extend_from_slice(flank_right);
    if full.len() < k {
        return Vec::new();
    }
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for hit in KmerIterU128::new(&full, k) {
        if seen.insert(hit.canonical) {
            let s = String::from_utf8_lossy(&decode_kmer_u128(hit.canonical, k)).into_owned();
            out.push(s);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::LibraryId;
    use arrg_kmer::CatalogStreamScanner;
    use arrg_kmer::StreamConfig;

    struct TestRng(u64);

    impl TestRng {
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
    }

    fn random_dna(rng: &mut TestRng, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| BASES[(rng.next_u64() & 3) as usize]).collect()
    }

    #[test]
    fn test_knot_quarantine_skips_repeat_anchors_and_paths() {
        let mut rng = TestRng(77);
        let k = 15;
        let left = random_dna(&mut rng, 40);
        let right = random_dna(&mut rng, 40);
        let knot_seq = b"AAACCCTAAACCCTAAACCCTAAACCCTAAACCCT".to_vec();

        let mut hap1 = left.clone();
        hap1.extend_from_slice(&knot_seq);
        hap1.extend_from_slice(&right);

        let mut hap2 = left.clone();
        hap2.extend_from_slice(b"ACGTTGCA");
        hap2.extend_from_slice(&right);

        let cdbg = build_cdbg_in_memory(
            k,
            &[(0, vec![hap1]), (1, vec![hap2])],
            vec!["h1".into(), "h2".into()],
        )
        .unwrap();

        let quarantine = KnotQuarantine::from_sequences(k, [knot_seq.as_slice()]);
        let cfg = AnchorConfig {
            min_unitig_len: k,
            k2_escalation: None,
            ..Default::default()
        };
        let anchors = extract_unique_anchors(&cdbg, &quarantine, &cfg);
        for anc in &anchors {
            assert!(!quarantine.sequence_hits_quarantine(&anc.sequence, k));
        }

        let loci = discover_loci_with_lazy_escalation(&cdbg, &quarantine, &cfg, None).unwrap();
        // Path through knot_seq must never be traversed
        for loc in &loci {
            for p in &loc.paths {
                assert!(!quarantine.sequence_hits_quarantine(&p.sequence, k));
            }
        }
    }

    #[test]
    fn test_lazy_k_escalation_resolves_short_repeat_tangle_and_inversion() {
        let mut rng = TestRng(2026);
        let k1 = 15usize;
        let k2 = 31usize;

        let anchor_l = random_dna(&mut rng, 60);
        let anchor_r = random_dna(&mut rng, 60);
        // Short repeat R of length 22 (> k1=15, < k2=31), placed as inverted repeat flanking bubble
        let repeat_r = random_dna(&mut rng, 22);
        let repeat_r_rc = revcomp_seq(&repeat_r);
        let core_std = random_dna(&mut rng, 32);
        let mut core_std_alt = core_std.clone();
        core_std_alt[16] = if core_std[16] == b'A' { b'G' } else { b'A' };

        // Standard haplotype 1: L + R + core_std + R_rc + R_anchor
        let mut hap_std1 = anchor_l.clone();
        hap_std1.extend_from_slice(&repeat_r);
        hap_std1.extend_from_slice(&core_std);
        hap_std1.extend_from_slice(&repeat_r_rc);
        hap_std1.extend_from_slice(&anchor_r);

        // Standard haplotype 2 (SNP in core_std_alt)
        let mut hap_std2 = anchor_l.clone();
        hap_std2.extend_from_slice(&repeat_r);
        hap_std2.extend_from_slice(&core_std_alt);
        hap_std2.extend_from_slice(&repeat_r_rc);
        hap_std2.extend_from_slice(&anchor_r);

        // Inverted haplotype 3: L + R + revcomp(core_std) + R_rc + revcomp(anchor_r)
        let mut hap_inv = anchor_l.clone();
        hap_inv.extend_from_slice(&repeat_r);
        hap_inv.extend_from_slice(&revcomp_seq(&core_std));
        hap_inv.extend_from_slice(&repeat_r_rc);
        hap_inv.extend_from_slice(&revcomp_seq(&anchor_r));

        let colored = vec![
            (0, vec![hap_std1]),
            (1, vec![hap_std2]),
            (2, vec![hap_inv]),
        ];
        let cdbg_k1 =
            build_cdbg_in_memory(k1, &colored, vec!["h0".into(), "h1".into(), "h2".into()])
                .unwrap();

        let cfg = AnchorConfig {
            min_unitig_len: 45,
            max_locus_span_bp: 500,
            max_clean_paths: 2,
            k2_escalation: Some(k2),
            ..Default::default()
        };

        let loci =
            discover_loci_with_lazy_escalation(&cdbg_k1, &KnotQuarantine::new(), &cfg, Some(&colored))
                .unwrap();
        assert!(!loci.is_empty(), "should discover anchored locus");
        let loc = &loci[0];
        assert!(loc.was_escalated, "repeat_r (22bp > k1=15) should trigger lazy k2={} escalation", k2);
        assert_eq!(loc.resolved_at_k, k2);

        let has_std = loc.paths.iter().any(|p| !p.is_inverted);
        let has_inv = loc.paths.iter().any(|p| p.is_inverted);
        assert!(has_std, "expected standard anchored path");
        assert!(has_inv, "expected inverted anchored path");

        assert!(
            loc.markers.iter().any(|m| !m.is_structural_junction),
            "expected SNP bubble marker"
        );
        assert!(
            loc.markers.iter().any(|m| m.is_structural_junction),
            "expected structural junction marker for inversion"
        );
    }

    #[test]
    fn test_compile_catalog_mphf_with_anchors_and_organellar_sidecar() {
        let mut rng = TestRng(99);
        let k = 19u8;
        let anc_seq = random_dna(&mut rng, 40);
        let sig_seq = String::from_utf8(random_dna(&mut rng, k as usize)).unwrap();
        let plastid_seq = random_dna(&mut rng, 80);

        let anchor = FlankingAnchor {
            anchor_id: "anc_1".into(),
            unitig_id: 0,
            orientation: Orientation::Plus,
            sequence: anc_seq.clone(),
            core_kmers_u64: vec![],
            core_kmers_u128: vec![],
            repeat_risk: 0.0,
            uniqueness: 1.0,
            color_set_id: 0,
        };
        let m_id = MarkerId::new("m1");
        let sig = SignatureRecord {
            signature_id: "sig1".into(),
            marker_id: m_id.clone(),
            allele_idx: 1,
            kmer_len: k,
            kmer_seq: sig_seq.clone(),
            block_index: 2,
            info_score: 0.9,
            is_core_anchor: false,
        };
        let mut m2l = HashMap::new();
        m2l.insert(m_id.clone(), 42u32);

        let sidecars = vec![SidecarSequence {
            compartment: OrganellarCompartment::Plastid,
            haplotype_name: "cp1".into(),
            allele_idx: 0,
            sequence: plastid_seq.clone(),
        }];

        let (dict, reg) = compile_catalog_mphf(
            k,
            &[sig],
            &[anchor],
            &HashSet::new(),
            &m2l,
            &sidecars,
            SharedKmerPolicy::TagShared,
        )
        .unwrap();

        assert!(reg.is_some());
        let fwd_sig = encode_kmer_u64(sig_seq.as_bytes()).unwrap();
        let hit = dict.query(canonical_u64(fwd_sig, k as usize)).unwrap();
        assert_eq!(hit.locus_id, 42);
        assert_eq!(hit.allele_idx, 1);
        assert_eq!(hit.block_idx, 2);

        let mut scanner = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        scanner.scan_sequences(&[anc_seq, plastid_seq]);
        let summary = scanner.finish(LibraryId::new("lib1"), reg.as_ref());
        assert_eq!(summary.scrubbed_reads, 1);
        assert_eq!(summary.nuclear_reads, 1);
    }

    #[test]
    fn test_selective_escalation_and_cross_k_reconciliation() {
        let mut rng = TestRng(555);
        let k1 = 15usize;
        let k2 = 31usize;

        // Clean untangled locus: L_clean + bubble(SNP) + R_clean (no repeat!)
        let anc_l = random_dna(&mut rng, 50);
        let anc_r = random_dna(&mut rng, 50);
        let mid_a = b"ACGTACGTAC".to_vec();
        let mut mid_b = mid_a.clone();
        mid_b[5] = b'T'; // C <-> T transition -> damage_confounded!

        let mut h0 = anc_l.clone();
        h0.extend_from_slice(&mid_a);
        h0.extend_from_slice(&anc_r);

        let mut h1 = anc_l.clone();
        h1.extend_from_slice(&mid_b);
        h1.extend_from_slice(&anc_r);

        let colored = vec![(0, vec![h0]), (1, vec![h1])];
        let cdbg = build_cdbg_in_memory(k1, &colored, vec!["h0".into(), "h1".into()]).unwrap();
        let cfg = AnchorConfig {
            min_unitig_len: 35,
            k2_escalation: Some(k2),
            ..Default::default()
        };
        let loci = discover_loci_with_lazy_escalation(&cdbg, &KnotQuarantine::new(), &cfg, Some(&colored)).unwrap();
        assert_eq!(loci.len(), 1);
        assert!(!loci[0].was_escalated, "clean SNP locus should NOT trigger lazy k2 escalation");
        assert_eq!(loci[0].resolved_at_k, k1);
        assert_eq!(loci[0].markers.len(), 1);
        assert!(loci[0].markers[0].damage_confounded);

        // Cross-k reconciliation deduplicates identical alleles and prefers higher k
        let m_k1 = loci[0].markers[0].clone();
        let a_k1 = loci[0].alleles.clone();
        let mut m_k2 = m_k1.clone();
        m_k2.polarization_source = PolarizationSource::OutgroupMultiCtmcEbSfs;
        let reconciled = reconcile_markers_across_k(
            &[(k1, m_k1, a_k1.clone()), (k2, m_k2, a_k1)],
            k1,
        );
        assert_eq!(reconciled.len(), 1);
        assert_eq!(reconciled[0].0.polarization_source, PolarizationSource::OutgroupMultiCtmcEbSfs);
    }
}
