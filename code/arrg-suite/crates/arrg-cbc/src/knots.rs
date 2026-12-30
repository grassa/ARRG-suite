//! Extension 1: Snarl / ultrabubble boundary finder, 3-parameter repeat-singularity
//! detector, tangled subgraph contraction with k-mer soft-tagging, and 2-stage
//! `--repeat-fasta` classifier producing [`KnotRecord`]s.

use anyhow::{Context, Result};
use arrg_core::{KnotClass, KnotId, KnotRecord, StableUid};
use arrg_kmer::{
    detect_monomer_periodicity, encode_kmer_u128, revcomp_seq, revcomp_u128,
    sketch_repeats_spaced17, BidirectedCdbg, BidirectedLink, KmerIterU128, Orientation,
    RepeatSketch, TandemPeriodicityReport,
};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// A Tier 1 phased haploid assembly walk traced onto `BidirectedCdbg` unitigs.
#[derive(Debug, Clone)]
pub struct HaploidUnitigWalk {
    pub haplotype_id: String,
    pub chrom_label: String,
    pub steps: Vec<(u32, Orientation)>,
}

/// Entry from a `--repeat-fasta` repeat library.
#[derive(Debug, Clone)]
pub struct RepeatLibraryEntry {
    pub name: String,
    pub hint_class: Option<KnotClass>,
    pub sequence: Vec<u8>,
}

/// Configuration for snarl detection, 3-parameter repeat singularity detection,
/// and 2-stage repeat classification.
#[derive(Debug, Clone)]
pub struct KnotDetectorConfig {
    /// Minimum haploid self-multiplicity to trigger Param (1) ($m_{\mathrm{self}}(u) > 1$).
    pub min_self_multiplicity: u32,
    /// Minimum local cyclomatic density $\nu(H) / |H|$ for Param (2).
    pub min_cyclomatic_density: f64,
    /// Minimum outgoing branching entropy (bits) for Param (2).
    pub min_branching_entropy: f64,
    /// Minimum distinct chromosome/contig labels for multi-chromosome color mixing (Param 2).
    pub min_color_mixing_chroms: usize,
    /// Copy-number jump threshold $\tau_{\mathrm{copy}}$ for Param (3): $\hat{c}(u) = d(u)/\mu_{\mathrm{hap}} > \tau_{\mathrm{copy}}$.
    pub tau_copy: f64,
    /// Maximum number of unitigs explored per snarl / tangle expansion.
    pub max_snarl_unitigs: usize,
    /// Maximum tandem monomer period tested by Stage 1 autocorrelation.
    pub max_monomer_period: usize,
    /// Minimum autocorrelation threshold for Stage 1 tandem repeat detection.
    pub min_monomer_autocorr: f64,
    /// Minimum banded Smith-Waterman alignment identity for Stage 2 repeat library match.
    pub min_stage2_identity: f64,
    /// Minimum aligned query length (bp) for Stage 2 repeat library match.
    pub min_stage2_aligned_bp: usize,
    /// Band half-width for Stage 2 banded local alignment.
    pub align_band_width: usize,
}

impl Default for KnotDetectorConfig {
    fn default() -> Self {
        Self {
            min_self_multiplicity: 2,
            min_cyclomatic_density: 0.25,
            min_branching_entropy: 0.8,
            min_color_mixing_chroms: 2,
            tau_copy: 2.2,
            max_snarl_unitigs: 256,
            max_monomer_period: 250,
            min_monomer_autocorr: 0.72,
            min_stage2_identity: 0.70,
            min_stage2_aligned_bp: 24,
            align_band_width: 16,
        }
    }
}

/// Per-unitig 3-parameter repeat-singularity diagnostics.
#[derive(Debug, Clone)]
pub struct UnitigSingularityMetrics {
    pub unitig_id: u32,
    pub max_self_multiplicity: u32,
    pub local_cyclomatic_density: f64,
    pub branching_entropy: f64,
    pub distinct_chroms: usize,
    pub normalized_depth: f64,
    pub triggered_self_mult: bool,
    pub triggered_topology: bool,
    pub triggered_depth_jump: bool,
}

impl UnitigSingularityMetrics {
    pub fn is_repeat_singularity(&self) -> bool {
        self.triggered_self_mult || self.triggered_topology || self.triggered_depth_jump
    }
}

/// A detected snarl / ultrabubble boundary in the bidirected graph.
#[derive(Debug, Clone)]
pub struct SnarlBoundary {
    pub entry_unitig: u32,
    pub entry_orient: Orientation,
    pub exit_unitig: u32,
    pub exit_orient: Orientation,
    pub internal_unitigs: Vec<u32>,
    pub is_ultrabubble: bool,
}

/// External portal connecting a non-knot unitig side to a contracted knot.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct KnotPortal {
    pub external_unitig: u32,
    pub external_orient: Orientation,
}

/// Stage 2 banded local alignment hit against `--repeat-fasta`.
#[derive(Debug, Clone)]
pub struct RepeatAlignmentHit {
    pub library_name: String,
    pub inferred_class: KnotClass,
    pub score: i32,
    pub aligned_bp: usize,
    pub identity: f64,
}

/// Complete representation of a contracted tangled subgraph $H$.
#[derive(Debug, Clone)]
pub struct ContractedKnot {
    pub knot_id: KnotId,
    pub stable_uid: StableUid,
    pub knot_class: KnotClass,
    pub entry_unitig: u32,
    pub exit_unitig: u32,
    pub entry_portals: Vec<KnotPortal>,
    pub exit_portals: Vec<KnotPortal>,
    pub internal_unitigs: Vec<u32>,
    pub cyclomatic_density: f64,
    pub max_self_multiplicity: u32,
    pub normalized_depth: f64,
    pub unitig_mass_bp: u64,
    pub deduplicated_sequences: Vec<Vec<u8>>,
    pub repeat_sketch: Option<RepeatSketch>,
    pub periodicity: Option<TandemPeriodicityReport>,
    pub library_hit: Option<RepeatAlignmentHit>,
}

/// Result of knot detection, contraction, k-mer soft-tagging, and 2-stage classification.
#[derive(Debug, Clone)]
pub struct ContractedGraphResult {
    pub unitig_metrics: Vec<UnitigSingularityMetrics>,
    pub snarls: Vec<SnarlBoundary>,
    pub contracted_knots: Vec<ContractedKnot>,
    pub knot_records: Vec<KnotRecord>,
    pub unitig_to_knot: HashMap<u32, KnotId>,
    pub soft_tagged_kmers: HashSet<u128>,
    pub kmer_to_knot: HashMap<u128, KnotId>,
    /// Contracted bidirected cDBG with tangled internal unitigs replaced by typed `KNOT` nodes.
    pub contracted_cdbg: BidirectedCdbg,
    /// Mapping from knot ID to its unitig ID inside `contracted_cdbg`.
    pub knot_unitig_in_contracted: HashMap<KnotId, u32>,
    /// Mapping from original unitig ID (non-knot) to unitig ID inside `contracted_cdbg`.
    pub orig_to_contracted_unitig: HashMap<u32, u32>,
}

/// Parse a `--repeat-fasta` file into [`RepeatLibraryEntry`] records.
pub fn parse_repeat_fasta(path: impl AsRef<Path>) -> Result<Vec<RepeatLibraryEntry>> {
    let path = path.as_ref();
    let file = File::open(path)
        .with_context(|| format!("failed to open repeat fasta {}", path.display()))?;
    parse_repeat_fasta_reader(BufReader::new(file))
}

/// Parse `--repeat-fasta` content from a buffered reader.
pub fn parse_repeat_fasta_reader<R: BufRead>(reader: R) -> Result<Vec<RepeatLibraryEntry>> {
    let mut entries = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_hint: Option<KnotClass> = None;
    let mut cur_seq = Vec::new();

    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                if !cur_seq.is_empty() {
                    entries.push(RepeatLibraryEntry {
                        name,
                        hint_class: cur_hint.take(),
                        sequence: std::mem::take(&mut cur_seq),
                    });
                }
            }
            let name = header.split_whitespace().next().unwrap_or("repeat").to_string();
            cur_hint = infer_knot_class_from_header(header);
            cur_name = Some(name);
            cur_seq.clear();
        } else if cur_name.is_some() {
            for &b in trimmed.as_bytes() {
                if b.is_ascii_alphabetic() {
                    cur_seq.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(name) = cur_name {
        if !cur_seq.is_empty() {
            entries.push(RepeatLibraryEntry {
                name,
                hint_class: cur_hint,
                sequence: cur_seq,
            });
        }
    }
    Ok(entries)
}

/// Infer [`KnotClass`] from repeat FASTA header metadata or family keywords.
pub fn infer_knot_class_from_header(header: &str) -> Option<KnotClass> {
    let lower = header.to_ascii_lowercase();
    if lower.contains("telomer") || lower.contains("ttaggg") || lower.contains("tttaggg") {
        Some(KnotClass::Telomere)
    } else if lower.contains("centromer") || lower.contains("satellite") || lower.contains("censat") || lower.contains("_sat") {
        Some(KnotClass::CentromereSat)
    } else if lower.contains("rdna") || lower.contains("rrna") || lower.contains("18s") || lower.contains("28s") || lower.contains("45s") || lower.contains("5s_r") {
        Some(KnotClass::RDna)
    } else if lower.contains("ltr") || lower.contains("gypsy") || lower.contains("copia") || lower.contains("retro") || lower.contains("ern") {
        Some(KnotClass::LtrTe)
    } else if lower.contains("dna_te") || lower.contains("dnate") || lower.contains("tir") || lower.contains("helitron") || lower.contains("hat") || lower.contains("mutator") || lower.contains("mariner") || lower.contains("transposon") {
        Some(KnotClass::DnaTe)
    } else if lower.contains("segdup") || lower.contains("seg_dup") || lower.contains("duplication") {
        Some(KnotClass::SegDup)
    } else {
        None
    }
}

/// Trace a DNA sequence (e.g. a Tier 1 haplotype contig) onto ordered `(unitig_id, Orientation)`
/// steps in `BidirectedCdbg` via exact k-mer lookup.
pub fn trace_sequence_on_cdbg(cdbg: &BidirectedCdbg, seq: &[u8]) -> Vec<(u32, Orientation)> {
    let k = cdbg.k;
    if seq.len() < k || cdbg.num_unitigs == 0 {
        return Vec::new();
    }

    // Index every canonical k-mer in the cDBG -> (unitig, offset, unitig_len, is_canonical_fwd)
    // Simpler and exact: map each forward k-mer of each unitig (and revcomp) -> (unitig_id, Orientation, pos_in_oriented_unitig)
    let mut kmer_loc: HashMap<u128, (u32, Orientation, usize)> = HashMap::new();
    for u in 0..cdbg.num_unitigs as u32 {
        let useq = cdbg.unitig_seq(u);
        if useq.len() < k {
            continue;
        }
        for hit in KmerIterU128::new(useq, k) {
            kmer_loc.insert(hit.forward, (u, Orientation::Plus, hit.pos));
            let rc_k = revcomp_u128(hit.forward, k);
            let rc_pos = useq.len() - k - hit.pos;
            kmer_loc.insert(rc_k, (u, Orientation::Minus, rc_pos));
        }
    }

    let mut steps: Vec<(u32, Orientation)> = Vec::new();
    let mut prev_pos_in_unitig: Option<usize> = None;
    for hit in KmerIterU128::new(seq, k) {
        if let Some(&(u, orient, pos_in_u)) = kmer_loc.get(&hit.forward) {
            let same_traversal = match (steps.last(), prev_pos_in_unitig) {
                (Some(&(pu, po)), Some(pp)) => pu == u && po == orient && pos_in_u == pp + 1,
                _ => false,
            };
            if !same_traversal {
                steps.push((u, orient));
            }
            prev_pos_in_unitig = Some(pos_in_u);
        } else {
            prev_pos_in_unitig = None;
        }
    }
    steps
}

/// A single oriented side in the bidirected graph: `(unitig_id, Orientation)` where
/// `Plus` = exit of `+` traversal (Tail), `Minus` = exit of `-` traversal (Head).
/// Note: in `BidirectedCdbg`, `unitig_links_oriented(u, o)` gives links leaving `u` when
/// traversing `u` in orientation `o` and entering `(v, v_o)`.
#[inline]
fn exit_side_of_entry(u: u32, entry_orient: Orientation) -> (u32, Orientation) {
    // Entering u in Plus exits at u in Plus; entering u in Minus exits at u in Minus.
    (u, entry_orient)
}

#[inline]
fn reverse_entry_from_exit(u: u32, exit_orient: Orientation) -> (u32, Orientation) {
    // To traverse backward into (u, exit_orient), enter u in exit_orient.flip().
    (u, exit_orient.flip())
}

/// Find snarl / ultrabubble boundaries in `cdbg` using bounded bidirected reachability
/// across branching sides.
pub fn find_snarls(cdbg: &BidirectedCdbg, max_snarl_unitigs: usize) -> Vec<SnarlBoundary> {
    let mut snarls = Vec::new();
    let mut seen_pairs: HashSet<(u32, Orientation, u32, Orientation)> = HashSet::new();

    for u in 0..cdbg.num_unitigs as u32 {
        for start_orient in [Orientation::Plus, Orientation::Minus] {
            let out_links: Vec<&BidirectedLink> =
                cdbg.unitig_links_oriented(u, start_orient).collect();
            if out_links.len() < 2 {
                continue;
            }
            if let Some(snarl) =
                probe_snarl_from_side(cdbg, u, start_orient, &out_links, max_snarl_unitigs)
            {
                let key = (
                    snarl.entry_unitig,
                    snarl.entry_orient,
                    snarl.exit_unitig,
                    snarl.exit_orient,
                );
                let rev_key = (
                    snarl.exit_unitig,
                    snarl.exit_orient.flip(),
                    snarl.entry_unitig,
                    snarl.entry_orient.flip(),
                );
                if !seen_pairs.contains(&key) && !seen_pairs.contains(&rev_key) {
                    seen_pairs.insert(key);
                    snarls.push(snarl);
                }
            }
        }
    }

    snarls.sort_by_key(|s| (s.entry_unitig, s.exit_unitig, s.internal_unitigs.len()));
    snarls
}

fn probe_snarl_from_side(
    cdbg: &BidirectedCdbg,
    entry_u: u32,
    entry_o: Orientation,
    out_links: &[&BidirectedLink],
    max_snarl_unitigs: usize,
) -> Option<SnarlBoundary> {
    // Explore forward from each immediate neighbor of `(entry_u, entry_o)`.
    // Track visited oriented unitigs and candidate sink unitigs where paths converge.
    let mut visited_oriented: HashSet<(u32, Orientation)> = HashSet::new();
    let mut queue: VecDeque<(u32, Orientation)> = VecDeque::new();
    let mut internal_set: BTreeSet<u32> = BTreeSet::new();
    let mut boundary_sinks: BTreeMap<(u32, Orientation), usize> = BTreeMap::new();

    for l in out_links {
        if l.to_unitig == entry_u {
            // Direct self-loop: snarl back to entry_u itself
            internal_set.insert(entry_u);
            continue;
        }
        let state = (l.to_unitig, l.to_orient);
        if visited_oriented.insert(state) {
            queue.push_back(state);
        }
    }

    let mut steps = 0usize;
    while let Some((cur_u, cur_o)) = queue.pop_front() {
        steps += 1;
        if steps > max_snarl_unitigs * 4 || internal_set.len() > max_snarl_unitigs {
            return None;
        }
        // Check if cur_u has multiple incoming links (candidate convergence sink) BEFORE checking next_links.is_empty()
        let (rev_u, rev_o) = reverse_entry_from_exit(cur_u, cur_o);
        let in_deg = cdbg.unitig_links_oriented(rev_u, rev_o).count();
        if in_deg >= 2 && cur_u != entry_u {
            *boundary_sinks.entry((cur_u, cur_o)).or_insert(0) += 1;
            // Don't expand past the first candidate sink until we test if it separates!
            continue;
        }

        let next_links: Vec<&BidirectedLink> = cdbg.unitig_links_oriented(cur_u, cur_o).collect();
        if next_links.is_empty() {
            // Dead-end tip inside the snarl: not a closed snarl boundary unless trivial
            internal_set.insert(cur_u);
            continue;
        }

        internal_set.insert(cur_u);
        for nl in next_links {
            if nl.to_unitig == entry_u {
                continue;
            }
            let st = (nl.to_unitig, nl.to_orient);
            if visited_oriented.insert(st) {
                queue.push_back(st);
            }
        }
    }

    // Find a single unique convergence sink (or test each candidate sink for separation).
    for ((cand_u, cand_o), _) in boundary_sinks {
        if let Some((verified_internal, cyclic)) =
            verify_snarl_separation(cdbg, entry_u, entry_o, cand_u, cand_o, max_snarl_unitigs)
        {
            return Some(SnarlBoundary {
                entry_unitig: entry_u,
                entry_orient: entry_o,
                exit_unitig: cand_u,
                exit_orient: cand_o,
                internal_unitigs: verified_internal,
                is_ultrabubble: !cyclic,
            });
        }
    }
    None
}

fn verify_snarl_separation(
    cdbg: &BidirectedCdbg,
    entry_u: u32,
    entry_o: Orientation,
    exit_u: u32,
    exit_o: Orientation,
    max_snarl_unitigs: usize,
) -> Option<(Vec<u32>, bool)> {
    // 1. Forward from (entry_u, entry_o) stopping at (exit_u, exit_o)
    let mut fwd_seen: HashSet<(u32, Orientation)> = HashSet::new();
    let mut internal: BTreeSet<u32> = BTreeSet::new();
    let mut q: VecDeque<(u32, Orientation)> = VecDeque::new();
    let mut reached_exit = false;
    let mut cyclic = false;

    for l in cdbg.unitig_links_oriented(entry_u, entry_o) {
        if l.to_unitig == exit_u && l.to_orient == exit_o {
            reached_exit = true;
            continue;
        }
        if l.to_unitig == entry_u {
            cyclic = true;
            continue;
        }
        let st = (l.to_unitig, l.to_orient);
        if fwd_seen.insert(st) {
            q.push_back(st);
        }
    }

    while let Some((u, o)) = q.pop_front() {
        if internal.len() > max_snarl_unitigs {
            return None;
        }
        internal.insert(u);
        // Must not leak out of the back of u except along our forward traversal
        let links: Vec<&BidirectedLink> = cdbg.unitig_links_oriented(u, o).collect();
        if links.is_empty() {
            // Tip inside snarl disqualifies strict ultrabubble/snarl separation unless filtered
            return None;
        }
        for l in links {
            if l.to_unitig == exit_u && l.to_orient == exit_o {
                reached_exit = true;
                continue;
            }
            if l.to_unitig == entry_u {
                cyclic = true;
                continue;
            }
            let st = (l.to_unitig, l.to_orient);
            if fwd_seen.insert(st) {
                q.push_back(st);
            }
        }
    }

    if !reached_exit || internal.is_empty() {
        return None;
    }

    // Check true directed cyclicity on the induced internal subgraph via 3-color DFS
    if !cyclic {
        let mut color: HashMap<(u32, Orientation), u8> = HashMap::new(); // 1=gray, 2=black
        fn dfs_cycle(
            cdbg: &BidirectedCdbg,
            st: (u32, Orientation),
            internal: &BTreeSet<u32>,
            exit_u: u32,
            exit_o: Orientation,
            color: &mut HashMap<(u32, Orientation), u8>,
        ) -> bool {
            color.insert(st, 1);
            for l in cdbg.unitig_links_oriented(st.0, st.1) {
                if l.to_unitig == exit_u && l.to_orient == exit_o {
                    continue;
                }
                if !internal.contains(&l.to_unitig) {
                    return true;
                }
                let nx = (l.to_unitig, l.to_orient);
                match color.get(&nx).copied().unwrap_or(0) {
                    1 => return true,
                    0 => {
                        if dfs_cycle(cdbg, nx, internal, exit_u, exit_o, color) {
                            return true;
                        }
                    }
                    _ => {}
                }
            }
            color.insert(st, 2);
            false
        }
        for l in cdbg.unitig_links_oriented(entry_u, entry_o) {
            if internal.contains(&l.to_unitig) {
                let st = (l.to_unitig, l.to_orient);
                if color.get(&st).copied().unwrap_or(0) == 0
                    && dfs_cycle(cdbg, st, &internal, exit_u, exit_o, &mut color)
                {
                    cyclic = true;
                    break;
                }
            }
        }
    }

    // 2. Verify no external unitig outside `{entry_u} U internal` feeds into `internal` or `exit`
    // via links that bypass `entry_u`.
    let (exit_rev_u, exit_rev_o) = reverse_entry_from_exit(exit_u, exit_o);
    let mut bwd_q: VecDeque<(u32, Orientation)> = VecDeque::new();
    let mut bwd_seen: HashSet<(u32, Orientation)> = HashSet::new();
    for l in cdbg.unitig_links_oriented(exit_rev_u, exit_rev_o) {
        let target_entry = (l.to_unitig, l.to_orient.flip());
        if target_entry == (entry_u, entry_o) {
            continue;
        }
        if !internal.contains(&l.to_unitig) {
            return None; // External path enters exit directly
        }
        if bwd_seen.insert(target_entry) {
            bwd_q.push_back(target_entry);
        }
    }
    while let Some((u, o)) = bwd_q.pop_front() {
        let (ru, ro) = reverse_entry_from_exit(u, o);
        for l in cdbg.unitig_links_oriented(ru, ro) {
            let target_entry = (l.to_unitig, l.to_orient.flip());
            if target_entry == (entry_u, entry_o) {
                continue;
            }
            if !internal.contains(&l.to_unitig) {
                return None;
            }
            if bwd_seen.insert(target_entry) {
                bwd_q.push_back(target_entry);
            }
        }
    }

    Some((internal.into_iter().collect(), cyclic))
}

/// Compute 3-parameter repeat-singularity metrics for every unitig in `cdbg`.
pub fn compute_singularity_metrics(
    cdbg: &BidirectedCdbg,
    walks: &[HaploidUnitigWalk],
    unitig_depths: Option<&[f64]>,
    mu_hap: f64,
    cfg: &KnotDetectorConfig,
) -> Vec<UnitigSingularityMetrics> {
    let n = cdbg.num_unitigs;
    let mut max_self_mult = vec![0u32; n];
    let mut chroms_per_unitig: Vec<BTreeSet<String>> = vec![BTreeSet::new(); n];

    for walk in walks {
        let mut counts: HashMap<u32, u32> = HashMap::new();
        for &(u, _) in &walk.steps {
            if (u as usize) < n {
                *counts.entry(u).or_insert(0) += 1;
                chroms_per_unitig[u as usize].insert(walk.chrom_label.clone());
            }
        }
        for (u, c) in counts {
            if c > max_self_mult[u as usize] {
                max_self_mult[u as usize] = c;
            }
        }
    }

    let safe_mu = mu_hap.max(1e-6);
    let mut out = Vec::with_capacity(n);
    for u in 0..n {
        let u32_id = u as u32;
        // 2-hop ego-neighborhood H for local cyclomatic density nu(H)/|H|
        let mut h_nodes: BTreeSet<u32> = BTreeSet::new();
        h_nodes.insert(u32_id);
        for l in cdbg.unitig_links(u32_id) {
            h_nodes.insert(l.to_unitig);
            for l2 in cdbg.unitig_links(l.to_unitig) {
                h_nodes.insert(l2.to_unitig);
            }
        }
        let mut undirected_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
        for &v in &h_nodes {
            for l in cdbg.unitig_links(v) {
                if h_nodes.contains(&l.to_unitig) {
                    let a = v.min(l.to_unitig);
                    let b = v.max(l.to_unitig);
                    undirected_edges.insert((a, b));
                }
            }
        }
        let v_cnt = h_nodes.len().max(1);
        let e_cnt = undirected_edges.len();
        // Count connected components c(H) (= 1 since 2-hop ego graph from u)
        let nu = e_cnt.saturating_sub(v_cnt) + 1;
        let cyc_density = nu as f64 / v_cnt as f64;

        // Branching entropy across outgoing sides of u
        let plus_deg = cdbg.unitig_links_oriented(u32_id, Orientation::Plus).count();
        let minus_deg = cdbg.unitig_links_oriented(u32_id, Orientation::Minus).count();
        let max_deg = plus_deg.max(minus_deg);
        let branch_entropy = if max_deg <= 1 {
            0.0
        } else {
            // Weighted by color overlap if available, else uniform log2(deg)
            let total_colors: usize = cdbg
                .unitig_links_oriented(u32_id, if plus_deg >= minus_deg { Orientation::Plus } else { Orientation::Minus })
                .map(|l| cdbg.unitig_colors(l.to_unitig).len().max(1))
                .sum();
            let orient = if plus_deg >= minus_deg {
                Orientation::Plus
            } else {
                Orientation::Minus
            };
            let mut h = 0.0;
            for l in cdbg.unitig_links_oriented(u32_id, orient) {
                let p = cdbg.unitig_colors(l.to_unitig).len().max(1) as f64
                    / total_colors.max(1) as f64;
                if p > 0.0 {
                    h -= p * p.log2();
                }
            }
            h
        };

        let distinct_chroms = chroms_per_unitig[u].len();
        let norm_depth = unitig_depths
            .and_then(|d| d.get(u))
            .map(|&d| d / safe_mu)
            .unwrap_or_else(|| {
                // Fallback proxy from haploid multiplicity if no WGS depth array passed
                if max_self_mult[u] > 0 {
                    max_self_mult[u] as f64
                } else {
                    1.0
                }
            });

        let triggered_self_mult = max_self_mult[u] >= cfg.min_self_multiplicity;
        // Topology trigger requires BOTH elevated cyclomatic density AND (high branching entropy OR multi-chrom mixing)
        // AND must exceed simple 2-way bubble baseline (cyc_density >= threshold and (deg>=3 or self-loop or multi-chrom)).
        let has_self_loop = cdbg
            .unitig_links(u32_id)
            .iter()
            .any(|l| l.to_unitig == u32_id);
        let triggered_topology = cyc_density >= cfg.min_cyclomatic_density
            && (has_self_loop
                || (branch_entropy >= cfg.min_branching_entropy
                    && (max_deg >= 3 || distinct_chroms >= cfg.min_color_mixing_chroms)));
        let triggered_depth_jump = unitig_depths.is_some() && norm_depth > cfg.tau_copy;

        out.push(UnitigSingularityMetrics {
            unitig_id: u32_id,
            max_self_multiplicity: max_self_mult[u],
            local_cyclomatic_density: cyc_density,
            branching_entropy: branch_entropy,
            distinct_chroms,
            normalized_depth: norm_depth,
            triggered_self_mult,
            triggered_topology,
            triggered_depth_jump,
        });
    }
    out
}

/// Banded Smith-Waterman local alignment score `(score, aligned_query_bp, identity)`
/// between `query` and `target`.
pub fn banded_local_align(
    query: &[u8],
    target: &[u8],
    band_half_width: usize,
) -> (i32, usize, f64) {
    if query.is_empty() || target.is_empty() {
        return (0, 0, 0.0);
    }
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -3;
    const GAP: i32 = -4;

    let m = query.len();
    let n = target.len();

    // Find best seed anchor offset `(i0 - j0)` using 7-mer exact hits if sequences are long,
    // or center diagonal 0 when lengths are comparable.
    let mut diag_votes: HashMap<isize, usize> = HashMap::new();
    let seed_k = 7usize.min(m).min(n);
    if seed_k >= 5 {
        let mut t_index: HashMap<&[u8], Vec<usize>> = HashMap::new();
        for j in 0..=n - seed_k {
            t_index.entry(&target[j..j + seed_k]).or_default().push(j);
        }
        for i in 0..=m - seed_k {
            if let Some(js) = t_index.get(&query[i..i + seed_k]) {
                for &j in js.iter().take(4) {
                    let d = i as isize - j as isize;
                    *diag_votes.entry(d).or_insert(0) += 1;
                }
            }
        }
    }
    let best_diag = diag_votes
        .into_iter()
        .max_by_key(|&(_, c)| c)
        .map(|(d, _)| d)
        .unwrap_or(0);

    // Banded Smith-Waterman around `j - i ≈ -best_diag` (i.e. `j_center = i - best_diag`).
    let mut prev = vec![(0i32, 0u32, 0u32); n + 1]; // (score, matches, alen)
    let mut curr = vec![(0i32, 0u32, 0u32); n + 1];

    let mut best_score = 0i32;
    let mut best_matches = 0u32;
    let mut best_alen = 0u32;

    for i in 1..=m {
        let j_center = (i as isize - best_diag).clamp(1, n as isize) as usize;
        let j_lo = j_center.saturating_sub(band_half_width).max(1);
        let j_hi = (j_center + band_half_width).min(n);

        for c in curr.iter_mut().take(j_hi + 1).skip(j_lo.saturating_sub(1)) {
            *c = (0, 0, 0);
        }
        for j in j_lo..=j_hi {
            let is_match = query[i - 1].eq_ignore_ascii_case(&target[j - 1]);
            let diag = prev[j - 1];
            let s_diag = diag.0 + if is_match { MATCH } else { MISMATCH };
            let s_up = prev[j].0 + GAP;
            let s_left = curr[j - 1].0 + GAP;

            let best = if s_diag >= s_up && s_diag >= s_left && s_diag > 0 {
                (
                    s_diag,
                    diag.1 + if is_match { 1 } else { 0 },
                    diag.2 + 1,
                )
            } else if s_up >= s_left && s_up > 0 {
                (s_up, prev[j].1, prev[j].2 + 1)
            } else if s_left > 0 {
                (s_left, curr[j - 1].1, curr[j - 1].2 + 1)
            } else {
                (0, 0, 0)
            };
            curr[j] = best;
            if best.0 > best_score {
                best_score = best.0;
                best_matches = best.1;
                best_alen = best.2;
            }
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let identity = if best_alen > 0 {
        best_matches as f64 / best_alen as f64
    } else {
        0.0
    };
    (best_score, best_alen as usize, identity)
}

/// 2-stage `--repeat-fasta` classifier on deduplicated knot unitig sequences.
pub fn classify_knot_sequences(
    dedup_seqs: &[Vec<u8>],
    repeat_library: &[RepeatLibraryEntry],
    cfg: &KnotDetectorConfig,
) -> (
    KnotClass,
    Option<RepeatSketch>,
    Option<TandemPeriodicityReport>,
    Option<RepeatAlignmentHit>,
) {
    if dedup_seqs.is_empty() {
        return (KnotClass::Unclassified, None, None, None);
    }

    // Build concatenated / representative sequence for sketching & periodicity
    let mut best_sketch: Option<RepeatSketch> = None;
    let mut best_periodicity: Option<TandemPeriodicityReport> = None;
    for seq in dedup_seqs {
        let sk = sketch_repeats_spaced17(seq);
        if best_sketch
            .as_ref()
            .map_or(true, |b| sk.repeat_fraction > b.repeat_fraction)
        {
            best_sketch = Some(sk);
        }
        if let Some(per) =
            detect_monomer_periodicity(seq, cfg.max_monomer_period, cfg.min_monomer_autocorr)
        {
            if best_periodicity
                .as_ref()
                .map_or(true, |b| per.autocorrelation > b.autocorrelation)
            {
                best_periodicity = Some(per);
            }
        }
    }

    // Stage 2: Pre-filter repeat library by spaced-17 seeds (when seq >= 17 bp) then banded SW alignment
    let mut lib_seed_index: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut lib_sketches: Vec<RepeatSketch> = Vec::with_capacity(repeat_library.len());
    for (idx, entry) in repeat_library.iter().enumerate() {
        let sk = sketch_repeats_spaced17(&entry.sequence);
        for &(seed, _) in &sk.top_seeds {
            lib_seed_index.entry(seed).or_default().push(idx);
        }
        lib_sketches.push(sk);
    }

    let mut best_hit: Option<RepeatAlignmentHit> = None;
    if !repeat_library.is_empty() {
        for seq in dedup_seqs {
            let q_sketch = sketch_repeats_spaced17(seq);
            let mut candidate_indices: BTreeSet<usize> = BTreeSet::new();
            for &(seed, _) in &q_sketch.top_seeds {
                if let Some(idxs) = lib_seed_index.get(&seed) {
                    candidate_indices.extend(idxs.iter().copied());
                }
            }
            // If sequence is short or spaced-17 seed pre-filter missed, fall back to all library entries
            // when the library is small (<= 64 entries) so short telomeric/TE unitigs still align.
            if candidate_indices.is_empty() && repeat_library.len() <= 64 {
                candidate_indices.extend(0..repeat_library.len());
            }

            let rc_seq = revcomp_seq(seq);
            for lib_idx in candidate_indices {
                let entry = &repeat_library[lib_idx];
                let (s1, al1, id1) =
                    banded_local_align(seq, &entry.sequence, cfg.align_band_width);
                let (s2, al2, id2) =
                    banded_local_align(&rc_seq, &entry.sequence, cfg.align_band_width);
                let (score, aligned_bp, identity) = if s1 >= s2 {
                    (s1, al1, id1)
                } else {
                    (s2, al2, id2)
                };
                let min_bp = cfg.min_stage2_aligned_bp.min(seq.len().min(entry.sequence.len()));
                if aligned_bp >= min_bp && identity >= cfg.min_stage2_identity {
                    let inferred = entry.hint_class.unwrap_or(KnotClass::Unclassified);
                    if best_hit.as_ref().map_or(true, |b| score > b.score) {
                        best_hit = Some(RepeatAlignmentHit {
                            library_name: entry.name.clone(),
                            inferred_class: inferred,
                            score,
                            aligned_bp,
                            identity,
                        });
                    }
                }
            }
        }
    }

    // Decision hierarchy combining Stage 1 & Stage 2
    let final_class = if let Some(ref hit) = best_hit {
        if hit.inferred_class != KnotClass::Unclassified {
            hit.inferred_class
        } else if let Some(ref per) = best_periodicity {
            per.suggested_knot_class
        } else {
            KnotClass::SegDup
        }
    } else if let Some(ref per) = best_periodicity {
        per.suggested_knot_class
    } else if best_sketch
        .as_ref()
        .is_some_and(|s| s.repeat_fraction >= 0.4 && s.max_seed_multiplicity >= 3)
    {
        KnotClass::CentromereSat
    } else {
        KnotClass::SegDup
    };

    (final_class, best_sketch, best_periodicity, best_hit)
}

/// Detect snarls and 3-parameter repeat singularities on `cdbg`, contract tangled subgraphs $H$
/// into typed `KNOT` nodes preserving entry/exit portals, soft-tag internal k-mers, and run
/// the 2-stage `--repeat-fasta` classifier.
pub fn detect_and_contract_knots(
    cdbg: &BidirectedCdbg,
    walks: &[HaploidUnitigWalk],
    unitig_depths: Option<&[f64]>,
    mu_hap: f64,
    repeat_library: &[RepeatLibraryEntry],
    cfg: &KnotDetectorConfig,
) -> ContractedGraphResult {
    let unitig_metrics = compute_singularity_metrics(cdbg, walks, unitig_depths, mu_hap, cfg);
    let snarls = find_snarls(cdbg, cfg.max_snarl_unitigs);

    // 1. Identify which unitigs are flagged as repeat singularities
    let mut flagged: HashSet<u32> = unitig_metrics
        .iter()
        .filter(|m| m.is_repeat_singularity())
        .map(|m| m.unitig_id)
        .collect();

    // Also include any cyclic/tangled snarl interiors whose cyclomatic density meets threshold
    let mut snarl_by_unitig: HashMap<u32, usize> = HashMap::new();
    for (s_idx, s) in snarls.iter().enumerate() {
        let mut cyc_edges = 0usize;
        let mut nodes: BTreeSet<u32> = s.internal_unitigs.iter().copied().collect();
        nodes.insert(s.entry_unitig);
        nodes.insert(s.exit_unitig);
        for &u in &nodes {
            for l in cdbg.unitig_links(u) {
                if nodes.contains(&l.to_unitig) && u <= l.to_unitig {
                    cyc_edges += 1;
                }
            }
        }
        let nu = cyc_edges.saturating_sub(nodes.len()) + 1;
        let density = nu as f64 / nodes.len().max(1) as f64;
        let any_flagged = s.internal_unitigs.iter().any(|u| flagged.contains(u));
        if any_flagged || (!s.is_ultrabubble && density >= cfg.min_cyclomatic_density) {
            for &u in &s.internal_unitigs {
                flagged.insert(u);
                snarl_by_unitig.insert(u, s_idx);
            }
        }
    }

    // 2. Group connected flagged unitigs into tangled subgraphs H (connected components in cDBG)
    let mut visited = HashSet::new();
    let mut components: Vec<Vec<u32>> = Vec::new();
    let mut sorted_flagged: Vec<u32> = flagged.iter().copied().collect();
    sorted_flagged.sort_unstable();

    for start in sorted_flagged {
        if !visited.insert(start) {
            continue;
        }
        let mut comp = Vec::new();
        let mut q = VecDeque::new();
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            comp.push(u);
            // Undirected adjacency over flagged unitigs
            for l in cdbg.unitig_links(u) {
                if flagged.contains(&l.to_unitig) && visited.insert(l.to_unitig) {
                    q.push_back(l.to_unitig);
                }
            }
            for v in 0..cdbg.num_unitigs as u32 {
                if flagged.contains(&v) && !visited.contains(&v) {
                    if cdbg.unitig_links(v).iter().any(|l| l.to_unitig == u) {
                        visited.insert(v);
                        q.push_back(v);
                    }
                }
            }
        }
        comp.sort_unstable();
        components.push(comp);
    }

    // 3. Contract each tangled component H into a typed KNOT node
    let mut contracted_knots = Vec::new();
    let mut knot_records = Vec::new();
    let mut unitig_to_knot: HashMap<u32, KnotId> = HashMap::new();
    let mut soft_tagged_kmers: HashSet<u128> = HashSet::new();
    let mut kmer_to_knot: HashMap<u128, KnotId> = HashMap::new();

    for (comp_idx, comp) in components.into_iter().enumerate() {
        let comp_set: HashSet<u32> = comp.iter().copied().collect();

        // Collect external entry and exit portals
        let mut entry_portals_set: BTreeSet<KnotPortal> = BTreeSet::new();
        let mut exit_portals_set: BTreeSet<KnotPortal> = BTreeSet::new();

        for &u in &comp {
            // Exits from comp -> external
            for l in cdbg.unitig_links(u) {
                if !comp_set.contains(&l.to_unitig) {
                    exit_portals_set.insert(KnotPortal {
                        external_unitig: l.to_unitig,
                        external_orient: l.to_orient,
                    });
                }
            }
            // Entries from external -> comp
            for ext_u in 0..cdbg.num_unitigs as u32 {
                if comp_set.contains(&ext_u) {
                    continue;
                }
                for l in cdbg.unitig_links(ext_u) {
                    if comp_set.contains(&l.to_unitig) {
                        entry_portals_set.insert(KnotPortal {
                            external_unitig: ext_u,
                            external_orient: l.from_orient,
                        });
                    }
                }
            }
        }

        let entry_portals: Vec<KnotPortal> = entry_portals_set.into_iter().collect();
        let exit_portals: Vec<KnotPortal> = exit_portals_set.into_iter().collect();

        let entry_unitig = entry_portals
            .first()
            .map(|p| p.external_unitig)
            .or_else(|| comp.first().copied())
            .unwrap_or(0);
        let exit_unitig = exit_portals
            .first()
            .map(|p| p.external_unitig)
            .or_else(|| comp.last().copied())
            .unwrap_or(entry_unitig);

        // Deduplicate unitig sequences across strand (min(seq, revcomp(seq)))
        let mut seen_canon_seqs: BTreeSet<Vec<u8>> = BTreeSet::new();
        let mut dedup_seqs = Vec::new();
        let mut unitig_mass_bp = 0u64;
        let mut max_mult = 0u32;
        let mut max_norm_depth = 0.0f64;
        let mut max_cyc = 0.0f64;

        for &u in &comp {
            let seq = cdbg.unitig_seq(u);
            unitig_mass_bp += seq.len() as u64;
            let rc = revcomp_seq(seq);
            let canon = if rc < seq.to_vec() { rc } else { seq.to_vec() };
            if seen_canon_seqs.insert(canon.clone()) {
                dedup_seqs.push(canon);
            }
            let m = &unitig_metrics[u as usize];
            max_mult = max_mult.max(m.max_self_multiplicity);
            max_norm_depth = max_norm_depth.max(m.normalized_depth);
            max_cyc = max_cyc.max(m.local_cyclomatic_density);
        }

        // Compute subgraph H cyclomatic density directly
        let mut h_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
        for &u in &comp {
            for l in cdbg.unitig_links(u) {
                if comp_set.contains(&l.to_unitig) {
                    h_edges.insert((u.min(l.to_unitig), u.max(l.to_unitig)));
                }
            }
        }
        let sub_nu = h_edges.len().saturating_sub(comp.len()) + 1;
        let sub_cyc_density = (sub_nu as f64 / comp.len().max(1) as f64).max(max_cyc);

        let (knot_class, repeat_sketch, periodicity, library_hit) =
            classify_knot_sequences(&dedup_seqs, repeat_library, cfg);

        // Deterministic content-derived UID & KnotId
        let mut uid_material = Vec::new();
        for s in &dedup_seqs {
            uid_material.extend_from_slice(s);
            uid_material.push(b'|');
        }
        let stable_uid = StableUid::from_content("knot", &uid_material);
        let knot_id = KnotId::new(format!("knot_{}_{}", comp_idx, stable_uid.as_str()));

        // Soft-tag all canonical internal k-mers against downstream lazy escalation
        for &u in &comp {
            unitig_to_knot.insert(u, knot_id.clone());
            for hit in KmerIterU128::new(cdbg.unitig_seq(u), cdbg.k) {
                soft_tagged_kmers.insert(hit.canonical);
                kmer_to_knot
                    .entry(hit.canonical)
                    .or_insert_with(|| knot_id.clone());
            }
        }

        let entry_u_label = format!("u{}", entry_unitig);
        let exit_u_label = format!("u{}", exit_unitig);

        knot_records.push(KnotRecord {
            knot_id: knot_id.clone(),
            stable_uid: stable_uid.clone(),
            knot_class,
            entry_unitig: entry_u_label,
            exit_unitig: exit_u_label,
            cyclomatic_density: sub_cyc_density,
            max_self_multiplicity: max_mult,
            normalized_depth: max_norm_depth,
            unitig_mass_bp,
        });

        contracted_knots.push(ContractedKnot {
            knot_id,
            stable_uid,
            knot_class,
            entry_unitig,
            exit_unitig,
            entry_portals,
            exit_portals,
            internal_unitigs: comp,
            cyclomatic_density: sub_cyc_density,
            max_self_multiplicity: max_mult,
            normalized_depth: max_norm_depth,
            unitig_mass_bp,
            deduplicated_sequences: dedup_seqs,
            repeat_sketch,
            periodicity,
            library_hit,
        });
    }

    let (contracted_cdbg, orig_to_contracted_unitig, knot_unitig_in_contracted) =
        build_contracted_cdbg(cdbg, &contracted_knots, &unitig_to_knot);

    ContractedGraphResult {
        unitig_metrics,
        snarls,
        contracted_knots,
        knot_records,
        unitig_to_knot,
        soft_tagged_kmers,
        kmer_to_knot,
        contracted_cdbg,
        knot_unitig_in_contracted,
        orig_to_contracted_unitig,
    }
}

fn build_contracted_cdbg(
    orig: &BidirectedCdbg,
    knots: &[ContractedKnot],
    unitig_to_knot: &HashMap<u32, KnotId>,
) -> (BidirectedCdbg, HashMap<u32, u32>, HashMap<KnotId, u32>) {
    let mut seq_data = Vec::new();
    let mut seq_offsets = Vec::new();
    seq_offsets.push(0);

    let mut orig_to_new: HashMap<u32, u32> = HashMap::new();
    let mut knot_to_new: HashMap<KnotId, u32> = HashMap::new();
    let mut new_color_set_ids = Vec::new();
    let mut new_digests = Vec::new();
    let mut color_sets = orig.color_sets.clone();

    let mut next_new_id = 0u32;
    for u in 0..orig.num_unitigs as u32 {
        if unitig_to_knot.contains_key(&u) {
            continue;
        }
        orig_to_new.insert(u, next_new_id);
        let s = orig.unitig_seq(u);
        seq_data.extend_from_slice(s);
        seq_offsets.push(seq_data.len() as u64);
        new_color_set_ids.push(orig.unitig_color_set_ids[u as usize]);
        new_digests.push(orig.unitig_digests[u as usize]);
        next_new_id += 1;
    }

    // Add one contracted KNOT unitig per ContractedKnot (preserving representative sequence or N-span)
    for k_node in knots {
        knot_to_new.insert(k_node.knot_id.clone(), next_new_id);
        let rep_seq = k_node
            .deduplicated_sequences
            .first()
            .cloned()
            .unwrap_or_else(|| vec![b'N'; orig.k.max(1)]);
        seq_data.extend_from_slice(&rep_seq);
        seq_offsets.push(seq_data.len() as u64);

        // Union colors across all internal unitigs of this knot
        let mut union_colors: BTreeSet<u32> = BTreeSet::new();
        for &u in &k_node.internal_unitigs {
            union_colors.extend(orig.unitig_colors(u).iter().copied());
        }
        let cols: Vec<u32> = union_colors.into_iter().collect();
        let bitset = arrg_kmer::ColorBitset::from_colors(&cols);
        let csid = color_sets.len() as u32;
        let d128 = bitset.digest_128();
        color_sets.push(arrg_kmer::ColorSetEntry {
            color_set_id: csid,
            digest_128: d128,
            bitset,
            physical_colors: cols,
        });
        new_color_set_ids.push(csid);
        new_digests.push(d128);
        next_new_id += 1;
    }

    let num_new = next_new_id as usize;
    let mut links_per_new: Vec<Vec<BidirectedLink>> = vec![Vec::new(); num_new];

    // Map original links: external->external stay, external->knot point to knot node, knot->external originate from knot node
    for u in 0..orig.num_unitigs as u32 {
        let from_new = if let Some(kid) = unitig_to_knot.get(&u) {
            knot_to_new[kid]
        } else {
            orig_to_new[&u]
        };
        let u_is_knot = unitig_to_knot.contains_key(&u);
        for l in orig.unitig_links(u) {
            let v_is_knot = unitig_to_knot.contains_key(&l.to_unitig);
            if u_is_knot && v_is_knot && unitig_to_knot[&u] == unitig_to_knot[&l.to_unitig] {
                continue; // Internal knot edge contracted away
            }
            let to_new = if let Some(kid) = unitig_to_knot.get(&l.to_unitig) {
                knot_to_new[kid]
            } else {
                orig_to_new[&l.to_unitig]
            };
            links_per_new[from_new as usize].push(BidirectedLink {
                from_orient: l.from_orient,
                to_unitig: to_new,
                to_orient: l.to_orient,
            });
        }
    }

    let mut links = Vec::new();
    let mut link_offsets = Vec::with_capacity(num_new + 1);
    link_offsets.push(0);
    for mut ul in links_per_new {
        ul.sort();
        ul.dedup();
        links.extend_from_slice(&ul);
        link_offsets.push(links.len() as u64);
    }

    let contracted = BidirectedCdbg {
        k: orig.k,
        num_unitigs: num_new,
        seq_data,
        seq_offsets,
        links,
        link_offsets,
        unitig_color_set_ids: new_color_set_ids,
        unitig_digests: new_digests,
        color_sets,
        color_names: orig.color_names.clone(),
    };

    // Keep compiler happy if unused helper fn in future edits
    let _ = exit_side_of_entry;
    let _ = encode_kmer_u128;

    (contracted, orig_to_new, knot_to_new)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_kmer::build_cdbg_in_memory;
    use std::io::Cursor;

    #[test]
    fn test_simple_snp_bubble_not_flagged_as_knot() {
        let h1 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTCGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let h2 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTTGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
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

        let cfg = KnotDetectorConfig::default();
        let res = detect_and_contract_knots(&cdbg, &walks, None, 30.0, &[], &cfg);
        assert_eq!(res.snarls.len(), 1);
        assert!(res.snarls[0].is_ultrabubble);
        assert!(res.contracted_knots.is_empty(), "simple SNP bubble must not become a knot");
        assert!(res.soft_tagged_kmers.is_empty());
    }

    #[test]
    fn test_telomere_and_ltr_knot_contraction_and_2stage_classification() {
        // Construct a genome with flanking unique anchor + tandem telomere repeat + unique anchor
        // plus a second chromosome sharing the LTR TE sequence (creating self-multiplicity + mixing + depth jump).
        let flank_l = b"GCTAGCATGCTTAGCAATGCCGTACTTGAC";
        let tel_repeat = b"TTTAGGGTTTAGGGTTTAGGGTTTAGGGTTTAGGG";
        let flank_r = b"TGGATCCGATACCAGGTCTAGATGCAACGT";
        let ltr_body = b"CCGTAAGCTTAGCTAGCGCTAGCATCGATCGATCGGCTAGCTAGC";
        let chr2_l = b"TGACTAGCATCGATCGTAGCTAGCTAG";
        let chr2_r = b"AACCTAGGCATTCAGGTCATCGTAGAT";

        let mut seq_chr1 = Vec::new();
        seq_chr1.extend_from_slice(flank_l);
        seq_chr1.extend_from_slice(tel_repeat);
        seq_chr1.extend_from_slice(flank_r);

        let mut seq_chr2a = Vec::new();
        seq_chr2a.extend_from_slice(chr2_l);
        seq_chr2a.extend_from_slice(ltr_body);
        seq_chr2a.extend_from_slice(ltr_body); // tandem duplication -> self_mult > 1
        seq_chr2a.extend_from_slice(chr2_r);

        let cdbg = build_cdbg_in_memory(
            11,
            &[(0, vec![seq_chr1.clone(), seq_chr2a.clone()])],
            vec!["ind1:H1".into()],
        )
        .unwrap();

        let walks = vec![
            HaploidUnitigWalk {
                haplotype_id: "ind1:H1".into(),
                chrom_label: "chr1".into(),
                steps: trace_sequence_on_cdbg(&cdbg, &seq_chr1),
            },
            HaploidUnitigWalk {
                haplotype_id: "ind1:H1".into(),
                chrom_label: "chr2".into(),
                steps: trace_sequence_on_cdbg(&cdbg, &seq_chr2a),
            },
        ];

        // Provide depth jump on telomere and LTR unitigs (checking both strands)
        let mut depths = vec![30.0; cdbg.num_unitigs];
        for u in 0..cdbg.num_unitigs as u32 {
            let s = String::from_utf8_lossy(cdbg.unitig_seq(u));
            if s.contains("TTTAGGG")
                || s.contains("CCCTAAA")
                || s.contains("CCGTAAGCTTAG")
                || s.contains("CTAAGCTTACGG")
            {
                depths[u as usize] = 180.0; // 6x depth jump
            }
        }

        let repeat_fa = format!(
            ">Gypsy_LTR_1 class=LTR_TE\n{}\n>Telomere_plant\n{}\n",
            String::from_utf8_lossy(ltr_body),
            String::from_utf8_lossy(tel_repeat)
        );
        let repeat_lib = parse_repeat_fasta_reader(Cursor::new(repeat_fa)).unwrap();
        assert_eq!(repeat_lib.len(), 2);

        let cfg = KnotDetectorConfig::default();
        let res = detect_and_contract_knots(&cdbg, &walks, Some(&depths), 30.0, &repeat_lib, &cfg);

        assert!(
            res.contracted_knots.len() >= 2,
            "expected >=2 contracted knots (telomere + LTR), got {}",
            res.contracted_knots.len()
        );
        assert!(!res.soft_tagged_kmers.is_empty());
        assert_eq!(res.knot_records.len(), res.contracted_knots.len());

        let classes: Vec<KnotClass> = res.knot_records.iter().map(|r| r.knot_class).collect();
        assert!(
            classes.contains(&KnotClass::Telomere),
            "expected Telomere class in {:?}",
            classes
        );
        assert!(
            classes.contains(&KnotClass::LtrTe),
            "expected LtrTe class in {:?}",
            classes
        );
        // Verify contracted cDBG has fewer unitigs than raw or replaces internal unitigs with knot nodes
        assert!(res.contracted_cdbg.num_unitigs <= cdbg.num_unitigs);
    }
}
