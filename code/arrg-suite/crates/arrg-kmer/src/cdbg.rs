//! Compact bidirected colored de Bruijn graph (`BidirectedCdbg`) with CSR storage,
//! 128-bit digests, 3-layer color ontology bitset rollups, pure-Rust in-memory compactor,
//! and `ggcat` external bridge + FASTA/GFA parsers.

use crate::kmer::{
    canonical_u128, decode_base, decode_kmer_u128, encode_kmer_u128, revcomp_seq, revcomp_u128,
    KmerIterU128,
};
use anyhow::{bail, Context, Result};
use arrg_core::{ColorOntologyRecord, IndividualId};
use serde::{Deserialize, Serialize};
use smallvec::SmallVec;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use xxhash_rust::xxh3::xxh3_128;

pub const DEFAULT_GGCAT_BIN: &str = "ggcat";

fn resolve_default_ggcat() -> PathBuf {
    let local_refs = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../arrg_refs/bin/ggcat");
    if local_refs.exists() {
        local_refs
    } else {
        PathBuf::from(DEFAULT_GGCAT_BIN)
    }
}

/// Strand orientation in a bidirected de Bruijn graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum Orientation {
    Plus,
    Minus,
}

impl Orientation {
    #[inline]
    pub fn flip(self) -> Self {
        match self {
            Self::Plus => Self::Minus,
            Self::Minus => Self::Plus,
        }
    }

    #[inline]
    pub fn to_char(self) -> char {
        match self {
            Self::Plus => '+',
            Self::Minus => '-',
        }
    }

    pub fn from_str_sign(s: &str) -> Result<Self> {
        match s.trim() {
            "+" => Ok(Self::Plus),
            "-" => Ok(Self::Minus),
            other => bail!("invalid orientation '{}'", other),
        }
    }
}

/// Oriented bidirected link from `(from_unitig, from_orient)` to `(to_unitig, to_orient)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct BidirectedLink {
    pub from_orient: Orientation,
    pub to_unitig: u32,
    pub to_orient: Orientation,
}

/// Arbitrary-width bitset over physical color IDs (`Vec<u64>` words).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub struct ColorBitset {
    pub words: Vec<u64>,
}

impl ColorBitset {
    pub fn with_num_colors(num_colors: usize) -> Self {
        let n_words = (num_colors + 63) / 64;
        Self {
            words: vec![0u64; n_words],
        }
    }

    pub fn from_colors(colors: &[u32]) -> Self {
        let max_c = colors.iter().copied().max().map_or(0, |m| m as usize + 1);
        let mut bs = Self::with_num_colors(max_c);
        for &c in colors {
            bs.set(c);
        }
        bs
    }

    #[inline]
    pub fn set(&mut self, color_id: u32) {
        let idx = color_id as usize;
        let word = idx / 64;
        if word >= self.words.len() {
            self.words.resize(word + 1, 0);
        }
        self.words[word] |= 1u64 << (idx % 64);
    }

    #[inline]
    pub fn contains(&self, color_id: u32) -> bool {
        let idx = color_id as usize;
        let word = idx / 64;
        word < self.words.len() && ((self.words[word] >> (idx % 64)) & 1) != 0
    }

    pub fn or_with(&mut self, other: &Self) {
        if other.words.len() > self.words.len() {
            self.words.resize(other.words.len(), 0);
        }
        for (a, b) in self.words.iter_mut().zip(other.words.iter()) {
            *a |= *b;
        }
    }

    #[inline]
    pub fn intersects(&self, other: &Self) -> bool {
        self.words
            .iter()
            .zip(other.words.iter())
            .any(|(&a, &b)| (a & b) != 0)
    }

    #[inline]
    pub fn is_superset_of(&self, mask: &Self) -> bool {
        for (i, &m) in mask.words.iter().enumerate() {
            let s = self.words.get(i).copied().unwrap_or(0);
            if (s & m) != m {
                return false;
            }
        }
        true
    }

    pub fn to_color_ids(&self) -> Vec<u32> {
        let mut out = Vec::new();
        for (wi, &w) in self.words.iter().enumerate() {
            let mut v = w;
            while v != 0 {
                let tz = v.trailing_zeros();
                out.push((wi * 64 + tz as usize) as u32);
                v &= v - 1;
            }
        }
        out
    }

    pub fn digest_128(&self) -> u128 {
        let colors = self.to_color_ids();
        let mut bytes = Vec::with_capacity(colors.len() * 4);
        for c in colors {
            bytes.extend_from_slice(&c.to_le_bytes());
        }
        xxh3_128(&bytes)
    }
}

/// Deduplicated color set entry referenced by `unitig_color_set_ids`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ColorSetEntry {
    pub color_set_id: u32,
    pub digest_128: u128,
    pub bitset: ColorBitset,
    pub physical_colors: Vec<u32>,
}

/// 3-layer color ontology index:
/// atomic (`ind:H1` / `ind:PS_k:A` / `ind:U`) -> `individual` -> `population` -> `taxon`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ColorOntologyIndex {
    pub records: Vec<ColorOntologyRecord>,
    by_physical_id: HashMap<u32, usize>,
    atomic_masks: HashMap<String, ColorBitset>,
    individual_masks: BTreeMap<IndividualId, ColorBitset>,
    population_masks: BTreeMap<String, ColorBitset>,
    taxon_masks: BTreeMap<String, ColorBitset>,
}

impl ColorOntologyIndex {
    pub fn build(records: Vec<ColorOntologyRecord>) -> Self {
        let mut by_physical_id = HashMap::with_capacity(records.len());
        let mut atomic_masks: HashMap<String, ColorBitset> = HashMap::new();
        let mut individual_masks: BTreeMap<IndividualId, ColorBitset> = BTreeMap::new();
        let mut population_masks: BTreeMap<String, ColorBitset> = BTreeMap::new();
        let mut taxon_masks: BTreeMap<String, ColorBitset> = BTreeMap::new();

        for (idx, rec) in records.iter().enumerate() {
            by_physical_id.insert(rec.physical_color_id, idx);
            let atomic_key = format!("{}:{}", rec.individual_id, rec.hap_or_ps_tag);
            atomic_masks
                .entry(atomic_key)
                .or_default()
                .set(rec.physical_color_id);
            individual_masks
                .entry(rec.individual_id.clone())
                .or_default()
                .set(rec.physical_color_id);
            population_masks
                .entry(rec.population.clone())
                .or_default()
                .set(rec.physical_color_id);
            taxon_masks
                .entry(rec.taxon.clone())
                .or_default()
                .set(rec.physical_color_id);
        }

        Self {
            records,
            by_physical_id,
            atomic_masks,
            individual_masks,
            population_masks,
            taxon_masks,
        }
    }

    pub fn atomic_mask(&self, atomic_label: &str) -> Option<&ColorBitset> {
        self.atomic_masks.get(atomic_label)
    }

    pub fn individual_mask(&self, ind: &IndividualId) -> Option<&ColorBitset> {
        self.individual_masks.get(ind)
    }

    pub fn population_mask(&self, pop: &str) -> Option<&ColorBitset> {
        self.population_masks.get(pop)
    }

    pub fn taxon_mask(&self, taxon: &str) -> Option<&ColorBitset> {
        self.taxon_masks.get(taxon)
    }

    pub fn record_for_color(&self, physical_color_id: u32) -> Option<&ColorOntologyRecord> {
        self.by_physical_id
            .get(&physical_color_id)
            .map(|&idx| &self.records[idx])
    }

    pub fn rollup_individuals(&self, bs: &ColorBitset) -> Vec<IndividualId> {
        self.individual_masks
            .iter()
            .filter(|(_, mask)| bs.intersects(mask))
            .map(|(id, _)| id.clone())
            .collect()
    }

    pub fn rollup_populations(&self, bs: &ColorBitset) -> Vec<String> {
        self.population_masks
            .iter()
            .filter(|(_, mask)| bs.intersects(mask))
            .map(|(pop, _)| pop.clone())
            .collect()
    }

    pub fn rollup_taxa(&self, bs: &ColorBitset) -> Vec<String> {
        self.taxon_masks
            .iter()
            .filter(|(_, mask)| bs.intersects(mask))
            .map(|(tax, _)| tax.clone())
            .collect()
    }
}

/// Compact CSR representation of a bidirected colored de Bruijn graph.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BidirectedCdbg {
    pub k: usize,
    pub num_unitigs: usize,
    pub seq_data: Vec<u8>,
    pub seq_offsets: Vec<u64>,
    pub links: Vec<BidirectedLink>,
    pub link_offsets: Vec<u64>,
    pub unitig_color_set_ids: Vec<u32>,
    pub unitig_digests: Vec<u128>,
    pub color_sets: Vec<ColorSetEntry>,
    pub color_names: Vec<String>,
}

impl BidirectedCdbg {
    pub fn unitig_seq(&self, u: u32) -> &[u8] {
        let i = u as usize;
        let s = self.seq_offsets[i] as usize;
        let e = self.seq_offsets[i + 1] as usize;
        &self.seq_data[s..e]
    }

    pub fn unitig_len(&self, u: u32) -> usize {
        let i = u as usize;
        (self.seq_offsets[i + 1] - self.seq_offsets[i]) as usize
    }

    pub fn unitig_links(&self, u: u32) -> &[BidirectedLink] {
        let i = u as usize;
        let s = self.link_offsets[i] as usize;
        let e = self.link_offsets[i + 1] as usize;
        &self.links[s..e]
    }

    pub fn unitig_links_oriented<'a>(
        &'a self,
        u: u32,
        orient: Orientation,
    ) -> impl Iterator<Item = &'a BidirectedLink> {
        self.unitig_links(u)
            .iter()
            .filter(move |l| l.from_orient == orient)
    }

    pub fn unitig_color_set(&self, u: u32) -> &ColorSetEntry {
        let cid = self.unitig_color_set_ids[u as usize] as usize;
        &self.color_sets[cid]
    }

    pub fn unitig_colors(&self, u: u32) -> &[u32] {
        &self.unitig_color_set(u).physical_colors
    }

    pub fn unitig_digest(&self, u: u32) -> u128 {
        self.unitig_digests[u as usize]
    }

    pub fn rollup_individuals(&self, u: u32, ontology: &ColorOntologyIndex) -> Vec<IndividualId> {
        ontology.rollup_individuals(&self.unitig_color_set(u).bitset)
    }

    pub fn rollup_populations(&self, u: u32, ontology: &ColorOntologyIndex) -> Vec<String> {
        ontology.rollup_populations(&self.unitig_color_set(u).bitset)
    }

    pub fn rollup_taxa(&self, u: u32, ontology: &ColorOntologyIndex) -> Vec<String> {
        ontology.rollup_taxa(&self.unitig_color_set(u).bitset)
    }

    pub fn query_unitigs_with_any(&self, mask: &ColorBitset) -> Vec<u32> {
        (0..self.num_unitigs as u32)
            .filter(|&u| self.unitig_color_set(u).bitset.intersects(mask))
            .collect()
    }

    pub fn query_unitigs_with_all(&self, mask: &ColorBitset) -> Vec<u32> {
        (0..self.num_unitigs as u32)
            .filter(|&u| self.unitig_color_set(u).bitset.is_superset_of(mask))
            .collect()
    }

    pub fn query_unitigs_by_individual(
        &self,
        ind: &IndividualId,
        ontology: &ColorOntologyIndex,
    ) -> Vec<u32> {
        ontology
            .individual_mask(ind)
            .map(|m| self.query_unitigs_with_any(m))
            .unwrap_or_default()
    }

    pub fn query_unitigs_by_population(
        &self,
        pop: &str,
        ontology: &ColorOntologyIndex,
    ) -> Vec<u32> {
        ontology
            .population_mask(pop)
            .map(|m| self.query_unitigs_with_any(m))
            .unwrap_or_default()
    }

    pub fn query_unitigs_by_taxon(
        &self,
        taxon: &str,
        ontology: &ColorOntologyIndex,
    ) -> Vec<u32> {
        ontology
            .taxon_mask(taxon)
            .map(|m| self.query_unitigs_with_any(m))
            .unwrap_or_default()
    }

    /// Extract the full set of canonical `u128` k-mers across all unitigs (for validation).
    pub fn all_canonical_kmers(&self) -> HashSet<u128> {
        let mut set = HashSet::new();
        for u in 0..self.num_unitigs as u32 {
            for hit in KmerIterU128::new(self.unitig_seq(u), self.k) {
                set.insert(hit.canonical);
            }
        }
        set
    }
}

/// Build a `BidirectedCdbg` from raw unitig descriptors `(seq, color_ids, raw_links)`.
fn assemble_csr(
    k: usize,
    unitig_seqs: Vec<Vec<u8>>,
    unitig_color_lists: Vec<Vec<u32>>,
    unitig_links_raw: Vec<Vec<BidirectedLink>>,
    color_names: Vec<String>,
) -> BidirectedCdbg {
    let num_unitigs = unitig_seqs.len();
    let mut seq_data = Vec::new();
    let mut seq_offsets = Vec::with_capacity(num_unitigs + 1);
    seq_offsets.push(0);
    for seq in &unitig_seqs {
        seq_data.extend_from_slice(seq);
        seq_offsets.push(seq_data.len() as u64);
    }

    let mut links = Vec::new();
    let mut link_offsets = Vec::with_capacity(num_unitigs + 1);
    link_offsets.push(0);
    for mut ul in unitig_links_raw {
        ul.sort();
        ul.dedup();
        links.extend_from_slice(&ul);
        link_offsets.push(links.len() as u64);
    }

    // Intern deduplicated ColorSetEntry table keyed by ColorBitset
    let mut color_sets = Vec::new();
    let mut bitset_to_id: HashMap<ColorBitset, u32> = HashMap::new();
    let mut unitig_color_set_ids = Vec::with_capacity(num_unitigs);
    let mut unitig_digests = Vec::with_capacity(num_unitigs);

    for (u, cols) in unitig_color_lists.into_iter().enumerate() {
        let mut sorted = cols;
        sorted.sort_unstable();
        sorted.dedup();
        let bitset = ColorBitset::from_colors(&sorted);
        let csid = if let Some(&existing) = bitset_to_id.get(&bitset) {
            existing
        } else {
            let id = color_sets.len() as u32;
            let digest_128 = bitset.digest_128();
            color_sets.push(ColorSetEntry {
                color_set_id: id,
                digest_128,
                bitset: bitset.clone(),
                physical_colors: sorted,
            });
            bitset_to_id.insert(bitset, id);
            id
        };
        unitig_color_set_ids.push(csid);

        // 128-bit unitig digest combining canonical sequence + color_set digest
        let mut d_in = Vec::with_capacity(unitig_seqs[u].len() + 16);
        d_in.extend_from_slice(&unitig_seqs[u]);
        d_in.extend_from_slice(&color_sets[csid as usize].digest_128.to_le_bytes());
        unitig_digests.push(xxh3_128(&d_in));
    }

    BidirectedCdbg {
        k,
        num_unitigs,
        seq_data,
        seq_offsets,
        links,
        link_offsets,
        unitig_color_set_ids,
        unitig_digests,
        color_sets,
        color_names,
    }
}

// ---------------------------------------------------------------------------
// Pure-Rust In-Memory Colored de Bruijn Compactor
// ---------------------------------------------------------------------------

/// Fast pure-Rust colored de Bruijn graph compactor for small/medium datasets and unit tests.
///
/// Produces maximal color-homogeneous bidirected unitigs with oriented `L:` links
/// matching BCALM2 / GGCAT semantics for `2 <= k <= 63`.
pub fn build_cdbg_in_memory(
    k: usize,
    colored_sequences: &[(u32, Vec<Vec<u8>>)],
    color_names: Vec<String>,
) -> Result<BidirectedCdbg> {
    if !(2..=63).contains(&k) {
        bail!("build_cdbg_in_memory requires 2 <= k <= 63, got {}", k);
    }
    let kmer_mask: u128 = (1u128 << (2 * k)) - 1;
    let shift_top: u32 = (2 * (k - 1)) as u32;

    // 1. Collect canonical k-mers -> color sets
    let mut kmer_colors: HashMap<u128, ColorBitset> = HashMap::new();
    for (color_id, seqs) in colored_sequences {
        for seq in seqs {
            for hit in KmerIterU128::new(seq, k) {
                kmer_colors
                    .entry(hit.canonical)
                    .or_default()
                    .set(*color_id);
            }
        }
    }

    // Intern color-set IDs for fast O(1) comparison during compaction
    let mut cs_map: HashMap<ColorBitset, u32> = HashMap::new();
    let mut kmer_cs_id: HashMap<u128, u32> = HashMap::with_capacity(kmer_colors.len());
    let mut cs_id_to_colors: Vec<Vec<u32>> = Vec::new();
    for (kmer, bs) in &kmer_colors {
        let id = if let Some(&id) = cs_map.get(bs) {
            id
        } else {
            let id = cs_id_to_colors.len() as u32;
            cs_map.insert(bs.clone(), id);
            cs_id_to_colors.push(bs.to_color_ids());
            id
        };
        kmer_cs_id.insert(*kmer, id);
    }

    let right_neighbors = |x: u128| -> SmallVec<[u128; 4]> {
        let mut out = SmallVec::new();
        for b in 0..4u128 {
            let y = ((x << 2) & kmer_mask) | b;
            let cy = canonical_u128(y, k);
            if kmer_cs_id.contains_key(&cy) {
                out.push(y);
            }
        }
        out
    };

    let left_neighbors = |x: u128| -> SmallVec<[u128; 4]> {
        let mut out = SmallVec::new();
        for b in 0..4u128 {
            let z = (x >> 2) | (b << shift_top);
            let cz = canonical_u128(z, k);
            if kmer_cs_id.contains_key(&cz) {
                out.push(z);
            }
        }
        out
    };

    let can_merge = |x: u128, y: u128| -> bool {
        let cx = canonical_u128(x, k);
        let cy = canonical_u128(y, k);
        if cx == cy {
            return false;
        }
        if kmer_cs_id[&cx] != kmer_cs_id[&cy] {
            return false;
        }
        let rn = right_neighbors(x);
        if rn.len() != 1 || rn[0] != y {
            return false;
        }
        let ln = left_neighbors(y);
        ln.len() == 1 && ln[0] == x
    };

    // 2. Deterministic sorted traversal of canonical k-mers to extract maximal unitigs
    let mut sorted_kmers: Vec<u128> = kmer_cs_id.keys().copied().collect();
    sorted_kmers.sort_unstable();

    let mut visited: HashSet<u128> = HashSet::with_capacity(sorted_kmers.len());
    let mut raw_unitigs: Vec<(Vec<u8>, u32)> = Vec::new();

    for &start_c in &sorted_kmers {
        if visited.contains(&start_c) {
            continue;
        }
        let cs_id = kmer_cs_id[&start_c];
        let mut path_set: HashSet<u128> = HashSet::new();
        path_set.insert(start_c);

        // Extend left
        let mut left_rev = Vec::new();
        let mut cur = start_c;
        loop {
            let ln = left_neighbors(cur);
            if ln.len() != 1 {
                break;
            }
            let prev = ln[0];
            let cp = canonical_u128(prev, k);
            if visited.contains(&cp) || path_set.contains(&cp) || !can_merge(prev, cur) {
                break;
            }
            path_set.insert(cp);
            left_rev.push(prev);
            cur = prev;
        }

        // Extend right
        let mut right_fwd = Vec::new();
        let mut cur = start_c;
        loop {
            let rn = right_neighbors(cur);
            if rn.len() != 1 {
                break;
            }
            let next = rn[0];
            let cn = canonical_u128(next, k);
            if visited.contains(&cn) || path_set.contains(&cn) || !can_merge(cur, next) {
                break;
            }
            path_set.insert(cn);
            right_fwd.push(next);
            cur = next;
        }

        for &ck in &path_set {
            visited.insert(ck);
        }

        let mut chain = Vec::with_capacity(left_rev.len() + 1 + right_fwd.len());
        chain.extend(left_rev.into_iter().rev());
        chain.push(start_c);
        chain.extend(right_fwd);

        let mut seq = decode_kmer_u128(chain[0], k);
        for &dk in &chain[1..] {
            seq.push(decode_base((dk & 3) as u8));
        }
        let rc = revcomp_seq(&seq);
        if rc < seq {
            seq = rc;
        }
        raw_unitigs.push((seq, cs_id));
    }

    raw_unitigs.sort_by(|a, b| a.0.cmp(&b.0));

    // 3. Build endpoint lookup to emit exact bidirected L: links
    // Entering unitig u in Plus uses first k-mer of seq(u); entering in Minus uses first k-mer of revcomp(seq(u)).
    let mut entry_map: HashMap<u128, (u32, Orientation)> = HashMap::with_capacity(raw_unitigs.len() * 2);
    for (u_idx, (seq, _)) in raw_unitigs.iter().enumerate() {
        let u = u_idx as u32;
        let first_fwd = encode_kmer_u128(&seq[..k]).unwrap();
        entry_map.insert(first_fwd, (u, Orientation::Plus));
        let last_fwd = encode_kmer_u128(&seq[seq.len() - k..]).unwrap();
        let first_rc = revcomp_u128(last_fwd, k);
        entry_map.insert(first_rc, (u, Orientation::Minus));
    }

    let mut unitig_seqs = Vec::with_capacity(raw_unitigs.len());
    let mut unitig_color_lists = Vec::with_capacity(raw_unitigs.len());
    let mut unitig_links_raw = Vec::with_capacity(raw_unitigs.len());

    for (seq, cs_id) in raw_unitigs {
        let mut links = Vec::new();
        // Exit in Plus (last k-mer of seq)
        let exit_plus = encode_kmer_u128(&seq[seq.len() - k..]).unwrap();
        for next in right_neighbors(exit_plus) {
            if let Some(&(to_u, to_o)) = entry_map.get(&next) {
                links.push(BidirectedLink {
                    from_orient: Orientation::Plus,
                    to_unitig: to_u,
                    to_orient: to_o,
                });
            }
        }
        // Exit in Minus (revcomp of first k-mer of seq)
        let first_fwd = encode_kmer_u128(&seq[..k]).unwrap();
        let exit_minus = revcomp_u128(first_fwd, k);
        for next in right_neighbors(exit_minus) {
            if let Some(&(to_u, to_o)) = entry_map.get(&next) {
                links.push(BidirectedLink {
                    from_orient: Orientation::Minus,
                    to_unitig: to_u,
                    to_orient: to_o,
                });
            }
        }
        unitig_seqs.push(seq);
        unitig_color_lists.push(cs_id_to_colors[cs_id as usize].clone());
        unitig_links_raw.push(links);
    }

    Ok(assemble_csr(
        k,
        unitig_seqs,
        unitig_color_lists,
        unitig_links_raw,
        color_names,
    ))
}

// ---------------------------------------------------------------------------
// ggcat Bridge & FASTA / GFA Parsers
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct GgcatConfig {
    pub ggcat_bin: PathBuf,
    pub k: usize,
    pub min_multiplicity: usize,
    pub threads: usize,
}

impl GgcatConfig {
    pub fn new(k: usize) -> Self {
        Self {
            ggcat_bin: resolve_default_ggcat(),
            k,
            min_multiplicity: 1,
            threads: 4,
        }
    }
}

/// Invoke `ggcat build -k <k> -s 1 -c -e -d <color_map> -o <out>` plus color resolution,
/// returning a parsed [`BidirectedCdbg`].
pub fn build_cdbg_via_ggcat(
    config: &GgcatConfig,
    color_inputs: &[(String, PathBuf)],
    out_fasta: &Path,
) -> Result<BidirectedCdbg> {
    if !config.ggcat_bin.exists() {
        bail!("ggcat binary not found at {}", config.ggcat_bin.display());
    }
    if color_inputs.is_empty() {
        bail!("at least one colored input file is required for ggcat build");
    }

    let tmp_dir = tempfile::tempdir().context("failed to create temp dir for ggcat")?;
    let color_map_path = tmp_dir.path().join("color_map.tsv");
    {
        let mut f = File::create(&color_map_path)?;
        for (cname, fpath) in color_inputs {
            writeln!(f, "{}\t{}", cname, fpath.display())?;
        }
    }

    let ggcat_tmp = tmp_dir.path().join("ggcat_work");
    std::fs::create_dir_all(&ggcat_tmp)?;

    let status = Command::new(&config.ggcat_bin)
        .arg("build")
        .arg("-k")
        .arg(config.k.to_string())
        .arg("-s")
        .arg(config.min_multiplicity.to_string())
        .arg("-c")
        .arg("-e")
        .arg("-d")
        .arg(&color_map_path)
        .arg("-t")
        .arg(&ggcat_tmp)
        .arg("-j")
        .arg(config.threads.to_string())
        .arg("-o")
        .arg(out_fasta)
        .output()
        .context("failed to spawn ggcat build")?;

    if !status.status.success() {
        bail!(
            "ggcat build failed (status {:?}): {}",
            status.status.code(),
            String::from_utf8_lossy(&status.stderr)
        );
    }

    // Resolve color index -> color name via `ggcat dump-colors`
    let colors_dat = out_fasta.with_extension("colors.dat");
    let mut color_names: Vec<String> = color_inputs.iter().map(|(n, _)| n.clone()).collect();
    if colors_dat.exists() {
        let dumped_jsonl = tmp_dir.path().join("dumped_colors.jsonl");
        let dc_out = Command::new(&config.ggcat_bin)
            .arg("dump-colors")
            .arg(&colors_dat)
            .arg(&dumped_jsonl)
            .output()
            .context("failed to spawn ggcat dump-colors")?;
        if dc_out.status.success() && dumped_jsonl.exists() {
            let txt = std::fs::read_to_string(&dumped_jsonl)?;
            let mut indexed: Vec<(usize, String)> = Vec::new();
            for line in txt.lines() {
                if line.trim().is_empty() {
                    continue;
                }
                if let Ok(v) = serde_json::from_str::<serde_json::Value>(line) {
                    if let (Some(idx), Some(name)) = (
                        v.get("color_index").and_then(|x| x.as_u64()),
                        v.get("color_name").and_then(|x| x.as_str()),
                    ) {
                        indexed.push((idx as usize, name.to_string()));
                    }
                }
            }
            if !indexed.is_empty() {
                let max_idx = indexed.iter().map(|x| x.0).max().unwrap_or(0);
                color_names = vec![String::new(); max_idx + 1];
                for (i, n) in indexed {
                    color_names[i] = n;
                }
            }
        }
    }

    // Query compacted unitigs against `out_fasta` to obtain exact color index lists per unitig.
    let q_prefix = tmp_dir.path().join("unitig_colors_q");
    let q_out = Command::new(&config.ggcat_bin)
        .arg("query")
        .arg("-c")
        .arg("--colored-query-output-format")
        .arg("json-lines-with-numbers")
        .arg("-k")
        .arg(config.k.to_string())
        .arg("-t")
        .arg(&ggcat_tmp)
        .arg("-j")
        .arg(config.threads.to_string())
        .arg("-o")
        .arg(&q_prefix)
        .arg(out_fasta)
        .arg(out_fasta)
        .output()
        .context("failed to spawn ggcat query")?;

    let mut per_unitig_colors: Option<Vec<Vec<u32>>> = None;
    let q_jsonl = q_prefix.with_extension("jsonl");
    if q_out.status.success() && q_jsonl.exists() {
        let q_txt = std::fs::read_to_string(&q_jsonl)?;
        let mut by_idx: BTreeMap<usize, Vec<u32>> = BTreeMap::new();
        for line in q_txt.lines() {
            if line.trim().is_empty() {
                continue;
            }
            if let Ok(v) = serde_json::from_str::<serde_json::Value>(line) {
                if let (Some(qi), Some(matches)) = (
                    v.get("query_index").and_then(|x| x.as_u64()),
                    v.get("matches").and_then(|x| x.as_object()),
                ) {
                    let mut cols = Vec::new();
                    for (k_str, _) in matches {
                        if let Ok(cid) = k_str.parse::<u32>() {
                            cols.push(cid);
                        }
                    }
                    cols.sort_unstable();
                    by_idx.insert(qi as usize, cols);
                }
            }
        }
        if !by_idx.is_empty() {
            let max_q = by_idx.keys().copied().max().unwrap_or(0);
            let mut vecs = vec![Vec::new(); max_q + 1];
            for (i, c) in by_idx {
                vecs[i] = c;
            }
            per_unitig_colors = Some(vecs);
        }
    }

    let file = File::open(out_fasta)
        .with_context(|| format!("failed to open ggcat output {}", out_fasta.display()))?;
    parse_ggcat_fasta_with_overrides(
        BufReader::new(file),
        config.k,
        None,
        per_unitig_colors.as_deref(),
        color_names,
    )
}

/// Parse a `ggcat` / BCALM2 FASTA file containing `L:<+/->:<id>:<+/->` links and `C:` color tags.
pub fn parse_ggcat_fasta<R: BufRead>(
    reader: R,
    k: usize,
    subset_to_colors: Option<&HashMap<u32, Vec<u32>>>,
) -> Result<BidirectedCdbg> {
    parse_ggcat_fasta_with_overrides(reader, k, subset_to_colors, None, Vec::new())
}

fn parse_ggcat_fasta_with_overrides<R: BufRead>(
    reader: R,
    k: usize,
    subset_to_colors: Option<&HashMap<u32, Vec<u32>>>,
    unitig_colors_override: Option<&[Vec<u32>]>,
    color_names: Vec<String>,
) -> Result<BidirectedCdbg> {
    struct RawRec {
        ext_id: String,
        seq: Vec<u8>,
        c_tags: Vec<u32>,
        l_tags: Vec<(Orientation, String, Orientation)>,
    }

    let mut records = Vec::new();
    let mut cur: Option<RawRec> = None;

    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(prev) = cur.take() {
                records.push(prev);
            }
            let mut parts = header.split_whitespace();
            let ext_id = parts.next().unwrap_or("0").to_string();
            let mut c_tags = Vec::new();
            let mut l_tags = Vec::new();

            for tok in parts {
                if let Some(rest) = tok.strip_prefix("C:") {
                    // Format `C:<color_or_subset_id>:<count>` or `C:<c1>,<c2>`
                    let first = rest.split(':').next().unwrap_or("");
                    for sub in first.split(',') {
                        if let Ok(cid) = sub.parse::<u32>() {
                            c_tags.push(cid);
                        }
                    }
                } else if let Some(rest) = tok.strip_prefix("L:") {
                    // Format `L:<+/->:<other_id>:<+/->`
                    let fields: Vec<&str> = rest.split(':').collect();
                    if fields.len() == 3 {
                        let from_o = Orientation::from_str_sign(fields[0])?;
                        let to_id = fields[1].to_string();
                        let to_o = Orientation::from_str_sign(fields[2])?;
                        l_tags.push((from_o, to_id, to_o));
                    }
                }
            }
            cur = Some(RawRec {
                ext_id,
                seq: Vec::new(),
                c_tags,
                l_tags,
            });
        } else if let Some(ref mut rec) = cur {
            rec.seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    if let Some(prev) = cur.take() {
        records.push(prev);
    }

    let mut id_map: HashMap<String, u32> = HashMap::with_capacity(records.len());
    for (idx, r) in records.iter().enumerate() {
        id_map.insert(r.ext_id.clone(), idx as u32);
    }

    let mut unitig_seqs = Vec::with_capacity(records.len());
    let mut unitig_color_lists = Vec::with_capacity(records.len());
    let mut unitig_links_raw = Vec::with_capacity(records.len());

    for (idx, r) in records.into_iter().enumerate() {
        unitig_seqs.push(r.seq);
        let cols = if let Some(over) = unitig_colors_override.and_then(|s| s.get(idx)) {
            over.clone()
        } else if let Some(sub_map) = subset_to_colors {
            let mut expanded = BTreeSet::new();
            for sid in r.c_tags {
                if let Some(cs) = sub_map.get(&sid) {
                    expanded.extend(cs.iter().copied());
                } else {
                    expanded.insert(sid);
                }
            }
            expanded.into_iter().collect()
        } else {
            r.c_tags
        };
        unitig_color_lists.push(cols);

        let mut links = Vec::with_capacity(r.l_tags.len());
        for (from_o, to_ext, to_o) in r.l_tags {
            if let Some(&to_u) = id_map.get(&to_ext) {
                links.push(BidirectedLink {
                    from_orient: from_o,
                    to_unitig: to_u,
                    to_orient: to_o,
                });
            }
        }
        unitig_links_raw.push(links);
    }

    Ok(assemble_csr(
        k,
        unitig_seqs,
        unitig_color_lists,
        unitig_links_raw,
        color_names,
    ))
}

/// Parse a GFA v1/v2 file (`S` segments and `L` links, plus optional `C:` / `CL:Z:` color tags).
pub fn parse_gfa<R: BufRead>(reader: R, k: usize) -> Result<BidirectedCdbg> {
    let mut seg_ids = Vec::new();
    let mut id_map: HashMap<String, u32> = HashMap::new();
    let mut unitig_seqs = Vec::new();
    let mut unitig_color_lists = Vec::new();
    let mut raw_edges: Vec<(String, Orientation, String, Orientation)> = Vec::new();

    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with('H') {
            continue;
        }
        let fields: Vec<&str> = trimmed.split('\t').collect();
        match fields.first().copied() {
            Some("S") if fields.len() >= 3 => {
                let sid = fields[1].to_string();
                let seq = if fields[2] == "*" {
                    Vec::new()
                } else {
                    fields[2].as_bytes().to_vec()
                };
                let mut cols = Vec::new();
                for tag in &fields[3..] {
                    if let Some(rest) = tag.strip_prefix("CL:Z:").or_else(|| tag.strip_prefix("C:"))
                    {
                        for part in rest.split(',') {
                            let cpart = part.split(':').next().unwrap_or("");
                            if let Ok(cid) = cpart.parse::<u32>() {
                                cols.push(cid);
                            }
                        }
                    }
                }
                let u_idx = unitig_seqs.len() as u32;
                id_map.insert(sid.clone(), u_idx);
                seg_ids.push(sid);
                unitig_seqs.push(seq);
                unitig_color_lists.push(cols);
            }
            Some("L") if fields.len() >= 5 => {
                let from_id = fields[1].to_string();
                let from_o = Orientation::from_str_sign(fields[2])?;
                let to_id = fields[3].to_string();
                let to_o = Orientation::from_str_sign(fields[4])?;
                raw_edges.push((from_id, from_o, to_id, to_o));
            }
            _ => {}
        }
    }

    let mut unitig_links_raw = vec![Vec::new(); unitig_seqs.len()];
    for (from_id, from_o, to_id, to_o) in raw_edges {
        if let (Some(&u), Some(&v)) = (id_map.get(&from_id), id_map.get(&to_id)) {
            unitig_links_raw[u as usize].push(BidirectedLink {
                from_orient: from_o,
                to_unitig: v,
                to_orient: to_o,
            });
            // GFA links are bidirected: also record reverse orientation traversal v^(to_o.flip) -> u^(from_o.flip)
            unitig_links_raw[v as usize].push(BidirectedLink {
                from_orient: to_o.flip(),
                to_unitig: u,
                to_orient: from_o.flip(),
            });
        }
    }

    Ok(assemble_csr(
        k,
        unitig_seqs,
        unitig_color_lists,
        unitig_links_raw,
        Vec::new(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_in_memory_cdbg_compaction_and_3_layer_ontology() {
        let s_h1 = b"ACTGACTGACTGACTGAAAAACTGACTGACTG".to_vec();
        let s_h2 = b"ACTGACTGACTGACTGCCCCACTGACTGACTG".to_vec();
        let s_out = b"ACTGACTGACTGACTGGGGGACTGACTGACTG".to_vec();

        let graph = build_cdbg_in_memory(
            11,
            &[
                (0, vec![s_h1.clone()]),
                (1, vec![s_h2.clone()]),
                (2, vec![s_out.clone()]),
            ],
            vec!["indA:H1".into(), "indA:H2".into(), "indB:U".into()],
        )
        .unwrap();

        // Exact k-mer preservation
        let mut expected_kmers = HashSet::new();
        for seq in [&s_h1, &s_h2, &s_out] {
            for h in KmerIterU128::new(seq, 11) {
                expected_kmers.insert(h.canonical);
            }
        }
        assert_eq!(graph.all_canonical_kmers(), expected_kmers);
        assert_eq!(graph.num_unitigs, 6);

        // Verify bidirected links exist on unitigs
        let total_links: usize = (0..graph.num_unitigs as u32)
            .map(|u| graph.unitig_links(u).len())
            .sum();
        assert!(total_links >= 6);

        // 3-layer color ontology rollup
        let ontology = ColorOntologyIndex::build(vec![
            ColorOntologyRecord {
                physical_color_id: 0,
                individual_id: IndividualId::new("indA"),
                hap_or_ps_tag: "H1".into(),
                population: "popNorth".into(),
                taxon: "Cannabis_sativa".into(),
            },
            ColorOntologyRecord {
                physical_color_id: 1,
                individual_id: IndividualId::new("indA"),
                hap_or_ps_tag: "H2".into(),
                population: "popNorth".into(),
                taxon: "Cannabis_sativa".into(),
            },
            ColorOntologyRecord {
                physical_color_id: 2,
                individual_id: IndividualId::new("indB"),
                hap_or_ps_tag: "U".into(),
                population: "popSouth".into(),
                taxon: "Cannabis_ruderalis".into(),
            },
        ]);

        let ind_a_unitigs = graph.query_unitigs_by_individual(&IndividualId::new("indA"), &ontology);
        assert!(ind_a_unitigs.len() >= 5);
        let south_unitigs = graph.query_unitigs_by_population("popSouth", &ontology);
        assert!(south_unitigs.len() >= 4);

        // Shared anchor unitig should roll up to both populations and both taxa
        let shared_u = (0..graph.num_unitigs as u32)
            .find(|&u| graph.unitig_colors(u) == [0, 1, 2])
            .expect("shared 3-color unitig");
        assert_eq!(
            graph.rollup_populations(shared_u, &ontology),
            vec!["popNorth".to_string(), "popSouth".to_string()]
        );
        assert_eq!(
            graph.rollup_taxa(shared_u, &ontology),
            vec![
                "Cannabis_ruderalis".to_string(),
                "Cannabis_sativa".to_string()
            ]
        );
    }

    #[test]
    fn test_ggcat_fasta_and_gfa_parsers() {
        let ggcat_fa = "\
>0 LN:i:12 C:2:2 L:+:1:+ L:-:2:-
ACTGACTGACTG
>1 LN:i:23 C:0:13 L:-:0:-
TGACTGACTGGGGGACTGACTGA
>2 LN:i:23 C:1:13 L:+:0:+
GACTGACTGAAAAACTGACTGAC
";
        let mut subset_map = HashMap::new();
        subset_map.insert(0, vec![2]);
        subset_map.insert(1, vec![0]);
        subset_map.insert(2, vec![0, 1, 2]);

        let g1 = parse_ggcat_fasta(Cursor::new(ggcat_fa), 11, Some(&subset_map)).unwrap();
        assert_eq!(g1.num_unitigs, 3);
        assert_eq!(g1.unitig_colors(0), &[0, 1, 2]);
        assert_eq!(g1.unitig_colors(1), &[2]);
        assert_eq!(g1.unitig_links(0).len(), 2);

        let gfa = "\
H\tVN:Z:1.0
S\tu1\tACTGACTGACTG\tCL:Z:0,1
S\tu2\tCTGACTGACTGA\tCL:Z:1
L\tu1\t+\tu2\t+\t11M
";
        let g2 = parse_gfa(Cursor::new(gfa), 11).unwrap();
        assert_eq!(g2.num_unitigs, 2);
        assert_eq!(g2.unitig_colors(0), &[0, 1]);
        assert_eq!(g2.unitig_links(0).len(), 1);
        assert_eq!(g2.unitig_links(1).len(), 1);
    }

    #[test]
    fn test_ggcat_binary_bridge_construction() {
        let bin = resolve_default_ggcat();
        if bin.is_absolute() && !bin.exists() {
            return;
        }
        if !bin.is_absolute() && Command::new(&bin).arg("--version").output().is_err() {
            return;
        }
        let dir = tempfile::tempdir().unwrap();
        let f1 = dir.path().join("a.fa");
        let f2 = dir.path().join("b.fa");
        let f3 = dir.path().join("c.fa");
        std::fs::write(&f1, ">s1\nACTGACTGACTGACTGAAAAACTGACTGACTG\n").unwrap();
        std::fs::write(&f2, ">s2\nACTGACTGACTGACTGCCCCACTGACTGACTG\n").unwrap();
        std::fs::write(&f3, ">s3\nACTGACTGACTGACTGGGGGACTGACTGACTG\n").unwrap();

        let out_fa = dir.path().join("cdbg.fa");
        let cfg = GgcatConfig {
            ggcat_bin: bin.to_path_buf(),
            k: 11,
            min_multiplicity: 1,
            threads: 2,
        };
        let graph = build_cdbg_via_ggcat(
            &cfg,
            &[
                ("indA:H1".into(), f1),
                ("indA:H2".into(), f2),
                ("indB:U".into(), f3),
            ],
            &out_fa,
        )
        .unwrap();

        assert_eq!(graph.num_unitigs, 6);
        assert_eq!(graph.color_names, vec!["indA:H1", "indA:H2", "indB:U"]);
        let shared = (0..graph.num_unitigs as u32)
            .filter(|&u| graph.unitig_colors(u) == [0, 1, 2])
            .count();
        assert_eq!(shared, 3);
        let unique_0 = (0..graph.num_unitigs as u32)
            .filter(|&u| graph.unitig_colors(u) == [0])
            .count();
        let unique_1 = (0..graph.num_unitigs as u32)
            .filter(|&u| graph.unitig_colors(u) == [1])
            .count();
        let unique_2 = (0..graph.num_unitigs as u32)
            .filter(|&u| graph.unitig_colors(u) == [2])
            .count();
        assert_eq!(unique_0, 1);
        assert_eq!(unique_1, 1);
        assert_eq!(unique_2, 1);
    }
}
