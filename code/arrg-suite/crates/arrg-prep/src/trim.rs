//! Native synthetic adapter trimming, paired-end overlap detection/merging (Tier 3
//! ancient/herbarium safe), 2-color poly-G trimming, Mott quality clipping, DUST/entropy
//! filtering, and long-read (PacBio HiFi / ONT) terminal adapter + internal chimera splitting.

use crate::fetch::{ReadItem, ReadRecord};
use crate::metadata::PresetKind;
use anyhow::{Context, Result};
use arrg_kmer::{encode_base, encode_kmer_u64, revcomp_seq};
use clap::ValueEnum;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

/// Policy for internal long-read adapter/palindrome chimeras.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum ChimeraPolicy {
    Split,
    Discard,
}

impl Default for ChimeraPolicy {
    fn default() -> Self {
        Self::Split
    }
}

/// Complete trimming and filtering configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TrimConfig {
    pub preset: PresetKind,
    pub adapters_fasta: Option<PathBuf>,
    pub screen_fasta: Option<PathBuf>,
    pub use_builtin_adapters: bool,
    pub k: usize,
    pub mink: usize,
    pub hdist: u8,
    pub trim_pe_overlap: bool,
    pub merge_pe_overlaps: bool,
    pub trim_poly_g: bool,
    pub poly_min_len: usize,
    pub qtrim_3p: bool,
    pub qtrim_5p: bool,
    pub qtrim_threshold: u8,
    pub min_mean_q: f64,
    pub min_len: usize,
    pub max_n_frac: f64,
    pub max_dust_score: f64,
    pub min_entropy: f64,
    pub split_chimeras: bool,
    pub chimera_policy: ChimeraPolicy,
    pub detect_palindromes: bool,
    pub long_read_terminal_window: usize,
    pub long_read_min_identity: f64,
}

impl TrimConfig {
    pub fn for_preset(preset: PresetKind) -> Self {
        match preset {
            PresetKind::Auto | PresetKind::WgsModern => Self {
                preset: PresetKind::WgsModern,
                adapters_fasta: None,
                screen_fasta: None,
                use_builtin_adapters: true,
                k: 19,
                mink: 11,
                hdist: 1,
                trim_pe_overlap: true,
                merge_pe_overlaps: false,
                trim_poly_g: false,
                poly_min_len: 10,
                qtrim_3p: true,
                qtrim_5p: false,
                qtrim_threshold: 15,
                min_mean_q: 15.0,
                min_len: 50,
                max_n_frac: 0.10,
                max_dust_score: 6.0,
                min_entropy: 0.50,
                split_chimeras: false,
                chimera_policy: ChimeraPolicy::Split,
                detect_palindromes: false,
                long_read_terminal_window: 150,
                long_read_min_identity: 0.80,
            },
            PresetKind::CaptureTarget => Self {
                preset: PresetKind::CaptureTarget,
                adapters_fasta: None,
                screen_fasta: None,
                use_builtin_adapters: true,
                k: 19,
                mink: 11,
                hdist: 1,
                trim_pe_overlap: true,
                merge_pe_overlaps: false,
                trim_poly_g: false,
                poly_min_len: 10,
                qtrim_3p: true,
                qtrim_5p: false,
                qtrim_threshold: 15,
                min_mean_q: 15.0,
                min_len: 40,
                max_n_frac: 0.10,
                max_dust_score: 6.0,
                min_entropy: 0.45,
                split_chimeras: false,
                chimera_policy: ChimeraPolicy::Split,
                detect_palindromes: false,
                long_read_terminal_window: 150,
                long_read_min_identity: 0.80,
            },
            PresetKind::AncientHerbarium => Self {
                preset: PresetKind::AncientHerbarium,
                adapters_fasta: None,
                screen_fasta: None,
                use_builtin_adapters: true,
                k: 17,
                mink: 11,
                hdist: 1,
                trim_pe_overlap: true,
                merge_pe_overlaps: true, // collapse short inserts to prevent double-counting k-mers
                trim_poly_g: false,
                poly_min_len: 10,
                // Preserve terminal 5' C->T and 3' G->A damage profiles!
                qtrim_3p: false,
                qtrim_5p: false,
                qtrim_threshold: 0,
                min_mean_q: 12.0,
                min_len: 30,
                max_n_frac: 0.10,
                max_dust_score: 6.0,
                min_entropy: 0.45,
                split_chimeras: false,
                chimera_policy: ChimeraPolicy::Split,
                detect_palindromes: false,
                long_read_terminal_window: 150,
                long_read_min_identity: 0.80,
            },
            PresetKind::PacbioHifi => Self {
                preset: PresetKind::PacbioHifi,
                adapters_fasta: None,
                screen_fasta: None,
                use_builtin_adapters: true,
                k: 19,
                mink: 11,
                hdist: 1,
                trim_pe_overlap: false,
                merge_pe_overlaps: false,
                trim_poly_g: false,
                poly_min_len: 20,
                qtrim_3p: false,
                qtrim_5p: false,
                qtrim_threshold: 0,
                min_mean_q: 20.0,
                min_len: 500,
                max_n_frac: 0.05,
                max_dust_score: 8.0,
                min_entropy: 0.40,
                split_chimeras: true,
                chimera_policy: ChimeraPolicy::Split,
                detect_palindromes: true,
                long_read_terminal_window: 150,
                long_read_min_identity: 0.82,
            },
            PresetKind::OntLongread => Self {
                preset: PresetKind::OntLongread,
                adapters_fasta: None,
                screen_fasta: None,
                use_builtin_adapters: true,
                k: 19,
                mink: 11,
                hdist: 1,
                trim_pe_overlap: false,
                merge_pe_overlaps: false,
                trim_poly_g: false,
                poly_min_len: 20,
                qtrim_3p: false,
                qtrim_5p: false,
                qtrim_threshold: 0,
                min_mean_q: 7.0,
                min_len: 500,
                max_n_frac: 0.10,
                max_dust_score: 8.0,
                min_entropy: 0.35,
                split_chimeras: true,
                chimera_policy: ChimeraPolicy::Split,
                detect_palindromes: true,
                long_read_terminal_window: 150,
                long_read_min_identity: 0.72,
            },
        }
    }

    pub fn is_long_read(&self) -> bool {
        matches!(self.preset, PresetKind::PacbioHifi | PresetKind::OntLongread)
    }
}

impl Default for TrimConfig {
    fn default() -> Self {
        Self::for_preset(PresetKind::WgsModern)
    }
}

/// Curated short-read synthetic adapter panels (Illumina TruSeq/Nextera/SmallRNA, MGI/BGI).
pub const SHORT_READ_ADAPTERS: &[(&str, &[u8])] = &[
    ("TruSeq_R1", b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"),
    ("TruSeq_R2", b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"),
    ("Nextera_R1", b"CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"),
    ("Nextera_R2", b"CTGTCTCTTATACACATCTGACGCTGCCGACGA"),
    ("SmallRNA_3p", b"TGGAATTCTCGGGTGCCAAGG"),
    ("MGI_DNB_R1", b"AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA"),
    ("MGI_DNB_R2", b"AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG"),
];

/// Curated PacBio SMRTbell blunt/hairpin adapters.
pub const PACBIO_ADAPTERS: &[(&str, &[u8])] = &[
    ("SMRTbell_Blunt", b"ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT"),
    ("SMRTbell_Hairpin", b"ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT"),
];

/// Curated Oxford Nanopore ligation/rapid/PCR adapters.
pub const ONT_ADAPTERS: &[(&str, &[u8])] = &[
    ("ONT_Ligation_Top", b"AATGTACTTCGTTCAGTTACGTATTGCT"),
    ("ONT_Ligation_Bot", b"GCAATACGTAACTGAACGAAGT"),
    ("ONT_Rapid_Transposase", b"GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA"),
    ("ONT_PCR_Primer", b"TTTCTGTTGGTGCTGATATTGC"),
];

/// Mergeable trimming and QC counters.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct TrimStats {
    pub input_items: u64,
    pub output_items: u64,
    pub input_bases: u64,
    pub output_bases: u64,
    pub pe_overlap_trimmed: u64,
    pub pe_merged: u64,
    pub adapter_trimmed_reads: u64,
    pub screen_dropped_reads: u64,
    pub poly_g_trimmed_reads: u64,
    pub qtrimmed_reads: u64,
    pub dropped_short: u64,
    pub dropped_low_q: u64,
    pub dropped_n_frac: u64,
    pub dropped_low_complexity: u64,
    pub long_terminal_adapter_trimmed: u64,
    pub long_chimeras_detected: u64,
    pub long_chimeras_split: u64,
    pub long_chimeras_discarded: u64,
    pub long_palindromes_detected: u64,
}

impl TrimStats {
    pub fn merge(&mut self, other: &Self) {
        self.input_items += other.input_items;
        self.output_items += other.output_items;
        self.input_bases += other.input_bases;
        self.output_bases += other.output_bases;
        self.pe_overlap_trimmed += other.pe_overlap_trimmed;
        self.pe_merged += other.pe_merged;
        self.adapter_trimmed_reads += other.adapter_trimmed_reads;
        self.screen_dropped_reads += other.screen_dropped_reads;
        self.poly_g_trimmed_reads += other.poly_g_trimmed_reads;
        self.qtrimmed_reads += other.qtrimmed_reads;
        self.dropped_short += other.dropped_short;
        self.dropped_low_q += other.dropped_low_q;
        self.dropped_n_frac += other.dropped_n_frac;
        self.dropped_low_complexity += other.dropped_low_complexity;
        self.long_terminal_adapter_trimmed += other.long_terminal_adapter_trimmed;
        self.long_chimeras_detected += other.long_chimeras_detected;
        self.long_chimeras_split += other.long_chimeras_split;
        self.long_chimeras_discarded += other.long_chimeras_discarded;
        self.long_palindromes_detected += other.long_palindromes_detected;
    }
}

/// Exact + optional 1-mismatch (`hdist=1`) k-mer lookup index for adapter trimming & screening.
struct AdapterKmerIndex {
    k: usize,
    mink: usize,
    exact: HashSet<u64>,
    tip_kmers: Vec<HashSet<u64>>, // indexed by len - mink for mink..k
}

impl AdapterKmerIndex {
    fn build(seqs: &[Vec<u8>], k: usize, mink: usize, hdist: u8, include_revcomp: bool) -> Self {
        let k = k.clamp(7, 31);
        let mink = mink.clamp(7, k);
        let mut exact = HashSet::new();
        let mut tip_kmers: Vec<HashSet<u64>> = (mink..k).map(|_| HashSet::new()).collect();

        let mut expanded = Vec::new();
        for s in seqs {
            let upper: Vec<u8> = s.iter().map(|b| b.to_ascii_uppercase()).collect();
            if include_revcomp {
                expanded.push(revcomp_seq(&upper));
            }
            expanded.push(upper);
        }

        for s in &expanded {
            if s.len() >= k {
                for w in s.windows(k) {
                    if let Some(code) = encode_kmer_u64(w) {
                        insert_with_hdist(&mut exact, code, k, hdist);
                    }
                }
            }
            // Tip k-mers (prefix of adapter of length mink..k) for partial 3' read-through
            for (idx, len) in (mink..k).enumerate() {
                if s.len() >= len {
                    if let Some(code) = encode_kmer_u64(&s[..len]) {
                        insert_with_hdist(&mut tip_kmers[idx], code, len, hdist.min(1));
                    }
                }
            }
        }

        Self {
            k,
            mink,
            exact,
            tip_kmers,
        }
    }

    fn find_right_trim(&self, seq: &[u8]) -> Option<usize> {
        if self.exact.is_empty() || seq.len() < self.mink {
            return None;
        }
        // Full k-mer scan from left to right -> trim from leftmost adapter hit
        if seq.len() >= self.k {
            for pos in 0..=(seq.len() - self.k) {
                if let Some(code) = encode_kmer_u64(&seq[pos..pos + self.k]) {
                    if self.exact.contains(&code) {
                        return Some(pos);
                    }
                }
            }
        }
        // Partial tip k-mer at 3' end (mink..k)
        for len in (self.mink..self.k).rev() {
            if seq.len() >= len {
                let start = seq.len() - len;
                if let Some(code) = encode_kmer_u64(&seq[start..]) {
                    if self.tip_kmers[len - self.mink].contains(&code) {
                        return Some(start);
                    }
                }
            }
        }
        None
    }

    fn count_hits(&self, seq: &[u8]) -> usize {
        if self.exact.is_empty() || seq.len() < self.k {
            return 0;
        }
        let mut hits = 0usize;
        for pos in 0..=(seq.len() - self.k) {
            if let Some(code) = encode_kmer_u64(&seq[pos..pos + self.k]) {
                if self.exact.contains(&code) {
                    hits += 1;
                    if hits >= 2 {
                        return hits;
                    }
                }
            }
        }
        hits
    }
}

fn insert_with_hdist(set: &mut HashSet<u64>, code: u64, k: usize, hdist: u8) {
    set.insert(code);
    if hdist >= 1 {
        for pos in 0..k {
            let shift = 2 * pos;
            let orig = (code >> shift) & 3;
            for alt in 0..4u64 {
                if alt != orig {
                    let mutated = (code & !(3u64 << shift)) | (alt << shift);
                    set.insert(mutated);
                }
            }
        }
    }
}

/// Seed-based adapter sequence entry for indel-tolerant long-read alignment.
struct LongAdapterEntry {
    seq: Vec<u8>,
    seed_positions: HashMap<u64, Vec<usize>>,
}

impl LongAdapterEntry {
    const SEED_K: usize = 9;

    fn new(seq: Vec<u8>) -> Self {
        let upper: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
        let mut seed_positions: HashMap<u64, Vec<usize>> = HashMap::new();
        if upper.len() >= Self::SEED_K {
            for pos in 0..=(upper.len() - Self::SEED_K) {
                if let Some(code) = encode_kmer_u64(&upper[pos..pos + Self::SEED_K]) {
                    seed_positions.entry(code).or_default().push(pos);
                }
            }
        }
        Self {
            seq: upper,
            seed_positions,
        }
    }
}

/// Thread-safe (`Send + Sync`) read trimmer shared across Rayon workers.
pub struct ReadTrimmer {
    config: TrimConfig,
    adapter_idx: AdapterKmerIndex,
    screen_idx: Option<AdapterKmerIndex>,
    long_adapters: Vec<LongAdapterEntry>,
}

impl ReadTrimmer {
    pub fn new(config: TrimConfig) -> Result<Self> {
        let mut short_seqs: Vec<Vec<u8>> = Vec::new();
        let mut long_seqs: Vec<Vec<u8>> = Vec::new();

        if config.use_builtin_adapters {
            match config.preset {
                PresetKind::PacbioHifi => {
                    for &(_, s) in PACBIO_ADAPTERS {
                        long_seqs.push(s.to_vec());
                        short_seqs.push(s.to_vec());
                    }
                }
                PresetKind::OntLongread => {
                    for &(_, s) in ONT_ADAPTERS {
                        long_seqs.push(s.to_vec());
                        short_seqs.push(s.to_vec());
                    }
                }
                _ => {
                    for &(_, s) in SHORT_READ_ADAPTERS {
                        short_seqs.push(s.to_vec());
                    }
                }
            }
        }

        if let Some(ref p) = config.adapters_fasta {
            let custom = load_fasta_seqs(p)?;
            for s in custom {
                long_seqs.push(s.clone());
                short_seqs.push(s);
            }
        }

        let adapter_idx = AdapterKmerIndex::build(
            &short_seqs,
            config.k,
            config.mink,
            config.hdist,
            config.is_long_read(),
        );

        let screen_idx = match config.screen_fasta {
            Some(ref p) => {
                let s_seqs = load_fasta_seqs(p)?;
                Some(AdapterKmerIndex::build(&s_seqs, config.k, config.k, 0, true))
            }
            None => None,
        };

        let mut long_adapters = Vec::new();
        for s in long_seqs {
            let rc = revcomp_seq(&s);
            long_adapters.push(LongAdapterEntry::new(s));
            if rc != long_adapters.last().unwrap().seq {
                long_adapters.push(LongAdapterEntry::new(rc));
            }
        }

        Ok(Self {
            config,
            adapter_idx,
            screen_idx,
            long_adapters,
        })
    }

    pub fn config(&self) -> &TrimConfig {
        &self.config
    }

    /// Process a single-end or paired-end [`ReadItem`], emitting 0, 1, or N clean items.
    /// (N > 1 occurs when long-read chimera splitting produces multiple clean subreads.)
    pub fn process_item(&self, item: ReadItem, stats: &mut TrimStats) -> Vec<ReadItem> {
        stats.input_items += 1;
        match item {
            ReadItem::Single(r) => {
                stats.input_bases += r.seq.len() as u64;
                if self.config.is_long_read() {
                    let out = self.process_long_read(r, stats);
                    for o in &out {
                        stats.output_bases += o.seq.len() as u64;
                    }
                    stats.output_items += out.len() as u64;
                    out.into_iter().map(ReadItem::Single).collect()
                } else if let Some(clean) = self.process_short_single(r, stats) {
                    stats.output_bases += clean.seq.len() as u64;
                    stats.output_items += 1;
                    vec![ReadItem::Single(clean)]
                } else {
                    Vec::new()
                }
            }
            ReadItem::Paired(mut r1, mut r2) => {
                stats.input_bases += (r1.seq.len() + r2.seq.len()) as u64;
                if self.config.trim_pe_overlap || self.config.merge_pe_overlaps {
                    if let Some(ov) = detect_pe_overlap(&r1, &r2, 12, 0.10) {
                        if ov.is_readthrough {
                            if self.config.merge_pe_overlaps {
                                let merged = merge_overlapping_pair(&r1, &r2, ov.overlap_len);
                                stats.pe_merged += 1;
                                if let Some(clean) = self.process_short_single(merged, stats) {
                                    stats.output_bases += clean.seq.len() as u64;
                                    stats.output_items += 1;
                                    return vec![ReadItem::Single(clean)];
                                }
                                return Vec::new();
                            } else {
                                r1.seq.truncate(ov.overlap_len);
                                r1.qual.truncate(ov.overlap_len);
                                r2.seq.truncate(ov.overlap_len);
                                r2.qual.truncate(ov.overlap_len);
                                stats.pe_overlap_trimmed += 1;
                            }
                        } else if self.config.merge_pe_overlaps && ov.overlap_len >= 12 {
                            let merged = merge_staggered_pair(&r1, &r2, ov.offset, ov.overlap_len);
                            stats.pe_merged += 1;
                            if let Some(clean) = self.process_short_single(merged, stats) {
                                stats.output_bases += clean.seq.len() as u64;
                                stats.output_items += 1;
                                return vec![ReadItem::Single(clean)];
                            }
                            return Vec::new();
                        }
                    }
                }

                let c1 = self.process_short_single(r1, stats);
                let c2 = self.process_short_single(r2, stats);
                match (c1, c2) {
                    (Some(a), Some(b)) => {
                        stats.output_bases += (a.seq.len() + b.seq.len()) as u64;
                        stats.output_items += 1;
                        vec![ReadItem::Paired(a, b)]
                    }
                    _ => Vec::new(),
                }
            }
        }
    }

    fn process_short_single(&self, mut r: ReadRecord, stats: &mut TrimStats) -> Option<ReadRecord> {
        if let Some(ref sc) = self.screen_idx {
            if sc.count_hits(&r.seq) >= 2 {
                stats.screen_dropped_reads += 1;
                return None;
            }
        }

        if let Some(cut) = self.adapter_idx.find_right_trim(&r.seq) {
            r.seq.truncate(cut);
            r.qual.truncate(cut);
            stats.adapter_trimmed_reads += 1;
        }

        if self.config.trim_poly_g {
            let cut = find_poly_tail_cut(&r.seq, b'G', self.config.poly_min_len, 1);
            if cut < r.seq.len() {
                r.seq.truncate(cut);
                r.qual.truncate(cut);
                stats.poly_g_trimmed_reads += 1;
            }
        }

        if self.config.qtrim_3p || self.config.qtrim_5p {
            let (s, e) = mott_trim_range(
                &r.qual,
                self.config.qtrim_threshold,
                self.config.qtrim_5p,
                self.config.qtrim_3p,
            );
            if s > 0 || e < r.seq.len() {
                r.seq = r.seq[s..e].to_vec();
                r.qual = r.qual[s..e].to_vec();
                stats.qtrimmed_reads += 1;
            }
        }

        if r.seq.len() < self.config.min_len {
            stats.dropped_short += 1;
            return None;
        }

        let n_count = r.seq.iter().filter(|&&b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')).count();
        if n_count as f64 / r.seq.len() as f64 > self.config.max_n_frac {
            stats.dropped_n_frac += 1;
            return None;
        }

        if mean_phred(&r.qual) < self.config.min_mean_q {
            stats.dropped_low_q += 1;
            return None;
        }

        if dust_score(&r.seq) > self.config.max_dust_score
            || shannon_entropy(&r.seq) < self.config.min_entropy
        {
            stats.dropped_low_complexity += 1;
            return None;
        }

        Some(r)
    }

    fn process_long_read(&self, mut r: ReadRecord, stats: &mut TrimStats) -> Vec<ReadRecord> {
        let win = self.config.long_read_terminal_window;
        let min_id = self.config.long_read_min_identity;

        // 1. Terminal adapter trimming (indel-tolerant k-mer seeded banded Levenshtein)
        let mut trimmed_term = false;
        if let Some(hit) = self.find_best_adapter_hit(&r.seq, 0, win.min(r.seq.len()), min_id) {
            if hit.end <= win.saturating_add(40) {
                let start = hit.end.min(r.seq.len());
                r.seq = r.seq[start..].to_vec();
                r.qual = r.qual[start..].to_vec();
                trimmed_term = true;
            }
        }
        if r.seq.len() > win {
            let tail_start = r.seq.len() - win;
            if let Some(hit) = self.find_best_adapter_hit(&r.seq, tail_start, r.seq.len(), min_id) {
                if hit.start >= r.seq.len().saturating_sub(win + 40) {
                    r.seq.truncate(hit.start);
                    r.qual.truncate(hit.start);
                    trimmed_term = true;
                }
            }
        }
        if trimmed_term {
            stats.long_terminal_adapter_trimmed += 1;
        }

        // 2. Internal adapter chimera detection / splitting
        let mut subreads = Vec::new();
        if self.config.split_chimeras && r.seq.len() > 2 * win {
            let internal_hits = self.find_internal_adapter_hits(&r.seq, win, r.seq.len() - win, min_id);
            if !internal_hits.is_empty() {
                stats.long_chimeras_detected += 1;
                match self.config.chimera_policy {
                    ChimeraPolicy::Discard => {
                        stats.long_chimeras_discarded += 1;
                        return Vec::new();
                    }
                    ChimeraPolicy::Split => {
                        stats.long_chimeras_split += 1;
                        let mut cur = 0usize;
                        let mut sub_idx = 0usize;
                        for hit in internal_hits {
                            if hit.start > cur {
                                let mut id = r.id.clone();
                                id.extend_from_slice(format!("_sub{sub_idx}").as_bytes());
                                subreads.push(ReadRecord {
                                    id,
                                    seq: r.seq[cur..hit.start].to_vec(),
                                    qual: r.qual[cur..hit.start].to_vec(),
                                });
                                sub_idx += 1;
                            }
                            cur = hit.end.max(cur);
                        }
                        if cur < r.seq.len() {
                            let mut id = r.id.clone();
                            id.extend_from_slice(format!("_sub{sub_idx}").as_bytes());
                            subreads.push(ReadRecord {
                                id,
                                seq: r.seq[cur..].to_vec(),
                                qual: r.qual[cur..].to_vec(),
                            });
                        }
                    }
                }
            }
        }

        if subreads.is_empty() {
            // Optional palindromic foldback chimera detection
            if self.config.detect_palindromes && self.config.split_chimeras && r.seq.len() >= 1000 {
                if let Some(mid) = detect_palindrome_midpoint(&r.seq) {
                    stats.long_palindromes_detected += 1;
                    stats.long_chimeras_detected += 1;
                    match self.config.chimera_policy {
                        ChimeraPolicy::Discard => {
                            stats.long_chimeras_discarded += 1;
                            return Vec::new();
                        }
                        ChimeraPolicy::Split => {
                            stats.long_chimeras_split += 1;
                            let mut id0 = r.id.clone();
                            id0.extend_from_slice(b"_sub0");
                            subreads.push(ReadRecord {
                                id: id0,
                                seq: r.seq[..mid].to_vec(),
                                qual: r.qual[..mid].to_vec(),
                            });
                        }
                    }
                } else {
                    subreads.push(r);
                }
            } else {
                subreads.push(r);
            }
        }

        let mut kept = Vec::new();
        for sr in subreads {
            if sr.seq.len() < self.config.min_len {
                stats.dropped_short += 1;
                continue;
            }
            if mean_phred(&sr.qual) < self.config.min_mean_q {
                stats.dropped_low_q += 1;
                continue;
            }
            let n_cnt = sr
                .seq
                .iter()
                .filter(|&&b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
                .count();
            if n_cnt as f64 / sr.seq.len() as f64 > self.config.max_n_frac {
                stats.dropped_n_frac += 1;
                continue;
            }
            kept.push(sr);
        }
        kept
    }

    fn find_best_adapter_hit(
        &self,
        seq: &[u8],
        win_start: usize,
        win_end: usize,
        min_identity: f64,
    ) -> Option<AdapterHit> {
        let hits = self.find_internal_adapter_hits(seq, win_start, win_end, min_identity);
        hits.into_iter()
            .max_by(|a, b| a.identity.total_cmp(&b.identity))
    }

    fn find_internal_adapter_hits(
        &self,
        seq: &[u8],
        win_start: usize,
        win_end: usize,
        min_identity: f64,
    ) -> Vec<AdapterHit> {
        let sk = LongAdapterEntry::SEED_K;
        if win_end <= win_start + sk || self.long_adapters.is_empty() {
            return Vec::new();
        }
        let region = &seq[win_start..win_end];
        let mut raw_hits: Vec<AdapterHit> = Vec::new();

        for entry in &self.long_adapters {
            let ad_len = entry.seq.len();
            if ad_len < sk {
                continue;
            }
            let max_dist = ((1.0 - min_identity) * ad_len as f64).ceil() as usize;
            let mut checked_starts: HashSet<usize> = HashSet::new();
            for pos in 0..=(region.len().saturating_sub(sk)) {
                let Some(code) = encode_kmer_u64(&region[pos..pos + sk]) else {
                    continue;
                };
                let Some(ad_positions) = entry.seed_positions.get(&code) else {
                    continue;
                };
                for &ap in ad_positions {
                    let est_start = pos.saturating_sub(ap);
                    // Bucket candidate starts to avoid duplicate alignments
                    let bucket = est_start / 8;
                    if !checked_starts.insert(bucket) {
                        continue;
                    }
                    let slice_start = est_start.saturating_sub(4);
                    let slice_end = (est_start + ad_len + 4).min(region.len());
                    if slice_end <= slice_start + (ad_len / 2) {
                        continue;
                    }
                    let (dist, best_end) = semi_global_edit_distance(
                        &entry.seq,
                        &region[slice_start..slice_end],
                    );
                    if dist <= max_dist {
                        let identity = 1.0 - (dist as f64 / ad_len as f64);
                        raw_hits.push(AdapterHit {
                            start: win_start + slice_start,
                            end: win_start + slice_start + best_end,
                            identity,
                        });
                    }
                }
            }
        }

        // Merge overlapping hits keeping highest identity
        raw_hits.sort_by_key(|h| h.start);
        let mut merged: Vec<AdapterHit> = Vec::new();
        for h in raw_hits {
            if let Some(last) = merged.last_mut() {
                if h.start <= last.end {
                    last.end = last.end.max(h.end);
                    if h.identity > last.identity {
                        last.identity = h.identity;
                    }
                    continue;
                }
            }
            merged.push(h);
        }
        merged
    }
}

#[derive(Debug, Clone, Copy)]
struct AdapterHit {
    start: usize,
    end: usize,
    identity: f64,
}

/// Banded semi-global Levenshtein edit distance aligning full `pattern` anywhere inside `text`.
/// Returns `(min_distance, end_pos_in_text)`.
fn semi_global_edit_distance(pattern: &[u8], text: &[u8]) -> (usize, usize) {
    let m = pattern.len();
    let n = text.len();
    let mut prev: Vec<usize> = vec![0; n + 1];
    let mut curr: Vec<usize> = vec![0; n + 1];

    for i in 1..=m {
        curr[0] = i;
        let pb = pattern[i - 1].to_ascii_uppercase();
        for j in 1..=n {
            let cost = if pb == text[j - 1].to_ascii_uppercase() { 0 } else { 1 };
            curr[j] = (prev[j] + 1)
                .min(curr[j - 1] + 1)
                .min(prev[j - 1] + cost);
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let mut best_d = usize::MAX;
    let mut best_j = n;
    for (j, &d) in prev.iter().enumerate().skip(1) {
        if d < best_d {
            best_d = d;
            best_j = j;
        }
    }
    (best_d, best_j)
}

/// Detect self-complementary palindromic foldback chimera midpoint using k=13 exact k-mer overlap
/// between the left half and the reverse complement of the right half.
fn detect_palindrome_midpoint(seq: &[u8]) -> Option<usize> {
    let k = 13usize;
    let n = seq.len();
    if n < 600 {
        return None;
    }
    let mid = n / 2;
    let mut left_kmers: HashMap<u64, usize> = HashMap::new();
    for pos in (0..mid.saturating_sub(k)).step_by(4) {
        if let Some(c) = encode_kmer_u64(&seq[pos..pos + k]) {
            left_kmers.insert(c, pos);
        }
    }
    let right_rc = revcomp_seq(&seq[mid..]);
    let mut matches = 0usize;
    let mut total = 0usize;
    for pos in (0..right_rc.len().saturating_sub(k)).step_by(4) {
        total += 1;
        if let Some(c) = encode_kmer_u64(&right_rc[pos..pos + k]) {
            if left_kmers.contains_key(&c) {
                matches += 1;
            }
        }
    }
    if total >= 20 && (matches as f64 / total as f64) >= 0.35 {
        Some(mid)
    } else {
        None
    }
}

/// Result of paired-end overlap detection between R1 and revcomp(R2).
#[derive(Debug, Clone, Copy)]
struct PeOverlap {
    overlap_len: usize,
    offset: usize,
    is_readthrough: bool,
}

fn detect_pe_overlap(r1: &ReadRecord, r2: &ReadRecord, min_ov: usize, max_err: f64) -> Option<PeOverlap> {
    let l1 = r1.seq.len();
    let l2 = r2.seq.len();
    if l1 < min_ov || l2 < min_ov {
        return None;
    }
    let rc2 = revcomp_seq(&r2.seq);

    let mut best: Option<(usize, usize, bool, f64)> = None;

    // Case A: Read-through (insert < read length): prefix of R1 matches suffix of rc(R2)
    // i.e. R1[0..ov] matches rc2[l2-ov..l2]
    let max_rt = l1.min(l2);
    for ov in (min_ov..=max_rt).rev() {
        let mut mm = 0usize;
        let allowed = (ov as f64 * max_err).floor() as usize;
        for i in 0..ov {
            if r1.seq[i].to_ascii_uppercase() != rc2[l2 - ov + i].to_ascii_uppercase() {
                mm += 1;
                if mm > allowed {
                    break;
                }
            }
        }
        if mm <= allowed {
            let err_rate = mm as f64 / ov as f64;
            best = Some((ov, 0, true, err_rate));
            break;
        }
    }
    if let Some((ov, off, rt, _)) = best {
        return Some(PeOverlap {
            overlap_len: ov,
            offset: off,
            is_readthrough: rt,
        });
    }

    // Case B: Staggered overlap (insert >= read length): suffix of R1 matches prefix of rc(R2)
    // i.e. R1[offset..l1] matches rc2[0..l1-offset]
    for off in 1..=(l1.saturating_sub(min_ov)) {
        let ov = (l1 - off).min(l2);
        let mut mm = 0usize;
        let allowed = (ov as f64 * max_err).floor() as usize;
        for i in 0..ov {
            if r1.seq[off + i].to_ascii_uppercase() != rc2[i].to_ascii_uppercase() {
                mm += 1;
                if mm > allowed {
                    break;
                }
            }
        }
        if mm <= allowed {
            return Some(PeOverlap {
                overlap_len: ov,
                offset: off,
                is_readthrough: false,
            });
        }
    }

    None
}

fn merge_overlapping_pair(r1: &ReadRecord, r2: &ReadRecord, ov: usize) -> ReadRecord {
    let rc2_seq = revcomp_seq(&r2.seq);
    let mut rc2_qual = r2.qual.clone();
    rc2_qual.reverse();
    let l2 = rc2_seq.len();

    let mut seq = Vec::with_capacity(ov);
    let mut qual = Vec::with_capacity(ov);
    for i in 0..ov {
        let b1 = r1.seq[i];
        let q1 = r1.qual.get(i).copied().unwrap_or(b'I');
        let b2 = rc2_seq[l2 - ov + i];
        let q2 = rc2_qual.get(l2 - ov + i).copied().unwrap_or(b'I');
        if b1.eq_ignore_ascii_case(&b2) {
            seq.push(b1);
            qual.push(q1.max(q2));
        } else if q1 >= q2 {
            seq.push(b1);
            qual.push(q1);
        } else {
            seq.push(b2);
            qual.push(q2);
        }
    }
    ReadRecord {
        id: r1.id.clone(),
        seq,
        qual,
    }
}

fn merge_staggered_pair(r1: &ReadRecord, r2: &ReadRecord, offset: usize, ov: usize) -> ReadRecord {
    let rc2_seq = revcomp_seq(&r2.seq);
    let mut rc2_qual = r2.qual.clone();
    rc2_qual.reverse();

    let total_len = offset + rc2_seq.len();
    let mut seq = Vec::with_capacity(total_len);
    let mut qual = Vec::with_capacity(total_len);

    seq.extend_from_slice(&r1.seq[..offset]);
    qual.extend_from_slice(&r1.qual[..offset]);

    for i in 0..ov {
        let b1 = r1.seq[offset + i];
        let q1 = r1.qual.get(offset + i).copied().unwrap_or(b'I');
        let b2 = rc2_seq[i];
        let q2 = rc2_qual.get(i).copied().unwrap_or(b'I');
        if b1.eq_ignore_ascii_case(&b2) {
            seq.push(b1);
            qual.push(q1.max(q2));
        } else if q1 >= q2 {
            seq.push(b1);
            qual.push(q1);
        } else {
            seq.push(b2);
            qual.push(q2);
        }
    }

    if ov < rc2_seq.len() {
        seq.extend_from_slice(&rc2_seq[ov..]);
        qual.extend_from_slice(&rc2_qual[ov..]);
    }
    ReadRecord {
        id: r1.id.clone(),
        seq,
        qual,
    }
}

fn find_poly_tail_cut(seq: &[u8], base: u8, min_len: usize, max_mismatch: usize) -> usize {
    let mut i = seq.len();
    let mut mm = 0usize;
    let mut run_len = 0usize;
    let mut best_cut = seq.len();
    while i > 0 {
        i -= 1;
        if seq[i].to_ascii_uppercase() == base {
            run_len += 1;
            if run_len >= min_len {
                best_cut = i;
            }
        } else {
            mm += 1;
            if mm > max_mismatch {
                break;
            }
        }
    }
    best_cut
}

fn mott_trim_range(qual: &[u8], threshold: u8, trim_5p: bool, trim_3p: bool) -> (usize, usize) {
    if qual.is_empty() || (!trim_5p && !trim_3p) {
        return (0, qual.len());
    }
    let thresh = threshold as i64;
    let mut best_score = 0i64;
    let mut score = 0i64;
    let mut best_start = 0usize;
    let mut best_end = qual.len();
    let mut cur_start = 0usize;

    for (i, &q_ch) in qual.iter().enumerate() {
        let q = q_ch.saturating_sub(33) as i64;
        score += q - thresh;
        if score < 0 {
            score = 0;
            cur_start = i + 1;
        } else if score >= best_score {
            best_score = score;
            best_start = cur_start;
            best_end = i + 1;
        }
    }

    if best_score == 0 {
        return (0, 0);
    }
    let out_start = if trim_5p { best_start } else { 0 };
    let out_end = if trim_3p { best_end } else { qual.len() };
    (out_start.min(out_end), out_end)
}

fn mean_phred(qual: &[u8]) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    let sum: u64 = qual.iter().map(|&q| q.saturating_sub(33) as u64).sum();
    sum as f64 / qual.len() as f64
}

/// Symmetric DUST complexity score computed over trinucleotides (`<= 6.0` for typical DNA).
fn dust_score(seq: &[u8]) -> f64 {
    if seq.len() < 4 {
        return 0.0;
    }
    let mut counts = [0u32; 64];
    let mut valid_tri = 0u32;
    for w in seq.windows(3) {
        if let (Some(a), Some(b), Some(c)) = (encode_base(w[0]), encode_base(w[1]), encode_base(w[2])) {
            let idx = ((a as usize) << 4) | ((b as usize) << 2) | (c as usize);
            counts[idx] += 1;
            valid_tri += 1;
        }
    }
    if valid_tri <= 1 {
        return 100.0;
    }
    let mut sum = 0.0f64;
    for &c in &counts {
        if c > 1 {
            sum += (c as f64) * ((c - 1) as f64) * 0.5;
        }
    }
    sum / ((valid_tri - 1) as f64)
}

/// Normalized Shannon entropy of base frequencies in `[0, 1]`.
fn shannon_entropy(seq: &[u8]) -> f64 {
    let mut counts = [0u64; 4];
    let mut total = 0u64;
    for &b in seq {
        if let Some(code) = encode_base(b) {
            counts[code as usize] += 1;
            total += 1;
        }
    }
    if total == 0 {
        return 0.0;
    }
    let mut h = 0.0f64;
    for &c in &counts {
        if c > 0 {
            let p = c as f64 / total as f64;
            h -= p * p.log2();
        }
    }
    h / 2.0 // normalize by log2(4) = 2
}

fn load_fasta_seqs(path: &Path) -> Result<Vec<Vec<u8>>> {
    let f = File::open(path)
        .with_context(|| format!("failed to open FASTA '{}'", path.display()))?;
    let reader = BufReader::new(f);
    let mut seqs = Vec::new();
    let mut cur = Vec::new();
    for line in reader.lines() {
        let l = line?;
        let t = l.trim();
        if t.is_empty() {
            continue;
        }
        if t.starts_with('>') {
            if !cur.is_empty() {
                seqs.push(std::mem::take(&mut cur));
            }
        } else {
            cur.extend_from_slice(t.as_bytes());
        }
    }
    if !cur.is_empty() {
        seqs.push(cur);
    }
    Ok(seqs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_short_read_adapter_polyg_mott_dust() {
        let mut cfg = TrimConfig::for_preset(PresetKind::WgsModern);
        cfg.trim_poly_g = true;
        cfg.min_len = 30;
        let trimmer = ReadTrimmer::new(cfg).unwrap();
        let mut stats = TrimStats::default();

        // Read with 1-mismatch TruSeq R1 adapter (pos 6 G->C)
        let insert = b"ACGTACGTCTAGCATCGATCGATCGATCGTACGATCGGACTACGA";
        let mut seq = insert.to_vec();
        seq.extend_from_slice(b"AGATCGCAAGAGCACACGT"); // 1-mismatch 19-bp TruSeq R1
        let qual = vec![b'I'; seq.len()];
        let out = trimmer.process_item(ReadItem::Single(ReadRecord { id: b"r1".to_vec(), seq, qual }), &mut stats);
        assert_eq!(out.len(), 1);
        assert_eq!(stats.adapter_trimmed_reads, 1);
        if let ReadItem::Single(r) = &out[0] {
            assert_eq!(r.seq.len(), insert.len());
        }

        // Poly-G tail
        let mut pg = insert.to_vec();
        pg.extend_from_slice(b"GGGGGGGGGGGGGGGG");
        let qpg = vec![b'I'; pg.len()];
        let out_pg = trimmer.process_item(ReadItem::Single(ReadRecord { id: b"r2".to_vec(), seq: pg, qual: qpg }), &mut stats);
        assert_eq!(out_pg.len(), 1);
        assert_eq!(stats.poly_g_trimmed_reads, 1);

        // Homopolymer low-complexity drop
        let low = vec![b'A'; 80];
        let qlow = vec![b'I'; 80];
        let out_low = trimmer.process_item(ReadItem::Single(ReadRecord { id: b"r3".to_vec(), seq: low, qual: qlow }), &mut stats);
        assert!(out_low.is_empty());
        assert_eq!(stats.dropped_low_complexity, 1);
    }

    #[test]
    fn test_pe_overlap_trim_and_ancient_merge() {
        // Short 45-bp insert sequenced as 70-bp PE with read-through TruSeq adapters
        let insert = b"ACGTACGTCTAGCATCGATCGATCGATCGTACGATCGGACTACGA";
        let mut r1 = insert.to_vec();
        r1.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAAC");
        let mut r2 = revcomp_seq(insert);
        r2.extend_from_slice(b"AGATCGGAAGAGCGTCGTGTAGGGA");

        // Standard WGS: overlap trims read-through adapters, keeps pair (min_len=35 for 45bp test)
        let mut wgs_cfg = TrimConfig::for_preset(PresetKind::WgsModern);
        wgs_cfg.min_len = 35;
        let trimmer_wgs = ReadTrimmer::new(wgs_cfg).unwrap();
        let mut s_wgs = TrimStats::default();
        let out_wgs = trimmer_wgs.process_item(
            ReadItem::Paired(
                ReadRecord { id: b"p1".to_vec(), seq: r1.clone(), qual: vec![b'I'; r1.len()] },
                ReadRecord { id: b"p1".to_vec(), seq: r2.clone(), qual: vec![b'I'; r2.len()] },
            ),
            &mut s_wgs,
        );
        assert_eq!(s_wgs.pe_overlap_trimmed, 1);
        assert_eq!(out_wgs.len(), 1);
        if let ReadItem::Paired(a, b) = &out_wgs[0] {
            assert_eq!(a.seq.len(), insert.len());
            assert_eq!(b.seq.len(), insert.len());
        } else {
            panic!("expected paired output");
        }

        // Ancient herbarium: merges short insert into single consensus read
        let trimmer_anc = ReadTrimmer::new(TrimConfig::for_preset(PresetKind::AncientHerbarium)).unwrap();
        let mut s_anc = TrimStats::default();
        let out_anc = trimmer_anc.process_item(
            ReadItem::Paired(
                ReadRecord { id: b"p2".to_vec(), seq: r1, qual: vec![b'I'; 70] },
                ReadRecord { id: b"p2".to_vec(), seq: r2, qual: vec![b'I'; 70] },
            ),
            &mut s_anc,
        );
        assert_eq!(s_anc.pe_merged, 1);
        assert_eq!(out_anc.len(), 1);
        assert!(matches!(out_anc[0], ReadItem::Single(ref r) if r.seq.len() == insert.len()));
    }

    #[test]
    fn test_pacbio_internal_chimera_split_and_palindrome() {
        use rand::{Rng, SeedableRng};
        use rand_chacha::ChaCha8Rng;
        let mut rng = ChaCha8Rng::seed_from_u64(77);
        const B: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let left: Vec<u8> = (0..700).map(|_| B[rng.random_range(0..4)]).collect();
        let right: Vec<u8> = (0..700).map(|_| B[rng.random_range(0..4)]).collect();

        // Concatenated SMRTbell chimera
        let mut chim = left.clone();
        chim.extend_from_slice(PACBIO_ADAPTERS[0].1);
        chim.extend_from_slice(&right);
        let q = vec![b'I'; chim.len()];

        let trimmer = ReadTrimmer::new(TrimConfig::for_preset(PresetKind::PacbioHifi)).unwrap();
        let mut stats = TrimStats::default();
        let out = trimmer.process_item(
            ReadItem::Single(ReadRecord { id: b"pb1".to_vec(), seq: chim, qual: q }),
            &mut stats,
        );
        assert_eq!(stats.long_chimeras_detected, 1);
        assert_eq!(stats.long_chimeras_split, 1);
        assert_eq!(out.len(), 2);

        // Palindromic foldback chimera without adapter sequence
        let mut pal = left.clone();
        pal.extend_from_slice(&revcomp_seq(&left));
        let qp = vec![b'I'; pal.len()];
        let mut pstats = TrimStats::default();
        let pout = trimmer.process_item(
            ReadItem::Single(ReadRecord { id: b"pb_pal".to_vec(), seq: pal, qual: qp }),
            &mut pstats,
        );
        assert_eq!(pstats.long_palindromes_detected, 1);
        assert_eq!(pout.len(), 1);
    }
}
