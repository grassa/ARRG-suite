//! Streaming FASTA/FASTQ (plain and `.gz` via `flate2`) read scanner against
//! [`FrozenCatalogDict`] in `O(N_reads)`, emitting allele counts, residual k-mers,
//! nuclear novelty mass `nu_l`, junction/split-k-mer discordance counts, calibrated
//! `(error_rate e_l, mu_depth, overdispersion_phi)`, and Tier 3 [`DamageProfileRecord`].

use crate::damage::{DamageAccumulator, DamageEstimate};
use crate::kmer::{canonical_u64, encode_base, KmerIterU64};
use crate::mphf::{FrozenCatalogDict, SlotPayload};
use crate::organellar::{
    summarize_organellar_counts, OrganellarCopySummary, OrganellarRegistry,
};
use anyhow::{bail, Context, Result};
use arrg_core::{DamageProfileRecord, LibraryId};
use flate2::read::MultiGzDecoder;
use serde::{Deserialize, Serialize};
use smallvec::SmallVec;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Configuration for [`CatalogStreamScanner`].
#[derive(Debug, Clone)]
pub struct StreamConfig {
    /// Minimum residual k-mer multiplicity to include in high-support novelty mass `nu_l`.
    pub min_residual_support: u32,
    /// Maximum flanking distance (bp) to walk from `IS_CORE_ANCHOR` hits for damage/error estimation.
    pub max_flank_walk: usize,
    /// Maximum position from 5'/3' read ends tracked in `DamageAccumulator`.
    pub damage_max_pos: usize,
    /// Fraction of catalog hits on a read that must be organellar/contaminant to scrub the read.
    pub scrub_read_threshold: f64,
}

impl Default for StreamConfig {
    fn default() -> Self {
        Self {
            min_residual_support: 3,
            max_flank_walk: 25,
            damage_max_pos: 25,
            scrub_read_threshold: 0.5,
        }
    }
}

/// Calibrated library nuisance parameters `(error_rate e_l, mu_depth, overdispersion_phi)`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LibraryNuisanceEstimate {
    pub error_rate: f64,
    pub mu_depth: f64,
    pub overdispersion_phi: f64,
    pub contam_rate: f64,
    pub anchor_kmers_observed: usize,
}

/// Summary emitted by [`CatalogStreamScanner::finish`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StreamCatalogSummary {
    pub total_reads: u64,
    pub total_bases: u64,
    pub total_kmers_scanned: u64,
    pub scrubbed_reads: u64,
    pub nuclear_reads: u64,
    pub nuclear_catalog_hits: u64,
    pub organellar_kmer_hits: u64,
    pub contaminant_kmer_hits: u64,
    pub junction_kmer_hits: u64,
    pub junction_discordant_reads: u64,
    /// Counts per `(locus_id, allele_idx)` across nuclear and organellar catalog entries.
    pub allele_counts: HashMap<(u32, u8), u64>,
    /// Counts per `locus_id` (useful for organellar summary & locus coverage).
    pub locus_counts: HashMap<u32, u64>,
    /// Counts per `IS_JUNCTION`-tagged `locus_id`.
    pub junction_locus_hits: HashMap<u32, u64>,
    /// High-support (`>= min_residual_support`) non-catalog nuclear residual k-mers.
    pub residual_high_support: HashMap<u64, u32>,
    /// Total multiplicity sum of high-support non-catalog nuclear residual k-mers.
    pub residual_high_support_mass: u64,
    /// Normalized nuclear novelty mass `nu_l = residual_high_support_mass / total_nuclear_kmers`.
    pub nuclear_novelty_mass_nu_l: f64,
    pub nuisance: LibraryNuisanceEstimate,
    pub damage: DamageEstimate,
    pub damage_record: DamageProfileRecord,
    pub organellar_summary: Option<OrganellarCopySummary>,
}

/// Streaming O(N_reads) scanner over FASTA/FASTQ (plain and `.gz`) against [`FrozenCatalogDict`].
pub struct CatalogStreamScanner<'a> {
    dict: &'a FrozenCatalogDict,
    k: usize,
    mask: u64,
    shift_top: u32,
    config: StreamConfig,
    total_reads: u64,
    total_bases: u64,
    total_kmers_scanned: u64,
    scrubbed_reads: u64,
    nuclear_reads: u64,
    nuclear_catalog_hits: u64,
    nuclear_total_kmers: u64,
    organellar_kmer_hits: u64,
    contaminant_kmer_hits: u64,
    junction_kmer_hits: u64,
    junction_discordant_reads: u64,
    allele_counts: HashMap<(u32, u8), u64>,
    locus_counts: HashMap<u32, u64>,
    junction_locus_hits: HashMap<u32, u64>,
    anchor_slot_counts: HashMap<usize, u64>,
    residual_counts: HashMap<u64, u32>,
    damage: DamageAccumulator,
    // Scratch buffers reused across reads to avoid per-read heap allocations.
    base_checked: Vec<bool>,
    read_residuals: Vec<u64>,
    read_nuclear_hits: Vec<(usize, u64, SlotPayload)>,
    read_blocks: SmallVec<[(u32, u16); 8]>,
    qual_masked_buf: Vec<u8>,
}

impl<'a> CatalogStreamScanner<'a> {
    pub fn new(dict: &'a FrozenCatalogDict, config: StreamConfig) -> Result<Self> {
        let k = dict.kmer_len() as usize;
        if !(1..=31).contains(&k) {
            bail!("CatalogStreamScanner supports 1 <= k <= 31, got {}", k);
        }
        let damage = DamageAccumulator::new(config.damage_max_pos);
        Ok(Self {
            dict,
            k,
            mask: (1u64 << (2 * k)) - 1,
            shift_top: (2 * (k - 1)) as u32,
            config,
            total_reads: 0,
            total_bases: 0,
            total_kmers_scanned: 0,
            scrubbed_reads: 0,
            nuclear_reads: 0,
            nuclear_catalog_hits: 0,
            nuclear_total_kmers: 0,
            organellar_kmer_hits: 0,
            contaminant_kmer_hits: 0,
            junction_kmer_hits: 0,
            junction_discordant_reads: 0,
            allele_counts: HashMap::new(),
            locus_counts: HashMap::new(),
            junction_locus_hits: HashMap::new(),
            anchor_slot_counts: HashMap::new(),
            residual_counts: HashMap::new(),
            damage,
            base_checked: Vec::new(),
            read_residuals: Vec::new(),
            read_nuclear_hits: Vec::new(),
            read_blocks: SmallVec::new(),
            qual_masked_buf: Vec::new(),
        })
    }

    /// Scan a FASTA or FASTQ file (plain, `.gz`/`.bgz`, or `.zst`), or FIFO/pipe.
    pub fn scan_file(&mut self, path: &Path) -> Result<()> {
        let mut reader = FastxReader::open(path)?;
        let mut seq_buf = Vec::with_capacity(512);
        let mut qual_buf = Vec::with_capacity(512);
        while reader.next_read(&mut seq_buf, &mut qual_buf)? {
            self.process_read(&seq_buf);
        }
        Ok(())
    }

    /// Scan a FASTA or FASTQ stream from a path or `"-"` (stdin), supporting plain/gz/zst.
    pub fn scan_path_or_stdin(&mut self, path: &Path) -> Result<()> {
        let mut reader = FastxReader::open_or_stdin(path)?;
        let mut seq_buf = Vec::with_capacity(512);
        let mut qual_buf = Vec::with_capacity(512);
        while reader.next_read(&mut seq_buf, &mut qual_buf)? {
            self.process_read(&seq_buf);
        }
        Ok(())
    }

    /// Scan a FASTA or FASTQ stream from any reader (plain, gzip, or zstd).
    pub fn scan_reader<R: Read + 'static>(&mut self, reader: R) -> Result<()> {
        let mut fx = FastxReader::from_reader(reader)?;
        let mut seq_buf = Vec::with_capacity(512);
        let mut qual_buf = Vec::with_capacity(512);
        while fx.next_read(&mut seq_buf, &mut qual_buf)? {
            self.process_read(&seq_buf);
        }
        Ok(())
    }

    /// Process one DNA read, optionally masking bases with Phred+33 quality `< min_base_q` to `N`.
    pub fn process_read_with_qual(&mut self, seq: &[u8], qual: &[u8], min_base_q: u8) {
        if min_base_q > 0 && qual.len() == seq.len() {
            let needs_mask = qual.iter().any(|&q| q.saturating_sub(33) < min_base_q);
            if needs_mask {
                let mut masked = std::mem::take(&mut self.qual_masked_buf);
                masked.clear();
                masked.reserve(seq.len());
                for (&b, &q) in seq.iter().zip(qual.iter()) {
                    if q.saturating_sub(33) < min_base_q {
                        masked.push(b'N');
                    } else {
                        masked.push(b);
                    }
                }
                self.process_read(&masked);
                self.qual_masked_buf = masked;
                return;
            }
        }
        self.process_read(seq);
    }

    /// Merge another scanner (e.g., from a parallel Rayon worker) into `self`.
    pub fn merge(&mut self, other: Self) {
        self.total_reads += other.total_reads;
        self.total_bases += other.total_bases;
        self.total_kmers_scanned += other.total_kmers_scanned;
        self.scrubbed_reads += other.scrubbed_reads;
        self.nuclear_reads += other.nuclear_reads;
        self.nuclear_catalog_hits += other.nuclear_catalog_hits;
        self.nuclear_total_kmers += other.nuclear_total_kmers;
        self.organellar_kmer_hits += other.organellar_kmer_hits;
        self.contaminant_kmer_hits += other.contaminant_kmer_hits;
        self.junction_kmer_hits += other.junction_kmer_hits;
        self.junction_discordant_reads += other.junction_discordant_reads;

        for (k, v) in other.allele_counts {
            *self.allele_counts.entry(k).or_insert(0) += v;
        }
        for (k, v) in other.locus_counts {
            *self.locus_counts.entry(k).or_insert(0) += v;
        }
        for (k, v) in other.junction_locus_hits {
            *self.junction_locus_hits.entry(k).or_insert(0) += v;
        }
        for (k, v) in other.anchor_slot_counts {
            *self.anchor_slot_counts.entry(k).or_insert(0) += v;
        }
        for (k, v) in other.residual_counts {
            let entry = self.residual_counts.entry(k).or_insert(0);
            *entry = entry.saturating_add(v);
        }
        self.damage.merge(&other.damage);
    }

    /// Scan a slice of raw sequences in memory.
    pub fn scan_sequences<S: AsRef<[u8]>>(&mut self, sequences: &[S]) {
        for s in sequences {
            self.process_read(s.as_ref());
        }
    }

    /// Process one DNA read in `O(read.len())`.
    pub fn process_read(&mut self, seq: &[u8]) {
        self.total_reads += 1;
        self.total_bases += seq.len() as u64;
        if seq.len() < self.k {
            return;
        }

        self.read_residuals.clear();
        self.read_nuclear_hits.clear();
        self.read_blocks.clear();

        let mut read_kmers = 0u64;
        let mut read_org_hits = 0u64;
        let mut read_contam_hits = 0u64;
        let mut read_nuc_cat_hits = 0u64;
        let mut read_has_junction = false;

        for hit in KmerIterU64::new(seq, self.k) {
            read_kmers += 1;
            if let Some(payload) = self.dict.query(hit.canonical) {
                *self
                    .allele_counts
                    .entry((payload.locus_id, payload.allele_idx))
                    .or_insert(0) += 1;
                *self.locus_counts.entry(payload.locus_id).or_insert(0) += 1;

                if payload.is_contaminant() {
                    read_contam_hits += 1;
                    self.contaminant_kmer_hits += 1;
                } else if payload.is_organellar() {
                    read_org_hits += 1;
                    self.organellar_kmer_hits += 1;
                } else {
                    read_nuc_cat_hits += 1;
                    self.nuclear_catalog_hits += 1;
                    if payload.is_junction() {
                        read_has_junction = true;
                        self.junction_kmer_hits += 1;
                        *self.junction_locus_hits.entry(payload.locus_id).or_insert(0) += 1;
                    }
                    let lb = (payload.locus_id, payload.block_idx);
                    if !self.read_blocks.contains(&lb) {
                        self.read_blocks.push(lb);
                    }
                    self.read_nuclear_hits
                        .push((hit.pos, hit.forward, payload));
                    if payload.is_core_anchor() {
                        if let Some(slot) = self.dict.slot_index(hit.canonical) {
                            *self.anchor_slot_counts.entry(slot).or_insert(0) += 1;
                        }
                    }
                }
            } else {
                self.read_residuals.push(hit.canonical);
            }
        }

        self.total_kmers_scanned += read_kmers;

        let total_cat_hits = read_org_hits + read_contam_hits + read_nuc_cat_hits;
        let non_nuc_hits = read_org_hits + read_contam_hits;
        let is_scrubbed = non_nuc_hits > 0
            && (read_nuc_cat_hits == 0
                || (non_nuc_hits as f64 / total_cat_hits.max(1) as f64)
                    >= self.config.scrub_read_threshold);

        if is_scrubbed {
            self.scrubbed_reads += 1;
            return;
        }

        // Nuclear read: record residuals, split-k-mer junction discordance, and core-anchor flanks
        self.nuclear_reads += 1;
        self.nuclear_total_kmers += read_kmers;
        for &res_kmer in &self.read_residuals {
            let entry = self.residual_counts.entry(res_kmer).or_insert(0);
            *entry = entry.saturating_add(1);
        }

        let mut split_discordant = read_has_junction;
        if !split_discordant && self.read_blocks.len() > 1 {
            let first_locus = self.read_blocks[0].0;
            let mut min_block = self.read_blocks[0].1;
            let mut max_block = self.read_blocks[0].1;
            for &(loc, blk) in &self.read_blocks[1..] {
                if loc != first_locus {
                    split_discordant = true;
                    break;
                }
                min_block = min_block.min(blk);
                max_block = max_block.max(blk);
            }
            if max_block.saturating_sub(min_block) > 1 {
                split_discordant = true;
            }
        }
        if split_discordant {
            self.junction_discordant_reads += 1;
        }

        self.process_core_anchor_flanks(seq);
    }

    fn process_core_anchor_flanks(&mut self, seq: &[u8]) {
        let has_anchor = self
            .read_nuclear_hits
            .iter()
            .any(|(_, _, p)| p.is_core_anchor());
        if !has_anchor {
            return;
        }

        let len = seq.len();
        self.base_checked.clear();
        self.base_checked.resize(len, false);

        // 1. Mark all bases covered by exact IS_CORE_ANCHOR k-mer matches.
        for &(pos, _, payload) in &self.read_nuclear_hits {
            if !payload.is_core_anchor() {
                continue;
            }
            for p in pos..(pos + self.k) {
                if !self.base_checked[p] {
                    if let Some(code) = encode_base(seq[p]) {
                        self.base_checked[p] = true;
                        self.damage.record_anchor_base(p, len, code, code);
                    }
                }
            }
        }

        // 2. Walk left (toward 5') and right (toward 3') from anchor runs to resolve mismatches.
        let k = self.k;
        let mask = self.mask;
        let shift_top = self.shift_top;
        let max_walk = self.config.max_flank_walk;

        for idx in 0..self.read_nuclear_hits.len() {
            let (start_pos, start_fwd, payload) = self.read_nuclear_hits[idx];
            if !payload.is_core_anchor() {
                continue;
            }
            let locus = payload.locus_id;

            // Walk left toward 5'
            let mut cur_pos = start_pos;
            let mut cur_fwd = start_fwd;
            let mut steps = 0usize;
            while cur_pos > 0 && steps < max_walk {
                let target = cur_pos - 1;
                if self.base_checked[target] {
                    break;
                }
                let Some(obs) = encode_base(seq[target]) else {
                    break;
                };
                let cand_obs = (cur_fwd >> 2) | ((obs as u64) << shift_top);
                if let Some(hit_p) = self.dict.query(canonical_u64(cand_obs, k)) {
                    if hit_p.is_core_anchor() && hit_p.locus_id == locus {
                        self.base_checked[target] = true;
                        self.damage.record_anchor_base(target, len, obs, obs);
                        cur_fwd = cand_obs;
                        cur_pos = target;
                        steps += 1;
                        continue;
                    }
                }

                // Probe the 3 alternative reference bases
                let mut unique_alt: Option<(u8, u64)> = None;
                let mut hit_count = 0usize;
                for alt in 0..4u8 {
                    if alt == obs {
                        continue;
                    }
                    let cand_alt = (cur_fwd >> 2) | ((alt as u64) << shift_top);
                    if let Some(hit_p) = self.dict.query(canonical_u64(cand_alt, k)) {
                        if hit_p.is_core_anchor() && hit_p.locus_id == locus {
                            unique_alt = Some((alt, cand_alt));
                            hit_count += 1;
                        }
                    }
                }
                if hit_count == 1 {
                    let (ref_base, repaired_fwd) = unique_alt.unwrap();
                    self.base_checked[target] = true;
                    self.damage.record_anchor_base(target, len, ref_base, obs);
                    cur_fwd = repaired_fwd;
                    cur_pos = target;
                    steps += 1;
                } else {
                    break;
                }
            }

            // Walk right toward 3'
            let mut cur_pos = start_pos;
            let mut cur_fwd = start_fwd;
            let mut steps = 0usize;
            while cur_pos + k < len && steps < max_walk {
                let target = cur_pos + k;
                if self.base_checked[target] {
                    break;
                }
                let Some(obs) = encode_base(seq[target]) else {
                    break;
                };
                let cand_obs = ((cur_fwd << 2) | (obs as u64)) & mask;
                if let Some(hit_p) = self.dict.query(canonical_u64(cand_obs, k)) {
                    if hit_p.is_core_anchor() && hit_p.locus_id == locus {
                        self.base_checked[target] = true;
                        self.damage.record_anchor_base(target, len, obs, obs);
                        cur_fwd = cand_obs;
                        cur_pos += 1;
                        steps += 1;
                        continue;
                    }
                }

                let mut unique_alt: Option<(u8, u64)> = None;
                let mut hit_count = 0usize;
                for alt in 0..4u8 {
                    if alt == obs {
                        continue;
                    }
                    let cand_alt = ((cur_fwd << 2) | (alt as u64)) & mask;
                    if let Some(hit_p) = self.dict.query(canonical_u64(cand_alt, k)) {
                        if hit_p.is_core_anchor() && hit_p.locus_id == locus {
                            unique_alt = Some((alt, cand_alt));
                            hit_count += 1;
                        }
                    }
                }
                if hit_count == 1 {
                    let (ref_base, repaired_fwd) = unique_alt.unwrap();
                    self.base_checked[target] = true;
                    self.damage.record_anchor_base(target, len, ref_base, obs);
                    cur_fwd = repaired_fwd;
                    cur_pos += 1;
                    steps += 1;
                } else {
                    break;
                }
            }
        }
    }

    fn calibrate_nuisance(&self) -> LibraryNuisanceEstimate {
        // Collect anchor slot indices and hit counts
        let mut all_anchor_slots = Vec::new();
        let mut hit_anchor_loci = HashSet::new();
        for (slot, payload) in self.dict.payloads().iter().enumerate() {
            if payload.is_core_anchor()
                && !payload.is_organellar()
                && !payload.is_contaminant()
            {
                all_anchor_slots.push((slot, payload.locus_id));
                if self.anchor_slot_counts.get(&slot).copied().unwrap_or(0) > 0 {
                    hit_anchor_loci.insert(payload.locus_id);
                }
            }
        }

        let counts: Vec<f64> = if all_anchor_slots.is_empty() {
            Vec::new()
        } else {
            let total_loci: HashSet<u32> = all_anchor_slots.iter().map(|x| x.1).collect();
            let use_all = hit_anchor_loci.len() * 2 >= total_loci.len();
            all_anchor_slots
                .iter()
                .filter(|&&(_, loc)| use_all || hit_anchor_loci.contains(&loc))
                .map(|&(slot, _)| self.anchor_slot_counts.get(&slot).copied().unwrap_or(0) as f64)
                .collect()
        };

        let (mu_depth, phi) = if counts.is_empty() {
            (0.0, 0.0)
        } else {
            let n = counts.len() as f64;
            let mean = counts.iter().sum::<f64>() / n;
            let var = if counts.len() > 1 {
                counts
                    .iter()
                    .map(|&c| {
                        let d = c - mean;
                        d * d
                    })
                    .sum::<f64>()
                    / (n - 1.0)
            } else {
                0.0
            };
            let phi = if mean > 1e-9 {
                ((var - mean) / (mean * mean)).max(0.0)
            } else {
                0.0
            };
            (mean, phi)
        };

        LibraryNuisanceEstimate {
            error_rate: self.damage.baseline_error_rate(),
            mu_depth,
            overdispersion_phi: phi,
            contam_rate: self.contaminant_kmer_hits as f64
                / self.total_kmers_scanned.max(1) as f64,
            anchor_kmers_observed: self.anchor_slot_counts.len(),
        }
    }

    /// Finalize streaming statistics, calibrate nuisance parameters, and optionally summarize
    /// organellar compartments.
    pub fn finish(
        self,
        library_id: LibraryId,
        organellar_registry: Option<&OrganellarRegistry>,
    ) -> StreamCatalogSummary {
        let nuisance = self.calibrate_nuisance();
        let damage_est = self.damage.estimate();
        let damage_record = self.damage.to_record(library_id);

        let min_sup = self.config.min_residual_support;
        let mut residual_high_support = HashMap::new();
        let mut residual_high_support_mass = 0u64;
        for (&kmer, &cnt) in &self.residual_counts {
            if cnt >= min_sup {
                residual_high_support.insert(kmer, cnt);
                residual_high_support_mass += cnt as u64;
            }
        }
        let nu_l = residual_high_support_mass as f64 / self.nuclear_total_kmers.max(1) as f64;

        let organellar_summary = organellar_registry.map(|reg| {
            summarize_organellar_counts(
                reg,
                &self.locus_counts,
                nuisance.mu_depth,
                self.total_reads,
                self.scrubbed_reads,
                self.total_kmers_scanned,
                self.contaminant_kmer_hits,
            )
        });

        StreamCatalogSummary {
            total_reads: self.total_reads,
            total_bases: self.total_bases,
            total_kmers_scanned: self.total_kmers_scanned,
            scrubbed_reads: self.scrubbed_reads,
            nuclear_reads: self.nuclear_reads,
            nuclear_catalog_hits: self.nuclear_catalog_hits,
            organellar_kmer_hits: self.organellar_kmer_hits,
            contaminant_kmer_hits: self.contaminant_kmer_hits,
            junction_kmer_hits: self.junction_kmer_hits,
            junction_discordant_reads: self.junction_discordant_reads,
            allele_counts: self.allele_counts,
            locus_counts: self.locus_counts,
            junction_locus_hits: self.junction_locus_hits,
            residual_high_support,
            residual_high_support_mass,
            nuclear_novelty_mass_nu_l: nu_l,
            nuisance,
            damage: damage_est,
            damage_record,
            organellar_summary,
        }
    }
}

/// Streaming plain/gzipped/zstd FASTA & FASTQ reader with reusable byte buffers.
/// Works on regular files, pipes/FIFOs, and stdin (`"-"`).
pub struct FastxReader {
    reader: BufReader<Box<dyn Read>>,
    line_buf: Vec<u8>,
    pending_header: Option<u8>,
    is_fastq: Option<bool>,
}

impl FastxReader {
    /// Wrap any `Read` stream, sniffing gzip (`1f 8b`) or zstd (`28 b5 2f fd`) magic
    /// bytes via `BufReader::fill_buf` without reopening the underlying source.
    pub fn from_reader<R: Read + 'static>(reader: R) -> Result<Self> {
        let mut peek_reader = BufReader::with_capacity(64 * 1024, reader);
        let prefix = peek_reader.fill_buf()?;
        let is_gz = prefix.len() >= 2 && prefix[0] == 0x1f && prefix[1] == 0x8b;
        let is_zst = prefix.len() >= 4
            && prefix[0] == 0x28
            && prefix[1] == 0xb5
            && prefix[2] == 0x2f
            && prefix[3] == 0xfd;

        let boxed: Box<dyn Read> = if is_gz {
            Box::new(MultiGzDecoder::new(peek_reader))
        } else if is_zst {
            let dec = zstd::stream::read::Decoder::new(peek_reader)
                .context("failed to initialize zstd FASTA/FASTQ decoder")?;
            Box::new(dec)
        } else {
            Box::new(peek_reader)
        };

        Ok(Self {
            reader: BufReader::with_capacity(128 * 1024, boxed),
            line_buf: Vec::with_capacity(1024),
            pending_header: None,
            is_fastq: None,
        })
    }

    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("failed to open read file {}", path.display()))?;
        Self::from_reader(file)
    }

    /// Open a path or `"-"` for standard input.
    pub fn open_or_stdin(path: &Path) -> Result<Self> {
        if path == Path::new("-") {
            Self::from_reader(std::io::stdin())
        } else {
            Self::open(path)
        }
    }

    pub fn next_read(&mut self, seq_out: &mut Vec<u8>, qual_out: &mut Vec<u8>) -> Result<bool> {
        seq_out.clear();
        qual_out.clear();

        // Find record start line if we don't have one buffered
        if self.pending_header.is_none() {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(false);
                }
                trim_line_end(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                let first = self.line_buf[0];
                if self.is_fastq.is_none() {
                    match first {
                        b'>' => self.is_fastq = Some(false),
                        b'@' => self.is_fastq = Some(true),
                        _ => bail!("unexpected FASTA/FASTQ header byte '{}'", first as char),
                    }
                }
                self.pending_header = Some(first);
                break;
            }
        }

        let is_fq = self.is_fastq.unwrap_or(false);
        self.pending_header = None;

        if !is_fq {
            // FASTA: accumulate sequence lines until next '>' or EOF
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    break;
                }
                trim_line_end(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] == b'>' {
                    self.pending_header = Some(b'>');
                    break;
                }
                seq_out.extend_from_slice(&self.line_buf);
            }
            Ok(true)
        } else {
            // FASTQ: sequence line(s) until '+', then equal-length quality line(s)
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    bail!("unexpected EOF inside FASTQ record sequence");
                }
                trim_line_end(&mut self.line_buf);
                if self.line_buf.starts_with(b"+") {
                    break;
                }
                seq_out.extend_from_slice(&self.line_buf);
            }
            while qual_out.len() < seq_out.len() {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    bail!("unexpected EOF inside FASTQ quality string");
                }
                trim_line_end(&mut self.line_buf);
                qual_out.extend_from_slice(&self.line_buf);
            }
            Ok(true)
        }
    }
}

#[inline]
fn trim_line_end(buf: &mut Vec<u8>) {
    while buf.last().map_or(false, |&b| b == b'\n' || b == b'\r') {
        buf.pop();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::{complement_ascii, encode_kmer_u64, revcomp_seq};
    use crate::mphf::IS_CORE_ANCHOR;
    use crate::organellar::{OrganellarCatalogBuilder, OrganellarCompartment, SharedKmerPolicy};
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use std::io::Write;

    fn random_dna(rng: &mut ChaCha8Rng, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| BASES[rng.random_range(0..4)]).collect()
    }

    #[test]
    fn test_organellar_scrubbing_preserves_nu_l_and_computes_copy_ratio() {
        let mut rng = ChaCha8Rng::seed_from_u64(101);
        let k = 19usize;

        // 4 nuclear anchor loci of 120 bp each
        let mut nuc_anchors = Vec::new();
        let mut nuc_entries_map: HashMap<u64, SlotPayload> = HashMap::new();
        for loc in 0..4u32 {
            let seq = random_dna(&mut rng, 120);
            for hit in KmerIterU64::new(&seq, k) {
                nuc_entries_map
                    .entry(hit.canonical)
                    .or_insert_with(|| SlotPayload::new(loc, 0, 0, IS_CORE_ANCHOR));
            }
            nuc_anchors.push(seq);
        }
        let nuc_entries: Vec<(u64, SlotPayload)> = nuc_entries_map.into_iter().collect();

        // Plastid genome 200 bp
        let plastid_seq = random_dna(&mut rng, 200);
        let mut org_builder = OrganellarCatalogBuilder::new(k as u8, 1000);
        org_builder.add_sequence(OrganellarCompartment::Plastid, "cp_hapA", 0, &plastid_seq);

        let (dict, registry) = org_builder
            .merge_into_catalog(&nuc_entries, SharedKmerPolicy::TagShared)
            .unwrap();

        // Simulate 10x nuclear reads + 100x plastid reads (with SNPs/errors inside plastid reads!)
        let mut reads = Vec::new();
        for anchor in &nuc_anchors {
            for _ in 0..10 {
                reads.push(anchor.clone());
            }
        }
        for r_idx in 0..100 {
            let mut p_read = plastid_seq[..100].to_vec();
            // Inject novel uncataloged SNP in plastid reads so without scrubbing nu_l would blow up!
            p_read[50] = complement_ascii(p_read[50]);
            if r_idx % 2 == 0 {
                p_read = revcomp_seq(&p_read);
            }
            reads.push(p_read);
        }

        let mut scanner = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        scanner.scan_sequences(&reads);
        let summary = scanner.finish(LibraryId::new("lib_scrub"), Some(&registry));

        assert_eq!(summary.scrubbed_reads, 100);
        assert_eq!(summary.nuclear_reads, 40);
        assert_eq!(summary.residual_high_support_mass, 0);
        assert_eq!(summary.nuclear_novelty_mass_nu_l, 0.0);

        let org = summary.organellar_summary.unwrap();
        assert_eq!(org.dominant_plastid_haplotype.as_deref(), Some("cp_hapA"));
        assert!(
            org.plastid_copy_ratio > 3.0,
            "expected high plastid copy ratio, got {}",
            org.plastid_copy_ratio
        );
        assert!((summary.nuisance.mu_depth - 10.0).abs() < 0.1);
    }

    #[test]
    fn test_junction_discordance_residuals_nu_l_and_plain_fasta() {
        use crate::mphf::IS_JUNCTION;

        let mut rng = ChaCha8Rng::seed_from_u64(303);
        let k = 15usize;
        let loc0_seq = random_dna(&mut rng, 80);
        let loc1_seq = random_dna(&mut rng, 80);
        let junc_seq = random_dna(&mut rng, 50);

        let mut map = HashMap::new();
        for h in KmerIterU64::new(&loc0_seq, k) {
            map.insert(h.canonical, SlotPayload::new(0, 0, 0, IS_CORE_ANCHOR));
        }
        for h in KmerIterU64::new(&loc1_seq, k) {
            map.insert(h.canonical, SlotPayload::new(1, 0, 0, IS_CORE_ANCHOR));
        }
        for h in KmerIterU64::new(&junc_seq, k) {
            map.insert(h.canonical, SlotPayload::new(2, 1, 0, IS_JUNCTION));
        }
        let entries: Vec<(u64, SlotPayload)> = map.into_iter().collect();
        let dict = FrozenCatalogDict::build(k as u8, &entries).unwrap();

        let novel_nuc = random_dna(&mut rng, 45);
        let mut split_read = loc0_seq[..30].to_vec();
        split_read.extend_from_slice(&loc1_seq[..30]);

        let dir = tempfile::tempdir().unwrap();
        let fa_path = dir.path().join("reads.fa");
        let mut f = File::create(&fa_path).unwrap();
        for i in 0..5 {
            writeln!(f, ">junc_{}\n{}", i, std::str::from_utf8(&junc_seq).unwrap()).unwrap();
            writeln!(f, ">split_{}\n{}", i, std::str::from_utf8(&split_read).unwrap()).unwrap();
            writeln!(f, ">novel_{}\n{}", i, std::str::from_utf8(&novel_nuc).unwrap()).unwrap();
        }
        // Singleton sequencing error read (should NOT pass min_residual_support=3)
        let singleton = random_dna(&mut rng, 45);
        writeln!(f, ">err_0\n{}", std::str::from_utf8(&singleton).unwrap()).unwrap();

        let mut scanner = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        scanner.scan_file(&fa_path).unwrap();
        let summary = scanner.finish(LibraryId::new("lib_junc"), None);

        assert_eq!(summary.total_reads, 16);
        assert_eq!(summary.junction_discordant_reads, 10); // 5 IS_JUNCTION + 5 split loc0|loc1
        assert!(summary.junction_kmer_hits > 0);
        // 31 novel_nuc k-mers + (k - 1) = 14 breakpoint-spanning k-mers from the 5x split_read
        assert_eq!(summary.residual_high_support.len(), (45 - k + 1) + (k - 1));
        assert!(summary.nuclear_novelty_mass_nu_l > 0.0);
    }

    #[test]
    fn test_tier3_ancient_damage_and_gzip_fastq_stream() {
        let mut rng = ChaCha8Rng::seed_from_u64(202);
        let k = 17usize;
        let mut anchors = Vec::new();
        let mut entries_map: HashMap<u64, SlotPayload> = HashMap::new();
        for loc in 0..8u32 {
            let seq = random_dna(&mut rng, 140);
            for hit in KmerIterU64::new(&seq, k) {
                entries_map
                    .entry(hit.canonical)
                    .or_insert_with(|| SlotPayload::new(loc, 0, 0, IS_CORE_ANCHOR));
            }
            anchors.push(seq);
        }
        let entries: Vec<(u64, SlotPayload)> = entries_map.into_iter().collect();
        let dict = FrozenCatalogDict::build(k as u8, &entries).unwrap();

        // Write gzipped FASTQ of 400 fragmented 65-bp reads with Tier 3 exponential 5' C->T & 3' G->A
        let dir = tempfile::tempdir().unwrap();
        let fq_gz_path = dir.path().join("ancient.fq.gz");
        let file = File::create(&fq_gz_path).unwrap();
        let mut gz = GzEncoder::new(file, Compression::default());

        let lambda = 0.35f64;
        let amp = 0.45f64;
        for i in 0..400usize {
            let anchor = &anchors[i % anchors.len()];
            let start = rng.random_range(0..(anchor.len() - 65));
            let mut frag = anchor[start..start + 65].to_vec();
            if i % 2 == 1 {
                frag = revcomp_seq(&frag);
            }
            let len = frag.len();
            for pos in 0..len {
                let d5 = pos;
                let d3 = len - 1 - pos;
                if frag[pos] == b'C' && rng.random::<f64>() < amp * (-lambda * d5 as f64).exp() {
                    frag[pos] = b'T';
                } else if frag[pos] == b'G'
                    && rng.random::<f64>() < amp * (-lambda * d3 as f64).exp()
                {
                    frag[pos] = b'A';
                } else if pos > 10 && pos + 10 < len && rng.random::<f64>() < 0.002 {
                    frag[pos] = complement_ascii(frag[pos]);
                }
            }
            let qual = vec![b'I'; len];
            writeln!(gz, "@read_{}", i).unwrap();
            gz.write_all(&frag).unwrap();
            writeln!(gz).unwrap();
            writeln!(gz, "+").unwrap();
            gz.write_all(&qual).unwrap();
            writeln!(gz).unwrap();
        }
        gz.finish().unwrap();

        let mut scanner = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        scanner.scan_file(&fq_gz_path).unwrap();
        let summary = scanner.finish(LibraryId::new("lib_t3"), None);

        assert_eq!(summary.total_reads, 400);
        assert!(summary.damage.is_ancient_damaged);
        assert!(
            summary.damage.c_to_t_5p_pos0 > 0.25,
            "5' C->T at pos 0 = {}",
            summary.damage.c_to_t_5p_pos0
        );
        assert!(
            summary.damage.g_to_a_3p_pos0 > 0.25,
            "3' G->A at pos 0 = {}",
            summary.damage.g_to_a_3p_pos0
        );
        assert!(
            summary.damage.decay_lambda > 0.15,
            "expected positive decay lambda, got {}",
            summary.damage.decay_lambda
        );
        assert!(summary.nuisance.error_rate < 0.02);
        // Verify JSON fields in DamageProfileRecord parse cleanly
        let parsed_5p: Vec<f64> =
            serde_json::from_str(&summary.damage_record.c_to_t_5p_json).unwrap();
        assert_eq!(parsed_5p.len(), 25);
        let _ = encode_kmer_u64;
    }

    #[test]
    fn test_fastx_from_reader_plain_gz_zst_and_scanner_merge_and_qual_mask() {
        use std::io::Cursor;

        let mut rng = ChaCha8Rng::seed_from_u64(404);
        let k = 15usize;
        let loc_seqs: Vec<Vec<u8>> = (0..4).map(|_| random_dna(&mut rng, 90)).collect();
        let mut entries_map = HashMap::new();
        for (idx, seq) in loc_seqs.iter().enumerate() {
            for h in KmerIterU64::new(seq, k) {
                entries_map.insert(h.canonical, SlotPayload::new(idx as u32, 0, 0, IS_CORE_ANCHOR));
            }
        }
        let entries: Vec<(u64, SlotPayload)> = entries_map.into_iter().collect();
        let dict = FrozenCatalogDict::build(k as u8, &entries).unwrap();

        // Build plain FASTQ bytes
        let mut fq = Vec::new();
        for (i, seq) in loc_seqs.iter().enumerate() {
            let mut s = seq.clone();
            if i == 3 {
                s[45] = complement_ascii(s[45]);
            }
            let qual = vec![b'I'; s.len()];
            writeln!(fq, "@r{i}").unwrap();
            fq.extend_from_slice(&s);
            writeln!(fq).unwrap();
            writeln!(fq, "+").unwrap();
            fq.extend_from_slice(&qual);
            writeln!(fq).unwrap();
        }

        // Gzip compress
        let mut gz_buf = Vec::new();
        {
            let mut enc = GzEncoder::new(&mut gz_buf, Compression::fast());
            enc.write_all(&fq).unwrap();
            enc.finish().unwrap();
        }
        // Zstd compress
        let zst_buf = zstd::stream::encode_all(Cursor::new(&fq), 3).unwrap();

        let mut s_plain = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        s_plain.scan_reader(Cursor::new(fq.clone())).unwrap();
        let r_plain = s_plain.finish(LibraryId::new("plain"), None);

        let mut s_gz = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        s_gz.scan_reader(Cursor::new(gz_buf)).unwrap();
        let r_gz = s_gz.finish(LibraryId::new("gz"), None);

        let mut s_zst = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        s_zst.scan_reader(Cursor::new(zst_buf)).unwrap();
        let r_zst = s_zst.finish(LibraryId::new("zst"), None);

        assert_eq!(r_plain.total_reads, 4);
        assert_eq!(r_gz.total_kmers_scanned, r_plain.total_kmers_scanned);
        assert_eq!(r_zst.total_kmers_scanned, r_plain.total_kmers_scanned);
        assert_eq!(r_zst.allele_counts, r_plain.allele_counts);
        assert_eq!(r_gz.nuclear_catalog_hits, r_plain.nuclear_catalog_hits);

        // Test parallel merge equivalence
        let mut s_a = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        let mut s_b = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        s_a.scan_sequences(&loc_seqs[..2]);
        s_b.scan_sequences(&loc_seqs[2..]);
        s_a.merge(s_b);
        let r_merged = s_a.finish(LibraryId::new("merged"), None);

        let mut s_seq = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        s_seq.scan_sequences(&loc_seqs);
        let r_seq = s_seq.finish(LibraryId::new("seq"), None);

        assert_eq!(r_merged.total_reads, r_seq.total_reads);
        assert_eq!(r_merged.total_bases, r_seq.total_bases);
        assert_eq!(r_merged.total_kmers_scanned, r_seq.total_kmers_scanned);
        assert_eq!(r_merged.nuclear_catalog_hits, r_seq.nuclear_catalog_hits);
        assert_eq!(r_merged.allele_counts, r_seq.allele_counts);
        assert_eq!(r_merged.locus_counts, r_seq.locus_counts);

        // Test process_read_with_qual masks low-Q bases
        let mut s_q = CatalogStreamScanner::new(&dict, StreamConfig::default()).unwrap();
        let q_low = vec![b'#'; loc_seqs[0].len()]; // Q=2 < 10
        s_q.process_read_with_qual(&loc_seqs[0], &q_low, 10);
        let r_q = s_q.finish(LibraryId::new("qmask"), None);
        assert_eq!(r_q.total_reads, 1);
        assert_eq!(r_q.total_kmers_scanned, 0);
    }
}
