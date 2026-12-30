//! Native zero-copy memory-mapped Kraken2 (`.k2d`) database reader, spaced-seed
//! canonical minimizer classifier (`ResolveTree`), `.kreport.tsv` emitter, and
//! multi-bucket taxonomic partition router.
//!
//! Binary layouts match `DerrickWood/kraken2` v2.1.x:
//! - `opts.k2d`: C `IndexOptions` struct (up to 64 bytes on LP64).
//! - `taxo.k2d`: `"K2TAXDAT"` magic + `(node_count, name_len, rank_len)` u64 +
//!   `TaxonomyNode[node_count]` (7 x u64 = 56 bytes each) + `name_data` + `rank_data`.
//! - `hash.k2d`: `(capacity, size, key_bits, value_bits)` u64 (no magic) +
//!   `capacity` packed cells (4 bytes for 32-bit `CompactHashCell`, 5 bytes for
//!   40-bit `CompactHashCell40`), probed via `MurmurHash3` (`fmix64`) and double
//!   hashing `step = (hc >> 8) | 1`.

use crate::fetch::ReadItem;
use anyhow::{bail, ensure, Context, Result};
use clap::ValueEnum;
use memmap2::Mmap;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet, VecDeque};
use std::fs::File;
use std::io::{Read, Write};
use std::path::Path;

pub const TAXO_MAGIC: &[u8; 8] = b"K2TAXDAT";
pub const DEFAULT_TOGGLE_MASK: u64 = 0xe37e_28c4_271b_5a2d;
pub const DEFAULT_EXCLUDE_TAXIDS: &[u64] = &[2, 2157, 4751, 10239, 9606]; // Bacteria, Archaea, Fungi, Viruses, Homo

/// Kraken2 `MurmurHash3` 64-bit finalizer (`fmix64`).
#[inline(always)]
pub fn murmur_hash3(mut k: u64) -> u64 {
    k ^= k >> 33;
    k = k.wrapping_mul(0xff51_afd7_ed55_8ccd);
    k ^= k >> 33;
    k = k.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    k ^= k >> 33;
    k
}

/// Parsed contents of `opts.k2d`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KrakenOptions {
    pub k: usize,
    pub l: usize,
    pub spaced_seed_mask: u64,
    pub toggle_mask: u64,
    pub dna_db: bool,
    pub minimum_acceptable_hash_value: u64,
    pub revcom_version: i32,
    pub db_version: i32,
    pub db_type: i32,
}

impl KrakenOptions {
    pub fn load(path: &Path) -> Result<Self> {
        let mut buf = Vec::new();
        File::open(path)
            .with_context(|| format!("failed to open '{}'", path.display()))?
            .read_to_end(&mut buf)?;
        ensure!(
            buf.len() >= 40,
            "opts.k2d too small ({} bytes, expected >= 40)",
            buf.len()
        );
        let read_u64 = |off: usize| -> u64 {
            u64::from_le_bytes(buf[off..off + 8].try_into().unwrap())
        };
        let read_i32 = |off: usize| -> i32 {
            if off + 4 <= buf.len() {
                i32::from_le_bytes(buf[off..off + 4].try_into().unwrap())
            } else {
                0
            }
        };
        let k = read_u64(0) as usize;
        let l = read_u64(8) as usize;
        let spaced_seed_mask = read_u64(16);
        let toggle_mask = read_u64(24);
        let dna_db = buf[32] != 0;
        let minimum_acceptable_hash_value = if buf.len() >= 48 { read_u64(40) } else { 0 };
        let revcom_version = if buf.len() >= 52 { read_i32(48) } else { 0 };
        let db_version = if buf.len() >= 56 { read_i32(52) } else { 0 };
        let db_type = if buf.len() >= 60 { read_i32(56) } else { 0 };

        ensure!(dna_db, "translated (protein) Kraken2 databases are not supported by arrg-prep");
        ensure!(
            l >= 1 && l <= 31 && k >= l,
            "invalid Kraken2 nucleotide index parameters k={k}, l={l}"
        );
        Ok(Self {
            k,
            l,
            spaced_seed_mask,
            toggle_mask,
            dna_db,
            minimum_acceptable_hash_value,
            revcom_version,
            db_version,
            db_type,
        })
    }

    pub fn to_bytes(&self) -> [u8; 64] {
        let mut buf = [0u8; 64];
        buf[0..8].copy_from_slice(&(self.k as u64).to_le_bytes());
        buf[8..16].copy_from_slice(&(self.l as u64).to_le_bytes());
        buf[16..24].copy_from_slice(&self.spaced_seed_mask.to_le_bytes());
        buf[24..32].copy_from_slice(&self.toggle_mask.to_le_bytes());
        buf[32] = if self.dna_db { 1 } else { 0 };
        buf[40..48].copy_from_slice(&self.minimum_acceptable_hash_value.to_le_bytes());
        buf[48..52].copy_from_slice(&self.revcom_version.to_le_bytes());
        buf[52..56].copy_from_slice(&self.db_version.to_le_bytes());
        buf[56..60].copy_from_slice(&self.db_type.to_le_bytes());
        buf
    }
}

/// Flattened BFS node from `taxo.k2d` (`56` bytes per entry).
#[derive(Debug, Clone, Copy)]
pub struct TaxonomyNode {
    pub parent_id: u64,
    pub first_child: u64,
    pub child_count: u64,
    pub name_offset: u64,
    pub rank_offset: u64,
    pub external_id: u64,
    pub godparent_id: u64,
}

/// Loaded Kraken2 taxonomy tree (`taxo.k2d`).
pub struct KrakenTaxonomy {
    nodes: Vec<TaxonomyNode>,
    name_data: Vec<u8>,
    rank_data: Vec<u8>,
    ext_to_int: HashMap<u64, u32>,
}

impl KrakenTaxonomy {
    pub fn load(path: &Path) -> Result<Self> {
        let mut buf = Vec::new();
        File::open(path)
            .with_context(|| format!("failed to open '{}'", path.display()))?
            .read_to_end(&mut buf)?;
        ensure!(buf.len() >= 32, "taxo.k2d too small ({} bytes)", buf.len());
        ensure!(&buf[0..8] == TAXO_MAGIC, "invalid taxo.k2d magic bytes");
        let read_u64 = |off: usize| -> u64 {
            u64::from_le_bytes(buf[off..off + 8].try_into().unwrap())
        };
        let node_count = read_u64(8) as usize;
        let name_len = read_u64(16) as usize;
        let rank_len = read_u64(24) as usize;
        let nodes_bytes = node_count
            .checked_mul(56)
            .context("taxo.k2d node_count overflow")?;
        let expected = 32usize
            .checked_add(nodes_bytes)
            .and_then(|x| x.checked_add(name_len))
            .and_then(|x| x.checked_add(rank_len))
            .context("taxo.k2d size overflow")?;
        ensure!(
            buf.len() >= expected,
            "taxo.k2d truncated: {} bytes < expected {}",
            buf.len(),
            expected
        );

        let mut nodes = Vec::with_capacity(node_count);
        let mut ext_to_int = HashMap::with_capacity(node_count);
        ext_to_int.insert(0, 0);
        for i in 0..node_count {
            let off = 32 + i * 56;
            let node = TaxonomyNode {
                parent_id: read_u64(off),
                first_child: read_u64(off + 8),
                child_count: read_u64(off + 16),
                name_offset: read_u64(off + 24),
                rank_offset: read_u64(off + 32),
                external_id: read_u64(off + 40),
                godparent_id: read_u64(off + 48),
            };
            if i > 0 {
                ext_to_int.insert(node.external_id, i as u32);
            }
            nodes.push(node);
        }

        let name_start = 32 + nodes_bytes;
        let rank_start = name_start + name_len;
        let name_data = buf[name_start..name_start + name_len].to_vec();
        let rank_data = buf[rank_start..rank_start + rank_len].to_vec();

        Ok(Self {
            nodes,
            name_data,
            rank_data,
            ext_to_int,
        })
    }

    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }

    #[inline]
    pub fn node(&self, internal_id: u32) -> Option<&TaxonomyNode> {
        self.nodes.get(internal_id as usize)
    }

    #[inline]
    pub fn internal_id(&self, external_id: u64) -> Option<u32> {
        self.ext_to_int.get(&external_id).copied()
    }

    #[inline]
    pub fn external_id(&self, internal_id: u32) -> u64 {
        self.nodes
            .get(internal_id as usize)
            .map(|n| n.external_id)
            .unwrap_or(0)
    }

    #[inline]
    pub fn parent(&self, internal_id: u32) -> u32 {
        self.nodes
            .get(internal_id as usize)
            .map(|n| n.parent_id as u32)
            .unwrap_or(0)
    }

    pub fn name(&self, internal_id: u32) -> &str {
        if internal_id == 0 {
            return "unclassified";
        }
        let Some(node) = self.nodes.get(internal_id as usize) else {
            return "unknown";
        };
        cstr_at(&self.name_data, node.name_offset as usize)
    }

    pub fn rank(&self, internal_id: u32) -> &str {
        if internal_id == 0 {
            return "no rank";
        }
        let Some(node) = self.nodes.get(internal_id as usize) else {
            return "no rank";
        };
        cstr_at(&self.rank_data, node.rank_offset as usize)
    }

    /// True iff `a` is an ancestor of (or equal to) `b` (internal IDs).
    #[inline]
    pub fn is_ancestor(&self, a: u32, mut b: u32) -> bool {
        if a == 0 || b == 0 {
            return false;
        }
        while b > a {
            b = self.parent(b);
        }
        b == a
    }

    /// Lowest common ancestor of two internal IDs (`LCA(x, 0) = x`).
    #[inline]
    pub fn lca(&self, mut a: u32, mut b: u32) -> u32 {
        if a == 0 {
            return b;
        }
        if b == 0 {
            return a;
        }
        while a != b {
            if a > b {
                a = self.parent(a);
            } else {
                b = self.parent(b);
            }
        }
        a
    }

    /// Lineage from `internal_id` up to root (`internal_id = 1`).
    pub fn lineage(&self, mut internal_id: u32) -> Vec<u32> {
        let mut out = Vec::new();
        while internal_id != 0 && (internal_id as usize) < self.nodes.len() {
            out.push(internal_id);
            let p = self.parent(internal_id);
            if p == internal_id {
                break;
            }
            internal_id = p;
        }
        out
    }

    /// Write a standard 6-column Kraken2 `.kreport.tsv` report.
    pub fn write_kreport(
        &self,
        direct_counts: &[u64],
        total_reads: u64,
        writer: &mut impl Write,
    ) -> Result<()> {
        let n = self.nodes.len();
        let mut clade_counts = vec![0u64; n];
        // Parents always have strictly smaller internal IDs in Kraken2 BFS layout!
        for id in (1..n).rev() {
            let d = direct_counts.get(id).copied().unwrap_or(0);
            clade_counts[id] += d;
            let p = self.nodes[id].parent_id as usize;
            if p > 0 && p < n {
                clade_counts[p] += clade_counts[id];
            }
        }

        let denom = total_reads.max(1) as f64;
        let uncl = direct_counts.first().copied().unwrap_or(0);
        if uncl > 0 || total_reads == 0 {
            writeln!(
                writer,
                "{:6.2}\t{}\t{}\tU\t0\tunclassified",
                uncl as f64 * 100.0 / denom,
                uncl,
                uncl
            )?;
        }

        if n > 1 && clade_counts[1] > 0 {
            self.dfs_kreport(
                1,
                0,
                "R",
                0,
                direct_counts,
                &clade_counts,
                denom,
                writer,
            )?;
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn dfs_kreport(
        &self,
        id: usize,
        depth: usize,
        last_major_code: &str,
        sub_rank_offset: usize,
        direct_counts: &[u64],
        clade_counts: &[u64],
        denom: f64,
        writer: &mut impl Write,
    ) -> Result<()> {
        let clade = clade_counts[id];
        if clade == 0 {
            return Ok(());
        }
        let direct = direct_counts.get(id).copied().unwrap_or(0);
        let rank_str = self.rank(id as u32);
        let (code, next_major, next_sub) = rank_to_kreport_code(id, rank_str, last_major_code, sub_rank_offset);

        let indent = "  ".repeat(depth);
        writeln!(
            writer,
            "{:6.2}\t{}\t{}\t{}\t{}\t{}{}",
            clade as f64 * 100.0 / denom,
            clade,
            direct,
            code,
            self.nodes[id].external_id,
            indent,
            self.name(id as u32)
        )?;

        let fc = self.nodes[id].first_child as usize;
        let cc = self.nodes[id].child_count as usize;
        let mut children: Vec<usize> = (fc..fc.saturating_add(cc))
            .filter(|&c| c < self.nodes.len() && clade_counts[c] > 0)
            .collect();
        children.sort_by(|&a, &b| clade_counts[b].cmp(&clade_counts[a]));
        for child in children {
            self.dfs_kreport(
                child,
                depth + 1,
                next_major,
                next_sub,
                direct_counts,
                clade_counts,
                denom,
                writer,
            )?;
        }
        Ok(())
    }
}

fn cstr_at(buf: &[u8], offset: usize) -> &str {
    if offset >= buf.len() {
        return "";
    }
    let slice = &buf[offset..];
    let end = slice.iter().position(|&b| b == 0).unwrap_or(slice.len());
    std::str::from_utf8(&slice[..end]).unwrap_or("")
}

fn rank_to_kreport_code<'a>(
    id: usize,
    rank: &str,
    last_major: &'a str,
    sub_off: usize,
) -> (String, &'a str, usize) {
    if id == 1 {
        return ("R".to_string(), "R", 0);
    }
    let major = match rank {
        "superkingdom" | "domain" => Some("D"),
        "kingdom" => Some("K"),
        "phylum" => Some("P"),
        "class" => Some("C"),
        "order" => Some("O"),
        "family" => Some("F"),
        "genus" => Some("G"),
        "species" => Some("S"),
        _ => None,
    };
    if let Some(m) = major {
        (m.to_string(), m, 0)
    } else {
        let next = sub_off + 1;
        (format!("{last_major}{next}"), last_major, next)
    }
}

/// Memory-mapped Kraken2 Compact Hash Table (`hash.k2d`), supporting both 32-bit
/// (`CompactHashCell`) and 40-bit (`CompactHashCell40`) entries.
pub struct KrakenHashTable {
    mmap: Mmap,
    pub capacity: usize,
    pub size: usize,
    pub key_bits: usize,
    pub value_bits: usize,
    cell_bytes: usize,
    value_mask: u64,
    key_shift: u32,
}

impl KrakenHashTable {
    pub fn open_mmap(path: &Path, preload: bool) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("failed to open '{}'", path.display()))?;
        let mmap = unsafe { Mmap::map(&file)? };
        ensure!(mmap.len() >= 32, "hash.k2d too small ({} bytes)", mmap.len());
        let read_u64 = |off: usize| -> u64 {
            u64::from_le_bytes(mmap[off..off + 8].try_into().unwrap())
        };
        let capacity = read_u64(0) as usize;
        let size = read_u64(8) as usize;
        let key_bits = read_u64(16) as usize;
        let value_bits = read_u64(24) as usize;

        let total_bits = key_bits + value_bits;
        let cell_bytes = match total_bits {
            32 => 4,
            40 => 5,
            other => bail!("unsupported Kraken2 compact hash cell width: {other} bits"),
        };
        ensure!(
            capacity > 0 && key_bits > 0 && value_bits > 0 && value_bits < 32,
            "invalid hash.k2d parameters: cap={capacity} kb={key_bits} vb={value_bits}"
        );
        let expected = 32usize
            .checked_add(capacity.checked_mul(cell_bytes).context("capacity overflow")?)
            .context("hash.k2d size overflow")?;
        ensure!(
            mmap.len() == expected,
            "hash.k2d size mismatch: {} bytes != expected {} (cap={capacity}, cell={cell_bytes}B)",
            mmap.len(),
            expected
        );

        if preload {
            // Best-effort sequential page-in without requiring unsafe syscalls on macOS
            let mut checksum = 0u8;
            for chunk in mmap.chunks(4096) {
                checksum ^= chunk[0];
            }
            std::hint::black_box(checksum);
        }

        let value_mask = (1u64 << value_bits) - 1;
        let key_shift = (64 - key_bits) as u32;

        Ok(Self {
            mmap,
            capacity,
            size,
            key_bits,
            value_bits,
            cell_bytes,
            value_mask,
            key_shift,
        })
    }

    #[inline(always)]
    fn read_cell(&self, idx: usize) -> (u64, u32) {
        let base = 32 + idx * self.cell_bytes;
        if self.cell_bytes == 4 {
            let data = u32::from_le_bytes(self.mmap[base..base + 4].try_into().unwrap());
            let val = (data as u64 & self.value_mask) as u32;
            let key = (data >> self.value_bits) as u64;
            (key, val)
        } else {
            let a = u32::from_le_bytes(self.mmap[base..base + 4].try_into().unwrap());
            let b = self.mmap[base + 4] as u64;
            let val = (a as u64 & self.value_mask) as u32;
            let key_a_bits = 32 - self.value_bits;
            let key = ((a >> self.value_bits) as u64) | (b << key_a_bits);
            (key, val)
        }
    }

    /// Look up a minimizer key using Kraken2's exact double-hash probing scheme.
    #[inline]
    pub fn get(&self, minimizer: u64) -> Option<u32> {
        let hc = murmur_hash3(minimizer);
        let compacted_key = hc >> self.key_shift;
        let cap = self.capacity;
        let mut idx = (hc as usize) % cap;
        let first_idx = idx;
        let mut step = 0usize;

        loop {
            let (cell_key, cell_val) = self.read_cell(idx);
            if cell_val == 0 {
                return None;
            }
            if cell_key == compacted_key {
                return Some(cell_val);
            }
            if step == 0 {
                step = ((hc >> 8) | 1) as usize;
            }
            idx = (idx + step) % cap;
            if idx == first_idx {
                return None;
            }
        }
    }
}

/// Complete memory-mapped Kraken2 database (`opts.k2d`, `taxo.k2d`, `hash.k2d`).
/// Thread-safe (`Send + Sync`) for lock-free Rayon classification.
pub struct KrakenDb {
    pub opts: KrakenOptions,
    pub taxo: KrakenTaxonomy,
    pub hash: KrakenHashTable,
}

impl KrakenDb {
    pub fn open(dir: &Path, preload: bool) -> Result<Self> {
        let opts = KrakenOptions::load(&dir.join("opts.k2d"))?;
        let taxo = KrakenTaxonomy::load(&dir.join("taxo.k2d"))?;
        let hash = KrakenHashTable::open_mmap(&dir.join("hash.k2d"), preload)?;
        Ok(Self { opts, taxo, hash })
    }

    pub fn classify_single(
        &self,
        seq: &[u8],
        confidence: f64,
        min_hit_groups: u32,
    ) -> TaxClassification {
        let mut hit_counts: HashMap<u32, u32> = HashMap::new();
        let mut total_kmers = 0u32;
        let mut hit_groups = 0u32;
        let mut prev_mm = u64::MAX;

        self.scan_mate(
            seq,
            &mut hit_counts,
            &mut total_kmers,
            &mut hit_groups,
            &mut prev_mm,
        );
        self.finalize_classification(hit_counts, total_kmers, hit_groups, confidence, min_hit_groups)
    }

    pub fn classify_paired(
        &self,
        seq1: &[u8],
        seq2: &[u8],
        confidence: f64,
        min_hit_groups: u32,
    ) -> TaxClassification {
        let mut hit_counts: HashMap<u32, u32> = HashMap::new();
        let mut total_kmers = 0u32;
        let mut hit_groups = 0u32;
        let mut prev_mm = u64::MAX;

        self.scan_mate(
            seq1,
            &mut hit_counts,
            &mut total_kmers,
            &mut hit_groups,
            &mut prev_mm,
        );
        // MATE_PAIR_BORDER_TAXON resets repeated-minimizer tracking
        prev_mm = u64::MAX;
        self.scan_mate(
            seq2,
            &mut hit_counts,
            &mut total_kmers,
            &mut hit_groups,
            &mut prev_mm,
        );
        self.finalize_classification(hit_counts, total_kmers, hit_groups, confidence, min_hit_groups)
    }

    pub fn classify_item(
        &self,
        item: &ReadItem,
        confidence: f64,
        min_hit_groups: u32,
    ) -> TaxClassification {
        match item {
            ReadItem::Single(r) => self.classify_single(&r.seq, confidence, min_hit_groups),
            ReadItem::Paired(r1, r2) => {
                self.classify_paired(&r1.seq, &r2.seq, confidence, min_hit_groups)
            }
        }
    }

    fn scan_mate(
        &self,
        seq: &[u8],
        hit_counts: &mut HashMap<u32, u32>,
        total_kmers: &mut u32,
        hit_groups: &mut u32,
        prev_mm: &mut u64,
    ) {
        let mut scanner = KrakenMinimizerScanner::new(
            self.opts.k,
            self.opts.l,
            self.opts.spaced_seed_mask,
            self.opts.toggle_mask,
            self.opts.revcom_version,
        );
        scanner.load_sequence(seq);

        let min_hash = self.opts.minimum_acceptable_hash_value;
        while let Some((mm, is_ambig)) = scanner.next_minimizer() {
            *total_kmers += 1;
            if is_ambig {
                // Ambiguous span does NOT reset prev_mm (matches classify.cc)
                continue;
            }
            if min_hash > 0 && murmur_hash3(mm) < min_hash {
                *prev_mm = u64::MAX;
                continue;
            }
            let repeat = mm == *prev_mm;
            *prev_mm = mm;
            if let Some(taxid) = self.hash.get(mm) {
                *hit_counts.entry(taxid).or_insert(0) += 1;
                if !repeat {
                    *hit_groups += 1;
                }
            }
        }
    }

    fn finalize_classification(
        &self,
        hit_counts: HashMap<u32, u32>,
        total_kmers: u32,
        hit_groups: u32,
        confidence: f64,
        min_hit_groups: u32,
    ) -> TaxClassification {
        let call = self.resolve_tree(&hit_counts, total_kmers as usize, confidence);
        let final_call = if call != 0 && hit_groups < min_hit_groups {
            0
        } else {
            call
        };
        let total_hits: u32 = if final_call != 0 {
            hit_counts
                .iter()
                .filter(|(&t, _)| self.taxo.is_ancestor(final_call, t))
                .map(|(_, &c)| c)
                .sum()
        } else {
            0
        };
        let conf_val = if total_kmers > 0 {
            total_hits as f64 / total_kmers as f64
        } else {
            0.0
        };
        TaxClassification {
            classified: final_call != 0,
            internal_taxid: final_call,
            external_taxid: self.taxo.external_id(final_call),
            confidence: conf_val,
            hit_groups,
            total_kmers,
        }
    }

    /// Exact port of Kraken2 `ResolveTree` scoring and confidence fallback.
    fn resolve_tree(
        &self,
        hit_counts: &HashMap<u32, u32>,
        total_minimizers: usize,
        confidence_threshold: f64,
    ) -> u32 {
        if hit_counts.is_empty() {
            return 0;
        }
        let required_score = (confidence_threshold * total_minimizers as f64).ceil() as u32;
        if hit_counts.len() == 1 {
            let (&t, &c) = hit_counts.iter().next().unwrap();
            return if t != 0 && c >= required_score { t } else { 0 };
        }

        let mut max_taxon = 0u32;
        let mut max_score = 0u32;
        for (&taxon, &count) in hit_counts {
            let mut score = if taxon != 0 { count } else { 0 };
            let mut anc = self.taxo.parent(taxon);
            while anc != 0 {
                if let Some(&ac) = hit_counts.get(&anc) {
                    score += ac;
                }
                anc = self.taxo.parent(anc);
            }
            if score > max_score {
                max_score = score;
                max_taxon = taxon;
            } else if score == max_score {
                max_taxon = self.taxo.lca(max_taxon, taxon);
            }
        }

        let direct_at_max = hit_counts.get(&max_taxon).copied().unwrap_or(0);
        if max_taxon == 0 || direct_at_max >= required_score {
            return max_taxon;
        }

        // Confidence fallback up the lineage of max_taxon
        let mut lineage = self.taxo.lineage(max_taxon);
        // `lineage` is strictly decreasing internal IDs (leaf -> root)
        let mut buckets = vec![0u32; lineage.len()];
        for (&t, &c) in hit_counts {
            if t == 0 {
                continue;
            }
            let inter = self.taxo.lca(max_taxon, t);
            if let Ok(idx) = lineage.binary_search_by(|probe| inter.cmp(probe)) {
                buckets[idx] += c;
            }
        }
        let _ = &mut lineage;
        let mut running = 0u32;
        for (i, &b) in buckets.iter().enumerate() {
            running += b;
            if running >= required_score {
                return lineage[i];
            }
        }
        0
    }
}

/// Exact port of Kraken2's `MinimizerScanner` for DNA sequences.
struct KrakenMinimizerScanner<'a> {
    seq: &'a [u8],
    k: usize,
    l: usize,
    str_pos: usize,
    spaced_seed_mask: u64,
    toggle_mask: u64,
    lmer: u64,
    lmer_mask: u64,
    last_minimizer: u64,
    loaded_ch: usize,
    queue: VecDeque<(u64, isize)>,
    queue_pos: isize,
    last_ambig: u64,
    revcom_version: i32,
}

impl<'a> KrakenMinimizerScanner<'a> {
    fn new(
        k: usize,
        l: usize,
        spaced_seed_mask: u64,
        toggle_mask: u64,
        revcom_version: i32,
    ) -> Self {
        let lmer_mask = (1u64 << (2 * l)) - 1;
        Self {
            seq: &[],
            k,
            l,
            str_pos: 0,
            spaced_seed_mask,
            toggle_mask: toggle_mask & lmer_mask,
            lmer: 0,
            lmer_mask,
            last_minimizer: u64::MAX,
            loaded_ch: 0,
            queue: VecDeque::with_capacity(k.saturating_sub(l) + 4),
            queue_pos: 0,
            last_ambig: 0,
            revcom_version,
        }
    }

    fn load_sequence(&mut self, seq: &'a [u8]) {
        self.seq = seq;
        self.str_pos = if seq.len() + 1 < self.l { seq.len() } else { 0 };
        self.queue.clear();
        self.queue_pos = 0;
        self.loaded_ch = 0;
        self.last_minimizer = u64::MAX;
        self.last_ambig = 0;
        self.lmer = 0;
    }

    #[inline(always)]
    fn revcom(&self, mut kmer: u64) -> u64 {
        kmer = ((kmer & 0xCCCC_CCCC_CCCC_CCCC) >> 2) | ((kmer & 0x3333_3333_3333_3333) << 2);
        kmer = ((kmer & 0xF0F0_F0F0_F0F0_F0F0) >> 4) | ((kmer & 0x0F0F_0F0F_0F0F_0F0F) << 4);
        kmer = ((kmer & 0xFF00_FF00_FF00_FF00) >> 8) | ((kmer & 0x00FF_00FF_00FF_00FF) << 8);
        kmer = ((kmer & 0xFFFF_0000_FFFF_0000) >> 16) | ((kmer & 0x0000_FFFF_0000_FFFF) << 16);
        kmer = (kmer >> 32) | (kmer << 32);
        if self.revcom_version == 0 {
            (!kmer) & self.lmer_mask
        } else {
            ((!kmer) >> (64 - self.l * 2)) & self.lmer_mask
        }
    }

    #[inline]
    fn is_ambiguous(&self) -> bool {
        self.queue_pos < (self.k - self.l) as isize || self.last_ambig != 0
    }

    fn next_minimizer(&mut self) -> Option<(u64, bool)> {
        let len = self.seq.len();
        if self.str_pos >= len {
            return None;
        }
        let window = (self.k - self.l) as isize;
        let mut changed = false;

        while !changed {
            if self.loaded_ch == self.l {
                self.loaded_ch -= 1;
            }
            while self.loaded_ch < self.l && self.str_pos < len {
                self.loaded_ch += 1;
                self.lmer <<= 2;
                self.last_ambig <<= 2;
                let b = self.seq[self.str_pos];
                self.str_pos += 1;
                let code = match b {
                    b'A' | b'a' => Some(0u64),
                    b'C' | b'c' => Some(1u64),
                    b'G' | b'g' => Some(2u64),
                    b'T' | b't' => Some(3u64),
                    _ => None,
                };
                if let Some(c) = code {
                    self.lmer |= c;
                } else {
                    self.queue.clear();
                    self.queue_pos = 0;
                    self.lmer = 0;
                    self.loaded_ch = 0;
                    self.last_ambig |= 3;
                }
                self.lmer &= self.lmer_mask;
                self.last_ambig &= self.lmer_mask;

                if self.str_pos >= self.k && self.loaded_ch < self.l {
                    return Some((self.last_minimizer, self.is_ambiguous()));
                }
            }
            if self.loaded_ch < self.l {
                return None;
            }

            let rc = self.revcom(self.lmer);
            let mut canonical = if self.lmer < rc { self.lmer } else { rc };
            if self.spaced_seed_mask != 0 {
                canonical &= self.spaced_seed_mask;
            }
            let candidate = canonical ^ self.toggle_mask;
            if self.k == self.l {
                self.last_minimizer = candidate ^ self.toggle_mask;
                return Some((self.last_minimizer, self.is_ambiguous()));
            }

            while let Some(&(back_cand, _)) = self.queue.back() {
                if back_cand > candidate {
                    self.queue.pop_back();
                } else {
                    break;
                }
            }
            if self.queue.is_empty() && self.queue_pos >= window {
                changed = true;
            }
            self.queue.push_back((candidate, self.queue_pos));
            if let Some(&(_, front_pos)) = self.queue.front() {
                if front_pos < self.queue_pos - window {
                    self.queue.pop_front();
                    changed = true;
                }
            }
            if self.queue_pos == window {
                changed = true;
            }
            self.queue_pos += 1;

            if self.str_pos >= self.k {
                break;
            }
        }

        let front = self.queue.front()?;
        self.last_minimizer = front.0 ^ self.toggle_mask;
        Some((self.last_minimizer, self.is_ambiguous()))
    }
}

/// Classification result for a single read or paired fragment.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct TaxClassification {
    pub classified: bool,
    pub internal_taxid: u32,
    pub external_taxid: u64,
    pub confidence: f64,
    pub hit_groups: u32,
    pub total_kmers: u32,
}

/// Filtering policy for non-model-safe taxonomic decontamination.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum FilterMode {
    Decontaminate,
    RetainClade,
}

impl Default for FilterMode {
    fn default() -> Self {
        Self::Decontaminate
    }
}

/// Named bucket rule routing matching external taxIDs (and descendants) to a partition sink.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PartitionRule {
    pub name: String,
    pub external_taxids: Vec<u64>,
}

/// Routing policy for a classified read.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PartitionPolicy {
    pub mode: FilterMode,
    pub target_taxid: Option<u64>,
    pub exclude_taxids: Vec<u64>,
    pub keep_unclassified: bool,
    pub confidence: f64,
    pub min_hit_groups: u32,
    pub rules: Vec<PartitionRule>,
}

impl Default for PartitionPolicy {
    fn default() -> Self {
        Self {
            mode: FilterMode::Decontaminate,
            target_taxid: None,
            exclude_taxids: DEFAULT_EXCLUDE_TAXIDS.to_vec(),
            keep_unclassified: true,
            confidence: 0.05,
            min_hit_groups: 2,
            rules: Vec::new(),
        }
    }
}

/// Routing destination emitted by [`PartitionRouter`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RouteDecision {
    Endogenous,
    Partition(String),
    DiscardContaminant,
}

/// Pre-resolved internal taxID routing table for fast per-read partitioning.
pub struct PartitionRouter {
    mode: FilterMode,
    target_internal: Option<u32>,
    exclude_internals: HashSet<u32>,
    keep_unclassified: bool,
    rules: Vec<(String, Vec<u32>)>,
}

impl PartitionRouter {
    pub fn build(db: &KrakenDb, policy: &PartitionPolicy) -> Self {
        let target_internal = policy.target_taxid.and_then(|t| db.taxo.internal_id(t));
        let mut exclude_internals = HashSet::new();
        for &ext in &policy.exclude_taxids {
            let Some(ei) = db.taxo.internal_id(ext) else {
                continue;
            };
            // Never exclude an ancestor or descendant of target_taxid!
            if let Some(ti) = target_internal {
                if db.taxo.is_ancestor(ei, ti) || db.taxo.is_ancestor(ti, ei) {
                    continue;
                }
            }
            exclude_internals.insert(ei);
        }
        let rules = policy
            .rules
            .iter()
            .map(|r| {
                let ints: Vec<u32> = r
                    .external_taxids
                    .iter()
                    .filter_map(|&ext| db.taxo.internal_id(ext))
                    .collect();
                (r.name.clone(), ints)
            })
            .collect();

        Self {
            mode: policy.mode,
            target_internal,
            exclude_internals,
            keep_unclassified: policy.keep_unclassified,
            rules,
        }
    }

    pub fn route(&self, db: &KrakenDb, class: &TaxClassification) -> RouteDecision {
        if !class.classified {
            return if self.keep_unclassified || self.mode == FilterMode::Decontaminate {
                RouteDecision::Endogenous
            } else {
                RouteDecision::DiscardContaminant
            };
        }

        let tid = class.internal_taxid;

        // Named partition buckets take priority (for explicit clade extraction)
        for (name, taxids) in &self.rules {
            if taxids.iter().any(|&anc| db.taxo.is_ancestor(anc, tid)) {
                return RouteDecision::Partition(name.clone());
            }
        }

        match self.mode {
            FilterMode::Decontaminate => {
                if let Some(target) = self.target_internal {
                    if db.taxo.is_ancestor(target, tid) || db.taxo.is_ancestor(tid, target) {
                        return RouteDecision::Endogenous;
                    }
                }
                if self
                    .exclude_internals
                    .iter()
                    .any(|&ex| db.taxo.is_ancestor(ex, tid))
                {
                    RouteDecision::DiscardContaminant
                } else {
                    RouteDecision::Endogenous
                }
            }
            FilterMode::RetainClade => {
                if let Some(target) = self.target_internal {
                    if db.taxo.is_ancestor(target, tid) {
                        RouteDecision::Endogenous
                    } else {
                        RouteDecision::DiscardContaminant
                    }
                } else {
                    RouteDecision::Endogenous
                }
            }
        }
    }
}

/// Mergeable classification statistics and direct per-internal-taxid counts.
#[derive(Debug, Clone, Default)]
pub struct TaxStats {
    pub total_items: u64,
    pub classified_items: u64,
    pub endogenous_items: u64,
    pub contaminant_items: u64,
    pub direct_counts: Vec<u64>,
    pub partition_counts: HashMap<String, u64>,
}

impl TaxStats {
    pub fn new(node_count: usize) -> Self {
        Self {
            direct_counts: vec![0; node_count],
            ..Default::default()
        }
    }

    pub fn record(&mut self, class: &TaxClassification, route: &RouteDecision) {
        self.total_items += 1;
        if class.classified {
            self.classified_items += 1;
        }
        let idx = class.internal_taxid as usize;
        if idx < self.direct_counts.len() {
            self.direct_counts[idx] += 1;
        }
        match route {
            RouteDecision::Endogenous => self.endogenous_items += 1,
            RouteDecision::DiscardContaminant => self.contaminant_items += 1,
            RouteDecision::Partition(name) => {
                self.contaminant_items += 1;
                *self.partition_counts.entry(name.clone()).or_insert(0) += 1;
            }
        }
    }

    pub fn merge(&mut self, other: &Self) {
        self.total_items += other.total_items;
        self.classified_items += other.classified_items;
        self.endogenous_items += other.endogenous_items;
        self.contaminant_items += other.contaminant_items;
        if self.direct_counts.len() < other.direct_counts.len() {
            self.direct_counts.resize(other.direct_counts.len(), 0);
        }
        for (i, &c) in other.direct_counts.iter().enumerate() {
            self.direct_counts[i] += c;
        }
        for (k, &v) in &other.partition_counts {
            *self.partition_counts.entry(k.clone()).or_insert(0) += v;
        }
    }
}

/// Test helper: build a valid minimal `{opts,taxo,hash}.k2d` Kraken2 database in `dir`.
#[cfg(test)]
pub fn write_synthetic_k2db(
    dir: &Path,
    k: usize,
    l: usize,
    entries: &[(Vec<u8>, u32)], // (reference_seq, internal_taxid)
) -> Result<()> {
    std::fs::create_dir_all(dir)?;
    let opts = KrakenOptions {
        k,
        l,
        spaced_seed_mask: 0,
        toggle_mask: DEFAULT_TOGGLE_MASK,
        dna_db: true,
        minimum_acceptable_hash_value: 0,
        revcom_version: 1,
        db_version: 0,
        db_type: 0,
    };
    std::fs::write(dir.join("opts.k2d"), opts.to_bytes())?;

    // Build minimal 5-node taxonomy:
    // 0: invalid
    // 1: root (ext 1)
    // 2: Viruses (ext 10239, parent 1)
    // 3: Bacteria (ext 2, parent 1)
    // 4: Eukaryota (ext 2759, parent 1)
    let names = ["", "root", "Viruses", "Bacteria", "Eukaryota"];
    let ranks = ["no rank", "acellular root", "domain"];
    let mut name_data = Vec::new();
    let mut name_offs = Vec::new();
    for nm in &names {
        name_offs.push(name_data.len() as u64);
        name_data.extend_from_slice(nm.as_bytes());
        name_data.push(0);
    }
    let mut rank_data = Vec::new();
    let mut rank_offs = Vec::new();
    for rk in &ranks {
        rank_offs.push(rank_data.len() as u64);
        rank_data.extend_from_slice(rk.as_bytes());
        rank_data.push(0);
    }

    let nodes = [
        (0u64, 0, 0, 0, 0, 0, 0),
        (0, 2, 3, name_offs[1], rank_offs[0], 1, 0),
        (1, 5, 0, name_offs[2], rank_offs[1], 10239, 0),
        (1, 5, 0, name_offs[3], rank_offs[2], 2, 0),
        (1, 5, 0, name_offs[4], rank_offs[2], 2759, 0),
    ];

    let mut taxo_buf = Vec::new();
    taxo_buf.extend_from_slice(TAXO_MAGIC);
    taxo_buf.extend_from_slice(&(nodes.len() as u64).to_le_bytes());
    taxo_buf.extend_from_slice(&(name_data.len() as u64).to_le_bytes());
    taxo_buf.extend_from_slice(&(rank_data.len() as u64).to_le_bytes());
    for n in &nodes {
        for v in [n.0, n.1, n.2, n.3, n.4, n.5, n.6] {
            taxo_buf.extend_from_slice(&v.to_le_bytes());
        }
    }
    taxo_buf.extend_from_slice(&name_data);
    taxo_buf.extend_from_slice(&rank_data);
    std::fs::write(dir.join("taxo.k2d"), taxo_buf)?;

    // Build compact hash table (32-bit cells: key_bits=24, value_bits=8)
    let key_bits = 24usize;
    let value_bits = 8usize;
    let mut kv: HashMap<u64, u32> = HashMap::new();
    for (seq, tid) in entries {
        let mut sc = KrakenMinimizerScanner::new(k, l, 0, DEFAULT_TOGGLE_MASK, 1);
        sc.load_sequence(seq);
        while let Some((mm, is_ambig)) = sc.next_minimizer() {
            if !is_ambig {
                kv.insert(mm, *tid);
            }
        }
    }
    let capacity = (kv.len() * 4).max(64);
    let mut cells = vec![0u32; capacity];
    let val_mask = (1u32 << value_bits) - 1;
    for (&mm, &tid) in &kv {
        let hc = murmur_hash3(mm);
        let ck = (hc >> (64 - key_bits)) as u32;
        let mut idx = (hc as usize) % capacity;
        let step = ((hc >> 8) | 1) as usize;
        while (cells[idx] & val_mask) != 0 {
            idx = (idx + step) % capacity;
        }
        cells[idx] = (ck << value_bits) | (tid & val_mask);
    }

    let mut hash_buf = Vec::with_capacity(32 + capacity * 4);
    hash_buf.extend_from_slice(&(capacity as u64).to_le_bytes());
    hash_buf.extend_from_slice(&(kv.len() as u64).to_le_bytes());
    hash_buf.extend_from_slice(&(key_bits as u64).to_le_bytes());
    hash_buf.extend_from_slice(&(value_bits as u64).to_le_bytes());
    for c in cells {
        hash_buf.extend_from_slice(&c.to_le_bytes());
    }
    std::fs::write(dir.join("hash.k2d"), hash_buf)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fetch::ReadRecord;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn random_dna(rng: &mut ChaCha8Rng, len: usize) -> Vec<u8> {
        const B: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| B[rng.random_range(0..4)]).collect()
    }

    #[test]
    fn test_synthetic_k2db_classify_route_and_kreport() {
        let mut rng = ChaCha8Rng::seed_from_u64(505);
        let viral = random_dna(&mut rng, 150);
        let bact = random_dna(&mut rng, 150);
        let plant = random_dna(&mut rng, 150);

        let dir = tempfile::tempdir().unwrap();
        write_synthetic_k2db(dir.path(), 25, 21, &[(viral.clone(), 2), (bact.clone(), 3)]).unwrap();

        let db = KrakenDb::open(dir.path(), false).unwrap();
        let c_v = db.classify_single(&viral, 0.05, 2);
        assert!(c_v.classified);
        assert_eq!(c_v.external_taxid, 10239);

        let c_b = db.classify_single(&bact, 0.05, 2);
        assert!(c_b.classified);
        assert_eq!(c_b.external_taxid, 2);

        let c_p = db.classify_single(&plant, 0.05, 2);
        assert!(!c_p.classified);

        let policy = PartitionPolicy {
            mode: FilterMode::Decontaminate,
            target_taxid: Some(2759),
            exclude_taxids: vec![2, 10239],
            keep_unclassified: true,
            confidence: 0.05,
            min_hit_groups: 2,
            rules: vec![PartitionRule {
                name: "viruses".to_string(),
                external_taxids: vec![10239],
            }],
        };
        let router = PartitionRouter::build(&db, &policy);
        assert_eq!(router.route(&db, &c_v), RouteDecision::Partition("viruses".to_string()));
        assert_eq!(router.route(&db, &c_b), RouteDecision::DiscardContaminant);
        assert_eq!(router.route(&db, &c_p), RouteDecision::Endogenous);

        // Paired-end classification
        let c_pe = db.classify_item(
            &ReadItem::Paired(
                ReadRecord { id: b"p".to_vec(), seq: viral[..80].to_vec(), qual: vec![b'I'; 80] },
                ReadRecord { id: b"p".to_vec(), seq: viral[70..].to_vec(), qual: vec![b'I'; 80] },
            ),
            0.05,
            2,
        );
        assert_eq!(c_pe.external_taxid, 10239);

        // kreport output
        let mut tstats = TaxStats::new(db.taxo.node_count());
        tstats.record(&c_v, &RouteDecision::Partition("viruses".to_string()));
        tstats.record(&c_b, &RouteDecision::DiscardContaminant);
        tstats.record(&c_p, &RouteDecision::Endogenous);
        let mut report = Vec::new();
        db.taxo.write_kreport(&tstats.direct_counts, tstats.total_items, &mut report).unwrap();
        let rep_str = String::from_utf8(report).unwrap();
        assert!(rep_str.contains("unclassified"));
        assert!(rep_str.contains("Viruses"));
        assert!(rep_str.contains("Bacteria"));
    }

    #[test]
    fn test_real_k2_viral_db_load_and_query() {
        let db_dir = Path::new("/Users/cg/cannabaceae/ARRG/code/arrg-suite/test_data/k2_viral");
        if !db_dir.join("hash.k2d").exists() {
            return;
        }
        let db = KrakenDb::open(db_dir, false).unwrap();
        assert_eq!(db.opts.k, 35);
        assert_eq!(db.opts.l, 31);
        assert!(db.opts.dna_db);
        assert!(db.taxo.node_count() > 30_000);
        let v_int = db.taxo.internal_id(10239).expect("Viruses taxid 10239 missing");
        assert_eq!(db.taxo.name(v_int), "Viruses");
        assert_eq!(db.hash.size, 116_395_863);
        assert_eq!(db.hash.key_bits + db.hash.value_bits, 32);

        // Synthetic random DNA should remain unclassified against k2_viral
        let mut rng = ChaCha8Rng::seed_from_u64(909);
        let rand_seq = random_dna(&mut rng, 150);
        let c = db.classify_single(&rand_seq, 0.05, 2);
        assert!(!c.classified, "random sequence falsely classified as {}", c.external_taxid);

        // Real RefSeq viral genomes (PhiX174 & TMV) must classify accurately under Viruses (10239)
        let load_fa_seq = |p: &Path| -> Vec<u8> {
            std::fs::read_to_string(p)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('>'))
                .flat_map(|l| l.trim().as_bytes().iter().copied())
                .collect()
        };
        let phix_path = Path::new("/Users/cg/cannabaceae/ARRG/code/arrg-suite/test_data/phix174.fa");
        let tmv_path = Path::new("/Users/cg/cannabaceae/ARRG/code/arrg-suite/test_data/tmv.fa");
        let vir_int = db.taxo.internal_id(10239).unwrap();

        if phix_path.exists() {
            let phix = load_fa_seq(phix_path);
            let c_phix = db.classify_single(&phix[100..250], 0.05, 2);
            assert!(c_phix.classified, "PhiX174 150bp read was unclassified!");
            assert!(
                db.taxo.is_ancestor(vir_int, c_phix.internal_taxid),
                "PhiX174 classified as {} (not under Viruses 10239)",
                c_phix.external_taxid
            );
            let phix_sp = db.taxo.internal_id(10847).unwrap();
            assert!(
                db.taxo.is_ancestor(phix_sp, c_phix.internal_taxid),
                "PhiX174 classified as {} (expected Sinsheimervirus phiX174 10847/2886930)",
                c_phix.external_taxid
            );
        }

        if tmv_path.exists() {
            let tmv = load_fa_seq(tmv_path);
            let c_tmv = db.classify_single(&tmv[200..350], 0.05, 2);
            assert!(c_tmv.classified, "TMV 150bp read was unclassified!");
            assert!(
                db.taxo.is_ancestor(vir_int, c_tmv.internal_taxid),
                "TMV classified as {} (not under Viruses 10239)",
                c_tmv.external_taxid
            );
            let tmv_sp = db.taxo.internal_id(12242).unwrap();
            assert!(
                db.taxo.is_ancestor(tmv_sp, c_tmv.internal_taxid),
                "TMV classified as {} (expected Tobacco mosaic virus 12242)",
                c_tmv.external_taxid
            );
        }
    }
}
