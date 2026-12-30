//! Native Pilot-Table Partitioned Static MPHF (`FrozenCatalogDict`) inspired by PTRHash.
//!
//! Uses `xxhash_rust::xxh3` 128-bit hashing, descending-size bucket sorting, 8-bit
//! pilot search against an occupancy bitset, a compact free-slot remap table, 16-bit
//! fingerprints, packed 64-bit [`SlotPayload`] records, and zero-copy `memmap2` I/O.

use anyhow::{bail, Context, Result};
use bitvec::prelude::*;
use bytemuck::{Pod, Zeroable};
use memmap2::Mmap;
use serde::{Deserialize, Serialize};
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use xxhash_rust::xxh3::{xxh3_128_with_seed, xxh3_64_with_seed};

pub const IS_CORE_ANCHOR: u8 = 1 << 0;
pub const IS_ORGANELLAR: u8 = 1 << 1;
pub const IS_CONTAMINANT: u8 = 1 << 2;
pub const IS_JUNCTION: u8 = 1 << 3;

const MAGIC: &[u8; 8] = b"ARRGMPHF";
const FORMAT_VERSION: u32 = 1;
const HEADER_SIZE: usize = 64;

/// Packed 64-bit payload stored per catalog k-mer slot.
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Pod, Zeroable, Serialize, Deserialize)]
pub struct SlotPayload {
    pub locus_id: u32,
    pub block_idx: u16,
    pub allele_idx: u8,
    pub flags: u8,
}

impl SlotPayload {
    #[inline]
    pub const fn new(locus_id: u32, allele_idx: u8, block_idx: u16, flags: u8) -> Self {
        Self {
            locus_id,
            block_idx,
            allele_idx,
            flags,
        }
    }

    #[inline]
    pub const fn is_core_anchor(&self) -> bool {
        (self.flags & IS_CORE_ANCHOR) != 0
    }

    #[inline]
    pub const fn is_organellar(&self) -> bool {
        (self.flags & IS_ORGANELLAR) != 0
    }

    #[inline]
    pub const fn is_contaminant(&self) -> bool {
        (self.flags & IS_CONTAMINANT) != 0
    }

    #[inline]
    pub const fn is_junction(&self) -> bool {
        (self.flags & IS_JUNCTION) != 0
    }

    #[inline]
    pub fn to_u64(self) -> u64 {
        u64::from_le_bytes(bytemuck::bytes_of(&self).try_into().unwrap())
    }

    #[inline]
    pub fn from_u64(v: u64) -> Self {
        *bytemuck::from_bytes(&v.to_le_bytes())
    }
}

/// 256 deterministic 64-bit pilot mixing constants.
const PILOT_MIX: [u64; 256] = {
    let mut table = [0u64; 256];
    let mut i = 0usize;
    let mut state = 0x243f_6a88_85a3_08d3u64;
    while i < 256 {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        table[i] = z ^ (z >> 31);
        i += 1;
    }
    table
};

#[inline(always)]
fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline(always)]
fn fast_range(val: u64, bound: usize) -> usize {
    ((val as u128 * bound as u128) >> 64) as usize
}

#[inline(always)]
fn fingerprint16(h2: u64) -> u16 {
    (h2 >> 48) as u16
}

enum DictBacking {
    Owned {
        pilots: Vec<u8>,
        remap: Vec<u32>,
        fingerprints: Vec<u16>,
        payloads: Vec<SlotPayload>,
    },
    Mmap {
        mmap: Mmap,
        pilots_off: usize,
        remap_off: usize,
        fp_off: usize,
        payloads_off: usize,
    },
}

/// Static partitioned minimal perfect hash dictionary with 16-bit fingerprints
/// and zero-copy `memmap2` loading.
pub struct FrozenCatalogDict {
    kmer_len: u8,
    key_bytes: u8,
    seed: u64,
    num_keys: usize,
    num_buckets: usize,
    table_slots: usize,
    remap_len: usize,
    backing: DictBacking,
}

impl std::fmt::Debug for FrozenCatalogDict {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FrozenCatalogDict")
            .field("kmer_len", &self.kmer_len)
            .field("key_bytes", &self.key_bytes)
            .field("num_keys", &self.num_keys)
            .field("num_buckets", &self.num_buckets)
            .field("table_slots", &self.table_slots)
            .finish()
    }
}

impl FrozenCatalogDict {
    /// Build a `FrozenCatalogDict` from unique `(u64 canonical_kmer, SlotPayload)` entries.
    pub fn build(kmer_len: u8, entries: &[(u64, SlotPayload)]) -> Result<Self> {
        Self::build_internal(kmer_len, 8, entries.len(), |i| {
            (entries[i].0.to_le_bytes().to_vec(), entries[i].1)
        })
    }

    /// Build a `FrozenCatalogDict` from unique `(u128 canonical_kmer, SlotPayload)` entries.
    pub fn build_u128(kmer_len: u8, entries: &[(u128, SlotPayload)]) -> Result<Self> {
        Self::build_internal(kmer_len, 16, entries.len(), |i| {
            (entries[i].0.to_le_bytes().to_vec(), entries[i].1)
        })
    }

    fn build_internal<F>(
        kmer_len: u8,
        key_bytes: u8,
        num_keys: usize,
        get_entry: F,
    ) -> Result<Self>
    where
        F: Fn(usize) -> (Vec<u8>, SlotPayload),
    {
        if num_keys == 0 {
            return Ok(Self {
                kmer_len,
                key_bytes,
                seed: 0,
                num_keys: 0,
                num_buckets: 0,
                table_slots: 0,
                remap_len: 0,
                backing: DictBacking::Owned {
                    pilots: Vec::new(),
                    remap: Vec::new(),
                    fingerprints: Vec::new(),
                    payloads: Vec::new(),
                },
            });
        }

        // Average ~2.8 keys per bucket -> fast pilot search with 8-bit pilots.
        let num_buckets = ((num_keys as f64) / 2.8).ceil().max(1.0) as usize;
        let mut load_factor = 0.91f64;

        for attempt in 0..32u64 {
            let seed = 0x517c_c1b7_2722_0a95u64.wrapping_add(attempt.wrapping_mul(0x9e37_79b9));
            if attempt > 0 && attempt % 4 == 0 {
                load_factor = (load_factor - 0.03).max(0.75);
            }
            let table_slots = ((num_keys as f64 / load_factor).ceil() as usize).max(num_keys + 16);

            // Bucket assignment
            let mut bucket_items: Vec<Vec<(u64, u16, SlotPayload, usize)>> =
                vec![Vec::new(); num_buckets];
            for i in 0..num_keys {
                let (kb, payload) = get_entry(i);
                let h = xxh3_128_with_seed(&kb, seed);
                let h1 = (h >> 64) as u64;
                let h2 = h as u64;
                let b = fast_range(h1, num_buckets);
                bucket_items[b].push((h2, fingerprint16(h2), payload, i));
            }

            // Detect duplicate keys inside same bucket
            let mut dup_found = false;
            for bvec in &bucket_items {
                if bvec.len() > 1 {
                    for a in 0..bvec.len() {
                        for c in (a + 1)..bvec.len() {
                            if bvec[a].0 == bvec[c].0 && get_entry(bvec[a].3).0 == get_entry(bvec[c].3).0
                            {
                                dup_found = true;
                                break;
                            }
                        }
                        if dup_found {
                            break;
                        }
                    }
                }
                if dup_found {
                    break;
                }
            }
            if dup_found {
                bail!("duplicate key provided to FrozenCatalogDict::build");
            }

            // Sort buckets descending by size
            let mut order: Vec<usize> = (0..num_buckets).collect();
            order.sort_unstable_by(|&a, &b| {
                bucket_items[b]
                    .len()
                    .cmp(&bucket_items[a].len())
                    .then_with(|| a.cmp(&b))
            });

            let mut occupied = bitvec![0; table_slots];
            let mut pilots = vec![0u8; num_buckets];
            let mut slot_owner: Vec<Option<(u16, SlotPayload)>> = vec![None; table_slots];
            let mut candidate_slots: SmallVec<[usize; 16]> = SmallVec::new();
            let mut failed = false;

            for &b in &order {
                let items = &bucket_items[b];
                if items.is_empty() {
                    continue;
                }
                let mut found_pilot = None;
                for p in 0..=255u8 {
                    let pm = PILOT_MIX[p as usize];
                    candidate_slots.clear();
                    let mut ok = true;
                    for &(h2, _, _, _) in items {
                        let s = fast_range(mix64(h2 ^ pm), table_slots);
                        if occupied[s] || candidate_slots.contains(&s) {
                            ok = false;
                            break;
                        }
                        candidate_slots.push(s);
                    }
                    if ok {
                        found_pilot = Some(p);
                        for (idx, &s) in candidate_slots.iter().enumerate() {
                            occupied.set(s, true);
                            let (_, fp, payload, _) = items[idx];
                            slot_owner[s] = Some((fp, payload));
                        }
                        break;
                    }
                }
                if let Some(p) = found_pilot {
                    pilots[b] = p;
                } else {
                    failed = true;
                    break;
                }
            }

            if failed {
                continue;
            }

            // Build dense [0..num_keys) arrays + remap table for slots >= num_keys
            let remap_len = table_slots - num_keys;
            let mut remap = vec![u32::MAX; remap_len];
            let mut fingerprints = vec![0u16; num_keys];
            let mut payloads = vec![SlotPayload::default(); num_keys];

            let mut free_slots_in_dense = Vec::with_capacity(remap_len);
            for (s, owner) in slot_owner[..num_keys].iter().enumerate() {
                if let Some((fp, payload)) = owner {
                    fingerprints[s] = *fp;
                    payloads[s] = *payload;
                } else {
                    free_slots_in_dense.push(s as u32);
                }
            }

            let mut free_iter = free_slots_in_dense.into_iter();
            for (offset, owner) in slot_owner[num_keys..].iter().enumerate() {
                if let Some((fp, payload)) = owner {
                    let dst = free_iter
                        .next()
                        .context("internal MPHF free-slot count mismatch")?;
                    remap[offset] = dst;
                    fingerprints[dst as usize] = *fp;
                    payloads[dst as usize] = *payload;
                }
            }

            return Ok(Self {
                kmer_len,
                key_bytes,
                seed,
                num_keys,
                num_buckets,
                table_slots,
                remap_len,
                backing: DictBacking::Owned {
                    pilots,
                    remap,
                    fingerprints,
                    payloads,
                },
            });
        }

        bail!(
            "FrozenCatalogDict failed to converge pilot table after retries for {} keys",
            num_keys
        )
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.num_keys
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.num_keys == 0
    }

    #[inline]
    pub fn kmer_len(&self) -> u8 {
        self.kmer_len
    }

    #[inline]
    fn slices(&self) -> (&[u8], &[u32], &[u16], &[SlotPayload]) {
        match &self.backing {
            DictBacking::Owned {
                pilots,
                remap,
                fingerprints,
                payloads,
            } => (pilots, remap, fingerprints, payloads),
            DictBacking::Mmap {
                mmap,
                pilots_off,
                remap_off,
                fp_off,
                payloads_off,
            } => {
                let pilots = &mmap[*pilots_off..*pilots_off + self.num_buckets];
                let remap = bytemuck::cast_slice(&mmap[*remap_off..*remap_off + self.remap_len * 4]);
                let fps = bytemuck::cast_slice(&mmap[*fp_off..*fp_off + self.num_keys * 2]);
                let payloads =
                    bytemuck::cast_slice(&mmap[*payloads_off..*payloads_off + self.num_keys * 8]);
                (pilots, remap, fps, payloads)
            }
        }
    }

    /// Expose all stored payloads (useful for catalog inventory & organellar checks).
    pub fn payloads(&self) -> &[SlotPayload] {
        self.slices().3
    }

    /// Query a single `u64` canonical k-mer in O(1).
    #[inline]
    pub fn query(&self, key: u64) -> Option<SlotPayload> {
        if self.num_keys == 0 {
            return None;
        }
        debug_assert_eq!(self.key_bytes, 8, "use query_u128 for 128-bit key dicts");
        self.query_bytes(&key.to_le_bytes())
    }

    /// Query a single `u128` canonical k-mer in O(1).
    #[inline]
    pub fn query_u128(&self, key: u128) -> Option<SlotPayload> {
        if self.num_keys == 0 {
            return None;
        }
        if self.key_bytes == 8 {
            return self.query_bytes(&(key as u64).to_le_bytes());
        }
        self.query_bytes(&key.to_le_bytes())
    }

    #[inline(always)]
    fn query_bytes(&self, key_bytes: &[u8]) -> Option<SlotPayload> {
        let (pilots, remap, fps, payloads) = self.slices();
        let h = xxh3_128_with_seed(key_bytes, self.seed);
        let h1 = (h >> 64) as u64;
        let h2 = h as u64;
        let b = fast_range(h1, self.num_buckets);
        let p = pilots[b];
        let s = fast_range(mix64(h2 ^ PILOT_MIX[p as usize]), self.table_slots);
        let idx = if s < self.num_keys {
            s
        } else {
            let r = remap[s - self.num_keys];
            if r == u32::MAX {
                return None;
            }
            r as usize
        };
        if fps[idx] == fingerprint16(h2) {
            Some(payloads[idx])
        } else {
            None
        }
    }

    /// Returns the dense MPHF slot index `[0..num_keys)` for a catalog key (without fingerprint check).
    #[inline]
    pub fn slot_index(&self, key: u64) -> Option<usize> {
        if self.num_keys == 0 {
            return None;
        }
        let (pilots, remap, _, _) = self.slices();
        let h = xxh3_128_with_seed(&key.to_le_bytes(), self.seed);
        let h1 = (h >> 64) as u64;
        let h2 = h as u64;
        let b = fast_range(h1, self.num_buckets);
        let p = pilots[b];
        let s = fast_range(mix64(h2 ^ PILOT_MIX[p as usize]), self.table_slots);
        if s < self.num_keys {
            Some(s)
        } else {
            let r = remap[s - self.num_keys];
            if r == u32::MAX {
                None
            } else {
                Some(r as usize)
            }
        }
    }

    /// Batch query helper returning results into a new `Vec`.
    pub fn query_batch(&self, keys: &[u64]) -> Vec<Option<SlotPayload>> {
        let mut out = Vec::with_capacity(keys.len());
        self.query_batch_into(keys, &mut out);
        out
    }

    /// Batch query helper reusing caller buffer.
    pub fn query_batch_into(&self, keys: &[u64], out: &mut Vec<Option<SlotPayload>>) {
        out.clear();
        out.reserve(keys.len());
        for &k in keys {
            out.push(self.query(k));
        }
    }

    /// Persist the MPHF index to disk in an 8-byte aligned zero-copy mmap layout.
    pub fn save_to_file(&self, path: &Path) -> Result<()> {
        let (pilots, remap, fps, payloads) = self.slices();
        let pilots_bytes = pilots;
        let remap_bytes = bytemuck::cast_slice::<u32, u8>(remap);
        let fp_bytes = bytemuck::cast_slice::<u16, u8>(fps);
        let payload_bytes = bytemuck::cast_slice::<SlotPayload, u8>(payloads);

        let pad_len = |len: usize| -> usize { (8 - (len % 8)) % 8 };
        let pilots_pad = pad_len(pilots_bytes.len());
        let remap_pad = pad_len(remap_bytes.len());
        let fp_pad = pad_len(fp_bytes.len());

        // Compute checksum over the four data arrays
        let mut csum_buf = Vec::with_capacity(
            pilots_bytes.len() + remap_bytes.len() + fp_bytes.len() + payload_bytes.len(),
        );
        csum_buf.extend_from_slice(pilots_bytes);
        csum_buf.extend_from_slice(remap_bytes);
        csum_buf.extend_from_slice(fp_bytes);
        csum_buf.extend_from_slice(payload_bytes);
        let checksum = xxh3_64_with_seed(&csum_buf, self.seed);

        let mut header = [0u8; HEADER_SIZE];
        header[0..8].copy_from_slice(MAGIC);
        header[8..12].copy_from_slice(&FORMAT_VERSION.to_le_bytes());
        header[12] = self.kmer_len;
        header[13] = self.key_bytes;
        header[16..24].copy_from_slice(&self.seed.to_le_bytes());
        header[24..32].copy_from_slice(&(self.num_keys as u64).to_le_bytes());
        header[32..40].copy_from_slice(&(self.num_buckets as u64).to_le_bytes());
        header[40..48].copy_from_slice(&(self.table_slots as u64).to_le_bytes());
        header[48..56].copy_from_slice(&(self.remap_len as u64).to_le_bytes());
        header[56..64].copy_from_slice(&checksum.to_le_bytes());

        let file = File::create(path)
            .with_context(|| format!("failed to create MPHF file {}", path.display()))?;
        let mut w = BufWriter::new(file);
        w.write_all(&header)?;
        let zeros = [0u8; 8];
        w.write_all(pilots_bytes)?;
        w.write_all(&zeros[..pilots_pad])?;
        w.write_all(remap_bytes)?;
        w.write_all(&zeros[..remap_pad])?;
        w.write_all(fp_bytes)?;
        w.write_all(&zeros[..fp_pad])?;
        w.write_all(payload_bytes)?;
        w.flush()?;
        Ok(())
    }

    /// Zero-copy load of a persisted `FrozenCatalogDict` via `memmap2`.
    pub fn open_mmap(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("failed to open MPHF file {}", path.display()))?;
        // Safety: The file is read-only mapped and we validate magic, version, bounds, and alignment.
        let mmap = unsafe { Mmap::map(&file) }
            .with_context(|| format!("failed to mmap MPHF file {}", path.display()))?;
        if mmap.len() < HEADER_SIZE {
            bail!("MPHF file truncated (< {} bytes)", HEADER_SIZE);
        }
        if &mmap[0..8] != MAGIC {
            bail!("invalid MPHF magic header");
        }
        let version = u32::from_le_bytes(mmap[8..12].try_into().unwrap());
        if version != FORMAT_VERSION {
            bail!("unsupported MPHF version {}", version);
        }
        let kmer_len = mmap[12];
        let key_bytes = mmap[13];
        if key_bytes != 8 && key_bytes != 16 {
            bail!("invalid MPHF key_bytes {}", key_bytes);
        }
        let seed = u64::from_le_bytes(mmap[16..24].try_into().unwrap());
        let num_keys = u64::from_le_bytes(mmap[24..32].try_into().unwrap()) as usize;
        let num_buckets = u64::from_le_bytes(mmap[32..40].try_into().unwrap()) as usize;
        let table_slots = u64::from_le_bytes(mmap[40..48].try_into().unwrap()) as usize;
        let remap_len = u64::from_le_bytes(mmap[48..56].try_into().unwrap()) as usize;
        let expected_checksum = u64::from_le_bytes(mmap[56..64].try_into().unwrap());

        let align8 = |n: usize| -> usize { (n + 7) & !7 };
        let pilots_off = HEADER_SIZE;
        let pilots_bytes_len = num_buckets;
        let remap_off = pilots_off + align8(pilots_bytes_len);
        let remap_bytes_len = remap_len * 4;
        let fp_off = remap_off + align8(remap_bytes_len);
        let fp_bytes_len = num_keys * 2;
        let payloads_off = fp_off + align8(fp_bytes_len);
        let payloads_bytes_len = num_keys * 8;
        let total_required = payloads_off + payloads_bytes_len;

        if mmap.len() < total_required {
            bail!(
                "MPHF file truncated: expected at least {} bytes, got {}",
                total_required,
                mmap.len()
            );
        }

        // Validate slice alignment via bytemuck
        let _: &[u32] = bytemuck::try_cast_slice(&mmap[remap_off..remap_off + remap_bytes_len])
            .map_err(|e| anyhow::anyhow!("remap slice alignment error: {}", e))?;
        let _: &[u16] = bytemuck::try_cast_slice(&mmap[fp_off..fp_off + fp_bytes_len])
            .map_err(|e| anyhow::anyhow!("fingerprint slice alignment error: {}", e))?;
        let _: &[SlotPayload] =
            bytemuck::try_cast_slice(&mmap[payloads_off..payloads_off + payloads_bytes_len])
                .map_err(|e| anyhow::anyhow!("payload slice alignment error: {}", e))?;

        let mut csum_buf = Vec::with_capacity(
            pilots_bytes_len + remap_bytes_len + fp_bytes_len + payloads_bytes_len,
        );
        csum_buf.extend_from_slice(&mmap[pilots_off..pilots_off + pilots_bytes_len]);
        csum_buf.extend_from_slice(&mmap[remap_off..remap_off + remap_bytes_len]);
        csum_buf.extend_from_slice(&mmap[fp_off..fp_off + fp_bytes_len]);
        csum_buf.extend_from_slice(&mmap[payloads_off..payloads_off + payloads_bytes_len]);
        let actual_checksum = xxh3_64_with_seed(&csum_buf, seed);
        if actual_checksum != expected_checksum {
            bail!(
                "MPHF checksum mismatch: expected {:#x}, got {:#x}",
                expected_checksum,
                actual_checksum
            );
        }

        Ok(Self {
            kmer_len,
            key_bytes,
            seed,
            num_keys,
            num_buckets,
            table_slots,
            remap_len,
            backing: DictBacking::Mmap {
                mmap,
                pilots_off,
                remap_off,
                fp_off,
                payloads_off,
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{RngCore, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use std::collections::HashSet;

    #[test]
    fn test_mphf_100k_zero_collision_and_mmap_reload() {
        let mut rng = ChaCha8Rng::seed_from_u64(42);
        let n = 100_000usize;
        let mut seen = HashSet::with_capacity(n);
        let mut entries = Vec::with_capacity(n);
        let mask21 = (1u64 << 42) - 1;

        while entries.len() < n {
            let kmer = rng.next_u64() & mask21;
            if seen.insert(kmer) {
                let idx = entries.len() as u32;
                let flags = if idx % 10 == 0 { IS_CORE_ANCHOR } else { 0 };
                entries.push((
                    kmer,
                    SlotPayload::new(idx, (idx & 0xFF) as u8, (idx >> 8) as u16, flags),
                ));
            }
        }

        let dict = FrozenCatalogDict::build(21, &entries).expect("MPHF build 100k");
        assert_eq!(dict.len(), n);

        // Zero collisions across all 100k catalog keys: every key maps to a unique slot in 0..n
        let mut used_slots = bitvec![0; n];
        for (kmer, expected) in &entries {
            let slot = dict.slot_index(*kmer).unwrap();
            assert!(!used_slots[slot], "MPHF slot collision at {}", slot);
            used_slots.set(slot, true);
            assert_eq!(dict.query(*kmer), Some(*expected));
        }
        assert_eq!(used_slots.count_ones(), n);

        // Save to disk and zero-copy mmap reload
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("catalog_100k.mphf");
        dict.save_to_file(&path).unwrap();

        let reloaded = FrozenCatalogDict::open_mmap(&path).unwrap();
        assert_eq!(reloaded.len(), n);
        let batch_keys: Vec<u64> = entries.iter().take(1024).map(|e| e.0).collect();
        let batch_res = reloaded.query_batch(&batch_keys);
        for (i, res) in batch_res.into_iter().enumerate() {
            assert_eq!(res, Some(entries[i].1));
        }
        for (kmer, expected) in &entries {
            assert_eq!(reloaded.query(*kmer), Some(*expected));
        }

        // Check non-catalog false-positive rate matches ~1/65536
        let mut fp_count = 0usize;
        let probes = 20_000usize;
        let mut checked = 0usize;
        while checked < probes {
            let kmer = rng.next_u64() & mask21;
            if !seen.contains(&kmer) {
                checked += 1;
                if reloaded.query(kmer).is_some() {
                    fp_count += 1;
                }
            }
        }
        assert!(
            fp_count < 10,
            "unexpectedly high 16-bit FP count: {}/{}",
            fp_count,
            probes
        );
    }

    #[test]
    fn test_mphf_u128_and_empty() {
        let empty = FrozenCatalogDict::build(21, &[]).unwrap();
        assert!(empty.is_empty());
        assert_eq!(empty.query(123), None);

        let entries = vec![
            (
                (1u128 << 80) | 0xDEADBEEF,
                SlotPayload::new(7, 1, 2, IS_JUNCTION),
            ),
            (
                (2u128 << 80) | 0xCAFEBABE,
                SlotPayload::new(8, 0, 3, IS_ORGANELLAR),
            ),
        ];
        let dict = FrozenCatalogDict::build_u128(45, &entries).unwrap();
        assert_eq!(dict.query_u128(entries[0].0), Some(entries[0].1));
        assert_eq!(dict.query_u128(entries[1].0), Some(entries[1].1));
    }
}
