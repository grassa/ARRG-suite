//! Fast 2-bit k-mer encoding, canonical iterators (`u64`/`u128`), `ntHash` rolling
//! hashing, `(w, k)` minimizers, spaced-seed repeat sketching, and monomer-periodicity
//! autocorrelation detection.

use arrg_core::KnotClass;
use serde::{Deserialize, Serialize};
use std::collections::VecDeque;

/// Lookup table mapping ASCII bytes to 2-bit bases (`A=0, C=1, G=2, T/U=3`, invalid=`0xFF`).
pub const BASE_TO_2BIT: [u8; 256] = {
    let mut t = [0xFFu8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// 2-bit value to uppercase ASCII base.
pub const TWOBIT_TO_BASE: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// Encode an ASCII nucleotide byte into 2-bit representation (`A=0, C=1, G=2, T=3`).
#[inline(always)]
pub fn encode_base(b: u8) -> Option<u8> {
    let v = BASE_TO_2BIT[b as usize];
    if v < 4 {
        Some(v)
    } else {
        None
    }
}

/// Decode a 2-bit base (`0..=3`) to ASCII `b'A'|b'C'|b'G'|b'T'`.
#[inline(always)]
pub fn decode_base(v: u8) -> u8 {
    TWOBIT_TO_BASE[(v & 3) as usize]
}

/// Complement a 2-bit base (`A<->T`, `C<->G`).
#[inline(always)]
pub fn complement_2bit(v: u8) -> u8 {
    v ^ 3
}

/// Complement an ASCII nucleotide byte (preserves `N` as `N`).
#[inline(always)]
pub fn complement_ascii(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' | b'U' | b'u' => b'A',
        _ => b'N',
    }
}

/// Reverse-complement an ASCII DNA sequence.
pub fn revcomp_seq(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_ascii(b)).collect()
}

/// Reverse-complement a packed `u64` k-mer for `1 <= k <= 31`.
#[inline]
pub fn revcomp_u64(kmer: u64, k: usize) -> u64 {
    debug_assert!((1..=31).contains(&k));
    // Complement all 64 bits, reverse pairs of bits, and shift down.
    let mut x = !kmer;
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4) | ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F);
    x = x.swap_bytes();
    x >> (64 - 2 * k)
}

/// Canonical `u64` k-mer (`min(fwd, revcomp)`) for `1 <= k <= 31`.
#[inline]
pub fn canonical_u64(kmer: u64, k: usize) -> u64 {
    kmer.min(revcomp_u64(kmer, k))
}

/// Reverse-complement a packed `u128` k-mer for `1 <= k <= 63`.
#[inline]
pub fn revcomp_u128(kmer: u128, k: usize) -> u128 {
    debug_assert!((1..=63).contains(&k));
    let mut x = !kmer;
    x = ((x & 0x3333_3333_3333_3333_3333_3333_3333_3333) << 2)
        | ((x >> 2) & 0x3333_3333_3333_3333_3333_3333_3333_3333);
    x = ((x & 0x0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F) << 4)
        | ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F_0F0F);
    x = x.swap_bytes();
    x >> (128 - 2 * k)
}

/// Canonical `u128` k-mer (`min(fwd, revcomp)`) for `1 <= k <= 63`.
#[inline]
pub fn canonical_u128(kmer: u128, k: usize) -> u128 {
    kmer.min(revcomp_u128(kmer, k))
}

/// Encode an exact `k`-bp slice (`1 <= k <= 31`) into a packed `u64`.
pub fn encode_kmer_u64(seq: &[u8]) -> Option<u64> {
    let k = seq.len();
    if k == 0 || k > 31 {
        return None;
    }
    let mut val = 0u64;
    for &b in seq {
        let code = BASE_TO_2BIT[b as usize];
        if code >= 4 {
            return None;
        }
        val = (val << 2) | (code as u64);
    }
    Some(val)
}

/// Decode a packed `u64` k-mer of length `k` into uppercase ASCII bytes.
pub fn decode_kmer_u64(kmer: u64, k: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(k);
    for i in (0..k).rev() {
        out.push(TWOBIT_TO_BASE[((kmer >> (2 * i)) & 3) as usize]);
    }
    out
}

/// Encode an exact `k`-bp slice (`1 <= k <= 63`) into a packed `u128`.
pub fn encode_kmer_u128(seq: &[u8]) -> Option<u128> {
    let k = seq.len();
    if k == 0 || k > 63 {
        return None;
    }
    let mut val = 0u128;
    for &b in seq {
        let code = BASE_TO_2BIT[b as usize];
        if code >= 4 {
            return None;
        }
        val = (val << 2) | (code as u128);
    }
    Some(val)
}

/// Decode a packed `u128` k-mer of length `k` into uppercase ASCII bytes.
pub fn decode_kmer_u128(kmer: u128, k: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(k);
    for i in (0..k).rev() {
        out.push(TWOBIT_TO_BASE[((kmer >> (2 * i)) & 3) as usize]);
    }
    out
}

/// Result emitted by [`KmerIterU64`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KmerHitU64 {
    /// 0-based start offset in the input sequence.
    pub pos: usize,
    /// Canonical `u64` k-mer (`min(forward, revcomp)`).
    pub canonical: u64,
    /// Forward-strand `u64` k-mer at `pos`.
    pub forward: u64,
    /// True when `forward <= revcomp(forward)`.
    pub is_forward: bool,
}

/// Streaming canonical `u64` k-mer iterator for `1 <= k <= 31`.
pub struct KmerIterU64<'a> {
    seq: &'a [u8],
    k: usize,
    mask: u64,
    shift_top: u32,
    idx: usize,
    valid_run: usize,
    fwd: u64,
    rev: u64,
}

impl<'a> KmerIterU64<'a> {
    pub fn new(seq: &'a [u8], k: usize) -> Self {
        assert!((1..=31).contains(&k), "KmerIterU64 requires 1 <= k <= 31");
        Self {
            seq,
            k,
            mask: (1u64 << (2 * k)) - 1,
            shift_top: (2 * (k - 1)) as u32,
            idx: 0,
            valid_run: 0,
            fwd: 0,
            rev: 0,
        }
    }
}

impl<'a> Iterator for KmerIterU64<'a> {
    type Item = KmerHitU64;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.idx < self.seq.len() {
            let b = self.seq[self.idx];
            self.idx += 1;
            let code = BASE_TO_2BIT[b as usize];
            if code >= 4 {
                self.valid_run = 0;
                self.fwd = 0;
                self.rev = 0;
                continue;
            }
            let c = code as u64;
            let rc = (code ^ 3) as u64;
            self.fwd = ((self.fwd << 2) | c) & self.mask;
            self.rev = (self.rev >> 2) | (rc << self.shift_top);
            self.valid_run += 1;
            if self.valid_run >= self.k {
                let is_forward = self.fwd <= self.rev;
                let canonical = if is_forward { self.fwd } else { self.rev };
                return Some(KmerHitU64 {
                    pos: self.idx - self.k,
                    canonical,
                    forward: self.fwd,
                    is_forward,
                });
            }
        }
        None
    }
}

/// Result emitted by [`KmerIterU128`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct KmerHitU128 {
    pub pos: usize,
    pub canonical: u128,
    pub forward: u128,
    pub is_forward: bool,
}

/// Streaming canonical `u128` k-mer iterator for `1 <= k <= 63` (primary target `32 <= k <= 63`).
pub struct KmerIterU128<'a> {
    seq: &'a [u8],
    k: usize,
    mask: u128,
    shift_top: u32,
    idx: usize,
    valid_run: usize,
    fwd: u128,
    rev: u128,
}

impl<'a> KmerIterU128<'a> {
    pub fn new(seq: &'a [u8], k: usize) -> Self {
        assert!((1..=63).contains(&k), "KmerIterU128 requires 1 <= k <= 63");
        Self {
            seq,
            k,
            mask: (1u128 << (2 * k)) - 1,
            shift_top: (2 * (k - 1)) as u32,
            idx: 0,
            valid_run: 0,
            fwd: 0,
            rev: 0,
        }
    }
}

impl<'a> Iterator for KmerIterU128<'a> {
    type Item = KmerHitU128;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.idx < self.seq.len() {
            let b = self.seq[self.idx];
            self.idx += 1;
            let code = BASE_TO_2BIT[b as usize];
            if code >= 4 {
                self.valid_run = 0;
                self.fwd = 0;
                self.rev = 0;
                continue;
            }
            let c = code as u128;
            let rc = (code ^ 3) as u128;
            self.fwd = ((self.fwd << 2) | c) & self.mask;
            self.rev = (self.rev >> 2) | (rc << self.shift_top);
            self.valid_run += 1;
            if self.valid_run >= self.k {
                let is_forward = self.fwd <= self.rev;
                let canonical = if is_forward { self.fwd } else { self.rev };
                return Some(KmerHitU128 {
                    pos: self.idx - self.k,
                    canonical,
                    forward: self.fwd,
                    is_forward,
                });
            }
        }
        None
    }
}

// ---------------------------------------------------------------------------
// ntHash O(1) rolling forward & canonical k-mer hasher
// ---------------------------------------------------------------------------

/// 64-bit base seeds from Mohamadi et al. (ntHash, Bioinformatics 2016).
const NTHASH_BASE_SEEDS: [u64; 4] = [
    0x3c8b_fbb3_95c6_0474, // A (0)
    0x3193_c185_62a0_2b4c, // C (1)
    0x2032_3ed0_8257_2324, // G (2)
    0x2955_49f5_4be2_4456, // T (3)
];

#[inline(always)]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Non-rolling `ntHash` for a single `k`-bp byte slice (returns `(fwd_hash, canonical_hash)`).
pub fn nthash_kmer(seq: &[u8]) -> Option<(u64, u64)> {
    let k = seq.len();
    if k == 0 {
        return None;
    }
    let mut hf = 0u64;
    let mut hr = 0u64;
    for (i, &b) in seq.iter().enumerate() {
        let code = BASE_TO_2BIT[b as usize];
        if code >= 4 {
            return None;
        }
        let rot_f = ((k - 1 - i) & 63) as u32;
        let rot_r = (i & 63) as u32;
        hf ^= NTHASH_BASE_SEEDS[code as usize].rotate_left(rot_f);
        hr ^= NTHASH_BASE_SEEDS[(code ^ 3) as usize].rotate_left(rot_r);
    }
    let canon = splitmix64(hf.min(hr));
    Some((splitmix64(hf), canon))
}

/// Output of [`NtHashIter`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NtHashHit {
    pub pos: usize,
    pub forward_hash: u64,
    pub reverse_hash: u64,
    pub canonical_hash: u64,
}

/// O(1)-per-base rolling forward and canonical `ntHash` iterator over a sequence.
pub struct NtHashIter<'a> {
    seq: &'a [u8],
    k: usize,
    idx: usize,
    valid_run: usize,
    hf_raw: u64,
    hr_raw: u64,
    rot_k: u32,
    rot_k_minus_1: u32,
}

impl<'a> NtHashIter<'a> {
    pub fn new(seq: &'a [u8], k: usize) -> Self {
        assert!(k >= 1, "NtHashIter requires k >= 1");
        Self {
            seq,
            k,
            idx: 0,
            valid_run: 0,
            hf_raw: 0,
            hr_raw: 0,
            rot_k: (k & 63) as u32,
            rot_k_minus_1: ((k - 1) & 63) as u32,
        }
    }
}

impl<'a> Iterator for NtHashIter<'a> {
    type Item = NtHashHit;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.idx < self.seq.len() {
            let b_in = self.seq[self.idx];
            let code_in = BASE_TO_2BIT[b_in as usize];
            if code_in >= 4 {
                self.idx += 1;
                self.valid_run = 0;
                self.hf_raw = 0;
                self.hr_raw = 0;
                continue;
            }
            let h_in = NTHASH_BASE_SEEDS[code_in as usize];
            let c_in = NTHASH_BASE_SEEDS[(code_in ^ 3) as usize];

            if self.valid_run < self.k {
                // Build initial window base-by-base.
                let pos_in_win = self.valid_run;
                self.hf_raw = self.hf_raw.rotate_left(1) ^ h_in;
                self.hr_raw ^= c_in.rotate_left((pos_in_win & 63) as u32);
                self.valid_run += 1;
                self.idx += 1;
                if self.valid_run == self.k {
                    let canonical_hash = splitmix64(self.hf_raw.min(self.hr_raw));
                    return Some(NtHashHit {
                        pos: self.idx - self.k,
                        forward_hash: splitmix64(self.hf_raw),
                        reverse_hash: splitmix64(self.hr_raw),
                        canonical_hash,
                    });
                }
            } else {
                // O(1) rolling update: pop seq[idx - k], push seq[idx].
                let b_out = self.seq[self.idx - self.k];
                let code_out = BASE_TO_2BIT[b_out as usize];
                let h_out = NTHASH_BASE_SEEDS[code_out as usize];
                let c_out = NTHASH_BASE_SEEDS[(code_out ^ 3) as usize];

                self.hf_raw = self.hf_raw.rotate_left(1) ^ h_out.rotate_left(self.rot_k) ^ h_in;
                self.hr_raw = self.hr_raw.rotate_right(1)
                    ^ c_out.rotate_right(1)
                    ^ c_in.rotate_left(self.rot_k_minus_1);
                self.idx += 1;
                let canonical_hash = splitmix64(self.hf_raw.min(self.hr_raw));
                return Some(NtHashHit {
                    pos: self.idx - self.k,
                    forward_hash: splitmix64(self.hf_raw),
                    reverse_hash: splitmix64(self.hr_raw),
                    canonical_hash,
                });
            }
        }
        None
    }
}

// ---------------------------------------------------------------------------
// (w, k) Minimizer Extractor
// ---------------------------------------------------------------------------

/// A deduplicated `(w, k)` minimizer hit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct MinimizerHit {
    pub pos: usize,
    pub hash: u64,
}

/// Extract canonical `(w, k)` minimizers in O(N) using a monotonic deque over `NtHashIter`.
///
/// Each window covers `w` consecutive valid k-mers (`w + k - 1` contiguous ACGT bases).
pub fn extract_minimizers(seq: &[u8], w: usize, k: usize) -> Vec<MinimizerHit> {
    assert!(w >= 1 && k >= 1, "w and k must be >= 1");
    let mut out = Vec::new();
    let mut deque: VecDeque<(usize, u64)> = VecDeque::with_capacity(w + 1);
    let mut last_emitted: Option<(usize, u64)> = None;
    let mut run_start_idx: usize = 0;
    let mut prev_pos: Option<usize> = None;
    let mut run_kmers: usize = 0;

    for hit in NtHashIter::new(seq, k) {
        if let Some(pp) = prev_pos {
            if hit.pos != pp + 1 {
                // Discontinuity (ambiguous base N); reset window state.
                deque.clear();
                run_start_idx = hit.pos;
                run_kmers = 0;
            }
        } else {
            run_start_idx = hit.pos;
        }
        prev_pos = Some(hit.pos);
        run_kmers += 1;

        while let Some(&(_, back_hash)) = deque.back() {
            if back_hash > hit.canonical_hash {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((hit.pos, hit.canonical_hash));

        let window_left = hit.pos + 1 - run_kmers.min(w);
        while let Some(&(front_pos, _)) = deque.front() {
            if front_pos < window_left.max(run_start_idx) {
                deque.pop_front();
            } else {
                break;
            }
        }

        if run_kmers >= w {
            if let Some(&(min_pos, min_hash)) = deque.front() {
                if last_emitted != Some((min_pos, min_hash)) {
                    out.push(MinimizerHit {
                        pos: min_pos,
                        hash: min_hash,
                    });
                    last_emitted = Some((min_pos, min_hash));
                }
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Spaced-seed (k = 17) Repeat Sketcher
// ---------------------------------------------------------------------------

/// Palindromic spaced-seed mask of span 17 and weight 13: `11101101110110111`.
pub const SPACED_SEED_17_MASK: u32 = 0b1_1101_1011_1011_0111;
pub const SPACED_SEED_17_SPAN: usize = 17;

#[inline]
fn apply_spaced_mask_17(kmer17: u64) -> u64 {
    let mut acc = 0u64;
    let mut bit_out = 0u32;
    for i in 0..SPACED_SEED_17_SPAN {
        if ((SPACED_SEED_17_MASK >> i) & 1) != 0 {
            let base = (kmer17 >> (2 * i)) & 3;
            acc |= base << (2 * bit_out);
            bit_out += 1;
        }
    }
    acc
}

/// Summary produced by [`sketch_repeats_spaced17`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RepeatSketch {
    pub total_windows: usize,
    pub unique_seeds: usize,
    pub max_seed_multiplicity: u32,
    /// Fraction of spaced-seed windows whose canonical seed occurs >= 2 times.
    pub repeat_fraction: f64,
    /// Top repeated canonical spaced-seed hashes `(seed_hash, count)`.
    pub top_seeds: Vec<(u64, u32)>,
}

/// Sketches repetitive content using a symmetric `k = 17` (weight-13) spaced seed.
pub fn sketch_repeats_spaced17(seq: &[u8]) -> RepeatSketch {
    use std::collections::HashMap;

    let mut counts: HashMap<u64, u32> = HashMap::new();
    let mut total_windows = 0usize;

    for hit in KmerIterU64::new(seq, SPACED_SEED_17_SPAN) {
        let rc = revcomp_u64(hit.forward, SPACED_SEED_17_SPAN);
        let mf = apply_spaced_mask_17(hit.forward);
        let mr = apply_spaced_mask_17(rc);
        let canon_seed = splitmix64(mf.min(mr));
        *counts.entry(canon_seed).or_insert(0) += 1;
        total_windows += 1;
    }

    if total_windows == 0 {
        return RepeatSketch {
            total_windows: 0,
            unique_seeds: 0,
            max_seed_multiplicity: 0,
            repeat_fraction: 0.0,
            top_seeds: Vec::new(),
        };
    }

    let unique_seeds = counts.len();
    let mut repeated_windows = 0usize;
    let mut max_mult = 0u32;
    let mut items: Vec<(u64, u32)> = counts.into_iter().collect();
    for &(_, c) in &items {
        if c >= 2 {
            repeated_windows += c as usize;
        }
        if c > max_mult {
            max_mult = c;
        }
    }
    items.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    items.truncate(16);

    RepeatSketch {
        total_windows,
        unique_seeds,
        max_seed_multiplicity: max_mult,
        repeat_fraction: repeated_windows as f64 / total_windows as f64,
        top_seeds: items,
    }
}

// ---------------------------------------------------------------------------
// Monomer-Periodicity Autocorrelation Detector
// ---------------------------------------------------------------------------

/// Result of tandem monomer-periodicity autocorrelation analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TandemPeriodicityReport {
    pub period: usize,
    pub autocorrelation: f64,
    pub consensus_monomer: String,
    pub canonical_monomer: String,
    pub copy_estimate: f64,
    pub suggested_knot_class: KnotClass,
}

/// Booth's O(n) lexicographically minimal string rotation.
fn minimal_rotation(s: &[u8]) -> Vec<u8> {
    if s.is_empty() {
        return Vec::new();
    }
    let n = s.len();
    let mut ss = Vec::with_capacity(2 * n);
    ss.extend_from_slice(s);
    ss.extend_from_slice(s);
    let mut f = vec![-1isize; 2 * n];
    let mut k = 0usize;
    for j in 1..(2 * n) {
        let sj = ss[j];
        let mut i = f[j - k - 1];
        while i != -1 && sj != ss[(k as isize + i + 1) as usize] {
            if sj < ss[(k as isize + i + 1) as usize] {
                k = (j as isize - i - 1) as usize;
            }
            i = f[i as usize];
        }
        if sj != ss[(k as isize + i + 1) as usize] {
            if sj < ss[k] {
                k = j;
            }
            f[j - k] = -1;
        } else {
            f[j - k] = i + 1;
        }
    }
    ss[k..k + n].to_vec()
}

/// Canonicalize a tandem repeat monomer across cyclic rotations and reverse-complement.
pub fn canonicalize_monomer(monomer: &[u8]) -> String {
    let upper: Vec<u8> = monomer
        .iter()
        .map(|&b| match encode_base(b) {
            Some(c) => decode_base(c),
            None => b'N',
        })
        .collect();
    let rc = revcomp_seq(&upper);
    let r1 = minimal_rotation(&upper);
    let r2 = minimal_rotation(&rc);
    let best = if r1 <= r2 { r1 } else { r2 };
    String::from_utf8_lossy(&best).into_owned()
}

/// Detect dominant tandem monomer periodicity via base-match autocorrelation over lags `2..=max_period`.
///
/// Picks the smallest primitive lag `p` whose base-identity autocorrelation meets `min_autocorr`
/// (e.g. `0.70`) and extracts the consensus monomer by majority vote per phase.
pub fn detect_monomer_periodicity(
    seq: &[u8],
    max_period: usize,
    min_autocorr: f64,
) -> Option<TandemPeriodicityReport> {
    let n = seq.len();
    if n < 12 || max_period < 2 {
        return None;
    }
    let cap = max_period.min(n / 2);
    if cap < 2 {
        return None;
    }

    let codes: Vec<u8> = seq.iter().map(|&b| BASE_TO_2BIT[b as usize]).collect();
    let mut best_lag: Option<(usize, f64)> = None;
    let mut max_seen_corr = 0.0f64;

    for p in 2..=cap {
        let mut valid = 0usize;
        let mut matches = 0usize;
        for i in 0..(n - p) {
            let a = codes[i];
            let b = codes[i + p];
            if a < 4 && b < 4 {
                valid += 1;
                if a == b {
                    matches += 1;
                }
            }
        }
        if valid < p.max(8) {
            continue;
        }
        let corr = matches as f64 / valid as f64;
        if corr >= min_autocorr {
            // Pick the smallest primitive lag >= min_autocorr so multiples 2p, 3p don't shadow p.
            best_lag = Some((p, corr));
            break;
        }
        if corr > max_seen_corr {
            max_seen_corr = corr;
        }
    }

    let (period, autocorr) = best_lag?;
    let mut monomer = Vec::with_capacity(period);
    for phase in 0..period {
        let mut hist = [0usize; 4];
        let mut idx = phase;
        while idx < n {
            let c = codes[idx];
            if c < 4 {
                hist[c as usize] += 1;
            }
            idx += period;
        }
        let best_base = hist
            .iter()
            .enumerate()
            .max_by_key(|&(_, &cnt)| cnt)
            .map(|(b, _)| b as u8)
            .unwrap_or(0);
        monomer.push(decode_base(best_base));
    }

    let consensus_monomer = String::from_utf8_lossy(&monomer).into_owned();
    let canonical_monomer = canonicalize_monomer(&monomer);
    let suggested_knot_class = classify_tandem_monomer(&canonical_monomer, period);
    Some(TandemPeriodicityReport {
        period,
        autocorrelation: autocorr,
        consensus_monomer,
        canonical_monomer,
        copy_estimate: n as f64 / period as f64,
        suggested_knot_class,
    })
}

fn classify_tandem_monomer(canonical: &str, period: usize) -> KnotClass {
    // Plant telomere (TTTAGGG / AAACCCT) or vertebrate telomere (TTAGGG / AACCCT)
    if canonical == "AAACCCT" || canonical == "AACCCT" || canonical == "AAACCC" {
        KnotClass::Telomere
    } else if period >= 20 {
        KnotClass::CentromereSat
    } else {
        KnotClass::CentromereSat
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_2bit_encoding_and_canonical_u64_u128() {
        let seq = b"ACGTTGCANacgt";
        let hits64: Vec<KmerHitU64> = KmerIterU64::new(seq, 5).collect();
        // Left of N: "ACGTTGCA" (8bp -> 4 k-mers of k=5); right of N: "acgt" (4bp -> 0 k-mers)
        assert_eq!(hits64.len(), 4);
        assert_eq!(hits64[0].pos, 0);
        assert_eq!(decode_kmer_u64(hits64[0].forward, 5), b"ACGTT");
        assert_eq!(
            canonical_u64(hits64[0].forward, 5),
            canonical_u64(revcomp_u64(hits64[0].forward, 5), 5)
        );

        let long_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"; // 48 bp
        let rc_long = revcomp_seq(long_seq);
        let fwd_u128: Vec<u128> = KmerIterU128::new(long_seq, 35)
            .map(|h| h.canonical)
            .collect();
        let mut rc_u128: Vec<u128> = KmerIterU128::new(&rc_long, 35)
            .map(|h| h.canonical)
            .collect();
        rc_u128.reverse();
        assert_eq!(fwd_u128.len(), 48 - 35 + 1);
        assert_eq!(fwd_u128, rc_u128);
        assert_eq!(decode_kmer_u128(fwd_u128[0], 35).len(), 35);
    }

    #[test]
    fn test_nthash_rolling_matches_direct_and_revcomp() {
        let seq = b"GATTACAGATTACANACGTTAGCTAGCATCGATCGTAGCTAGCTA";
        let k = 15;
        let rolled: Vec<NtHashHit> = NtHashIter::new(seq, k).collect();
        for hit in &rolled {
            let (direct_f, direct_c) = nthash_kmer(&seq[hit.pos..hit.pos + k]).unwrap();
            assert_eq!(hit.forward_hash, direct_f);
            assert_eq!(hit.canonical_hash, direct_c);
        }

        // Check strand-invariance on N-free substring
        let clean = b"GATTACAGATTACAGCTAGCTAGCATCG";
        let rc_clean = revcomp_seq(clean);
        let fwd_hashes: Vec<u64> = NtHashIter::new(clean, k)
            .map(|h| h.canonical_hash)
            .collect();
        let mut rc_hashes: Vec<u64> = NtHashIter::new(&rc_clean, k)
            .map(|h| h.canonical_hash)
            .collect();
        rc_hashes.reverse();
        assert_eq!(fwd_hashes, rc_hashes);
    }

    #[test]
    fn test_minimizers_and_spaced_seed_sketcher() {
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let mins = extract_minimizers(seq, 5, 11);
        assert!(!mins.is_empty());
        // Every window of 5 consecutive k-mers must be covered by a minimizer within 5 positions
        for i in 0..=(seq.len() - 11 - 5 + 1) {
            assert!(mins.iter().any(|m| m.pos >= i && m.pos < i + 5));
        }

        let sketch = sketch_repeats_spaced17(seq);
        assert!(sketch.total_windows > 20);
        assert!(sketch.repeat_fraction > 0.8);
    }

    #[test]
    fn test_monomer_periodicity_telomere_and_centromere() {
        let telomere = b"TTTAGGG".repeat(12);
        let rep = detect_monomer_periodicity(&telomere, 200, 0.75).expect("telomere detected");
        assert_eq!(rep.period, 7);
        assert!(rep.autocorrelation > 0.99);
        assert_eq!(rep.canonical_monomer, "AAACCCT");
        assert_eq!(rep.suggested_knot_class, KnotClass::Telomere);

        // 42-bp satellite monomer repeated 6x with slight noise
        let sat_unit = b"ATGCTAGCATCGATCGATCGATAGCATCGATCGCTAGCTAGC";
        let mut sat = sat_unit.repeat(6);
        sat[50] = b'A';
        let rep_sat = detect_monomer_periodicity(&sat, 100, 0.75).expect("satellite detected");
        assert_eq!(rep_sat.period, sat_unit.len());
        assert_eq!(rep_sat.suggested_knot_class, KnotClass::CentromereSat);
    }
}
