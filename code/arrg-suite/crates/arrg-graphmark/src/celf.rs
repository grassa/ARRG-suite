//! Algorithm 1: Two-Stage Scalable Redundancy-Penalized Signature Selection (CELF)
//! plus Wet-Lab Assay Design Profile and Exact Branch-and-Bound QIP Solver (`|V'| <= 200`).

use anyhow::{bail, Result};
use arrg_core::{MarkerId, SignatureRecord};
use arrg_kmer::{encode_kmer_u64, KmerIterU64};
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashSet};

/// Wrapper for total ordering of finite `f64` values in a `BinaryHeap`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct OrdF64(f64);

impl Eq for OrdF64 {}

impl PartialOrd for OrdF64 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for OrdF64 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0)
    }
}

/// Wet-lab primer/bait/amplicon design constraints applied in Stage 1 linear pruning.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssayDesignConstraints {
    pub min_gc: f64,
    pub max_gc: f64,
    pub min_tm_c: f64,
    pub max_tm_c: f64,
    pub max_homopolymer_run: Option<usize>,
    pub na_molar: f64,
}

impl Default for AssayDesignConstraints {
    fn default() -> Self {
        Self {
            min_gc: 0.35,
            max_gc: 0.65,
            min_tm_c: 50.0,
            max_tm_c: 75.0,
            max_homopolymer_run: Some(4),
            na_molar: 0.05,
        }
    }
}

impl AssayDesignConstraints {
    pub fn passes(&self, seq: &[u8]) -> bool {
        if seq.is_empty() {
            return false;
        }
        let gc = compute_gc_fraction(seq);
        if gc < self.min_gc || gc > self.max_gc {
            return false;
        }
        let tm = estimate_tm_celsius(seq, self.na_molar);
        if tm < self.min_tm_c || tm > self.max_tm_c {
            return false;
        }
        if let Some(max_hp) = self.max_homopolymer_run {
            if max_homopolymer_run(seq) > max_hp {
                return false;
            }
        }
        true
    }
}

/// Compute GC fraction in `[0.0, 1.0]` for an ASCII DNA sequence.
pub fn compute_gc_fraction(seq: &[u8]) -> f64 {
    let mut valid = 0usize;
    let mut gc = 0usize;
    for &b in seq {
        match b.to_ascii_uppercase() {
            b'G' | b'C' => {
                gc += 1;
                valid += 1;
            }
            b'A' | b'T' | b'U' => {
                valid += 1;
            }
            _ => {}
        }
    }
    if valid == 0 {
        0.0
    } else {
        gc as f64 / valid as f64
    }
}

/// Estimate melting temperature $T_m$ (°C) using Wallace rule (<14 bp) or salt-adjusted
/// Marmur-Schildkraut formula ($\ge 14$ bp).
pub fn estimate_tm_celsius(seq: &[u8], na_molar: f64) -> f64 {
    let mut gc = 0usize;
    let mut at = 0usize;
    for &b in seq {
        match b.to_ascii_uppercase() {
            b'G' | b'C' => gc += 1,
            b'A' | b'T' | b'U' => at += 1,
            _ => {}
        }
    }
    let len = gc + at;
    if len == 0 {
        return 0.0;
    }
    if len < 14 {
        return 4.0 * (gc as f64) + 2.0 * (at as f64);
    }
    let gc_frac = gc as f64 / len as f64;
    let salt = na_molar.max(1e-6).log10();
    81.5 + 16.6 * salt + 41.0 * gc_frac - 600.0 / (len as f64)
}

/// Maximum contiguous identical-base homopolymer run length.
pub fn max_homopolymer_run(seq: &[u8]) -> usize {
    let mut best = 0usize;
    let mut cur = 0usize;
    let mut prev = 0u8;
    for &b in seq {
        let up = b.to_ascii_uppercase();
        if up == prev {
            cur += 1;
        } else {
            prev = up;
            cur = 1;
        }
        if cur > best {
            best = cur;
        }
    }
    best
}

/// Pluggable assay scoring profile computing candidate informativeness $I(k)$.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssayScoringProfile {
    pub w_discrimination: f64,
    pub w_uniqueness: f64,
    pub w_detectability: f64,
    pub junction_bonus: f64,
    pub core_anchor_bonus: f64,
}

impl Default for AssayScoringProfile {
    fn default() -> Self {
        Self {
            w_discrimination: 0.45,
            w_uniqueness: 0.30,
            w_detectability: 0.25,
            junction_bonus: 0.0,
            core_anchor_bonus: 0.0,
        }
    }
}

impl AssayScoringProfile {
    /// Profile tailored for inversion breakpoint & rearrangement diagnostic panels.
    pub fn inversion_breakpoint_panel() -> Self {
        Self {
            w_discrimination: 0.50,
            w_uniqueness: 0.30,
            w_detectability: 0.20,
            junction_bonus: 0.35,
            core_anchor_bonus: 0.05,
        }
    }

    /// Profile tailored for cultivar/germplasm fingerprinting panels.
    pub fn cultivar_fingerprint_panel() -> Self {
        Self {
            w_discrimination: 0.60,
            w_uniqueness: 0.25,
            w_detectability: 0.15,
            junction_bonus: 0.10,
            core_anchor_bonus: 0.0,
        }
    }

    pub fn score(
        &self,
        uniqueness: f64,
        detectability: f64,
        discrimination: f64,
        is_junction: bool,
        is_core_anchor: bool,
    ) -> f64 {
        let base = self.w_discrimination * discrimination
            + self.w_uniqueness * uniqueness
            + self.w_detectability * detectability;
        let bonus = if is_junction { self.junction_bonus } else { 0.0 }
            + if is_core_anchor {
                self.core_anchor_bonus
            } else {
                0.0
            };
        (base + bonus).max(0.0)
    }
}

/// Candidate signature evaluated by Stage 1 pruning and Stage 2 CELF selection.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CandidateSignature {
    pub signature_id: String,
    pub marker_id: MarkerId,
    pub allele_idx: u16,
    pub kmer_len: u8,
    pub kmer_seq: String,
    pub block_index: u16,
    pub pos_bp: u64,
    pub is_core_anchor: bool,
    pub info_score: f64,
    pub uniqueness: f64,
    pub detectability: f64,
    pub discrimination: f64,
}

impl CandidateSignature {
    pub fn to_signature_record(&self) -> SignatureRecord {
        SignatureRecord {
            signature_id: self.signature_id.clone(),
            marker_id: self.marker_id.clone(),
            allele_idx: self.allele_idx,
            kmer_len: self.kmer_len,
            kmer_seq: self.kmer_seq.clone(),
            block_index: self.block_index,
            info_score: self.info_score,
            is_core_anchor: self.is_core_anchor,
        }
    }
}

/// Configuration for Algorithm 1 two-stage signature selection.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CelfConfig {
    pub tau_uniq: f64,
    pub tau_det: f64,
    pub tau_disc: f64,
    pub gamma_red: f64,
    pub m_max: usize,
    /// Fragment decorrelation length scale (bp) used by default pairwise redundancy.
    pub fragment_decorrelation_bp: u64,
    /// Optional wet-lab assay design constraints (GC% and $T_m$ bounds).
    pub assay_constraints: Option<AssayDesignConstraints>,
}

impl Default for CelfConfig {
    fn default() -> Self {
        Self {
            tau_uniq: 0.55,
            tau_det: 0.52,
            tau_disc: 0.48,
            gamma_red: 0.55,
            m_max: 8,
            fragment_decorrelation_bp: 250,
            assay_constraints: None,
        }
    }
}

/// Result of Stage 1 + Stage 2 signature selection.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CelfSelectionResult {
    pub selected_original_indices: Vec<usize>,
    pub selected_signatures: Vec<SignatureRecord>,
    pub objective_value: f64,
    pub pruned_pool_size: usize,
    pub eval_count: usize,
}

/// Stage 1 linear threshold pruning (`tau_uniq`, `tau_det`, `tau_disc`, plus optional
/// `AssayDesignConstraints` for GC% and $T_m$). Returns indices into `candidates`.
pub fn stage1_prune(candidates: &[CandidateSignature], cfg: &CelfConfig) -> Vec<usize> {
    candidates
        .iter()
        .enumerate()
        .filter(|(_, c)| {
            if c.uniqueness < cfg.tau_uniq
                || c.detectability < cfg.tau_det
                || c.discrimination < cfg.tau_disc
                || c.info_score <= 0.0
            {
                return false;
            }
            if let Some(ref assay) = cfg.assay_constraints {
                if !assay.passes(c.kmer_seq.as_bytes()) {
                    return false;
                }
            }
            true
        })
        .map(|(i, _)| i)
        .collect()
}

/// Symmetric pairwise redundancy $R(k_a, k_b) \ge 0$ combining:
/// 1) fragment-block co-occurrence decay (decorrelating markers across blocks $\ge L_{\mathrm{frag}}$),
/// 2) k-mer sequence overlap, and
/// 3) shared `(marker_id, allele_idx)` correlation.
pub fn default_pairwise_redundancy(
    a: &CandidateSignature,
    b: &CandidateSignature,
    fragment_decorrelation_bp: u64,
) -> f64 {
    let frag_scale = (fragment_decorrelation_bp.max(1) as f64) * 0.5;
    let dist = a.pos_bp.abs_diff(b.pos_bp) as f64;

    let block_red = if a.block_index == b.block_index {
        0.5 + 0.5 * (-dist / frag_scale).exp()
    } else if dist < fragment_decorrelation_bp as f64 {
        0.35 * (-dist / frag_scale).exp()
    } else {
        0.0
    };

    let seq_red = kmer_subseq_jaccard(a.kmer_seq.as_bytes(), b.kmer_seq.as_bytes(), 7);
    let marker_red = if a.marker_id == b.marker_id && a.allele_idx == b.allele_idx {
        0.25
    } else if a.marker_id == b.marker_id {
        0.10
    } else {
        0.0
    };

    (block_red + 0.5 * seq_red + marker_red).max(0.0)
}

fn kmer_subseq_jaccard(seq_a: &[u8], seq_b: &[u8], sub_k: usize) -> f64 {
    let k = sub_k.min(seq_a.len()).min(seq_b.len()).min(31);
    if k == 0 {
        return 0.0;
    }
    let set_a: HashSet<u64> = if k <= 31 {
        KmerIterU64::new(seq_a, k).map(|h| h.canonical).collect()
    } else {
        return 0.0;
    };
    let set_b: HashSet<u64> = KmerIterU64::new(seq_b, k).map(|h| h.canonical).collect();
    if set_a.is_empty() || set_b.is_empty() {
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

/// Evaluate objective $F(S) = \sum_{k \in S} I(k) - \gamma_{\mathrm{red}} \sum_{\{a,b\} \subseteq S} R(k_a, k_b)$
/// given scores `info` and symmetric redundancy matrix `red` (indexed over the candidate pool).
pub fn evaluate_objective(
    selected_indices: &[usize],
    info: &[f64],
    red: &[Vec<f64>],
    gamma_red: f64,
) -> f64 {
    let mut sum_i = 0.0f64;
    let mut sum_r = 0.0f64;
    for (pos_a, &a) in selected_indices.iter().enumerate() {
        sum_i += info[a];
        for &b in &selected_indices[pos_a + 1..] {
            sum_r += red[a][b];
        }
    }
    sum_i - gamma_red * sum_r
}

/// Stage 2 CELF max-heap lazy-greedy optimizer over a pre-pruned candidate pool with
/// explicit `info` vector and symmetric `red` matrix (`R(a, b) >= 0`).
pub fn celf_optimize_matrix(
    info: &[f64],
    red: &[Vec<f64>],
    gamma_red: f64,
    m_max: usize,
) -> Result<(Vec<usize>, f64, usize)> {
    let n = info.len();
    if red.len() != n || red.iter().any(|row| row.len() != n) {
        bail!("redundancy matrix dimensions must match info.len()={}", n);
    }
    if gamma_red < 0.0 {
        bail!("gamma_red must be >= 0, got {}", gamma_red);
    }
    if m_max == 0 || n == 0 {
        return Ok((Vec::new(), 0.0, 0));
    }

    #[derive(Clone, Copy, Eq, PartialEq)]
    struct HeapItem {
        gain: OrdF64,
        idx: usize,
        eval_iter: usize,
    }

    impl Ord for HeapItem {
        fn cmp(&self, other: &Self) -> Ordering {
            self.gain
                .cmp(&other.gain)
                .then_with(|| other.idx.cmp(&self.idx))
        }
    }

    impl PartialOrd for HeapItem {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }

    let mut heap = BinaryHeap::with_capacity(n);
    let mut eval_count = 0usize;
    for (idx, &val) in info.iter().enumerate() {
        eval_count += 1;
        if val > 0.0 {
            heap.push(HeapItem {
                gain: OrdF64(val),
                idx,
                eval_iter: 0,
            });
        }
    }

    let mut selected: Vec<usize> = Vec::with_capacity(m_max.min(n));
    while selected.len() < m_max {
        let Some(top) = heap.pop() else {
            break;
        };
        if top.gain.0 <= 0.0 {
            break;
        }
        if top.eval_iter == selected.len() {
            selected.push(top.idx);
        } else {
            let mut penalty = 0.0f64;
            for &s in &selected {
                penalty += red[top.idx][s];
            }
            let g_new = info[top.idx] - gamma_red * penalty;
            eval_count += 1;
            if g_new > 0.0 {
                heap.push(HeapItem {
                    gain: OrdF64(g_new),
                    idx: top.idx,
                    eval_iter: selected.len(),
                });
            }
        }
    }

    let obj = evaluate_objective(&selected, info, red, gamma_red);
    Ok((selected, obj, eval_count))
}

/// Standard naive greedy baseline on the same `(info, red)` instance (for verifying CELF exactness & speedup).
pub fn naive_greedy_matrix(
    info: &[f64],
    red: &[Vec<f64>],
    gamma_red: f64,
    m_max: usize,
) -> (Vec<usize>, f64, usize) {
    let n = info.len();
    let mut in_s = vec![false; n];
    let mut selected = Vec::new();
    let mut eval_count = 0usize;

    while selected.len() < m_max {
        let mut best: Option<(usize, f64)> = None;
        for idx in 0..n {
            if in_s[idx] {
                continue;
            }
            let penalty: f64 = selected.iter().map(|&s| red[idx][s]).sum();
            let gain = info[idx] - gamma_red * penalty;
            eval_count += 1;
            if gain > 0.0 {
                let better = match best {
                    None => true,
                    Some((b_idx, b_gain)) => {
                        gain > b_gain || (gain == b_gain && idx < b_idx)
                    }
                };
                if better {
                    best = Some((idx, gain));
                }
            }
        }
        if let Some((idx, _)) = best {
            in_s[idx] = true;
            selected.push(idx);
        } else {
            break;
        }
    }

    let obj = evaluate_objective(&selected, info, red, gamma_red);
    (selected, obj, eval_count)
}

/// Full two-stage Algorithm 1 runner on `CandidateSignature`s using `default_pairwise_redundancy`.
pub fn select_signatures_celf(
    candidates: &[CandidateSignature],
    cfg: &CelfConfig,
) -> Result<CelfSelectionResult> {
    let pruned = stage1_prune(candidates, cfg);
    let m = pruned.len();
    if m == 0 || cfg.m_max == 0 {
        return Ok(CelfSelectionResult {
            selected_original_indices: Vec::new(),
            selected_signatures: Vec::new(),
            objective_value: 0.0,
            pruned_pool_size: m,
            eval_count: 0,
        });
    }

    let info: Vec<f64> = pruned.iter().map(|&i| candidates[i].info_score).collect();
    let mut red = vec![vec![0.0f64; m]; m];
    for i in 0..m {
        for j in (i + 1)..m {
            let r = default_pairwise_redundancy(
                &candidates[pruned[i]],
                &candidates[pruned[j]],
                cfg.fragment_decorrelation_bp,
            );
            red[i][j] = r;
            red[j][i] = r;
        }
    }

    let (sel_local, obj, eval_count) =
        celf_optimize_matrix(&info, &red, cfg.gamma_red, cfg.m_max)?;

    let selected_original_indices: Vec<usize> = sel_local.iter().map(|&li| pruned[li]).collect();
    let selected_signatures: Vec<SignatureRecord> = selected_original_indices
        .iter()
        .map(|&oi| candidates[oi].to_signature_record())
        .collect();

    Ok(CelfSelectionResult {
        selected_original_indices,
        selected_signatures,
        objective_value: obj,
        pruned_pool_size: m,
        eval_count,
    })
}

/// Exact Branch-and-Bound QIP solver for small instances (`|V'| <= 200`):
/// maximizes $F(S) = \sum_{i \in S} I_i - \gamma_{\mathrm{red}} \sum_{\{a,b\} \subseteq S} R_{ab}$
/// subject to $|S| \le M_{\max}$, using CELF as a warm-start incumbent and an admissible
/// submodular + minimum-pair upper bound.
pub fn solve_exact_qip(
    info: &[f64],
    red: &[Vec<f64>],
    gamma_red: f64,
    m_max: usize,
) -> Result<(Vec<usize>, f64)> {
    let n = info.len();
    if n > 200 {
        bail!("exact QIP solver requires |V'| <= 200, got {}", n);
    }
    if red.len() != n || red.iter().any(|r| r.len() != n) {
        bail!("redundancy matrix dimensions must match info.len()={}", n);
    }
    if gamma_red < 0.0 {
        bail!("gamma_red must be >= 0");
    }
    if n == 0 || m_max == 0 {
        return Ok((Vec::new(), 0.0));
    }

    // Order variables descending by info[i] for rapid branch pruning
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| info[b].total_cmp(&info[a]).then_with(|| a.cmp(&b)));

    let info_ord: Vec<f64> = order.iter().map(|&i| info[i]).collect();
    let mut red_ord = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in 0..n {
            red_ord[i][j] = red[order[i]][order[j]].max(0.0);
        }
    }

    // Warm start from CELF
    let (warm_sel, warm_obj, _) = celf_optimize_matrix(&info_ord, &red_ord, gamma_red, m_max)?;
    let mut best_obj = warm_obj;
    let mut best_set = warm_sel;

    let mut cur_set: Vec<usize> = Vec::with_capacity(m_max.min(n));
    let mut gains_buf: Vec<(f64, usize)> = Vec::with_capacity(n);
    let mut pair_r_buf: Vec<f64> = Vec::new();

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        pos: usize,
        cur_obj: f64,
        cur_set: &mut Vec<usize>,
        best_obj: &mut f64,
        best_set: &mut Vec<usize>,
        info: &[f64],
        red: &[Vec<f64>],
        gamma_red: f64,
        m_max: usize,
        gains_buf: &mut Vec<(f64, usize)>,
        pair_r_buf: &mut Vec<f64>,
    ) {
        if cur_obj > *best_obj + 1e-12 {
            *best_obj = cur_obj;
            *best_set = cur_set.clone();
        }
        let rem_cap = m_max.saturating_sub(cur_set.len());
        if rem_cap == 0 || pos >= info.len() {
            return;
        }

        // Compute upper bound on additional gain achievable from [pos..n)
        gains_buf.clear();
        for j in pos..info.len() {
            let pen: f64 = cur_set.iter().map(|&s| red[j][s]).sum();
            let mj = info[j] - gamma_red * pen;
            if mj > 0.0 {
                gains_buf.push((mj, j));
            }
        }
        if gains_buf.is_empty() {
            return;
        }
        gains_buf.sort_by(|a, b| b.0.total_cmp(&a.0));

        let k_take = rem_cap.min(gains_buf.len());
        // Upper bound over any subset T of size t <= k_take:
        // sum of top t marginal gains minus sum of smallest (t*(t-1)/2) pairwise R among positive candidates.
        let mut best_ub = cur_obj;
        let mut prefix_sum = 0.0f64;

        // Collect all pairwise R among positive-gain remaining candidates if small enough to bound tightly
        let pos_pool_len = gains_buf.len();
        let use_pair_lb = gamma_red > 0.0 && k_take >= 2 && pos_pool_len <= 64;
        if use_pair_lb {
            pair_r_buf.clear();
            for a in 0..pos_pool_len {
                let ia = gains_buf[a].1;
                for b in (a + 1)..pos_pool_len {
                    let ib = gains_buf[b].1;
                    pair_r_buf.push(red[ia][ib]);
                }
            }
            pair_r_buf.sort_by(|a, b| a.total_cmp(b));
        }

        let mut pair_lb_prefix = 0.0f64;
        let mut pairs_used = 0usize;
        for t in 1..=k_take {
            prefix_sum += gains_buf[t - 1].0;
            if use_pair_lb {
                let needed_pairs = t * (t - 1) / 2;
                while pairs_used < needed_pairs && pairs_used < pair_r_buf.len() {
                    pair_lb_prefix += pair_r_buf[pairs_used];
                    pairs_used += 1;
                }
            }
            let cand_ub = cur_obj + prefix_sum - gamma_red * pair_lb_prefix;
            if cand_ub > best_ub {
                best_ub = cand_ub;
            }
        }

        if best_ub <= *best_obj + 1e-12 {
            return;
        }

        // Branch on next positive candidate (only branching on candidates with mj > 0 is exact
        // because R >= 0 => adding a candidate with mj <= 0 can never improve F!)
        let pen_pos: f64 = cur_set.iter().map(|&s| red[pos][s]).sum();
        let m_pos = info[pos] - gamma_red * pen_pos;
        if m_pos > 0.0 {
            cur_set.push(pos);
            dfs(
                pos + 1,
                cur_obj + m_pos,
                cur_set,
                best_obj,
                best_set,
                info,
                red,
                gamma_red,
                m_max,
                gains_buf,
                pair_r_buf,
            );
            cur_set.pop();
        }

        // Exclude `pos`
        dfs(
            pos + 1,
            cur_obj,
            cur_set,
            best_obj,
            best_set,
            info,
            red,
            gamma_red,
            m_max,
            gains_buf,
            pair_r_buf,
        );
    }

    dfs(
        0,
        0.0,
        &mut cur_set,
        &mut best_obj,
        &mut best_set,
        &info_ord,
        &red_ord,
        gamma_red,
        m_max,
        &mut gains_buf,
        &mut pair_r_buf,
    );

    let mut orig_set: Vec<usize> = best_set.into_iter().map(|oi| order[oi]).collect();
    orig_set.sort_unstable();
    let verified_obj = evaluate_objective(&orig_set, info, red, gamma_red);
    Ok((orig_set, verified_obj))
}

/// Convenience helper: check if a candidate k-mer string is valid ASCII ACGT for encoding.
pub fn is_valid_acgt_kmer(seq: &str) -> bool {
    let bytes = seq.as_bytes();
    !bytes.is_empty() && bytes.len() <= 31 && encode_kmer_u64(bytes).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;
    struct TestRng(u64);

    impl TestRng {
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn next_f64(&mut self, lo: f64, hi: f64) -> f64 {
            let u = ((self.next_u64() >> 11) as f64) / ((1u64 << 53) as f64);
            lo + u * (hi - lo)
        }
    }

    fn random_dna(rng: &mut TestRng, len: usize) -> String {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|_| BASES[(rng.next_u64() & 3) as usize] as char)
            .collect()
    }

    #[test]
    fn test_celf_matches_naive_greedy_and_is_faster() {
        let mut rng = TestRng(12345);
        let n = 120usize;
        let mut candidates = Vec::with_capacity(n);

        for i in 0..n {
            let seq = random_dna(&mut rng, 31);
            let block = (i / 30) as u16; // 4 blocks of 300 bp
            let pos_bp = (i as u64) * 10;
            // Distribute 55 passing candidates evenly across all 4 blocks
            let (u, d, disc) = if (i * 55) / 120 != ((i + 1) * 55) / 120 {
                (
                    rng.next_f64(0.56, 0.98),
                    rng.next_f64(0.53, 0.98),
                    rng.next_f64(0.49, 0.98),
                )
            } else {
                // Pruned out by Stage 1
                (0.30, 0.40, 0.30)
            };
            let info = AssayScoringProfile::default().score(u, d, disc, false, false);
            candidates.push(CandidateSignature {
                signature_id: format!("sig_{}", i),
                marker_id: MarkerId::new(format!("m_{}", i / 5)),
                allele_idx: (i % 2) as u16,
                kmer_len: 31,
                kmer_seq: seq,
                block_index: block,
                pos_bp,
                is_core_anchor: false,
                info_score: info,
                uniqueness: u,
                detectability: d,
                discrimination: disc,
            });
        }

        let cfg = CelfConfig::default();
        let pruned = stage1_prune(&candidates, &cfg);
        assert_eq!(pruned.len(), 55);

        let m = pruned.len();
        let info: Vec<f64> = pruned.iter().map(|&i| candidates[i].info_score).collect();
        let mut red = vec![vec![0.0; m]; m];
        for i in 0..m {
            for j in (i + 1)..m {
                let r = default_pairwise_redundancy(
                    &candidates[pruned[i]],
                    &candidates[pruned[j]],
                    cfg.fragment_decorrelation_bp,
                );
                red[i][j] = r;
                red[j][i] = r;
            }
        }

        let (celf_sel, celf_obj, celf_evals) =
            celf_optimize_matrix(&info, &red, cfg.gamma_red, cfg.m_max).unwrap();
        let (naive_sel, naive_obj, naive_evals) =
            naive_greedy_matrix(&info, &red, cfg.gamma_red, cfg.m_max);

        assert_eq!(celf_sel, naive_sel, "CELF must produce exact same greedy set");
        assert!((celf_obj - naive_obj).abs() < 1e-12);
        assert!(
            celf_evals < naive_evals,
            "CELF evals ({}) should be strictly fewer than naive greedy ({})",
            celf_evals,
            naive_evals
        );

        // Verify selected markers span multiple decorrelated blocks
        let res = select_signatures_celf(&candidates, &cfg).unwrap();
        let blocks: HashSet<u16> = res.selected_signatures.iter().map(|s| s.block_index).collect();
        assert!(blocks.len() >= 3, "expected markers spread across blocks, got {:?}", blocks);
    }

    #[test]
    fn test_celf_vs_exact_qip_small_approximation_gap() {
        let mut rng = TestRng(909);
        let n = 22usize;
        let gamma_red = 0.55;
        let m_max = 6usize;

        let info: Vec<f64> = (0..n).map(|_| rng.next_f64(0.5, 1.0)).collect();
        let mut red = vec![vec![0.0; n]; n];
        for i in 0..n {
            for j in (i + 1)..n {
                let r = if i / 5 == j / 5 {
                    rng.next_f64(0.25, 0.60)
                } else {
                    rng.next_f64(0.0, 0.10)
                };
                red[i][j] = r;
                red[j][i] = r;
            }
        }

        let (_celf_sel, celf_obj, _) = celf_optimize_matrix(&info, &red, gamma_red, m_max).unwrap();
        let (qip_sel, qip_obj) = solve_exact_qip(&info, &red, gamma_red, m_max).unwrap();

        assert!(qip_sel.len() <= m_max);
        assert!(
            qip_obj + 1e-12 >= celf_obj,
            "QIP optimum {} must be >= CELF {}",
            qip_obj,
            celf_obj
        );
        let gap = (qip_obj - celf_obj) / qip_obj.max(1e-9);
        assert!(gap < 0.05, "unexpectedly large approximation gap: {}", gap);
    }

    #[test]
    fn test_wet_lab_assay_constraints_gc_tm_and_homopolymer() {
        let constraints = AssayDesignConstraints {
            min_gc: 0.40,
            max_gc: 0.60,
            min_tm_c: 55.0,
            max_tm_c: 70.0,
            max_homopolymer_run: Some(3),
            na_molar: 0.05,
        };

        // 25bp with 52% GC and no homopolymer > 3
        let good = b"ACGTACGTGACTAGCTGACTAGCGT";
        assert!(constraints.passes(good));

        // Low GC (AT-rich)
        let at_rich = b"AAATTTAAATTTAAATTTAAATTTT";
        assert!(!constraints.passes(at_rich));

        // Homopolymer run AAAA
        let poly_a = b"ACGTACGAAAATGACTGACTAGCGT";
        assert!(!constraints.passes(poly_a));

        let cands = vec![
            CandidateSignature {
                signature_id: "s_good".into(),
                marker_id: MarkerId::new("m1"),
                allele_idx: 0,
                kmer_len: 25,
                kmer_seq: String::from_utf8_lossy(good).into_owned(),
                block_index: 0,
                pos_bp: 10,
                is_core_anchor: false,
                info_score: 0.9,
                uniqueness: 0.9,
                detectability: 0.9,
                discrimination: 0.9,
            },
            CandidateSignature {
                signature_id: "s_at".into(),
                marker_id: MarkerId::new("m2"),
                allele_idx: 0,
                kmer_len: 25,
                kmer_seq: String::from_utf8_lossy(at_rich).into_owned(),
                block_index: 1,
                pos_bp: 500,
                is_core_anchor: false,
                info_score: 0.99,
                uniqueness: 0.99,
                detectability: 0.99,
                discrimination: 0.99,
            },
        ];

        let cfg = CelfConfig {
            assay_constraints: Some(constraints),
            ..Default::default()
        };
        let res = select_signatures_celf(&cands, &cfg).unwrap();
        assert_eq!(res.pruned_pool_size, 1);
        assert_eq!(res.selected_signatures[0].signature_id, "s_good");
    }

    #[test]
    fn test_exact_qip_rejects_oversized() {
        let info = vec![1.0; 201];
        let red = vec![vec![0.0; 201]; 201];
        assert!(solve_exact_qip(&info, &red, 0.5, 5).is_err());
    }
}
