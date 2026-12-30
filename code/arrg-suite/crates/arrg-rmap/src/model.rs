use arrg_core::{
    sigmoid, logit, AdjacencyClass, AdjacencyRecord, KnotClass, KnotRecord, SegmentClass,
    SegmentRecord, StableUid,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};

/// 5-point Gauss-Legendre nodes and weights on [-1, 1] for exact interval averaging of kappa(x).
const GL5_NODES: [f64; 5] = [
    -0.906_179_845_938_664,
    -0.538_469_310_105_683_1,
    0.0,
    0.538_469_310_105_683_1,
    0.906_179_845_938_664,
];
const GL5_WEIGHTS: [f64; 5] = [
    0.236_926_885_056_189_1,
    0.478_628_670_499_366_5,
    0.568_888_888_888_888_9,
    0.478_628_670_499_366_5,
    0.236_926_885_056_189_1,
];

/// Classification of an interval on the ARRG homology axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum IntervalKind {
    Segment,
    Tight,
    DarkSpan,
}

impl IntervalKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Segment => "segment",
            Self::Tight => "TIGHT",
            Self::DarkSpan => "DARK_SPAN",
        }
    }

    pub fn from_adjacency_class(c: AdjacencyClass) -> Self {
        match c {
            AdjacencyClass::Tight => Self::Tight,
            AdjacencyClass::DarkSpan => Self::DarkSpan,
        }
    }
}

/// Genomic covariates attached to a homology interval for Source 4 prior modeling.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GenomicCovariates {
    pub gene_density: f64,
    pub telomere_proximity: f64,
    pub centromere_proximity: f64,
    pub methylation: f64,
    pub knot_class: Option<KnotClass>,
    pub repeat_risk: f64,
    /// Physical length of an unanchored repeat/TE insertion inside a `DARK_SPAN`.
    /// Stored separately so TE insertions do not distort the shared homology coordinate axis.
    pub dark_span_len_bp: u64,
}

/// A single interval (segment interior or macro-adjacency) carrying baseline genetic distance ΔM_{0,t}.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HomologyMapInterval {
    pub interval_id: String,
    pub stable_uid: Option<StableUid>,
    pub left: f64,
    pub right: f64,
    pub kind: IntervalKind,
    /// Baseline homokaryotypic genetic-distance increment ΔM_{0,t} in Morgans (> 0).
    pub delta_m0: f64,
    pub covariates: GenomicCovariates,
    pub bp_cluster_id: Option<String>,
}

impl HomologyMapInterval {
    /// Length in homology-axis base pairs.
    pub fn homology_len_bp(&self) -> f64 {
        (self.right - self.left).max(0.0)
    }

    /// Physical denominator (bp) for converting ΔM_{0,t} (Morgans) to cM/Mb.
    /// For zero-width adjacency intervals, uses `dark_span_len_bp` if nonzero else 1.0 bp
    /// while keeping homology coordinates undistorted.
    pub fn rate_denominator_bp(&self) -> f64 {
        let h_len = self.homology_len_bp();
        if h_len > 0.0 {
            h_len
        } else if self.covariates.dark_span_len_bp > 0 {
            self.covariates.dark_span_len_bp as f64
        } else {
            1.0
        }
    }

    /// Baseline recombination rate r_0 in cM/Mb = (ΔM_{0,t} * 100 cM) / (len_bp / 1e6 Mb).
    pub fn r0_cm_mb(&self) -> f64 {
        let bp = self.rate_denominator_bp();
        (self.delta_m0 * 1e8) / bp
    }

    /// Sets `delta_m0` from a rate in cM/Mb.
    pub fn set_r0_cm_mb(&mut self, r0_cm_mb: f64) {
        let bp = self.rate_denominator_bp();
        self.delta_m0 = (r0_cm_mb.max(1e-12) * bp) / 1e8;
    }

    pub fn midpoint(&self) -> f64 {
        0.5 * (self.left + self.right)
    }

    pub fn from_segment(seg: &SegmentRecord, default_r0_cm_mb: f64) -> Self {
        let len_bp = (seg.tskit_right - seg.tskit_left).max(1.0);
        let delta_m0 = (default_r0_cm_mb.max(1e-12) * len_bp) / 1e8;
        let is_cent = matches!(seg.knot_class, Some(KnotClass::CentromereSat));
        let is_telo = matches!(seg.knot_class, Some(KnotClass::Telomere));
        Self {
            interval_id: seg.stable_uid.to_string(),
            stable_uid: Some(seg.stable_uid.clone()),
            left: seg.tskit_left,
            right: seg.tskit_right,
            kind: IntervalKind::Segment,
            delta_m0,
            covariates: GenomicCovariates {
                gene_density: if seg.segment_class == SegmentClass::Colinear {
                    0.5
                } else {
                    0.1
                },
                telomere_proximity: if is_telo { 1.0 } else { 0.0 },
                centromere_proximity: if is_cent { 1.0 } else { 0.0 },
                methylation: 0.0,
                knot_class: seg.knot_class,
                repeat_risk: seg.repeat_risk,
                dark_span_len_bp: 0,
            },
            bp_cluster_id: None,
        }
    }

    pub fn from_adjacency(
        adj: &AdjacencyRecord,
        left: f64,
        right: f64,
        default_r0_cm_mb: f64,
    ) -> Self {
        let kind = IntervalKind::from_adjacency_class(adj.adjacency_class);
        let denom_bp = if right > left {
            right - left
        } else if adj.dark_span_len_bp > 0 {
            adj.dark_span_len_bp as f64
        } else {
            1.0
        };
        let is_cent = matches!(adj.dominant_knot_class, Some(KnotClass::CentromereSat));
        let is_telo = matches!(adj.dominant_knot_class, Some(KnotClass::Telomere));
        // For DARK_SPAN TE insertions, baseline ΔM_0 is attached directly to the adjacency
        // rather than scaling linearly with TE insertion length unless biologically supported.
        let effective_init_bp = match kind {
            IntervalKind::DarkSpan => denom_bp.min(1_000.0),
            _ => denom_bp,
        };
        let delta_m0 = (default_r0_cm_mb.max(1e-12) * effective_init_bp) / 1e8;
        Self {
            interval_id: adj.adj_id.clone(),
            stable_uid: None,
            left,
            right: right.max(left),
            kind,
            delta_m0,
            covariates: GenomicCovariates {
                gene_density: 0.0,
                telomere_proximity: if is_telo { 1.0 } else { 0.0 },
                centromere_proximity: if is_cent { 1.0 } else { 0.0 },
                methylation: if kind == IntervalKind::DarkSpan { 0.7 } else { 0.0 },
                knot_class: adj.dominant_knot_class,
                repeat_risk: if kind == IntervalKind::DarkSpan { 0.9 } else { 0.1 },
                dark_span_len_bp: adj.dark_span_len_bp,
            },
            bp_cluster_id: Some(adj.bp_cluster_id.clone()),
        }
    }
}

/// Builds an ordered list of segment and adjacency intervals along the shared homology axis.
/// Adjacent `TIGHT` / `DARK_SPAN` records sit between their endpoint segments without expanding
/// segment homology coordinates when `dark_span_len_bp` is large.
pub fn build_homology_axis(
    segments: &[SegmentRecord],
    adjacencies: &[AdjacencyRecord],
    knots: &[KnotRecord],
    default_r0_cm_mb: f64,
) -> Vec<HomologyMapInterval> {
    let mut seg_by_uid: HashMap<&StableUid, &SegmentRecord> = HashMap::new();
    for s in segments {
        seg_by_uid.insert(&s.stable_uid, s);
    }
    let mut knot_by_uid: HashMap<&StableUid, &KnotRecord> = HashMap::new();
    for k in knots {
        knot_by_uid.insert(&k.stable_uid, k);
    }

    let mut ordered_segs: Vec<&SegmentRecord> = segments.iter().collect();
    ordered_segs.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));

    let mut adj_by_pair: HashMap<(&StableUid, &StableUid), Vec<&AdjacencyRecord>> = HashMap::new();
    for a in adjacencies {
        adj_by_pair.entry((&a.seg_a, &a.seg_b)).or_default().push(a);
    }

    let mut out = Vec::with_capacity(ordered_segs.len() + adjacencies.len());
    for (i, seg) in ordered_segs.iter().enumerate() {
        let mut item = HomologyMapInterval::from_segment(seg, default_r0_cm_mb);
        if item.covariates.knot_class.is_none() {
            if let Some(k) = knot_by_uid.get(&seg.stable_uid) {
                item.covariates.knot_class = Some(k.knot_class);
                if k.knot_class == KnotClass::CentromereSat {
                    item.covariates.centromere_proximity = 1.0;
                } else if k.knot_class == KnotClass::Telomere {
                    item.covariates.telomere_proximity = 1.0;
                }
            }
        }
        out.push(item);

        if i + 1 < ordered_segs.len() {
            let next = ordered_segs[i + 1];
            let gap_left = seg.tskit_right;
            let gap_right = next.tskit_left.max(gap_left);
            if let Some(adjs) = adj_by_pair.get(&(&seg.stable_uid, &next.stable_uid)) {
                for adj in adjs {
                    out.push(HomologyMapInterval::from_adjacency(
                        adj,
                        gap_left,
                        gap_right,
                        default_r0_cm_mb,
                    ));
                }
            } else if let Some(adjs) = adj_by_pair.get(&(&next.stable_uid, &seg.stable_uid)) {
                for adj in adjs {
                    out.push(HomologyMapInterval::from_adjacency(
                        adj,
                        gap_left,
                        gap_right,
                        default_r0_cm_mb,
                    ));
                }
            }
        }
    }
    out
}

/// Parametric heterokaryotypic breakpoint suppression curve parameters per inversion cluster:
/// Inside `[left, right]`:
///   κ(x) = κ_min + (κ_max - κ_min) * (1 - exp(-d(x) / ℓ_in))
/// Outside `[left, right]`:
///   κ(x) = 1 - (1 - κ_min) * exp(-d_out(x) / ℓ_out)
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct InversionParams {
    pub kappa_min: f64,
    pub kappa_max: f64,
    pub ell_in: f64,
    pub ell_out: f64,
}

impl Default for InversionParams {
    fn default() -> Self {
        Self {
            kappa_min: 0.02,
            kappa_max: 0.65,
            ell_in: 50_000.0,
            ell_out: 20_000.0,
        }
    }
}

impl InversionParams {
    pub fn clamped(self) -> Self {
        let kmin = self.kappa_min.clamp(1e-5, 0.999);
        let kmax = self.kappa_max.clamp(kmin + 1e-6, 0.999999);
        Self {
            kappa_min: kmin,
            kappa_max: kmax,
            ell_in: self.ell_in.clamp(1.0, 1e9),
            ell_out: self.ell_out.clamp(1.0, 1e9),
        }
    }

    /// Maps `(kappa_min, kappa_max, ell_in, ell_out)` to unconstrained R^4.
    pub fn to_unconstrained(&self) -> [f64; 4] {
        let p = self.clamped();
        let u_min = logit(p.kappa_min);
        let span = ((p.kappa_max - p.kappa_min) / (1.0 - p.kappa_min)).clamp(1e-6, 1.0 - 1e-6);
        let u_span = logit(span);
        [u_min, u_span, p.ell_in.ln(), p.ell_out.ln()]
    }

    /// Reconstructs constrained parameters from unconstrained R^4.
    pub fn from_unconstrained(u: &[f64; 4]) -> Self {
        let kmin = sigmoid(u[0].clamp(-14.0, 14.0)).clamp(1e-6, 0.99999);
        let span = sigmoid(u[1].clamp(-14.0, 14.0)).clamp(1e-6, 0.99999);
        let kmax = (kmin + (1.0 - kmin) * span).clamp(kmin, 0.999999);
        let ell_in = u[2].clamp(0.0, 20.0).exp();
        let ell_out = u[3].clamp(0.0, 20.0).exp();
        Self {
            kappa_min: kmin,
            kappa_max: kmax,
            ell_in,
            ell_out,
        }
    }
}

/// An inversion breakpoint cluster on the homology axis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InversionRegion {
    pub bp_cluster_id: String,
    pub left: f64,
    pub right: f64,
    pub params: InversionParams,
}

impl InversionRegion {
    /// Pointwise heterokaryotypic recombination suppression multiplier κ(x) ∈ [0, 1].
    pub fn eval_kappa(&self, x: f64) -> f64 {
        let p = &self.params;
        if x >= self.left && x <= self.right {
            let d = (x - self.left).min(self.right - x).max(0.0);
            let val = p.kappa_min + (p.kappa_max - p.kappa_min) * (1.0 - (-d / p.ell_in).exp());
            val.clamp(0.0, 1.0)
        } else {
            let d_out = if x < self.left {
                self.left - x
            } else {
                x - self.right
            };
            let val = 1.0 - (1.0 - p.kappa_min) * (-d_out / p.ell_out).exp();
            val.clamp(0.0, 1.0)
        }
    }

    /// Piecewise Gauss-Legendre average of κ(x) over `[a, b]`.
    pub fn eval_kappa_interval(&self, a: f64, b: f64) -> f64 {
        if b <= a {
            return self.eval_kappa(a);
        }
        // Split at breakpoints so exponential kinks at `left` and `right` are integrated cleanly.
        let mut pts = [a, 0.0, 0.0, b];
        let mut len = 1;
        if self.left > a && self.left < b {
            pts[len] = self.left;
            len += 1;
        }
        if self.right > a && self.right < b {
            pts[len] = self.right;
            len += 1;
        }
        pts[len] = b;
        len += 1;

        let total = b - a;
        let mut accum = 0.0;
        for w in pts[..len].windows(2) {
            let lo = w[0];
            let hi = w[1];
            if hi <= lo {
                continue;
            }
            let half = 0.5 * (hi - lo);
            let mid = 0.5 * (hi + lo);
            let mut sub = 0.0;
            for (&node, &wt) in GL5_NODES.iter().zip(GL5_WEIGHTS.iter()) {
                sub += wt * self.eval_kappa(mid + half * node);
            }
            accum += half * sub;
        }
        (accum / total).clamp(0.0, 1.0)
    }
}

/// A hemizygous presence/absence variation (PAV) region where κ = 0.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PavRegion {
    pub left: f64,
    pub right: f64,
    pub stable_uid: Option<StableUid>,
}

impl PavRegion {
    pub fn contains(&self, x: f64) -> bool {
        x >= self.left && x <= self.right
    }

    pub fn overlaps_interval(&self, a: f64, b: f64) -> bool {
        if a == b {
            self.contains(a)
        } else {
            a < self.right && self.left < b
        }
    }
}

/// Structural configuration across a diploid/paired pair (G_i, G_j).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PairKaryotypeState {
    Colinear,
    HemizygousPav,
    InversionHet { cluster_idx: usize },
    Composite {
        inversion_indices: Vec<usize>,
        hemizygous_pav: bool,
    },
}

/// Structural landscape holding inversions and hemizygous PAVs.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct StructuralLandscape {
    pub inversions: Vec<InversionRegion>,
    pub pavs: Vec<PavRegion>,
}

impl StructuralLandscape {
    pub fn eval_kappa(&self, x: f64, state: &PairKaryotypeState) -> f64 {
        match state {
            PairKaryotypeState::Colinear => 1.0,
            PairKaryotypeState::HemizygousPav => 0.0,
            PairKaryotypeState::InversionHet { cluster_idx } => self
                .inversions
                .get(*cluster_idx)
                .map(|inv| inv.eval_kappa(x))
                .unwrap_or(1.0),
            PairKaryotypeState::Composite {
                inversion_indices,
                hemizygous_pav,
            } => {
                if *hemizygous_pav && self.pavs.iter().any(|p| p.contains(x)) {
                    return 0.0;
                }
                let mut k = 1.0;
                for &idx in inversion_indices {
                    if let Some(inv) = self.inversions.get(idx) {
                        k *= inv.eval_kappa(x);
                    }
                }
                k.clamp(0.0, 1.0)
            }
        }
    }

    pub fn eval_kappa_interval(&self, left: f64, right: f64, state: &PairKaryotypeState) -> f64 {
        match state {
            PairKaryotypeState::Colinear => 1.0,
            PairKaryotypeState::HemizygousPav => 0.0,
            PairKaryotypeState::InversionHet { cluster_idx } => self
                .inversions
                .get(*cluster_idx)
                .map(|inv| inv.eval_kappa_interval(left, right))
                .unwrap_or(1.0),
            PairKaryotypeState::Composite {
                inversion_indices,
                hemizygous_pav,
            } => {
                if *hemizygous_pav && self.pavs.iter().any(|p| p.overlaps_interval(left, right)) {
                    // Fraction of interval outside PAV if partially overlapping
                    if right <= left {
                        return 0.0;
                    }
                    let mut covered = 0.0;
                    for p in &self.pavs {
                        let lo = left.max(p.left);
                        let hi = right.min(p.right);
                        if hi > lo {
                            covered += hi - lo;
                        }
                    }
                    let non_pav_frac = (1.0 - covered / (right - left)).clamp(0.0, 1.0);
                    if non_pav_frac == 0.0 {
                        return 0.0;
                    }
                    let mut k = non_pav_frac;
                    for &idx in inversion_indices {
                        if let Some(inv) = self.inversions.get(idx) {
                            k *= inv.eval_kappa_interval(left, right);
                        }
                    }
                    return k.clamp(0.0, 1.0);
                }
                let mut k = 1.0;
                for &idx in inversion_indices {
                    if let Some(inv) = self.inversions.get(idx) {
                        k *= inv.eval_kappa_interval(left, right);
                    }
                }
                k.clamp(0.0, 1.0)
            }
        }
    }

    /// Returns whether interval `[left, right]` lies within or near an inversion region
    /// (interior or within `3 * ell_out` of a breakpoint).
    pub fn interval_inversion_indices(&self, left: f64, right: f64) -> Vec<usize> {
        let mut out = Vec::new();
        for (idx, inv) in self.inversions.iter().enumerate() {
            let reach = 3.0 * inv.params.ell_out.max(1.0);
            if right >= inv.left - reach && left <= inv.right + reach {
                out.push(idx);
            }
        }
        out
    }
}

/// Biological scaling factor η (global + optional per-sex / ploidy / inbreeding class modifiers).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BiologicalScaling {
    pub eta_global: f64,
    pub class_multipliers: BTreeMap<String, f64>,
}

impl Default for BiologicalScaling {
    fn default() -> Self {
        Self {
            eta_global: 1.0,
            class_multipliers: BTreeMap::new(),
        }
    }
}

impl BiologicalScaling {
    pub fn eta_for_class(&self, class_name: Option<&str>) -> f64 {
        let mult = class_name
            .and_then(|c| self.class_multipliers.get(c).copied())
            .unwrap_or(1.0);
        (self.eta_global * mult).max(1e-12)
    }
}

/// Complete structure-conditioned recombination map model:
///   r(x, G_i, G_j) = r_0(x) * κ(x; G_i, G_j) * η
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RecombinationModel {
    pub intervals: Vec<HomologyMapInterval>,
    pub landscape: StructuralLandscape,
    pub scaling: BiologicalScaling,
}

impl RecombinationModel {
    pub fn new(
        intervals: Vec<HomologyMapInterval>,
        landscape: StructuralLandscape,
        scaling: BiologicalScaling,
    ) -> Self {
        Self {
            intervals,
            landscape,
            scaling,
        }
    }

    /// Evaluates κ on interval `interval_idx` for a given pair karyotype state.
    pub fn interval_kappa(&self, interval_idx: usize, state: &PairKaryotypeState) -> f64 {
        let iv = &self.intervals[interval_idx];
        self.landscape.eval_kappa_interval(iv.left, iv.right, state)
    }

    /// Evaluates effective genetic-distance increment ΔM_eff = η * κ * ΔM_0 (in Morgans).
    pub fn delta_m_eff(
        &self,
        interval_idx: usize,
        state: &PairKaryotypeState,
        class_name: Option<&str>,
    ) -> f64 {
        let dm0 = self.intervals[interval_idx].delta_m0.max(0.0);
        let kappa = self.interval_kappa(interval_idx, state);
        let eta = self.scaling.eta_for_class(class_name);
        dm0 * kappa * eta
    }

    /// Evaluates effective rate r_eff in cM/Mb on interval `interval_idx`.
    pub fn rate_eff_cm_mb(
        &self,
        interval_idx: usize,
        state: &PairKaryotypeState,
        class_name: Option<&str>,
    ) -> f64 {
        let r0 = self.intervals[interval_idx].r0_cm_mb();
        let kappa = self.interval_kappa(interval_idx, state);
        let eta = self.scaling.eta_for_class(class_name);
        r0 * kappa * eta
    }

    /// Haldane single-meiosis crossover probability θ = 0.5 * (1 - exp(-2 * ΔM_eff)).
    pub fn haldane_recomb_prob(
        &self,
        interval_idx: usize,
        state: &PairKaryotypeState,
        class_name: Option<&str>,
    ) -> f64 {
        let dm = self.delta_m_eff(interval_idx, state, class_name);
        haldane_theta(dm)
    }
}

/// Haldane map function θ(d) = 0.5 * (1 - exp(-2d)), numerically stable for tiny d.
#[inline]
pub fn haldane_theta(morgan: f64) -> f64 {
    let d = morgan.max(0.0);
    -0.5 * (-2.0 * d).exp_m1()
}

/// Derivative dθ/dd = exp(-2d).
#[inline]
pub fn haldane_dtheta_dmorgan(morgan: f64) -> f64 {
    (-2.0 * morgan.max(0.0)).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_inversion_kappa_curve_boundaries_and_continuity() {
        let inv = InversionRegion {
            bp_cluster_id: "inv_1".into(),
            left: 150_000.0,
            right: 480_000.0,
            params: InversionParams {
                kappa_min: 0.02,
                kappa_max: 0.70,
                ell_in: 40_000.0,
                ell_out: 15_000.0,
            },
        };
        // Exact value at breakpoints from both sides
        assert!((inv.eval_kappa(150_000.0) - 0.02).abs() < 1e-12);
        assert!((inv.eval_kappa(150_000.0 - 1e-9) - 0.02).abs() < 1e-8);
        assert!((inv.eval_kappa(480_000.0) - 0.02).abs() < 1e-12);

        // Monotonic interior recovery toward center
        let k_near = inv.eval_kappa(160_000.0);
        let k_mid = inv.eval_kappa(315_000.0);
        assert!(k_near > 0.02 && k_mid > k_near && k_mid < 0.70);

        // Exterior recovery toward 1.0
        let k_ext_close = inv.eval_kappa(140_000.0);
        let k_ext_far = inv.eval_kappa(50_000.0);
        assert!(k_ext_close > 0.02 && k_ext_far > k_ext_close && k_ext_far > 0.99);
    }

    #[test]
    fn test_dark_span_te_insertion_does_not_distort_homology_coords() {
        let seg1 = SegmentRecord {
            stable_uid: StableUid::new("uid_seg_1"),
            segment_label: "S1".into(),
            tskit_left: 0.0,
            tskit_right: 100_000.0,
            segment_class: SegmentClass::Colinear,
            knot_class: None,
            repeat_risk: 0.0,
            consensus_order: Some(0),
            group_id: Some("chr1".into()),
            asm_coord_primary: "chr1:0-100000".into(),
        };
        let seg2 = SegmentRecord {
            stable_uid: StableUid::new("uid_seg_2"),
            segment_label: "S2".into(),
            tskit_left: 100_000.0,
            tskit_right: 200_000.0,
            segment_class: SegmentClass::Colinear,
            knot_class: None,
            repeat_risk: 0.0,
            consensus_order: Some(1),
            group_id: Some("chr1".into()),
            asm_coord_primary: "chr1:100000-200000".into(),
        };
        let dark_adj = AdjacencyRecord {
            adj_id: "adj_dark_1".into(),
            seg_a: seg1.stable_uid.clone(),
            ext_a: arrg_core::Extremity::Tail,
            seg_b: seg2.stable_uid.clone(),
            ext_b: arrg_core::Extremity::Head,
            adjacency_class: AdjacencyClass::DarkSpan,
            dark_span_len_bp: 1_500_000, // 1.5 Mb TE insertion
            dominant_knot_class: Some(KnotClass::LtrTe),
            bp_cluster_id: "bp_0".into(),
            karyotype_class: "colinear".into(),
            post_support: 0.99,
            is_derived_polarized: Some(false),
        };

        let intervals = build_homology_axis(&[seg1, seg2], &[dark_adj], &[], 2.0);
        assert_eq!(intervals.len(), 3);
        assert_eq!(intervals[0].kind, IntervalKind::Segment);
        assert_eq!(intervals[1].kind, IntervalKind::DarkSpan);
        assert_eq!(intervals[2].kind, IntervalKind::Segment);
        // Seg2 homology coordinates remain [100_000, 200_000] despite 1.5 Mb TE insertion
        assert_eq!(intervals[2].left, 100_000.0);
        assert_eq!(intervals[2].right, 200_000.0);
        // DARK_SPAN keeps its baseline ΔM_0 capped/decoupled from the 1.5 Mb TE insertion size
        assert!(intervals[1].delta_m0 < 0.001);
        assert_eq!(intervals[1].covariates.dark_span_len_bp, 1_500_000);
    }

    #[test]
    fn test_pav_kappa_zero_and_colinear_one() {
        let mut landscape = StructuralLandscape::default();
        landscape.pavs.push(PavRegion {
            left: 50_000.0,
            right: 80_000.0,
            stable_uid: None,
        });
        assert_eq!(
            landscape.eval_kappa_interval(55_000.0, 75_000.0, &PairKaryotypeState::Colinear),
            1.0
        );
        assert_eq!(
            landscape.eval_kappa_interval(55_000.0, 75_000.0, &PairKaryotypeState::HemizygousPav),
            0.0
        );
    }
}
