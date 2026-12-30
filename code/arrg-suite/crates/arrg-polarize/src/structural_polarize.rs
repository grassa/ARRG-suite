use crate::align::{CbcSegmentInterval, SyntenicChain};
use crate::inference::FelsensteinWorkspace;
use crate::subst::SubstModel;
use crate::topology::OutgroupTree;
use arrg_core::ids::StableUid;
use arrg_core::math::logsumexp;
use arrg_core::schema::{AdjacencyRecord, RearrangementRecord, SegmentStateRecord};
use arrg_core::types::{Extremity, PolarizationSource, RearrangementType};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

/// A syntenically mapped segment hit in an outgroup assembly.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OutgroupSegmentHit {
    pub stable_uid: StableUid,
    pub contig: String,
    pub order_rank: i32,
    pub orientation: i8, // +1, -1, or 0
    pub aligned_fraction: f64,
}

/// Ordered syntenic block map for a single outgroup taxon `O_r`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct OutgroupSyntenicOrder {
    pub outgroup_name: String,
    pub hits_by_uid: HashMap<StableUid, Vec<OutgroupSegmentHit>>,
    pub contigs: HashMap<String, Vec<OutgroupSegmentHit>>,
}

impl OutgroupSyntenicOrder {
    pub fn from_hits(outgroup_name: impl Into<String>, mut hits: Vec<OutgroupSegmentHit>) -> Self {
        let outgroup_name = outgroup_name.into();
        hits.sort_by(|a, b| a.contig.cmp(&b.contig).then_with(|| a.order_rank.cmp(&b.order_rank)));
        let mut hits_by_uid: HashMap<StableUid, Vec<OutgroupSegmentHit>> = HashMap::new();
        let mut contigs: HashMap<String, Vec<OutgroupSegmentHit>> = HashMap::new();
        for h in hits {
            hits_by_uid.entry(h.stable_uid.clone()).or_default().push(h.clone());
            contigs.entry(h.contig.clone()).or_default().push(h);
        }
        Self {
            outgroup_name,
            hits_by_uid,
            contigs,
        }
    }

    pub fn from_segment_states(
        outgroup_name: impl Into<String>,
        states: &[SegmentStateRecord],
    ) -> Self {
        let hits = states
            .iter()
            .filter(|s| s.z_present > 0)
            .map(|s| OutgroupSegmentHit {
                stable_uid: s.stable_uid.clone(),
                contig: s.contig.clone(),
                order_rank: s.order_rank,
                orientation: s.orientation,
                aligned_fraction: s.post_prob.clamp(0.0, 1.0),
            })
            .collect();
        Self::from_hits(outgroup_name, hits)
    }

    /// Derives syntenic segment order directly from chained PAF alignments and `cbc` segments.
    pub fn from_syntenic_chains(
        outgroup_name: impl Into<String>,
        chains: &[SyntenicChain],
        cbc_segments: &[CbcSegmentInterval],
    ) -> Self {
        let mut by_contig: HashMap<String, Vec<(u64, OutgroupSegmentHit)>> = HashMap::new();

        for chain in chains {
            let mut segs: Vec<&CbcSegmentInterval> = cbc_segments
                .iter()
                .filter(|s| s.tname == chain.tname && s.tstart < chain.tend && chain.tstart < s.tend)
                .collect();
            segs.sort_by_key(|s| s.tstart);

            for seg in segs {
                let seg_len = (seg.tend - seg.tstart).max(1);
                let mut covered_bp = 0u64;
                for aln in &chain.alignments {
                    let ov = aln.tend.min(seg.tend).saturating_sub(aln.tstart.max(seg.tstart));
                    covered_bp += ov;
                }
                let frac = (covered_bp as f64 / seg_len as f64).clamp(0.0, 1.0);
                if frac <= 0.0 {
                    continue;
                }
                let orient = if chain.strand == '-' { -1 } else { 1 };
                // Approximate query coordinate along contig for ordering
                let approx_qpos = if chain.strand == '+' {
                    chain.qstart + seg.tstart.saturating_sub(chain.tstart)
                } else {
                    chain.qend.saturating_sub(seg.tstart.saturating_sub(chain.tstart))
                };
                by_contig.entry(chain.qname.clone()).or_default().push((
                    approx_qpos,
                    OutgroupSegmentHit {
                        stable_uid: StableUid::new(seg.stable_uid.clone()),
                        contig: chain.qname.clone(),
                        order_rank: 0,
                        orientation: orient,
                        aligned_fraction: frac,
                    },
                ));
            }
        }

        let mut all_hits = Vec::new();
        for (_contig, mut items) in by_contig {
            items.sort_by_key(|(qpos, _)| *qpos);
            for (rank, (_, mut hit)) in items.into_iter().enumerate() {
                hit.order_rank = rank as i32;
                all_hits.push(hit);
            }
        }
        Self::from_hits(outgroup_name, all_hits)
    }

    /// Checks whether two segments are co-localized on the same contig within `max_rank_gap`.
    fn has_syntenic_anchor_pair(
        &self,
        left: &StableUid,
        right: &StableUid,
        max_rank_gap: i32,
    ) -> bool {
        let Some(lhits) = self.hits_by_uid.get(left) else {
            return false;
        };
        let Some(rhits) = self.hits_by_uid.get(right) else {
            return false;
        };
        for l in lhits {
            for r in rhits {
                if l.contig == r.contig && (l.order_rank - r.order_rank).abs() <= max_rank_gap {
                    return true;
                }
            }
        }
        false
    }

    /// Collects all canonical undirected breakpoint extremity pairs `(seg_a, ext_a, seg_b, ext_b)`
    /// observed between adjacent blocks (gap `<= max_intervening_blocks + 1`) on outgroup contigs.
    fn observed_extremity_pairs(&self, max_intervening_blocks: usize) -> HashSet<CanonicalExtPair> {
        let mut set = HashSet::new();
        for blocks in self.contigs.values() {
            for i in 0..blocks.len() {
                let a = &blocks[i];
                if a.orientation == 0 {
                    continue;
                }
                let exit_ext = if a.orientation > 0 {
                    Extremity::Tail
                } else {
                    Extremity::Head
                };
                let max_j = (i + 2 + max_intervening_blocks).min(blocks.len());
                for b in &blocks[(i + 1)..max_j] {
                    if b.orientation == 0 {
                        continue;
                    }
                    let entry_ext = if b.orientation > 0 {
                        Extremity::Head
                    } else {
                        Extremity::Tail
                    };
                    set.insert(CanonicalExtPair::new(
                        a.stable_uid.clone(),
                        exit_ext,
                        b.stable_uid.clone(),
                        entry_ext,
                    ));
                }
            }
        }
        set
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct CanonicalExtPair {
    seg_1: StableUid,
    ext_1: Extremity,
    seg_2: StableUid,
    ext_2: Extremity,
}

impl CanonicalExtPair {
    fn new(sa: StableUid, ea: Extremity, sb: StableUid, eb: Extremity) -> Self {
        let ord_a = (&sa.0, ea.as_str());
        let ord_b = (&sb.0, eb.as_str());
        if ord_a <= ord_b {
            Self {
                seg_1: sa,
                ext_1: ea,
                seg_2: sb,
                ext_2: eb,
            }
        } else {
            Self {
                seg_1: sb,
                ext_1: eb,
                seg_2: sa,
                ext_2: ea,
            }
        }
    }

    fn from_adjacency(adj: &AdjacencyRecord) -> Self {
        Self::new(adj.seg_a.clone(), adj.ext_a, adj.seg_b.clone(), adj.ext_b)
    }
}

/// Configuration for structural presence/absence and karyotype polarization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StructuralPolarizeConfig {
    pub min_present_aligned_fraction: f64,
    pub max_anchor_rank_gap: i32,
    pub max_intervening_blocks: usize,
    /// Equilibrium frequency `[pi_absent_or_std, pi_present_or_inv]`.
    pub state_frequencies: [f64; 2],
    /// Scale multiplier from sequence branch lengths to structural gain/loss/inversion branch lengths.
    pub structural_rate_scale: f64,
    /// Use focal allele frequency prior `(1 - f, f)` fallback when outgroups are missing.
    pub use_frequency_fallback: bool,
}

impl Default for StructuralPolarizeConfig {
    fn default() -> Self {
        Self {
            min_present_aligned_fraction: 0.5,
            max_anchor_rank_gap: 4,
            max_intervening_blocks: 0,
            state_frequencies: [0.5, 0.5],
            structural_rate_scale: 0.5,
            use_frequency_fallback: true,
        }
    }
}

/// Input describing a polymorphic segment (`Z in {0, 1}`) to polarize as derived insertion vs derived deletion.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentPolarizeInput {
    pub stable_uid: StableUid,
    pub focal_present_count: usize,
    pub focal_total_count: usize,
    pub left_anchor_uid: Option<StableUid>,
    pub right_anchor_uid: Option<StableUid>,
    /// Optional spatial-ARG inherited probability that ancestral state was present (`Z = 1`).
    pub spatial_arg_inherited_p_present: Option<f64>,
}

/// Polarization result for a segment's presence/absence state (`Z in {0, 1}`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentPolarizationResult {
    pub stable_uid: StableUid,
    /// `0` => ancestral absent (derived insertion); `1` => ancestral present (derived deletion).
    pub ancestral_z_present: u8,
    pub prob_ancestral_absent: f64,
    pub prob_ancestral_present: f64,
    pub derived_event_type: RearrangementType,
    pub polarization_source: PolarizationSource,
}

/// Ancestral karyotype classification for a breakpoint extremity cluster.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum AncestralKaryotype {
    Std,
    Inv,
}

/// Input describing competing `Std` vs `Inv` breakpoint extremity adjacencies for a cluster.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KaryotypePolarizeInput {
    pub bp_cluster_id: String,
    pub std_adjacencies: Vec<AdjacencyRecord>,
    pub inv_adjacencies: Vec<AdjacencyRecord>,
    pub focal_std_count: usize,
    pub focal_inv_count: usize,
    /// Optional spatial-ARG inherited probability that ancestral karyotype was `Std`.
    pub spatial_arg_inherited_p_std: Option<f64>,
}

/// Polarization result for a breakpoint cluster's ancestral karyotype (`Std` vs `Inv`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KaryotypePolarizationResult {
    pub bp_cluster_id: String,
    pub ancestral_karyotype: AncestralKaryotype,
    pub prob_ancestral_std: f64,
    pub prob_ancestral_inv: f64,
    pub polarization_source: PolarizationSource,
}

impl KaryotypePolarizationResult {
    /// Updates `is_derived_polarized` on matching `AdjacencyRecord`s in `bp_cluster_id`.
    pub fn apply_to_adjacencies(&self, adjacencies: &mut [AdjacencyRecord]) {
        for adj in adjacencies {
            if adj.bp_cluster_id != self.bp_cluster_id {
                continue;
            }
            let is_inv = adj.karyotype_class.eq_ignore_ascii_case("inv");
            let is_std = adj.karyotype_class.eq_ignore_ascii_case("std");
            if is_inv {
                adj.is_derived_polarized = Some(self.ancestral_karyotype == AncestralKaryotype::Std);
            } else if is_std {
                adj.is_derived_polarized = Some(self.ancestral_karyotype == AncestralKaryotype::Inv);
            }
        }
    }

    /// Updates `is_derived_polarized` on matching `RearrangementRecord`s in `bp_cluster_id`.
    pub fn apply_to_rearrangements(&self, events: &mut [RearrangementRecord]) {
        for ev in events {
            if ev.bp_cluster_id == self.bp_cluster_id {
                ev.is_derived_polarized = Some(self.ancestral_karyotype == AncestralKaryotype::Std);
            }
        }
    }
}

/// Polarizes segment presence/absence (`Z in {0, 1}`: derived insertion vs derived deletion)
/// across `1..M` outgroups using syntenic block-order chaining + 2-state Felsenstein pruning.
pub fn polarize_segment_presence_absence(
    tree: &OutgroupTree,
    branch_lengths: &[f64],
    outgroup_orders: &[OutgroupSyntenicOrder],
    segments: &[SegmentPolarizeInput],
    cfg: &StructuralPolarizeConfig,
) -> Vec<SegmentPolarizationResult> {
    let model = SubstModel::f81(cfg.state_frequencies.to_vec())
        .unwrap_or_else(|_| SubstModel::jc69_k(2).unwrap());
    let scaled_branches: Vec<f64> = branch_lengths
        .iter()
        .map(|&d| (d * cfg.structural_rate_scale).max(1e-6))
        .collect();
    let n_out = tree.num_outgroups();

    segments
        .par_iter()
        .map_init(
            || {
                let mut ws = FelsensteinWorkspace::new(tree, &model);
                ws.prepare_branches(&model, &scaled_branches, 1.0);
                ws
            },
            |ws, seg| {
                let mut masks = Vec::with_capacity(n_out);
                let mut n_missing = 0usize;

                for order in outgroup_orders.iter().take(n_out) {
                    let is_present = order
                        .hits_by_uid
                        .get(&seg.stable_uid)
                        .map(|hits| {
                            hits.iter()
                                .any(|h| h.aligned_fraction >= cfg.min_present_aligned_fraction)
                        })
                        .unwrap_or(false);

                    if is_present {
                        masks.push(0b10u64); // Z = 1 (present)
                    } else if let (Some(l), Some(r)) = (&seg.left_anchor_uid, &seg.right_anchor_uid)
                    {
                        if order.has_syntenic_anchor_pair(l, r, cfg.max_anchor_rank_gap) {
                            masks.push(0b01u64); // Z = 0 (absent between syntenic anchors)
                        } else {
                            n_missing += 1;
                            masks.push(0b11u64);
                        }
                    } else {
                        n_missing += 1;
                        masks.push(0b11u64);
                    }
                }
                while masks.len() < n_out {
                    n_missing += 1;
                    masks.push(0b11u64);
                }

                // Fallback annotation for unaligned blocks
                if n_missing == n_out {
                    if let Some(p_pres) = seg.spatial_arg_inherited_p_present {
                        let p_pres = p_pres.clamp(1e-6, 1.0 - 1e-6);
                        let p_abs = 1.0 - p_pres;
                        let anc = u8::from(p_pres >= 0.5);
                        return SegmentPolarizationResult {
                            stable_uid: seg.stable_uid.clone(),
                            ancestral_z_present: anc,
                            prob_ancestral_absent: p_abs,
                            prob_ancestral_present: p_pres,
                            derived_event_type: if anc == 0 {
                                RearrangementType::Insertion
                            } else {
                                RearrangementType::Deletion
                            },
                            polarization_source: PolarizationSource::SpatialArgInherited,
                        };
                    }
                    let p_pres = if cfg.use_frequency_fallback && seg.focal_total_count > 0 {
                        (seg.focal_present_count as f64 / seg.focal_total_count as f64)
                            .clamp(0.01, 0.99)
                    } else {
                        0.5
                    };
                    let p_abs = 1.0 - p_pres;
                    let anc = u8::from(p_pres >= 0.5);
                    return SegmentPolarizationResult {
                        stable_uid: seg.stable_uid.clone(),
                        ancestral_z_present: anc,
                        prob_ancestral_absent: p_abs,
                        prob_ancestral_present: p_pres,
                        derived_event_type: if anc == 0 {
                            RearrangementType::Insertion
                        } else {
                            RearrangementType::Deletion
                        },
                        polarization_source: PolarizationSource::InferredNoOutgroup,
                    };
                }

                let ln_abs = ws.eval_log_likelihood_given_anc(tree, 0, &masks, None);
                let ln_pres = ws.eval_log_likelihood_given_anc(tree, 1, &masks, None);

                let (prior_abs, prior_pres) = if cfg.use_frequency_fallback
                    && seg.focal_total_count >= 2
                {
                    // Mild folded-frequency prior weight: higher-frequency state is slightly more likely ancestral
                    let f = (seg.focal_present_count as f64 / seg.focal_total_count as f64)
                        .clamp(0.05, 0.95);
                    (1.0 - f, f)
                } else {
                    (0.5, 0.5)
                };

                let lp0 = ln_abs + prior_abs.ln();
                let lp1 = ln_pres + prior_pres.ln();
                let lse = logsumexp(&[lp0, lp1]);
                let p_abs = (lp0 - lse).exp();
                let p_pres = (lp1 - lse).exp();
                let anc = u8::from(p_pres >= p_abs);

                let source = if n_missing == 0 {
                    PolarizationSource::OutgroupMultiCtmcEbSfs
                } else {
                    PolarizationSource::OutgroupPartialMissing
                };

                SegmentPolarizationResult {
                    stable_uid: seg.stable_uid.clone(),
                    ancestral_z_present: anc,
                    prob_ancestral_absent: p_abs,
                    prob_ancestral_present: p_pres,
                    derived_event_type: if anc == 0 {
                        RearrangementType::Insertion
                    } else {
                        RearrangementType::Deletion
                    },
                    polarization_source: source,
                }
            },
        )
        .collect()
}

/// Polarizes breakpoint extremity adjacencies (`Std` vs `Inv` ancestral karyotype) across `1..M`
/// outgroups using syntenic block-order extremity matching + 2-state Felsenstein pruning.
pub fn polarize_karyotype_adjacencies(
    tree: &OutgroupTree,
    branch_lengths: &[f64],
    outgroup_orders: &[OutgroupSyntenicOrder],
    clusters: &[KaryotypePolarizeInput],
    cfg: &StructuralPolarizeConfig,
) -> Vec<KaryotypePolarizationResult> {
    let model = SubstModel::f81(cfg.state_frequencies.to_vec())
        .unwrap_or_else(|_| SubstModel::jc69_k(2).unwrap());
    let scaled_branches: Vec<f64> = branch_lengths
        .iter()
        .map(|&d| (d * cfg.structural_rate_scale).max(1e-6))
        .collect();
    let n_out = tree.num_outgroups();

    // Precompute observed canonical extremity pairs for each outgroup
    let og_pairs: Vec<HashSet<CanonicalExtPair>> = outgroup_orders
        .iter()
        .take(n_out)
        .map(|ord| ord.observed_extremity_pairs(cfg.max_intervening_blocks))
        .collect();

    clusters
        .par_iter()
        .map_init(
            || {
                let mut ws = FelsensteinWorkspace::new(tree, &model);
                ws.prepare_branches(&model, &scaled_branches, 1.0);
                ws
            },
            |ws, cluster| {
                let std_pairs: Vec<CanonicalExtPair> = cluster
                    .std_adjacencies
                    .iter()
                    .map(CanonicalExtPair::from_adjacency)
                    .collect();
                let inv_pairs: Vec<CanonicalExtPair> = cluster
                    .inv_adjacencies
                    .iter()
                    .map(CanonicalExtPair::from_adjacency)
                    .collect();

                let mut masks = Vec::with_capacity(n_out);
                let mut n_missing = 0usize;

                for pairs in &og_pairs {
                    let has_std = !std_pairs.is_empty() && std_pairs.iter().any(|p| pairs.contains(p));
                    let has_inv = !inv_pairs.is_empty() && inv_pairs.iter().any(|p| pairs.contains(p));
                    match (has_std, has_inv) {
                        (true, false) => masks.push(0b01u64), // state 0 = Std
                        (false, true) => masks.push(0b10u64), // state 1 = Inv
                        _ => {
                            n_missing += 1;
                            masks.push(0b11u64); // unaligned / ambiguous
                        }
                    }
                }
                while masks.len() < n_out {
                    n_missing += 1;
                    masks.push(0b11u64);
                }

                if n_missing == n_out {
                    if let Some(p_std) = cluster.spatial_arg_inherited_p_std {
                        let p_std = p_std.clamp(1e-6, 1.0 - 1e-6);
                        let p_inv = 1.0 - p_std;
                        return KaryotypePolarizationResult {
                            bp_cluster_id: cluster.bp_cluster_id.clone(),
                            ancestral_karyotype: if p_std >= 0.5 {
                                AncestralKaryotype::Std
                            } else {
                                AncestralKaryotype::Inv
                            },
                            prob_ancestral_std: p_std,
                            prob_ancestral_inv: p_inv,
                            polarization_source: PolarizationSource::SpatialArgInherited,
                        };
                    }
                    let tot = cluster.focal_std_count + cluster.focal_inv_count;
                    let p_std = if cfg.use_frequency_fallback && tot > 0 {
                        (cluster.focal_std_count as f64 / tot as f64).clamp(0.01, 0.99)
                    } else {
                        0.5
                    };
                    let p_inv = 1.0 - p_std;
                    return KaryotypePolarizationResult {
                        bp_cluster_id: cluster.bp_cluster_id.clone(),
                        ancestral_karyotype: if p_std >= 0.5 {
                            AncestralKaryotype::Std
                        } else {
                            AncestralKaryotype::Inv
                        },
                        prob_ancestral_std: p_std,
                        prob_ancestral_inv: p_inv,
                        polarization_source: PolarizationSource::InferredNoOutgroup,
                    };
                }

                let ln_std = ws.eval_log_likelihood_given_anc(tree, 0, &masks, None);
                let ln_inv = ws.eval_log_likelihood_given_anc(tree, 1, &masks, None);

                let tot = cluster.focal_std_count + cluster.focal_inv_count;
                let (prior_std, prior_inv) = if cfg.use_frequency_fallback && tot >= 2 {
                    let f = (cluster.focal_std_count as f64 / tot as f64).clamp(0.05, 0.95);
                    (f, 1.0 - f)
                } else {
                    (0.5, 0.5)
                };

                let lp0 = ln_std + prior_std.ln();
                let lp1 = ln_inv + prior_inv.ln();
                let lse = logsumexp(&[lp0, lp1]);
                let p_std = (lp0 - lse).exp();
                let p_inv = (lp1 - lse).exp();
                let anc = if p_std >= p_inv {
                    AncestralKaryotype::Std
                } else {
                    AncestralKaryotype::Inv
                };

                let source = if n_missing == 0 {
                    PolarizationSource::OutgroupMultiCtmcEbSfs
                } else {
                    PolarizationSource::OutgroupPartialMissing
                };

                KaryotypePolarizationResult {
                    bp_cluster_id: cluster.bp_cluster_id.clone(),
                    ancestral_karyotype: anc,
                    prob_ancestral_std: p_std,
                    prob_ancestral_inv: p_inv,
                    polarization_source: source,
                }
            },
        )
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::types::AdjacencyClass;

    fn make_adj(id: &str, sa: &str, ea: Extremity, sb: &str, eb: Extremity, kclass: &str) -> AdjacencyRecord {
        AdjacencyRecord {
            adj_id: id.to_string(),
            seg_a: StableUid::new(sa),
            ext_a: ea,
            seg_b: StableUid::new(sb),
            ext_b: eb,
            adjacency_class: AdjacencyClass::Tight,
            dark_span_len_bp: 0,
            dominant_knot_class: None,
            bp_cluster_id: "bp_inv1".to_string(),
            karyotype_class: kclass.to_string(),
            post_support: 0.99,
            is_derived_polarized: None,
        }
    }

    #[test]
    fn test_structural_insertion_vs_deletion_and_fallback() {
        let tree = OutgroupTree::ladderized_count(3).unwrap();
        let branches = vec![0.03, 0.05, 0.06, 0.12, 0.22];

        // Segment order: A -- (INS_SEG or DEL_SEG) -- B
        // Outgroups O1, O2, O3:
        // - For seg_ins: absent between anchors A and B in all 3 outgroups -> derived Insertion!
        // - For seg_del: present in O1 and O2, missing anchors in O3 -> derived Deletion (OutgroupPartialMissing)!
        // - For seg_unaligned_arg: no anchors or hits in any outgroup, has SpatialArgInherited!
        let o1 = OutgroupSyntenicOrder::from_hits(
            "O1",
            vec![
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("A"),
                    contig: "c1".into(),
                    order_rank: 0,
                    orientation: 1,
                    aligned_fraction: 0.98,
                },
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("B"),
                    contig: "c1".into(),
                    order_rank: 1,
                    orientation: 1,
                    aligned_fraction: 0.98,
                },
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("seg_del"),
                    contig: "c2".into(),
                    order_rank: 0,
                    orientation: 1,
                    aligned_fraction: 0.95,
                },
            ],
        );
        let o2 = OutgroupSyntenicOrder::from_hits(
            "O2",
            vec![
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("A"),
                    contig: "c1".into(),
                    order_rank: 0,
                    orientation: 1,
                    aligned_fraction: 0.95,
                },
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("B"),
                    contig: "c1".into(),
                    order_rank: 1,
                    orientation: 1,
                    aligned_fraction: 0.95,
                },
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("seg_del"),
                    contig: "c2".into(),
                    order_rank: 0,
                    orientation: 1,
                    aligned_fraction: 0.90,
                },
            ],
        );
        let o3 = OutgroupSyntenicOrder::from_hits(
            "O3",
            vec![
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("A"),
                    contig: "c1".into(),
                    order_rank: 0,
                    orientation: 1,
                    aligned_fraction: 0.92,
                },
                OutgroupSegmentHit {
                    stable_uid: StableUid::new("B"),
                    contig: "c1".into(),
                    order_rank: 1,
                    orientation: 1,
                    aligned_fraction: 0.92,
                },
            ],
        );

        let inputs = vec![
            SegmentPolarizeInput {
                stable_uid: StableUid::new("seg_ins"),
                focal_present_count: 3,
                focal_total_count: 20,
                left_anchor_uid: Some(StableUid::new("A")),
                right_anchor_uid: Some(StableUid::new("B")),
                spatial_arg_inherited_p_present: None,
            },
            SegmentPolarizeInput {
                stable_uid: StableUid::new("seg_del"),
                focal_present_count: 17,
                focal_total_count: 20,
                left_anchor_uid: None,
                right_anchor_uid: None,
                spatial_arg_inherited_p_present: None,
            },
            SegmentPolarizeInput {
                stable_uid: StableUid::new("seg_unaligned_arg"),
                focal_present_count: 10,
                focal_total_count: 20,
                left_anchor_uid: None,
                right_anchor_uid: None,
                spatial_arg_inherited_p_present: Some(0.12),
            },
            SegmentPolarizeInput {
                stable_uid: StableUid::new("seg_no_out"),
                focal_present_count: 2,
                focal_total_count: 20,
                left_anchor_uid: None,
                right_anchor_uid: None,
                spatial_arg_inherited_p_present: None,
            },
        ];

        let res = polarize_segment_presence_absence(
            &tree,
            &branches,
            &[o1, o2, o3],
            &inputs,
            &StructuralPolarizeConfig::default(),
        );

        assert_eq!(res[0].ancestral_z_present, 0);
        assert_eq!(res[0].derived_event_type, RearrangementType::Insertion);
        assert_eq!(res[0].polarization_source, PolarizationSource::OutgroupMultiCtmcEbSfs);
        assert!(res[0].prob_ancestral_absent > 0.95);

        assert_eq!(res[1].ancestral_z_present, 1);
        assert_eq!(res[1].derived_event_type, RearrangementType::Deletion);
        assert_eq!(res[1].polarization_source, PolarizationSource::OutgroupPartialMissing);
        assert!(res[1].prob_ancestral_present > 0.90);

        assert_eq!(res[2].ancestral_z_present, 0);
        assert_eq!(res[2].polarization_source, PolarizationSource::SpatialArgInherited);

        assert_eq!(res[3].ancestral_z_present, 0);
        assert_eq!(res[3].polarization_source, PolarizationSource::InferredNoOutgroup);
    }

    #[test]
    fn test_structural_inversion_karyotype_polarization() {
        let tree = OutgroupTree::ladderized_count(3).unwrap();
        let branches = vec![0.03, 0.05, 0.06, 0.12, 0.22];

        // Standard order: A(+1) -> B(+1) -> C(+1) -> D(+1)
        // Inverted order: A(+1) -> C(-1) -> B(-1) -> D(+1)
        // Outgroups O1, O3 have Std; O2 is unaligned/broken -> Ancestral = Std, Inv is derived!
        let make_std = |name: &str| {
            OutgroupSyntenicOrder::from_hits(
                name,
                vec![
                    OutgroupSegmentHit {
                        stable_uid: StableUid::new("A"),
                        contig: "c1".into(),
                        order_rank: 0,
                        orientation: 1,
                        aligned_fraction: 1.0,
                    },
                    OutgroupSegmentHit {
                        stable_uid: StableUid::new("B"),
                        contig: "c1".into(),
                        order_rank: 1,
                        orientation: 1,
                        aligned_fraction: 1.0,
                    },
                    OutgroupSegmentHit {
                        stable_uid: StableUid::new("C"),
                        contig: "c1".into(),
                        order_rank: 2,
                        orientation: 1,
                        aligned_fraction: 1.0,
                    },
                    OutgroupSegmentHit {
                        stable_uid: StableUid::new("D"),
                        contig: "c1".into(),
                        order_rank: 3,
                        orientation: 1,
                        aligned_fraction: 1.0,
                    },
                ],
            )
        };
        let o1 = make_std("O1");
        let o2 = OutgroupSyntenicOrder::from_hits("O2", vec![]); // missing
        let o3 = make_std("O3");

        let mut adjs = vec![
            make_adj("adj_std1", "A", Extremity::Tail, "B", Extremity::Head, "Std"),
            make_adj("adj_std2", "C", Extremity::Tail, "D", Extremity::Head, "Std"),
            make_adj("adj_inv1", "A", Extremity::Tail, "C", Extremity::Tail, "Inv"),
            make_adj("adj_inv2", "B", Extremity::Head, "D", Extremity::Head, "Inv"),
        ];

        let cluster = KaryotypePolarizeInput {
            bp_cluster_id: "bp_inv1".to_string(),
            std_adjacencies: vec![adjs[0].clone(), adjs[1].clone()],
            inv_adjacencies: vec![adjs[2].clone(), adjs[3].clone()],
            focal_std_count: 14,
            focal_inv_count: 6,
            spatial_arg_inherited_p_std: None,
        };

        let res = polarize_karyotype_adjacencies(
            &tree,
            &branches,
            &[o1, o2, o3],
            &[cluster],
            &StructuralPolarizeConfig::default(),
        );
        assert_eq!(res[0].ancestral_karyotype, AncestralKaryotype::Std);
        assert_eq!(res[0].polarization_source, PolarizationSource::OutgroupPartialMissing);
        assert!(res[0].prob_ancestral_std > 0.95);

        res[0].apply_to_adjacencies(&mut adjs);
        assert_eq!(adjs[0].is_derived_polarized, Some(false)); // Std is ancestral
        assert_eq!(adjs[1].is_derived_polarized, Some(false));
        assert_eq!(adjs[2].is_derived_polarized, Some(true));  // Inv is derived
        assert_eq!(adjs[3].is_derived_polarized, Some(true));
    }
}
