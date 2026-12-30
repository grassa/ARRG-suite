use anyhow::{ensure, Result};
use arrg_core::{
    EpochId, KnotClass, LineageRecord, MarkerId, MarkerRecord, SegmentClass, SegmentRecord,
    StableUid,
};
use arrg_store::{
    marker_lineage_path, markers_path, segment_lineage_path, segments_path, write_lineage,
    write_markers, write_segments,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

/// Split-only coordinate ledger across epoch transition $E_{n-1} \to E_n$ (Section 2.5.2 & Fig. 3B).
///
/// Guarantees:
/// - Existing segments may only be subdivided in place (`split_segment_in_place`), keeping the
///   union `[left, right)` identical and preserving **zero shift** in all flanking intervals.
/// - Logical grouping (`group_segments_logically`) updates `group_id` without altering physical offsets.
/// - Novel segments (`SEG_ins`) may only be appended strictly at the right tail (`append_novel_segment`).
/// - Emits `LineageRecord`s for `segment_lineage.parquet` and `marker_lineage.parquet`.
#[derive(Debug, Clone)]
pub struct AxisLedger {
    pub epoch_from: EpochId,
    pub epoch_to: EpochId,
    parent_segments: Vec<SegmentRecord>,
    parent_markers: Vec<MarkerRecord>,
    parent_max_right: f64,
    segments: Vec<SegmentRecord>,
    markers: Vec<MarkerRecord>,
    segment_lineage: Vec<LineageRecord>,
    marker_lineage: Vec<LineageRecord>,
    touched_segments: HashSet<StableUid>,
    touched_markers: HashSet<MarkerId>,
    next_tail_pos: f64,
    split_counter: usize,
    append_counter: usize,
}

impl AxisLedger {
    /// Creates a new split-only coordinate ledger seeded from parent epoch `segments` and `markers`.
    pub fn new(
        epoch_from: EpochId,
        epoch_to: EpochId,
        parent_segments: Vec<SegmentRecord>,
        parent_markers: Vec<MarkerRecord>,
    ) -> Result<Self> {
        let mut sorted_segs = parent_segments;
        sorted_segs.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));
        validate_disjoint_segments(&sorted_segs)?;

        let parent_max_right = sorted_segs
            .iter()
            .map(|s| s.tskit_right)
            .fold(0.0_f64, f64::max);

        Ok(Self {
            epoch_from,
            epoch_to,
            parent_segments: sorted_segs.clone(),
            parent_markers: parent_markers.clone(),
            parent_max_right,
            segments: sorted_segs,
            markers: parent_markers,
            segment_lineage: Vec::new(),
            marker_lineage: Vec::new(),
            touched_segments: HashSet::new(),
            touched_markers: HashSet::new(),
            next_tail_pos: parent_max_right,
            split_counter: 0,
            append_counter: 0,
        })
    }

    pub fn segments(&self) -> &[SegmentRecord] {
        &self.segments
    }

    pub fn markers(&self) -> &[MarkerRecord] {
        &self.markers
    }

    pub fn segment_lineage(&self) -> &[LineageRecord] {
        &self.segment_lineage
    }

    pub fn marker_lineage(&self) -> &[LineageRecord] {
        &self.marker_lineage
    }

    pub fn next_tail_pos(&self) -> f64 {
        self.next_tail_pos
    }

    /// Subdivides `parent_uid` in place at strictly internal breakpoint `split_pos` into
    /// `seg_a` (`[left, split_pos)`) and `seg_b` (`[split_pos, right)`), preserving zero shift
    /// in all flanking segments and reparenting enclosed markers without shifting `tskit_pos`.
    #[allow(clippy::too_many_arguments)]
    pub fn split_segment_in_place(
        &mut self,
        parent_uid: &StableUid,
        split_pos: f64,
        label_a: Option<String>,
        label_b: Option<String>,
        class_a: Option<SegmentClass>,
        class_b: Option<SegmentClass>,
    ) -> Result<(SegmentRecord, SegmentRecord)> {
        let idx = self
            .segments
            .iter()
            .position(|s| &s.stable_uid == parent_uid)
            .ok_or_else(|| anyhow::anyhow!("segment '{}' not found in ledger", parent_uid))?;

        let parent = self.segments[idx].clone();
        ensure!(
            split_pos.is_finite()
                && split_pos > parent.tskit_left
                && split_pos < parent.tskit_right,
            "split_pos {} must lie strictly inside segment '{}' [{}, {})",
            split_pos,
            parent_uid,
            parent.tskit_left,
            parent.tskit_right
        );

        self.split_counter += 1;
        let uid_a = StableUid::from_content(
            "seg",
            format!(
                "{}:split:{}:A:{:.6}:{}",
                parent.stable_uid, self.epoch_to, split_pos, self.split_counter
            )
            .as_bytes(),
        );
        let uid_b = StableUid::from_content(
            "seg",
            format!(
                "{}:split:{}:B:{:.6}:{}",
                parent.stable_uid, self.epoch_to, split_pos, self.split_counter
            )
            .as_bytes(),
        );

        let seg_a = SegmentRecord {
            stable_uid: uid_a.clone(),
            segment_label: label_a.unwrap_or_else(|| format!("{}_a", parent.segment_label)),
            tskit_left: parent.tskit_left,
            tskit_right: split_pos,
            segment_class: class_a.unwrap_or(parent.segment_class),
            knot_class: parent.knot_class,
            repeat_risk: parent.repeat_risk,
            consensus_order: parent.consensus_order,
            group_id: parent.group_id.clone(),
            asm_coord_primary: parent.asm_coord_primary.clone(),
        };
        let seg_b = SegmentRecord {
            stable_uid: uid_b.clone(),
            segment_label: label_b.unwrap_or_else(|| format!("{}_b", parent.segment_label)),
            tskit_left: split_pos,
            tskit_right: parent.tskit_right,
            segment_class: class_b.unwrap_or(parent.segment_class),
            knot_class: parent.knot_class,
            repeat_risk: parent.repeat_risk,
            consensus_order: parent.consensus_order.map(|o| o + 1),
            group_id: parent.group_id.clone(),
            asm_coord_primary: parent.asm_coord_primary.clone(),
        };

        self.segments.splice(idx..=idx, [seg_a.clone(), seg_b.clone()]);
        self.touched_segments.insert(parent.stable_uid.clone());
        self.touched_segments.insert(uid_a.clone());
        self.touched_segments.insert(uid_b.clone());

        for op_uid in [&uid_a, &uid_b] {
            self.segment_lineage.push(LineageRecord {
                child_uid: op_uid.as_str().to_string(),
                parent_uid: parent.stable_uid.as_str().to_string(),
                epoch_from: self.epoch_from.clone(),
                epoch_to: self.epoch_to.clone(),
                operation: "split".to_string(),
            });
        }

        // Reparent markers falling within parent_uid without modifying `tskit_pos`.
        for m in &mut self.markers {
            if &m.stable_uid == parent_uid {
                m.stable_uid = if m.tskit_pos < split_pos {
                    uid_a.clone()
                } else {
                    uid_b.clone()
                };
                self.touched_markers.insert(m.marker_id.clone());
                self.marker_lineage.push(LineageRecord {
                    child_uid: m.marker_id.as_str().to_string(),
                    parent_uid: m.marker_id.as_str().to_string(),
                    epoch_from: self.epoch_from.clone(),
                    epoch_to: self.epoch_to.clone(),
                    operation: "split".to_string(),
                });
            }
        }

        Ok((seg_a, seg_b))
    }

    /// Assigns logical `group_id` to `target_uids` without altering any physical coordinates.
    pub fn group_segments_logically(
        &mut self,
        target_uids: &[StableUid],
        group_id: impl Into<String>,
    ) -> Result<Vec<SegmentRecord>> {
        let group_id = group_id.into();
        let target_set: HashSet<&StableUid> = target_uids.iter().collect();
        let mut found = HashSet::new();
        let mut updated = Vec::new();

        for seg in &mut self.segments {
            if target_set.contains(&seg.stable_uid) {
                seg.group_id = Some(group_id.clone());
                found.insert(seg.stable_uid.clone());
                self.touched_segments.insert(seg.stable_uid.clone());
                self.segment_lineage.push(LineageRecord {
                    child_uid: seg.stable_uid.as_str().to_string(),
                    parent_uid: seg.stable_uid.as_str().to_string(),
                    epoch_from: self.epoch_from.clone(),
                    epoch_to: self.epoch_to.clone(),
                    operation: "group".to_string(),
                });
                updated.push(seg.clone());
            }
        }

        for uid in target_uids {
            ensure!(
                found.contains(uid),
                "cannot group unknown segment '{}'",
                uid
            );
        }
        Ok(updated)
    }

    /// Appends a novel segment (e.g. `SEG_ins`) strictly at the right tail `[next_tail_pos, next_tail_pos + len_bp)`.
    #[allow(clippy::too_many_arguments)]
    pub fn append_novel_segment(
        &mut self,
        len_bp: f64,
        label: impl Into<String>,
        segment_class: SegmentClass,
        knot_class: Option<KnotClass>,
        repeat_risk: f64,
        group_id: Option<String>,
        asm_coord_primary: impl Into<String>,
    ) -> Result<SegmentRecord> {
        ensure!(
            len_bp.is_finite() && len_bp > 0.0,
            "novel segment length must be finite and > 0, got {}",
            len_bp
        );
        self.append_counter += 1;
        let label = label.into();
        let asm_coord_primary = asm_coord_primary.into();
        let left = self.next_tail_pos;
        let right = left + len_bp;
        self.next_tail_pos = right;

        let uid = StableUid::from_content(
            "seg",
            format!(
                "{}:append:{}:{:.6}:{:.6}:{}",
                self.epoch_to, label, left, right, self.append_counter
            )
            .as_bytes(),
        );
        let order = self
            .segments
            .iter()
            .filter_map(|s| s.consensus_order)
            .max()
            .map(|m| m + 1)
            .or(Some(self.segments.len() as u32));

        let rec = SegmentRecord {
            stable_uid: uid.clone(),
            segment_label: label,
            tskit_left: left,
            tskit_right: right,
            segment_class,
            knot_class,
            repeat_risk,
            consensus_order: order,
            group_id,
            asm_coord_primary,
        };
        self.segments.push(rec.clone());
        self.touched_segments.insert(uid.clone());
        self.segment_lineage.push(LineageRecord {
            child_uid: uid.as_str().to_string(),
            parent_uid: uid.as_str().to_string(),
            epoch_from: self.epoch_from.clone(),
            epoch_to: self.epoch_to.clone(),
            operation: "append".to_string(),
        });

        Ok(rec)
    }

    /// Registers a newly discovered marker on an existing/appended segment.
    pub fn append_marker(&mut self, marker: MarkerRecord) -> Result<()> {
        let seg = self
            .segments
            .iter()
            .find(|s| s.stable_uid == marker.stable_uid)
            .ok_or_else(|| {
                anyhow::anyhow!(
                    "marker '{}' references unknown segment '{}'",
                    marker.marker_id,
                    marker.stable_uid
                )
            })?;
        ensure!(
            marker.tskit_pos >= seg.tskit_left && marker.tskit_pos <= seg.tskit_right,
            "marker '{}' pos {} lies outside segment '{}' [{}, {})",
            marker.marker_id,
            marker.tskit_pos,
            seg.stable_uid,
            seg.tskit_left,
            seg.tskit_right
        );
        let mid = marker.marker_id.clone();
        self.markers.push(marker);
        self.touched_markers.insert(mid.clone());
        self.marker_lineage.push(LineageRecord {
            child_uid: mid.as_str().to_string(),
            parent_uid: mid.as_str().to_string(),
            epoch_from: self.epoch_from.clone(),
            epoch_to: self.epoch_to.clone(),
            operation: "append".to_string(),
        });
        Ok(())
    }

    /// Emits `"identity"` lineage records for all unchanged segments and markers,
    /// then verifies split-only coordinate invariants across $E_{n-1} \to E_n$.
    pub fn finalize(mut self) -> Result<FinalizedAxis> {
        let mut sorted_segs = self.segments.clone();
        sorted_segs.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));
        self.segments = sorted_segs;

        for seg in &self.segments {
            if !self.touched_segments.contains(&seg.stable_uid) {
                self.segment_lineage.push(LineageRecord {
                    child_uid: seg.stable_uid.as_str().to_string(),
                    parent_uid: seg.stable_uid.as_str().to_string(),
                    epoch_from: self.epoch_from.clone(),
                    epoch_to: self.epoch_to.clone(),
                    operation: "identity".to_string(),
                });
            }
        }
        for m in &self.markers {
            if !self.touched_markers.contains(&m.marker_id) {
                self.marker_lineage.push(LineageRecord {
                    child_uid: m.marker_id.as_str().to_string(),
                    parent_uid: m.marker_id.as_str().to_string(),
                    epoch_from: self.epoch_from.clone(),
                    epoch_to: self.epoch_to.clone(),
                    operation: "identity".to_string(),
                });
            }
        }

        verify_split_only_invariants(
            &self.parent_segments,
            &self.segments,
            &self.segment_lineage,
            &self.parent_markers,
            &self.markers,
            self.parent_max_right,
        )?;

        Ok(FinalizedAxis {
            segments: self.segments,
            markers: self.markers,
            segment_lineage: self.segment_lineage,
            marker_lineage: self.marker_lineage,
            total_axis_length: self.next_tail_pos,
        })
    }
}

#[derive(Debug, Clone)]
pub struct FinalizedAxis {
    pub segments: Vec<SegmentRecord>,
    pub markers: Vec<MarkerRecord>,
    pub segment_lineage: Vec<LineageRecord>,
    pub marker_lineage: Vec<LineageRecord>,
    pub total_axis_length: f64,
}

impl FinalizedAxis {
    /// Persists `segments.parquet`, `markers.parquet`, `segment_lineage.parquet`, and `marker_lineage.parquet`.
    pub fn write_to_workspace(&self, ws: &Path) -> Result<()> {
        write_segments(segments_path(ws), &self.segments)?;
        write_markers(markers_path(ws), &self.markers)?;
        write_lineage(segment_lineage_path(ws), &self.segment_lineage)?;
        write_lineage(marker_lineage_path(ws), &self.marker_lineage)?;
        Ok(())
    }
}

fn validate_disjoint_segments(segs: &[SegmentRecord]) -> Result<()> {
    for s in segs {
        ensure!(
            s.tskit_left.is_finite()
                && s.tskit_right.is_finite()
                && s.tskit_left >= 0.0
                && s.tskit_left < s.tskit_right,
            "invalid segment '{}' interval [{}, {})",
            s.stable_uid,
            s.tskit_left,
            s.tskit_right
        );
    }
    for pair in segs.windows(2) {
        ensure!(
            pair[0].tskit_right <= pair[1].tskit_left + 1e-9,
            "overlapping segments '{}' [{}, {}) and '{}' [{}, {})",
            pair[0].stable_uid,
            pair[0].tskit_left,
            pair[0].tskit_right,
            pair[1].stable_uid,
            pair[1].tskit_left,
            pair[1].tskit_right
        );
    }
    Ok(())
}

/// Verifies all split-only coordinate invariants across an epoch transition.
pub fn verify_split_only_invariants(
    parent_segments: &[SegmentRecord],
    child_segments: &[SegmentRecord],
    segment_lineage: &[LineageRecord],
    parent_markers: &[MarkerRecord],
    child_markers: &[MarkerRecord],
    parent_max_right: f64,
) -> Result<()> {
    let mut sorted_children = child_segments.to_vec();
    sorted_children.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));
    validate_disjoint_segments(&sorted_children)?;

    let child_by_uid: HashMap<&str, &SegmentRecord> = child_segments
        .iter()
        .map(|s| (s.stable_uid.as_str(), s))
        .collect();

    // Index children produced from each parent UID via lineage
    let mut children_of_parent: BTreeMap<&str, Vec<(&str, &str)>> = BTreeMap::new();
    for lin in segment_lineage {
        children_of_parent
            .entry(lin.parent_uid.as_str())
            .or_default()
            .push((lin.child_uid.as_str(), lin.operation.as_str()));
    }

    // 1. Every parent segment must be preserved identically OR partitioned by splits into exact union [left, right)
    for p in parent_segments {
        if let Some(c) = child_by_uid.get(p.stable_uid.as_str()) {
            ensure!(
                (c.tskit_left - p.tskit_left).abs() < 1e-9
                    && (c.tskit_right - p.tskit_right).abs() < 1e-9,
                "parent segment '{}' shifted from [{}, {}) to [{}, {})",
                p.stable_uid,
                p.tskit_left,
                p.tskit_right,
                c.tskit_left,
                c.tskit_right
            );
        } else {
            let kids = children_of_parent
                .get(p.stable_uid.as_str())
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "parent segment '{}' vanished without split lineage",
                        p.stable_uid
                    )
                })?;
            let mut pieces: Vec<&SegmentRecord> = Vec::new();
            for &(kid_uid, op) in kids {
                ensure!(
                    op == "split",
                    "parent segment '{}' missing without 'split' operation (got '{}')",
                    p.stable_uid,
                    op
                );
                let kid = child_by_uid.get(kid_uid).copied().ok_or_else(|| {
                    anyhow::anyhow!("split child '{}' missing from child_segments", kid_uid)
                })?;
                pieces.push(kid);
            }
            pieces.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));
            ensure!(
                !pieces.is_empty(),
                "parent segment '{}' has empty split pieces",
                p.stable_uid
            );
            ensure!(
                (pieces.first().unwrap().tskit_left - p.tskit_left).abs() < 1e-9
                    && (pieces.last().unwrap().tskit_right - p.tskit_right).abs() < 1e-9,
                "split pieces of '{}' do not preserve outer bounds [{}, {})",
                p.stable_uid,
                p.tskit_left,
                p.tskit_right
            );
            for w in pieces.windows(2) {
                ensure!(
                    (w[0].tskit_right - w[1].tskit_left).abs() < 1e-9,
                    "split pieces of '{}' are not contiguous: {} vs {}",
                    p.stable_uid,
                    w[0].tskit_right,
                    w[1].tskit_left
                );
            }
        }
    }

    // 2. Any appended novel segment must sit strictly at the right tail (>= parent_max_right)
    for lin in segment_lineage {
        if lin.operation == "append" {
            let seg = child_by_uid
                .get(lin.child_uid.as_str())
                .ok_or_else(|| anyhow::anyhow!("appended segment '{}' missing", lin.child_uid))?;
            ensure!(
                seg.tskit_left + 1e-9 >= parent_max_right,
                "appended novel segment '{}' left {} precedes parent_max_right {}",
                seg.stable_uid,
                seg.tskit_left,
                parent_max_right
            );
        }
    }

    // 3. No parent marker may shift its tskit_pos
    let child_m_by_id: HashMap<&str, &MarkerRecord> = child_markers
        .iter()
        .map(|m| (m.marker_id.as_str(), m))
        .collect();
    for pm in parent_markers {
        let cm = child_m_by_id.get(pm.marker_id.as_str()).ok_or_else(|| {
            anyhow::anyhow!("parent marker '{}' missing in child epoch", pm.marker_id)
        })?;
        ensure!(
            (cm.tskit_pos - pm.tskit_pos).abs() < 1e-9,
            "marker '{}' tskit_pos shifted from {} to {}",
            pm.marker_id,
            pm.tskit_pos,
            cm.tskit_pos
        );
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::PolarizationSource;

    fn seg(uid: &str, left: f64, right: f64, order: u32) -> SegmentRecord {
        SegmentRecord {
            stable_uid: StableUid::new(uid),
            segment_label: uid.into(),
            tskit_left: left,
            tskit_right: right,
            segment_class: SegmentClass::Colinear,
            knot_class: None,
            repeat_risk: 0.0,
            consensus_order: Some(order),
            group_id: Some("chr1".into()),
            asm_coord_primary: format!("chr1:{left}-{right}"),
        }
    }

    fn marker(mid: &str, uid: &str, pos: f64) -> MarkerRecord {
        MarkerRecord {
            marker_id: MarkerId::new(mid),
            stable_uid: StableUid::new(uid),
            tskit_pos: pos,
            ref_chrom: "chr1".into(),
            ref_pos: pos as u64,
            ancestral_allele: Some("A".into()),
            ancestral_prob_json: Some("[1.0, 0.0]".into()),
            polarization_source: PolarizationSource::InferredNoOutgroup,
            damage_confounded: false,
            is_structural_junction: false,
        }
    }

    #[test]
    fn test_split_only_coordinate_ledger_invariants() {
        let parent_segs = vec![
            seg("seg_0", 0.0, 100.0, 0),
            seg("seg_1", 100.0, 300.0, 1),
            seg("seg_2", 300.0, 450.0, 2),
        ];
        let parent_markers = vec![
            marker("m0", "seg_0", 50.0),
            marker("m1a", "seg_1", 140.0),
            marker("m1b", "seg_1", 240.0),
            marker("m2", "seg_2", 380.0),
        ];

        let mut ledger = AxisLedger::new(
            EpochId::new("ep1"),
            EpochId::new("ep2"),
            parent_segs,
            parent_markers,
        )
        .unwrap();

        // 1. Split seg_1 at 200.0 in place
        let (sa, sb) = ledger
            .split_segment_in_place(&StableUid::new("seg_1"), 200.0, None, None, None, None)
            .unwrap();
        assert_eq!(sa.tskit_left, 100.0);
        assert_eq!(sa.tskit_right, 200.0);
        assert_eq!(sb.tskit_left, 200.0);
        assert_eq!(sb.tskit_right, 300.0);

        // 2. Logical group assignment does not alter coordinates
        ledger
            .group_segments_logically(&[sa.stable_uid.clone(), sb.stable_uid.clone()], "chr1_inv_grp")
            .unwrap();

        // 3. Novel SEG_ins appended strictly at right tail (>= 450.0)
        let novel = ledger
            .append_novel_segment(
                75.0,
                "SEG_ins_1",
                SegmentClass::Insertion,
                None,
                0.0,
                Some("unplaced".into()),
                "ins1:0-75",
            )
            .unwrap();
        assert_eq!(novel.tskit_left, 450.0);
        assert_eq!(novel.tskit_right, 525.0);

        let finalized = ledger.finalize().unwrap();
        assert_eq!(finalized.segments.len(), 5);
        assert_eq!(finalized.total_axis_length, 525.0);

        // Flanking segments untouched!
        assert_eq!(finalized.segments[0].stable_uid.as_str(), "seg_0");
        assert_eq!(finalized.segments[0].tskit_left, 0.0);
        assert_eq!(finalized.segments[0].tskit_right, 100.0);
        assert_eq!(finalized.segments[3].stable_uid.as_str(), "seg_2");
        assert_eq!(finalized.segments[3].tskit_left, 300.0);
        assert_eq!(finalized.segments[3].tskit_right, 450.0);

        // Markers preserved exact tskit_pos while reparented into split children
        let m1a = finalized
            .markers
            .iter()
            .find(|m| m.marker_id.as_str() == "m1a")
            .unwrap();
        let m1b = finalized
            .markers
            .iter()
            .find(|m| m.marker_id.as_str() == "m1b")
            .unwrap();
        assert_eq!(m1a.stable_uid, sa.stable_uid);
        assert_eq!(m1a.tskit_pos, 140.0);
        assert_eq!(m1b.stable_uid, sb.stable_uid);
        assert_eq!(m1b.tskit_pos, 240.0);

        // Verify lineage operations emitted
        assert!(finalized
            .segment_lineage
            .iter()
            .any(|l| l.operation == "split" && l.parent_uid == "seg_1"));
        assert!(finalized
            .segment_lineage
            .iter()
            .any(|l| l.operation == "group" && l.child_uid == sa.stable_uid.as_str()));
        assert!(finalized
            .segment_lineage
            .iter()
            .any(|l| l.operation == "append" && l.child_uid == novel.stable_uid.as_str()));
        assert!(finalized
            .segment_lineage
            .iter()
            .any(|l| l.operation == "identity" && l.child_uid == "seg_0"));

        // Negative check: verify_split_only_invariants rejects coordinate shifts
        let mut shifted = finalized.segments.clone();
        shifted[3].tskit_left = 305.0;
        assert!(verify_split_only_invariants(
            &[seg("seg_0", 0.0, 100.0, 0), seg("seg_1", 100.0, 300.0, 1), seg("seg_2", 300.0, 450.0, 2)],
            &shifted,
            &finalized.segment_lineage,
            &[marker("m0", "seg_0", 50.0), marker("m1a", "seg_1", 140.0), marker("m1b", "seg_1", 240.0), marker("m2", "seg_2", 380.0)],
            &finalized.markers,
            450.0,
        ).is_err());
    }
}
