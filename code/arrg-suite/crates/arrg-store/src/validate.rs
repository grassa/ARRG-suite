use crate::parquet_io::{
    adjacencies_path, color_phase_overlay_path, genotypes_gl_path, markers_path,
    read_adjacencies, read_batches_parquet, read_color_phase_overlay, read_genotypes_gl,
    read_library_evidence, read_markers, read_posteriors, read_rate_map, read_rearrangements,
    read_segment_states, read_segments, rearrangements_path, segment_states_path, segments_path,
    rate_map_path,
};
use crate::registry::RegistryDb;
use crate::tskit_ffi::{parse_node_haplotype_id, TskitTables, TSK_NODE_IS_SAMPLE};
use anyhow::{bail, Result};
use arrg_core::{PriorFamily, StableUid};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Default)]
pub struct ValidationReport {
    pub sqlite_checked: bool,
    pub trees_checked: bool,
    pub segments_checked: usize,
    pub gl_records_checked: usize,
    pub posterior_simplices_checked: usize,
    pub rearrangements_checked: usize,
    pub z0_checks_passed: usize,
    pub violations: Vec<String>,
}

impl ValidationReport {
    pub fn is_valid(&self) -> bool {
        self.violations.is_empty()
    }
}

fn find_registry_path(ws: &Path) -> Option<PathBuf> {
    for name in ["registry.sqlite", "registry.db", "arrg_registry.sqlite"] {
        let p = ws.join(name);
        if p.exists() {
            return Some(p);
        }
    }
    None
}

fn find_trees_path(ws: &Path) -> Option<PathBuf> {
    for name in ["arg.trees", "arrg.trees", "trees.trees"] {
        let p = ws.join(name);
        if p.exists() {
            return Some(p);
        }
    }
    if let Ok(entries) = fs::read_dir(ws) {
        let mut candidates: Vec<PathBuf> = entries
            .filter_map(|e| e.ok().map(|x| x.path()))
            .filter(|p| p.is_file() && p.extension().and_then(|s| s.to_str()) == Some("trees"))
            .collect();
        candidates.sort();
        return candidates.into_iter().next();
    }
    None
}

const PROB_EPS: f64 = 1e-12;

fn check_prob_01(val: f64, label: &str, violations: &mut Vec<String>) {
    if !val.is_finite() || val < -PROB_EPS || val > 1.0 + PROB_EPS {
        violations.push(format!("{} is not a valid probability in [0, 1]: {}", label, val));
    }
}

fn check_json_prob_simplex(json_str: &str, label: &str, violations: &mut Vec<String>) {
    let parsed: serde_json::Value = match serde_json::from_str(json_str) {
        Ok(v) => v,
        Err(e) => {
            violations.push(format!("{}: invalid JSON '{}': {}", label, json_str, e));
            return;
        }
    };
    let probs: Vec<f64> = match parsed {
        serde_json::Value::Array(arr) => arr
            .iter()
            .filter_map(|v| v.as_f64())
            .collect(),
        serde_json::Value::Object(map) => map
            .values()
            .filter_map(|v| v.as_f64())
            .collect(),
        _ => {
            violations.push(format!("{}: ancestral_prob_json must be array or object", label));
            return;
        }
    };
    if probs.is_empty() {
        violations.push(format!("{}: empty probability simplex", label));
        return;
    }
    let mut sum = 0.0;
    for p in &probs {
        check_prob_01(*p, label, violations);
        sum += *p;
    }
    if (sum - 1.0).abs() > 1e-4 {
        violations.push(format!(
            "{}: probability simplex sums to {} (expected 1.0)",
            label, sum
        ));
    }
}

pub fn validate_workspace(workspace_dir: impl AsRef<Path>) -> Result<ValidationReport> {
    let ws = workspace_dir.as_ref();
    let mut report = ValidationReport::default();

    // 1. SQLite FK integrity
    if let Some(reg_path) = find_registry_path(ws) {
        let db = RegistryDb::open(&reg_path)?;
        let fk_errors = db.check_foreign_key_integrity()?;
        report.violations.extend(fk_errors);
        report.sqlite_checked = true;
    } else {
        report.violations.push(format!(
            "missing SQLite registry (expected registry.sqlite or registry.db in {})",
            ws.display()
        ));
    }

    // 2. Load .trees and check tskit integrity
    let tables = if let Some(trees_path) = find_trees_path(ws) {
        let t = TskitTables::load(&trees_path)?;
        if let Err(e) = t.check_integrity() {
            report
                .violations
                .push(format!("tskit integrity check failed on {}: {}", trees_path.display(), e));
        }
        report.trees_checked = true;
        Some(t)
    } else {
        report.violations.push(format!(
            "missing .trees file in workspace {}",
            ws.display()
        ));
        None
    };

    // 3. Split-only non-overlapping segment intervals inside tskit.sequence_length
    let mut seg_bounds: HashMap<StableUid, (f64, f64)> = HashMap::new();
    let seg_p = segments_path(ws);
    if seg_p.exists() {
        let mut segs = read_segments(&seg_p)?;
        report.segments_checked = segs.len();
        for seg in &segs {
            if !seg.tskit_left.is_finite()
                || !seg.tskit_right.is_finite()
                || seg.tskit_left < 0.0
                || seg.tskit_left >= seg.tskit_right
            {
                report.violations.push(format!(
                    "segment '{}' has invalid interval [{}, {})",
                    seg.stable_uid, seg.tskit_left, seg.tskit_right
                ));
            }
            if let Some(ref t) = tables {
                if seg.tskit_right > t.sequence_length() {
                    report.violations.push(format!(
                        "segment '{}' right {} exceeds tskit.sequence_length {}",
                        seg.stable_uid,
                        seg.tskit_right,
                        t.sequence_length()
                    ));
                }
            }
            seg_bounds.insert(seg.stable_uid.clone(), (seg.tskit_left, seg.tskit_right));
        }
        segs.sort_by(|a, b| {
            a.tskit_left
                .total_cmp(&b.tskit_left)
                .then_with(|| a.tskit_right.total_cmp(&b.tskit_right))
        });
        for pair in segs.windows(2) {
            let prev = &pair[0];
            let curr = &pair[1];
            if prev.tskit_right > curr.tskit_left {
                report.violations.push(format!(
                    "overlapping segments '{}' [{}, {}) and '{}' [{}, {})",
                    prev.stable_uid,
                    prev.tskit_left,
                    prev.tskit_right,
                    curr.stable_uid,
                    curr.tskit_left,
                    curr.tskit_right
                ));
            }
        }
    }

    // 4. Strictly finite/non-NaN data-only GLs (and no prior/GT columns in genotypes_gl.parquet)
    let gl_p = genotypes_gl_path(ws);
    if gl_p.exists() {
        let (schema, _batches) = read_batches_parquet(&gl_p)?;
        let forbidden = ["gp", "excl_prior", "gt", "prior", "prior_family", "dosage_ds", "gq"];
        for field in schema.fields() {
            let lower = field.name().to_ascii_lowercase();
            if forbidden.contains(&lower.as_str()) {
                report.violations.push(format!(
                    "genotypes_gl.parquet must be prior-free and GT-free, found forbidden column '{}'",
                    field.name()
                ));
            }
        }
        let gls = read_genotypes_gl(&gl_p)?;
        report.gl_records_checked += gls.len();
        for g in &gls {
            if !g.log_likelihood.is_finite() {
                report.violations.push(format!(
                    "non-finite GL log_likelihood {} for ({}, {}, {}, dosage={})",
                    g.log_likelihood, g.stable_uid, g.marker_id, g.individual_id, g.dosage
                ));
            }
        }
    }

    let ev_dir = ws.join("genotype_evidence");
    if ev_dir.exists() {
        for entry in fs::read_dir(&ev_dir)? {
            let path = entry?.path();
            if path.is_file() && path.extension().and_then(|s| s.to_str()) == Some("parquet") {
                let evs = read_library_evidence(&path)?;
                report.gl_records_checked += evs.len();
                for e in &evs {
                    if !e.log_likelihood.is_finite() {
                        report.violations.push(format!(
                            "non-finite library evidence log_likelihood {} in {} for ({}, {}, dosage={})",
                            e.log_likelihood,
                            path.display(),
                            e.library_id,
                            e.marker_id,
                            e.dosage
                        ));
                    }
                }
            }
        }
    }

    // 5. Valid probability simplices (posteriors_*, markers, segment_states, color_phase_overlay, adjacencies)
    if let Ok(entries) = fs::read_dir(ws) {
        let mut post_files: Vec<PathBuf> = entries
            .filter_map(|e| e.ok().map(|x| x.path()))
            .filter(|p| {
                p.is_file()
                    && p.file_name()
                        .and_then(|n| n.to_str())
                        .map(|n| n.starts_with("posteriors_") && n.ends_with(".parquet"))
                        .unwrap_or(false)
            })
            .collect();
        post_files.sort();

        for pf in post_files {
            let posts = read_posteriors(&pf)?;
            let mut groups: BTreeMap<
                (StableUid, String, String, u8),
                Vec<(u8, f64, f64)>,
            > = BTreeMap::new();
            for p in &posts {
                check_prob_01(
                    p.gp,
                    &format!("posteriors gp ({}/{}/{})", p.stable_uid, p.marker_id, p.individual_id),
                    &mut report.violations,
                );
                check_prob_01(
                    p.excl_prior,
                    &format!("posteriors excl_prior ({}/{}/{})", p.stable_uid, p.marker_id, p.individual_id),
                    &mut report.violations,
                );
                check_prob_01(
                    p.phase_prob,
                    &format!("posteriors phase_prob ({}/{}/{})", p.stable_uid, p.marker_id, p.individual_id),
                    &mut report.violations,
                );
                if !p.dosage_ds.is_finite() || !p.gq.is_finite() {
                    report.violations.push(format!(
                        "non-finite dosage_ds/gq in {} for ({}, {}, {})",
                        pf.display(),
                        p.stable_uid,
                        p.marker_id,
                        p.individual_id
                    ));
                }
                let fam_tag = match p.prior_family {
                    PriorFamily::Flat => 0,
                    PriorFamily::Population => 1,
                    PriorFamily::ArrgLs => 2,
                };
                groups
                    .entry((
                        p.stable_uid.clone(),
                        p.marker_id.as_str().to_string(),
                        p.individual_id.as_str().to_string(),
                        fam_tag,
                    ))
                    .or_default()
                    .push((p.dosage, p.gp, p.excl_prior));
            }
            for ((uid, mid, iid, fam), vals) in groups {
                report.posterior_simplices_checked += 1;
                let gp_sum: f64 = vals.iter().map(|v| v.1).sum();
                if (gp_sum - 1.0).abs() > 1e-4 {
                    report.violations.push(format!(
                        "posterior gp simplex for ({}, {}, {}, fam={}) sums to {} (expected 1.0)",
                        uid, mid, iid, fam, gp_sum
                    ));
                }
                let excl_sum: f64 = vals.iter().map(|v| v.2).sum();
                if excl_sum > 0.0 && (excl_sum - 1.0).abs() > 1e-4 {
                    report.violations.push(format!(
                        "posterior excl_prior simplex for ({}, {}, {}, fam={}) sums to {} (expected 1.0)",
                        uid, mid, iid, fam, excl_sum
                    ));
                }
            }
        }
    }

    let markers_p = markers_path(ws);
    if markers_p.exists() {
        for m in read_markers(&markers_p)? {
            if let Some(ref json_str) = m.ancestral_prob_json {
                check_json_prob_simplex(
                    json_str,
                    &format!("marker '{}' ancestral_prob_json", m.marker_id),
                    &mut report.violations,
                );
            }
        }
    }

    let cpo_p = color_phase_overlay_path(ws);
    if cpo_p.exists() {
        for c in read_color_phase_overlay(&cpo_p)? {
            check_prob_01(
                c.posterior_prob,
                &format!("color_phase_overlay ({}/{})", c.stable_uid, c.individual_id),
                &mut report.violations,
            );
        }
    }

    let adj_p = adjacencies_path(ws);
    if adj_p.exists() {
        for a in read_adjacencies(&adj_p)? {
            check_prob_01(
                a.post_support,
                &format!("adjacency '{}' post_support", a.adj_id),
                &mut report.violations,
            );
        }
    }

    // 6. Z=0 isolated-sample consistency in .trees + segment_states validity
    let ss_p = segment_states_path(ws);
    if ss_p.exists() {
        let states = read_segment_states(&ss_p)?;
        let hap_to_node: HashMap<String, i32> = if let Some(ref t) = tables {
            t.nodes()
                .into_iter()
                .filter(|n| (n.flags & TSK_NODE_IS_SAMPLE) != 0)
                .filter_map(|n| parse_node_haplotype_id(&n.metadata).map(|h| (h, n.id)))
                .collect()
        } else {
            HashMap::new()
        };

        for s in &states {
            check_prob_01(
                s.post_prob,
                &format!("segment_state ({}/{})", s.haplotype_id, s.stable_uid),
                &mut report.violations,
            );
            if s.z_present > 1 {
                report.violations.push(format!(
                    "segment_state ({}/{}) has invalid z_present={} (must be 0 or 1)",
                    s.haplotype_id, s.stable_uid, s.z_present
                ));
            }
            if s.z_present == 0 && s.copy_number != 0 {
                report.violations.push(format!(
                    "segment_state ({}/{}) has z_present=0 but copy_number={}",
                    s.haplotype_id, s.stable_uid, s.copy_number
                ));
            }
            if s.z_present == 0 {
                if let (Some(ref t), Some(&node_id), Some(&(left, right))) = (
                    &tables,
                    hap_to_node.get(&s.haplotype_id),
                    seg_bounds.get(&s.stable_uid),
                ) {
                    if t.is_node_isolated_on_interval(node_id, left, right)? {
                        report.z0_checks_passed += 1;
                    } else {
                        report.violations.push(format!(
                            "Z=0 isolated-sample violation: haplotype '{}' (node {}) has edges in [{}, {}) for segment '{}'",
                            s.haplotype_id, node_id, left, right, s.stable_uid
                        ));
                    }
                }
            }
        }
    }

    // 7. Herbarium tip bound consistency (t_map_gen >= herbarium_min_age_bound) & rate map bounds
    let rearr_p = rearrangements_path(ws);
    if rearr_p.exists() {
        let rearrs = read_rearrangements(&rearr_p)?;
        report.rearrangements_checked = rearrs.len();
        for r in &rearrs {
            check_prob_01(
                r.post_support,
                &format!("rearrangement '{}' post_support", r.event_id),
                &mut report.violations,
            );
            if !r.t_map_gen.is_finite()
                || !r.t_ci_low.is_finite()
                || !r.t_ci_high.is_finite()
                || !r.herbarium_min_age_bound.is_finite()
            {
                report.violations.push(format!(
                    "rearrangement '{}' has non-finite timing fields",
                    r.event_id
                ));
                continue;
            }
            if r.herbarium_min_age_bound < 0.0 {
                report.violations.push(format!(
                    "rearrangement '{}' has negative herbarium_min_age_bound {}",
                    r.event_id, r.herbarium_min_age_bound
                ));
            }
            if r.t_map_gen < r.herbarium_min_age_bound {
                report.violations.push(format!(
                    "herbarium tip bound violation in rearrangement '{}': t_map_gen={} < herbarium_min_age_bound={}",
                    r.event_id, r.t_map_gen, r.herbarium_min_age_bound
                ));
            }
            if r.t_ci_low > r.t_map_gen || r.t_map_gen > r.t_ci_high {
                report.violations.push(format!(
                    "rearrangement '{}' has inconsistent CI [{}, {}] for t_map_gen={}",
                    r.event_id, r.t_ci_low, r.t_ci_high, r.t_map_gen
                ));
            }
            if let Some(ref t) = tables {
                if !r.tskit_left.is_finite()
                    || !r.tskit_right.is_finite()
                    || r.tskit_left < 0.0
                    || r.tskit_left >= r.tskit_right
                    || r.tskit_right > t.sequence_length()
                {
                    report.violations.push(format!(
                        "rearrangement '{}' interval [{}, {}) outside [0, {})",
                        r.event_id,
                        r.tskit_left,
                        r.tskit_right,
                        t.sequence_length()
                    ));
                }
            }
        }
    }

    let rmap_p = rate_map_path(ws);
    if rmap_p.exists() {
        for rm in read_rate_map(&rmap_p)? {
            if !rm.left.is_finite() || !rm.right.is_finite() || rm.left < 0.0 || rm.left >= rm.right
            {
                report.violations.push(format!(
                    "rate_map interval '{}' has invalid bounds [{}, {})",
                    rm.interval_id, rm.left, rm.right
                ));
            }
            if let Some(ref t) = tables {
                if rm.right > t.sequence_length() {
                    report.violations.push(format!(
                        "rate_map interval '{}' right {} exceeds sequence_length {}",
                        rm.interval_id,
                        rm.right,
                        t.sequence_length()
                    ));
                }
            }
        }
    }

    if !report.is_valid() {
        bail!(
            "workspace validation failed with {} violation(s):\n- {}",
            report.violations.len(),
            report.violations.join("\n- ")
        );
    }

    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parquet_io::{
        write_genotypes_gl, write_posteriors, write_rearrangements, write_segment_states,
        write_segments,
    };
    use arrg_core::{
        GenotypeGlRecord, GenotypePosteriorRecord, IndividualId, IndividualRecord, MarkerId,
        RearrangementRecord, RearrangementType, SegmentClass, SegmentRecord, SegmentStateRecord,
    };
    use tempfile::tempdir;

    fn setup_valid_workspace(ws: &Path) {
        let db = RegistryDb::open(ws.join("registry.sqlite")).unwrap();
        db.upsert_individual(&IndividualRecord {
            individual_id: IndividualId::new("ind1"),
            taxon: "Cannabis_sativa".into(),
            population: "pop1".into(),
            ploidy: 2,
            sex_or_mating_type: None,
            is_outgroup: false,
        })
        .unwrap();

        let mut tables = TskitTables::new(200.0).unwrap();
        let n0 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 0.0, -1, -1, br#"{"haplotype_id":"h0"}"#)
            .unwrap();
        let n1 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 0.0, -1, -1, br#"{"haplotype_id":"h1"}"#)
            .unwrap();
        let root = tables.add_node(0, 100.0, -1, -1, &[]).unwrap();
        // h0 present on [0, 100), absent (Z=0) on [100, 200); h1 present on [0, 200)
        tables.add_edge(0.0, 100.0, root, n0).unwrap();
        tables.add_edge(0.0, 200.0, root, n1).unwrap();
        tables.sort().unwrap();
        tables.dump(ws.join("arg.trees")).unwrap();

        write_segments(
            segments_path(ws),
            &[
                SegmentRecord {
                    stable_uid: StableUid::new("seg0"),
                    segment_label: "s0".into(),
                    tskit_left: 0.0,
                    tskit_right: 100.0,
                    segment_class: SegmentClass::Colinear,
                    knot_class: None,
                    repeat_risk: 0.0,
                    consensus_order: Some(0),
                    group_id: Some("chr1".into()),
                    asm_coord_primary: "chr1:0-100".into(),
                },
                SegmentRecord {
                    stable_uid: StableUid::new("seg1"),
                    segment_label: "s1".into(),
                    tskit_left: 100.0,
                    tskit_right: 200.0,
                    segment_class: SegmentClass::Insertion,
                    knot_class: None,
                    repeat_risk: 0.0,
                    consensus_order: Some(1),
                    group_id: Some("chr1".into()),
                    asm_coord_primary: "chr1:100-200".into(),
                },
            ],
        )
        .unwrap();

        write_segment_states(
            segment_states_path(ws),
            &[
                SegmentStateRecord {
                    haplotype_id: "h0".into(),
                    individual_id: IndividualId::new("ind1"),
                    stable_uid: StableUid::new("seg0"),
                    copy_number: 1,
                    z_present: 1,
                    orientation: 1,
                    copy_index: 0,
                    contig: "chr1".into(),
                    order_rank: 0,
                    post_prob: 1.0,
                },
                SegmentStateRecord {
                    haplotype_id: "h0".into(),
                    individual_id: IndividualId::new("ind1"),
                    stable_uid: StableUid::new("seg1"),
                    copy_number: 0,
                    z_present: 0,
                    orientation: 0,
                    copy_index: 0,
                    contig: "chr1".into(),
                    order_rank: 1,
                    post_prob: 1.0,
                },
            ],
        )
        .unwrap();

        write_genotypes_gl(
            genotypes_gl_path(ws),
            &[GenotypeGlRecord {
                stable_uid: StableUid::new("seg0"),
                marker_id: MarkerId::new("m1"),
                individual_id: IndividualId::new("ind1"),
                dosage: 0,
                log_likelihood: -0.2,
            }],
        )
        .unwrap();

        write_posteriors(
            ws.join("posteriors_arrg_ls.parquet"),
            &[
                GenotypePosteriorRecord {
                    stable_uid: StableUid::new("seg0"),
                    marker_id: MarkerId::new("m1"),
                    individual_id: IndividualId::new("ind1"),
                    prior_family: PriorFamily::ArrgLs,
                    dosage: 0,
                    gp: 0.8,
                    excl_prior: 0.5,
                    dosage_ds: 0.2,
                    gq: 20.0,
                    hap1_allele: Some(0),
                    hap2_allele: Some(0),
                    phase_prob: 0.95,
                    phase_set_id: Some("ps1".into()),
                },
                GenotypePosteriorRecord {
                    stable_uid: StableUid::new("seg0"),
                    marker_id: MarkerId::new("m1"),
                    individual_id: IndividualId::new("ind1"),
                    prior_family: PriorFamily::ArrgLs,
                    dosage: 1,
                    gp: 0.2,
                    excl_prior: 0.5,
                    dosage_ds: 0.2,
                    gq: 20.0,
                    hap1_allele: Some(0),
                    hap2_allele: Some(1),
                    phase_prob: 0.95,
                    phase_set_id: Some("ps1".into()),
                },
            ],
        )
        .unwrap();

        write_rearrangements(
            rearrangements_path(ws),
            &[RearrangementRecord {
                event_id: "ev1".into(),
                event_type: RearrangementType::Inversion,
                bp_cluster_id: "bp1".into(),
                tskit_left: 10.0,
                tskit_right: 90.0,
                branch_child_node: 0,
                branch_parent_node: 2,
                t_map_gen: 75.0,
                t_ci_low: 50.0,
                t_ci_high: 100.0,
                herbarium_min_age_bound: 40.0,
                post_support: 0.9,
                is_derived_polarized: Some(true),
                notes: "".into(),
            }],
        )
        .unwrap();
    }

    #[test]
    fn test_validate_workspace_passes_and_catches_violations() {
        let dir = tempdir().unwrap();
        setup_valid_workspace(dir.path());
        let report = validate_workspace(dir.path()).unwrap();
        assert!(report.is_valid());
        assert_eq!(report.z0_checks_passed, 1);

        // Violate herbarium tip bound
        write_rearrangements(
            rearrangements_path(dir.path()),
            &[RearrangementRecord {
                event_id: "ev_bad".into(),
                event_type: RearrangementType::Inversion,
                bp_cluster_id: "bp1".into(),
                tskit_left: 10.0,
                tskit_right: 90.0,
                branch_child_node: 0,
                branch_parent_node: 2,
                t_map_gen: 20.0,
                t_ci_low: 10.0,
                t_ci_high: 30.0,
                herbarium_min_age_bound: 40.0,
                post_support: 0.9,
                is_derived_polarized: None,
                notes: "".into(),
            }],
        )
        .unwrap();
        let err = validate_workspace(dir.path()).unwrap_err().to_string();
        assert!(err.contains("herbarium tip bound violation"), "got: {}", err);

        // Restore valid rearrangement, then violate Z=0 isolated-sample rule
        setup_valid_workspace(dir.path());
        write_segment_states(
            segment_states_path(dir.path()),
            &[SegmentStateRecord {
                haplotype_id: "h1".into(), // h1 has edge on [100, 200)!
                individual_id: IndividualId::new("ind1"),
                stable_uid: StableUid::new("seg1"),
                copy_number: 0,
                z_present: 0,
                orientation: 0,
                copy_index: 0,
                contig: "chr1".into(),
                order_rank: 0,
                post_prob: 1.0,
            }],
        )
        .unwrap();
        let err2 = validate_workspace(dir.path()).unwrap_err().to_string();
        assert!(err2.contains("Z=0 isolated-sample violation"), "got: {}", err2);
    }

    #[test]
    fn test_check_prob_01_ieee754_rounding_tolerance() {
        let mut violations = Vec::new();
        check_prob_01(1.0000000000000002, "m_eps_hi", &mut violations);
        check_prob_01(-1e-15, "m_eps_lo", &mut violations);
        assert!(violations.is_empty(), "unexpected violations: {violations:?}");

        check_prob_01(1.001, "m_bad_hi", &mut violations);
        check_prob_01(-0.001, "m_bad_lo", &mut violations);
        check_prob_01(f64::NAN, "m_nan", &mut violations);
        assert_eq!(violations.len(), 3, "expected 3 violations, got: {violations:?}");
    }
}
