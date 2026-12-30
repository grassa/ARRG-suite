//! Extension 3: Tier 5 External Reference-Aligned VCF/BCF & gVCF Ingestion.
//!
//! - Streams indexed or plain VCF/BCF (`noodles::vcf` / `noodles::bcf`) along the
//!   designated Tier 1 reference path + `CrosswalkPafRecord`s (`crosswalk.paf.gz`).
//! - Reconciles `(CHROM, POS, REF, ALT)` to catalog `AlleleRecord`s or attaches novel
//!   simple reference-backbone SNPs/small indels gated by within-sample depth QC
//!   (without re-segmenting blocks).
//! - Converts `PL`/`GL` directly, `AD` via Beta-Binomial with $b_{\mathrm{vcf}} = 0.53$,
//!   or `GT:GQ` via calibrated soft likelihoods into strictly evidence-only `LibraryEvidenceRecord`s.
//! - Enforces gVCF `END`/`DP` blocks and `callable.bed[.gz]` masks: emits strictly flat
//!   $\ell_{i,m}(g) = 0.0$ at uncallable sites, inside non-reference insertions (`SEG_ins`),
//!   and at structural junctions (never hallucinating `0/0`).
//! - Optionally emits soft `Z=0` deletion likelihoods from normalized gVCF depth drops.

use crate::gl_models::{
    beta_binomial_gl_vector, is_damage_confounded_alleles, nb_or_poisson_depth_log_pmf,
    DamageMatrix, LibraryGlParams,
};
use anyhow::{bail, Context, Result};
use arrg_core::{
    AlleleId, AlleleRecord, CrosswalkPafRecord, IndividualId, LibraryEvidenceRecord, LibraryId,
    MarkerId, MarkerRecord, PolarizationSource, SegmentClass, SegmentRecord, StableUid,
};
use arrg_kmer::revcomp_seq;
use flate2::read::MultiGzDecoder;
use noodles::bcf;
use noodles::core::Region;
use noodles::vcf;
use noodles::vcf::variant::record::samples::series::value::{Array as SampleArray, Value as SampleValue};
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::{AlternateBases, Info, ReferenceBases, Samples};
use noodles::vcf::variant::Record as VcfRecordTrait;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Configuration for Tier 5 reference VCF/BCF/gVCF ingestion.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Tier5Config {
    /// Reference-mapping allelic bias parameter ($b_{\mathrm{vcf}} > 0.5$, default `0.53`).
    pub b_vcf: f64,
    /// Minimum sample depth `DP` for callability.
    pub min_dp: u32,
    /// Minimum mapping quality (`INFO/MQ` or BED) for callability.
    pub min_mapq: u8,
    /// Minimum genotype quality (`GQ`/`RGQ`) for gVCF reference block callability.
    pub min_gq: f64,
    /// Fallback GQ when `GT` is present without `GQ` (for calibrated soft GLs).
    pub default_gt_gq: f64,
    /// Fallback reference GQ inside callable invariant blocks lacking `PL`/`GL`/`RGQ`.
    pub default_ref_gq: f64,
    /// Expected cohort diploid depth used for paralog upper-tail QC & soft `Z=0` depth drops.
    pub expected_diploid_dp: f64,
    /// Whether to attach novel simple SNPs/small indels on the colinear reference backbone.
    pub attach_novel_backbone_variants: bool,
    /// Maximum ref/alt allele length (bp) for attaching novel simple indels.
    pub max_novel_indel_len: usize,
    /// Minimum site `QUAL` for novel backbone variant attachment (if `QUAL` is non-missing).
    pub min_novel_qual: f64,
    /// Minimum within-sample `DP` in at least one sample for novel backbone variant attachment.
    pub min_novel_dp: u32,
    /// Upper-tail paralog/collapsed-duplication depth cap multiplier (`<= factor * expected_diploid_dp`).
    pub max_paralog_dp_factor: f64,
    /// Emit calibrated reference evidence at catalog markers covered by callable gVCF blocks or `callable.bed`.
    pub emit_callable_invariant_ref: bool,
    /// Emit soft `Z=0` presence/absence likelihoods from normalized gVCF `DP` drops across blocks.
    pub emit_soft_z0_from_depth: bool,
    /// Expected background depth fraction under true deletion (`Z=0`).
    pub z0_bg_depth_fraction: f64,
    /// Negative-binomial overdispersion for block depth `Z=0` model.
    pub depth_overdispersion: f64,
    /// Baseline sequencing error rate $e_l$.
    pub error_rate: f64,
    /// Library overdispersion $\phi_l$ for `AD` Beta-Binomial model.
    pub overdispersion_phi: f64,
    /// Contamination fraction $c_l$.
    pub contam_rate: f64,
    /// Contaminant allele frequency $q_l$.
    pub contam_alt_freq: f64,
    /// Optional region strings (e.g. `"chr1:100-500"`) for indexed `.vcf.gz`/`.bcf` streaming.
    pub regions: Vec<String>,
}

impl Default for Tier5Config {
    fn default() -> Self {
        Self {
            b_vcf: 0.53,
            min_dp: 5,
            min_mapq: 20,
            min_gq: 10.0,
            default_gt_gq: 20.0,
            default_ref_gq: 20.0,
            expected_diploid_dp: 20.0,
            attach_novel_backbone_variants: true,
            max_novel_indel_len: 50,
            min_novel_qual: 20.0,
            min_novel_dp: 5,
            max_paralog_dp_factor: 2.5,
            emit_callable_invariant_ref: true,
            emit_soft_z0_from_depth: true,
            z0_bg_depth_fraction: 0.05,
            depth_overdispersion: 0.05,
            error_rate: 0.002,
            overdispersion_phi: 0.01,
            contam_rate: 0.0,
            contam_alt_freq: 0.0,
            regions: Vec::new(),
        }
    }
}

/// Mapping from a VCF/BCF sample column to ARRG individual/library provenance and ploidy.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Tier5SampleSpec {
    pub vcf_sample_name: String,
    pub individual_id: IndividualId,
    pub library_id: LibraryId,
    pub ploidy: u8,
}

/// Soft segment presence/absence ($Z \in \{0, 1\}$) evidence derived from normalized gVCF depth drops.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentPresenceEvidence {
    pub library_id: LibraryId,
    pub individual_id: IndividualId,
    pub stable_uid: StableUid,
    pub log_likelihood_z0: f64,
    pub log_likelihood_z1: f64,
    pub mean_normalized_depth: f64,
    pub callable_fraction: f64,
}

/// Output bundle produced by Tier 5 VCF/BCF/gVCF streaming ingestion.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Tier5IngestOutput {
    pub evidence: Vec<LibraryEvidenceRecord>,
    pub attached_markers: Vec<MarkerRecord>,
    pub attached_alleles: Vec<AlleleRecord>,
    pub presence_evidence: Vec<SegmentPresenceEvidence>,
    pub sites_processed: usize,
    pub uncallable_flat_emissions: usize,
    pub non_ref_ins_flat_emissions: usize,
    pub junction_flat_emissions: usize,
}

// ---------------------------------------------------------------------------
// Crosswalk PAF & Callable BED Readers
// ---------------------------------------------------------------------------

fn open_plain_or_gz(path: &Path) -> Result<BufReader<Box<dyn Read>>> {
    let mut probe = File::open(path)
        .with_context(|| format!("failed to open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = probe.read(&mut magic)?;
    drop(probe);

    let file = File::open(path)?;
    let is_gz = (n == 2 && magic == [0x1f, 0x8b])
        || path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("gz") || e.eq_ignore_ascii_case("bgz"))
            .unwrap_or(false);

    let reader: Box<dyn Read> = if is_gz {
        Box::new(MultiGzDecoder::new(BufReader::with_capacity(64 * 1024, file)))
    } else {
        Box::new(file)
    };
    Ok(BufReader::with_capacity(128 * 1024, reader))
}

/// Parse plain or gzipped `crosswalk.paf[.gz]` conforming to `arrg-store`'s 12+ column PAF format.
pub fn read_crosswalk_paf(path: impl AsRef<Path>) -> Result<Vec<CrosswalkPafRecord>> {
    let path = path.as_ref();
    let mut reader = open_plain_or_gz(path)?;
    let mut line = String::new();
    let mut out = Vec::new();

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 12 {
            bail!("invalid PAF line (<12 columns) in {}: {}", path.display(), trimmed);
        }
        let qname = StableUid::new(cols[0]);
        let qlen: u64 = cols[1].parse()?;
        let qstart: u64 = cols[2].parse()?;
        let qend: u64 = cols[3].parse()?;
        let strand = cols[4].chars().next().unwrap_or('+');
        let tname = cols[5].to_string();
        let tlen: u64 = cols[6].parse()?;
        let tstart: u64 = cols[7].parse()?;
        let tend: u64 = cols[8].parse()?;
        let nmatch: u64 = cols[9].parse()?;
        let alen: u64 = cols[10].parse()?;
        let mapq: u8 = cols[11].parse()?;

        let mut alignment_role = 'P';
        let mut identity = if alen > 0 {
            nmatch as f64 / alen as f64
        } else {
            0.0
        };
        let mut sa_tag = None;

        for tag in &cols[12..] {
            if let Some(rest) = tag.strip_prefix("tp:A:") {
                if let Some(c) = rest.chars().next() {
                    alignment_role = c;
                }
            } else if let Some(rest) = tag.strip_prefix("id:f:") {
                if let Ok(v) = rest.parse::<f64>() {
                    identity = v;
                }
            } else if let Some(rest) = tag.strip_prefix("SA:Z:") {
                sa_tag = Some(rest.to_string());
            }
        }

        out.push(CrosswalkPafRecord {
            qname,
            qlen,
            qstart,
            qend,
            strand,
            tname,
            tlen,
            tstart,
            tend,
            nmatch,
            alen,
            mapq,
            identity,
            alignment_role,
            sa_tag,
        });
        line.clear();
    }
    Ok(out)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Interval0 {
    start: u64,
    end: u64,
}

fn merge_intervals(mut ivs: Vec<Interval0>) -> Vec<Interval0> {
    if ivs.is_empty() {
        return ivs;
    }
    ivs.sort_by_key(|x| (x.start, x.end));
    let mut merged = Vec::with_capacity(ivs.len());
    let mut cur = ivs[0];
    for iv in ivs.into_iter().skip(1) {
        if iv.start <= cur.end {
            cur.end = cur.end.max(iv.end);
        } else {
            merged.push(cur);
            cur = iv;
        }
    }
    merged.push(cur);
    merged
}

fn intervals_contain(sorted_merged: &[Interval0], pos_0: u64) -> bool {
    let idx = sorted_merged.partition_point(|iv| iv.start <= pos_0);
    idx > 0 && pos_0 < sorted_merged[idx - 1].end
}

/// Global or per-sample callable-site BED mask (`callable.bed[.gz]`).
#[derive(Debug, Clone, Default)]
pub struct CallableBedMask {
    global_by_chrom: HashMap<String, Vec<Interval0>>,
    sample_by_chrom: HashMap<(String, String), Vec<Interval0>>,
    has_sample_specific: HashSet<String>,
}

impl CallableBedMask {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_interval(&mut self, sample: Option<&str>, chrom: &str, start_0: u64, end_0: u64) {
        if start_0 >= end_0 {
            return;
        }
        let iv = Interval0 {
            start: start_0,
            end: end_0,
        };
        if let Some(s) = sample {
            self.has_sample_specific.insert(s.to_string());
            self.sample_by_chrom
                .entry((s.to_string(), chrom.to_string()))
                .or_default()
                .push(iv);
        } else {
            self.global_by_chrom
                .entry(chrom.to_string())
                .or_default()
                .push(iv);
        }
    }

    pub fn finalize(&mut self) {
        for v in self.global_by_chrom.values_mut() {
            *v = merge_intervals(std::mem::take(v));
        }
        for v in self.sample_by_chrom.values_mut() {
            *v = merge_intervals(std::mem::take(v));
        }
    }

    /// Load a plain or gzipped BED file (`chrom  start0  end0  [optional_sample_or_name]  [optional_dp]`).
    /// If `sample_col_is_sample_id` is `true` and column 4 exists (and isn't `.`), registers per-sample intervals.
    pub fn from_bed_file(
        path: impl AsRef<Path>,
        sample_col_is_sample_id: bool,
        min_score_dp: Option<f64>,
    ) -> Result<Self> {
        let path = path.as_ref();
        let mut reader = open_plain_or_gz(path)?;
        let mut mask = Self::new();
        let mut line = String::new();

        while reader.read_line(&mut line)? > 0 {
            let trimmed = line.trim_end_matches(['\r', '\n']);
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                line.clear();
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 3 {
                line.clear();
                continue;
            }
            let chrom = cols[0];
            let start_0: u64 = cols[1].parse().with_context(|| {
                format!("invalid BED start in {}: {}", path.display(), trimmed)
            })?;
            let end_0: u64 = cols[2].parse().with_context(|| {
                format!("invalid BED end in {}: {}", path.display(), trimmed)
            })?;

            if let Some(min_dp) = min_score_dp {
                if let Some(sc_str) = cols.get(4) {
                    if let Ok(sc) = sc_str.parse::<f64>() {
                        if sc < min_dp {
                            line.clear();
                            continue;
                        }
                    }
                }
            }

            let sample = if sample_col_is_sample_id {
                cols.get(3).copied().filter(|&s| !s.is_empty() && s != ".")
            } else {
                None
            };
            mask.add_interval(sample, chrom, start_0, end_0);
            line.clear();
        }
        mask.finalize();
        Ok(mask)
    }

    pub fn is_empty(&self) -> bool {
        self.global_by_chrom.is_empty() && self.sample_by_chrom.is_empty()
    }

    pub fn is_callable(&self, sample_name: &str, chrom: &str, pos_1based: u64) -> bool {
        if pos_1based == 0 {
            return false;
        }
        let pos_0 = pos_1based - 1;
        if self.has_sample_specific.contains(sample_name) {
            return self
                .sample_by_chrom
                .get(&(sample_name.to_string(), chrom.to_string()))
                .map_or(false, |ivs| intervals_contain(ivs, pos_0));
        }
        self.global_by_chrom
            .get(chrom)
            .map_or(false, |ivs| intervals_contain(ivs, pos_0))
    }
}

// ---------------------------------------------------------------------------
// Reference Crosswalk & Marker Index
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct CrosswalkHit {
    pub stable_uid: StableUid,
    pub segment_class: SegmentClass,
    pub local_offset_bp: u64,
    pub strand: char,
    pub mapq: u8,
}

/// Maps Tier 1 reference coordinates `(chrom, pos_1based)` onto graph blocks (`stable_uid`)
/// and matches `(CHROM, POS, REF, ALT)` against catalog `MarkerRecord`s and `AlleleRecord`s.
#[derive(Debug, Clone)]
pub struct ReferenceCrosswalk {
    segments_by_uid: HashMap<StableUid, SegmentRecord>,
    paf_by_chrom: HashMap<String, Vec<CrosswalkPafRecord>>,
    markers_by_id: HashMap<MarkerId, MarkerRecord>,
    markers_by_chrom_pos: HashMap<(String, u64), Vec<MarkerId>>,
    markers_by_uid_offset: HashMap<(StableUid, u64), Vec<MarkerId>>,
    alleles_by_marker: HashMap<MarkerId, Vec<AlleleRecord>>,
}

impl ReferenceCrosswalk {
    pub fn build(
        segments: &[SegmentRecord],
        paf_records: &[CrosswalkPafRecord],
        markers: &[MarkerRecord],
        alleles: &[AlleleRecord],
    ) -> Self {
        let mut segments_by_uid = HashMap::with_capacity(segments.len());
        for s in segments {
            segments_by_uid.insert(s.stable_uid.clone(), s.clone());
        }

        let mut paf_by_chrom: HashMap<String, Vec<CrosswalkPafRecord>> = HashMap::new();
        for p in paf_records {
            paf_by_chrom.entry(p.tname.clone()).or_default().push(p.clone());
        }
        for v in paf_by_chrom.values_mut() {
            v.sort_by(|a, b| {
                a.tstart
                    .cmp(&b.tstart)
                    .then_with(|| b.mapq.cmp(&a.mapq))
            });
        }

        let mut markers_by_id = HashMap::with_capacity(markers.len());
        let mut markers_by_chrom_pos: HashMap<(String, u64), Vec<MarkerId>> = HashMap::new();
        let mut markers_by_uid_offset: HashMap<(StableUid, u64), Vec<MarkerId>> = HashMap::new();
        for m in markers {
            markers_by_id.insert(m.marker_id.clone(), m.clone());
            markers_by_chrom_pos
                .entry((m.ref_chrom.clone(), m.ref_pos))
                .or_default()
                .push(m.marker_id.clone());
            if let Some(seg) = segments_by_uid.get(&m.stable_uid) {
                let off = (m.tskit_pos - seg.tskit_left).round().max(0.0) as u64;
                markers_by_uid_offset
                    .entry((m.stable_uid.clone(), off))
                    .or_default()
                    .push(m.marker_id.clone());
            }
        }

        let mut alleles_by_marker: HashMap<MarkerId, Vec<AlleleRecord>> = HashMap::new();
        for a in alleles {
            alleles_by_marker
                .entry(a.marker_id.clone())
                .or_default()
                .push(a.clone());
        }
        for v in alleles_by_marker.values_mut() {
            v.sort_by_key(|a| a.allele_idx);
        }

        Self {
            segments_by_uid,
            paf_by_chrom,
            markers_by_id,
            markers_by_chrom_pos,
            markers_by_uid_offset,
            alleles_by_marker,
        }
    }

    /// Map 1-based reference `(chrom, pos_1based)` onto the designated Tier 1 reference block.
    pub fn lift_ref_pos(&self, chrom: &str, pos_1based: u64) -> Option<CrosswalkHit> {
        if pos_1based == 0 {
            return None;
        }
        let pos_0 = pos_1based - 1;
        let recs = self.paf_by_chrom.get(chrom)?;
        let mut best: Option<&CrosswalkPafRecord> = None;
        for r in recs {
            if r.tstart <= pos_0 && pos_0 < r.tend {
                let take = match best {
                    None => true,
                    Some(prev) => {
                        (r.alignment_role == 'P' && prev.alignment_role != 'P')
                            || (r.alignment_role == prev.alignment_role && r.mapq > prev.mapq)
                    }
                };
                if take {
                    best = Some(r);
                }
            }
        }
        let r = best?;
        let seg_class = self
            .segments_by_uid
            .get(&r.qname)
            .map(|s| s.segment_class)
            .unwrap_or(SegmentClass::Colinear);
        let delta = pos_0 - r.tstart;
        let local_offset_bp = if r.strand == '-' {
            r.qend.saturating_sub(1 + delta)
        } else {
            r.qstart + delta
        };
        Some(CrosswalkHit {
            stable_uid: r.qname.clone(),
            segment_class: seg_class,
            local_offset_bp,
            strand: r.strand,
            mapq: r.mapq,
        })
    }

    /// Find matching catalog marker & `(ref_allele, alt_allele)` pair for `(chrom, pos_1based, vcf_ref, vcf_alt)`.
    pub fn match_marker(
        &self,
        chrom: &str,
        pos_1based: u64,
        vcf_ref: &str,
        vcf_alt: &str,
        hit: Option<&CrosswalkHit>,
    ) -> Option<(&MarkerRecord, &AlleleRecord, &AlleleRecord)> {
        let mut cand_ids: Vec<&MarkerId> = Vec::new();
        if let Some(ids) = self.markers_by_chrom_pos.get(&(chrom.to_string(), pos_1based)) {
            cand_ids.extend(ids.iter());
        }
        if let Some(h) = hit {
            if let Some(ids) = self
                .markers_by_uid_offset
                .get(&(h.stable_uid.clone(), h.local_offset_bp))
            {
                for id in ids {
                    if !cand_ids.contains(&id) {
                        cand_ids.push(id);
                    }
                }
            }
        }

        let strand = hit.map(|h| h.strand).unwrap_or('+');
        let ref_up = vcf_ref.to_ascii_uppercase();
        let alt_up = vcf_alt.to_ascii_uppercase();
        let ref_rc = String::from_utf8_lossy(&revcomp_seq(ref_up.as_bytes())).into_owned();
        let alt_rc = String::from_utf8_lossy(&revcomp_seq(alt_up.as_bytes())).into_owned();

        for mid in cand_ids {
            let marker = self.markers_by_id.get(mid)?;
            let alleles = self.alleles_by_marker.get(mid)?;
            let a_ref = alleles.iter().find(|a| a.is_reference).or_else(|| alleles.first())?;

            for a_alt in alleles.iter().filter(|a| a.allele_idx != a_ref.allele_idx) {
                let s0 = a_ref.sequence.to_ascii_uppercase();
                let s1 = a_alt.sequence.to_ascii_uppercase();
                let direct_match = s0 == ref_up && s1 == alt_up;
                let rev_match = strand == '-' && s0 == ref_rc && s1 == alt_rc;
                if direct_match || rev_match {
                    return Some((marker, a_ref, a_alt));
                }
            }
        }
        None
    }

    pub fn markers(&self) -> impl Iterator<Item = &MarkerRecord> {
        self.markers_by_id.values()
    }

    pub fn segment(&self, uid: &StableUid) -> Option<&SegmentRecord> {
        self.segments_by_uid.get(uid)
    }

    /// Iterate `(chrom, pos_1based, marker)` for all existing markers that lie within a PAF crosswalk span.
    pub fn colinear_reference_markers(&self) -> Vec<(String, u64, &MarkerRecord)> {
        let mut out = Vec::new();
        for m in self.markers_by_id.values() {
            if let Some(seg) = self.segments_by_uid.get(&m.stable_uid) {
                if seg.segment_class == SegmentClass::Colinear && !m.is_structural_junction {
                    out.push((m.ref_chrom.clone(), m.ref_pos, m));
                }
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------
// Evidence Conversion Helpers (PL / GL / AD / Calibrated Soft GT:GQ)
// ---------------------------------------------------------------------------

/// Convert Phred-scaled `PL` (`-10 log10 L(g)`) to natural log-likelihoods for `g = 0..=ploidy`.
pub fn pl_to_ln_gls(pl_vals: &[Option<i32>], ploidy: u8) -> Option<Vec<f64>> {
    let n_dosages = ploidy as usize + 1;
    if pl_vals.len() < n_dosages {
        return None;
    }
    let scale = -std::f64::consts::LN_10 / 10.0;
    let mut out = Vec::with_capacity(n_dosages);
    for v in &pl_vals[..n_dosages] {
        let p = (*v)?;
        if p < 0 {
            return None;
        }
        out.push((p as f64) * scale);
    }
    Some(out)
}

/// Convert `log10` `GL` values directly to natural log-likelihoods for `g = 0..=ploidy`.
pub fn gl_to_ln_gls(gl_vals: &[Option<f32>], ploidy: u8) -> Option<Vec<f64>> {
    let n_dosages = ploidy as usize + 1;
    if gl_vals.len() < n_dosages {
        return None;
    }
    let ln10 = std::f64::consts::LN_10;
    let mut out = Vec::with_capacity(n_dosages);
    for v in &gl_vals[..n_dosages] {
        let g = (*v)? as f64;
        if !g.is_finite() {
            return None;
        }
        out.push(g * ln10);
    }
    Some(out)
}

/// Convert allelic depths `(n_ref, n_alt)` via `gl_models::beta_binomial_gl_vector`
/// using Tier-5 reference-mapping bias `cfg.b_vcf` (default `0.53`).
pub fn ad_to_ln_gls(
    n_ref: u64,
    n_alt: u64,
    ploidy: u8,
    allele_a: &str,
    allele_b: &str,
    cfg: &Tier5Config,
) -> Result<Vec<f64>> {
    let params = LibraryGlParams {
        mu_depth: cfg.expected_diploid_dp,
        error_rate: cfg.error_rate,
        overdispersion_phi: cfg.overdispersion_phi,
        allelic_bias: cfg.b_vcf,
        contam_rate: cfg.contam_rate,
        contam_alt_freq: cfg.contam_alt_freq,
        damage_matrix: DamageMatrix::isotropic(cfg.error_rate),
    };
    beta_binomial_gl_vector(n_ref, n_alt, ploidy, allele_a, allele_b, &params)
}

/// Convert hard `GT` dosage + Phred `GQ` into calibrated **soft** natural log-likelihoods
/// (never emitting $\pm\infty$).
pub fn gt_gq_to_soft_ln_gls(called_dosage: u8, gq: f64, ploidy: u8) -> Vec<f64> {
    let p = ploidy.max(1);
    let n_dosages = p as usize + 1;
    let g_star = (called_dosage.min(p)) as usize;
    let eps = 10.0f64.powf(-gq.max(0.0) / 10.0).clamp(1e-6, 0.99);
    let ll_match = (1.0 - eps).ln();
    let ll_other = (eps / (p as f64)).ln();

    let mut out = vec![ll_other; n_dosages];
    out[g_star] = ll_match;
    out
}

#[inline]
fn is_symbolic_or_missing_alt(alt: &str) -> bool {
    alt.is_empty()
        || alt == "."
        || alt == "*"
        || alt.starts_with('<')
        || alt.contains('[')
        || alt.contains(']')
}

#[inline]
fn is_gvcf_ref_block(alt_bases: &[String], has_info_end: bool) -> bool {
    if !has_info_end {
        return false;
    }
    alt_bases.is_empty()
        || alt_bases
            .iter()
            .all(|a| a == "<NON_REF>" || a == "<*>" || a == ".")
}

// ---------------------------------------------------------------------------
// Record Extraction & Streaming Engine
// ---------------------------------------------------------------------------

fn get_info_int<R: VcfRecordTrait>(rec: &R, header: &vcf::Header, key: &str) -> Option<i32> {
    use noodles::vcf::variant::record::info::field::Value;
    match rec.info().get(header, key) {
        Some(Ok(Some(Value::Integer(n)))) => Some(n),
        _ => None,
    }
}

fn get_info_mq<R: VcfRecordTrait>(rec: &R, header: &vcf::Header) -> Option<u8> {
    use noodles::vcf::variant::record::info::field::Value;
    match rec.info().get(header, "MQ") {
        Some(Ok(Some(Value::Float(v)))) => Some(v.round().clamp(0.0, 255.0) as u8),
        Some(Ok(Some(Value::Integer(n)))) => Some(n.clamp(0, 255) as u8),
        _ => None,
    }
}

fn get_sample_int(sample: &Box<dyn Sample + '_>, header: &vcf::Header, key: &str) -> Option<i32> {
    match sample.get(header, key) {
        Some(Ok(Some(SampleValue::Integer(n)))) => Some(n),
        _ => None,
    }
}

fn get_sample_float(sample: &Box<dyn Sample + '_>, header: &vcf::Header, key: &str) -> Option<f64> {
    match sample.get(header, key) {
        Some(Ok(Some(SampleValue::Float(v)))) => Some(v as f64),
        Some(Ok(Some(SampleValue::Integer(v)))) => Some(v as f64),
        _ => None,
    }
}

fn get_sample_int_array(
    sample: &Box<dyn Sample + '_>,
    header: &vcf::Header,
    key: &str,
) -> Option<Vec<Option<i32>>> {
    match sample.get(header, key) {
        Some(Ok(Some(SampleValue::Array(SampleArray::Integer(arr))))) => {
            arr.iter().collect::<std::io::Result<Vec<_>>>().ok()
        }
        _ => None,
    }
}

fn get_sample_float_array(
    sample: &Box<dyn Sample + '_>,
    header: &vcf::Header,
    key: &str,
) -> Option<Vec<Option<f32>>> {
    match sample.get(header, key) {
        Some(Ok(Some(SampleValue::Array(SampleArray::Float(arr))))) => {
            arr.iter().collect::<std::io::Result<Vec<_>>>().ok()
        }
        _ => None,
    }
}

fn get_sample_gt_dosage(
    sample: &Box<dyn Sample + '_>,
    header: &vcf::Header,
    target_alt_idx: usize,
) -> Option<(u8, u8)> {
    match sample.get(header, "GT") {
        Some(Ok(Some(SampleValue::Genotype(gt)))) => {
            let mut total_alleles = 0u8;
            let mut alt_count = 0u8;
            for res in gt.iter() {
                match res {
                    Ok((Some(idx), _)) => {
                        total_alleles = total_alleles.saturating_add(1);
                        if idx == target_alt_idx {
                            alt_count = alt_count.saturating_add(1);
                        }
                    }
                    Ok((None, _)) => return None, // missing allele in GT (e.g. ./.)
                    Err(_) => return None,
                }
            }
            if total_alleles == 0 {
                None
            } else {
                Some((alt_count, total_alleles))
            }
        }
        _ => None,
    }
}

/// Stateful streaming processor for Tier 5 VCF/BCF/gVCF ingestion.
pub struct Tier5StreamProcessor<'a> {
    crosswalk: &'a ReferenceCrosswalk,
    samples: Vec<Tier5SampleSpec>,
    bed_mask: Option<&'a CallableBedMask>,
    cfg: Tier5Config,
    /// Map from VCF sample column index -> index in `self.samples`.
    col_to_spec: Vec<Option<usize>>,
    /// Tracks `(sample_idx, marker_id)` that received explicit variant/gVCF evidence.
    emitted_markers: HashSet<(usize, MarkerId)>,
    /// Pre-indexed markers by `(chrom, pos_1based)` for fast lookup when gVCF blocks span them.
    catalog_markers_by_chrom: HashMap<String, Vec<(u64, MarkerRecord, Vec<AlleleRecord>)>>,
    /// Per-(sample_idx, stable_uid) depth accumulators from gVCF blocks: `(weighted_dp_sum, total_bp, callable_bp)`.
    segment_depth_acc: HashMap<(usize, StableUid), (f64, u64, u64)>,
    /// Newly attached simple backbone variants keyed by `(chrom, pos, ref, alt)`.
    attached_seen: HashSet<(String, u64, String, String)>,
    output: Tier5IngestOutput,
}

impl<'a> Tier5StreamProcessor<'a> {
    pub fn new(
        header: &vcf::Header,
        crosswalk: &'a ReferenceCrosswalk,
        samples: Vec<Tier5SampleSpec>,
        bed_mask: Option<&'a CallableBedMask>,
        cfg: Tier5Config,
    ) -> Result<Self> {
        let mut by_name: HashMap<&str, usize> = HashMap::new();
        for (i, s) in samples.iter().enumerate() {
            by_name.insert(s.vcf_sample_name.as_str(), i);
        }
        let col_to_spec: Vec<Option<usize>> = header
            .sample_names()
            .iter()
            .map(|name| by_name.get(name.as_str()).copied())
            .collect();

        let mut catalog_markers_by_chrom: HashMap<
            String,
            Vec<(u64, MarkerRecord, Vec<AlleleRecord>)>,
        > = HashMap::new();
        for m in crosswalk.markers() {
            let als = crosswalk
                .alleles_by_marker
                .get(&m.marker_id)
                .cloned()
                .unwrap_or_default();
            catalog_markers_by_chrom
                .entry(m.ref_chrom.clone())
                .or_default()
                .push((m.ref_pos, m.clone(), als));
        }
        for v in catalog_markers_by_chrom.values_mut() {
            v.sort_by_key(|x| x.0);
        }

        Ok(Self {
            crosswalk,
            samples,
            bed_mask,
            cfg,
            col_to_spec,
            emitted_markers: HashSet::new(),
            catalog_markers_by_chrom,
            segment_depth_acc: HashMap::new(),
            attached_seen: HashSet::new(),
            output: Tier5IngestOutput::default(),
        })
    }

    fn emit_flat(&mut self, spec_idx: usize, stable_uid: &StableUid, marker_id: &MarkerId) {
        let spec = &self.samples[spec_idx];
        let p = spec.ploidy.max(1);
        for g in 0..=p {
            self.output.evidence.push(LibraryEvidenceRecord {
                library_id: spec.library_id.clone(),
                individual_id: spec.individual_id.clone(),
                stable_uid: stable_uid.clone(),
                marker_id: marker_id.clone(),
                dosage: g,
                log_likelihood: 0.0,
            });
        }
    }

    fn emit_gls(
        &mut self,
        spec_idx: usize,
        stable_uid: &StableUid,
        marker_id: &MarkerId,
        gls: &[f64],
    ) {
        let spec = &self.samples[spec_idx];
        for (g, &ll) in gls.iter().enumerate() {
            self.output.evidence.push(LibraryEvidenceRecord {
                library_id: spec.library_id.clone(),
                individual_id: spec.individual_id.clone(),
                stable_uid: stable_uid.clone(),
                marker_id: marker_id.clone(),
                dosage: g as u8,
                log_likelihood: if ll.is_finite() { ll } else { 0.0 },
            });
        }
    }

    pub fn process_record<R: VcfRecordTrait>(
        &mut self,
        header: &vcf::Header,
        record: &R,
    ) -> Result<()> {
        let chrom = record.reference_sequence_name(header)?.to_string();
        let Some(pos_res) = record.variant_start() else {
            return Ok(());
        };
        let pos_1based = usize::from(pos_res?) as u64;
        self.output.sites_processed += 1;

        let ref_bytes: Vec<u8> = record
            .reference_bases()
            .iter()
            .collect::<std::io::Result<Vec<u8>>>()?;
        let ref_str = String::from_utf8(ref_bytes).unwrap_or_else(|_| "N".into());
        let alt_strs: Vec<String> = record
            .alternate_bases()
            .iter()
            .map(|r| r.map(|s| s.to_string()))
            .collect::<std::io::Result<Vec<String>>>()?;

        let info_end = get_info_int(record, header, "END").map(|v| v.max(pos_1based as i32) as u64);
        let info_mq = get_info_mq(record, header);
        let site_qual = record.quality_score().transpose()?.map(|q| q as f64);

        // 1. Handle gVCF reference block (INFO/END + <NON_REF> / <*> / .)
        if is_gvcf_ref_block(&alt_strs, info_end.is_some()) {
            let end_1based = info_end.unwrap();
            return self.process_gvcf_block(header, record, &chrom, pos_1based, end_1based, info_mq);
        }

        if alt_strs.is_empty() {
            return Ok(());
        }

        let primary_alt = &alt_strs[0];
        let cw_hit = self.crosswalk.lift_ref_pos(&chrom, pos_1based);
        let samples_view = record.samples()?;

        // 2. Match existing catalog marker or attach novel simple reference-backbone variant
        let matched = self
            .crosswalk
            .match_marker(&chrom, pos_1based, &ref_str, primary_alt, cw_hit.as_ref())
            .map(|(m, a0, a1)| (m.clone(), a0.sequence.clone(), a1.sequence.clone()));

        let (marker, allele_a_seq, allele_b_seq) = if let Some(m) = matched {
            m
        } else if self.cfg.attach_novel_backbone_variants {
            let Some(ref hit) = cw_hit else {
                return Ok(());
            };
            if hit.segment_class != SegmentClass::Colinear {
                return Ok(());
            }
            if is_symbolic_or_missing_alt(primary_alt)
                || ref_str.len().max(primary_alt.len()) > self.cfg.max_novel_indel_len
            {
                return Ok(());
            }
            if let Some(q) = site_qual {
                if q < self.cfg.min_novel_qual {
                    return Ok(());
                }
            }
            // Within-sample depth QC + upper-tail paralog cap (Extension 2)
            let mut max_dp_seen = 0u32;
            let mut any_pass_dp = false;
            let max_paralog_dp =
                (self.cfg.max_paralog_dp_factor * self.cfg.expected_diploid_dp).round() as u32;
            for (col_idx, sample) in samples_view.iter().enumerate() {
                if col_idx >= self.col_to_spec.len() || self.col_to_spec[col_idx].is_none() {
                    continue;
                }
                if let Some(dp) = get_sample_int(&sample, header, "DP") {
                    let dp_u = dp.max(0) as u32;
                    max_dp_seen = max_dp_seen.max(dp_u);
                    if dp_u >= self.cfg.min_novel_dp {
                        any_pass_dp = true;
                    }
                }
            }
            if (!any_pass_dp && max_dp_seen > 0) || (max_paralog_dp > 0 && max_dp_seen > max_paralog_dp) {
                return Ok(());
            }
            // If DP wasn't present on any sample, require explicit callable BED or default pass if QUAL passed
            let key = (chrom.clone(), pos_1based, ref_str.clone(), primary_alt.clone());
            if !self.attached_seen.insert(key) {
                return Ok(());
            }
            let seg = self.crosswalk.segment(&hit.stable_uid);
            let tskit_pos = seg.map(|s| s.tskit_left).unwrap_or(0.0) + hit.local_offset_bp as f64;
            let mat = format!(
                "{}:{}:{}:{}:{}",
                hit.stable_uid, chrom, pos_1based, ref_str, primary_alt
            );
            let marker_id = MarkerId::new(StableUid::from_content("mrkt5", mat.as_bytes()).0);
            let new_marker = MarkerRecord {
                marker_id: marker_id.clone(),
                stable_uid: hit.stable_uid.clone(),
                tskit_pos,
                ref_chrom: chrom.clone(),
                ref_pos: pos_1based,
                ancestral_allele: None,
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: is_damage_confounded_alleles(&ref_str, primary_alt),
                is_structural_junction: false,
            };
            let a0 = AlleleRecord {
                allele_id: AlleleId::new(
                    StableUid::from_content("allt5", format!("{}:0", marker_id).as_bytes()).0,
                ),
                marker_id: marker_id.clone(),
                allele_idx: 0,
                sequence: ref_str.clone(),
                is_reference: true,
            };
            let a1 = AlleleRecord {
                allele_id: AlleleId::new(
                    StableUid::from_content("allt5", format!("{}:1", marker_id).as_bytes()).0,
                ),
                marker_id: marker_id.clone(),
                allele_idx: 1,
                sequence: primary_alt.clone(),
                is_reference: false,
            };
            self.output.attached_markers.push(new_marker.clone());
            self.output.attached_alleles.push(a0);
            self.output.attached_alleles.push(a1);
            (new_marker, ref_str.clone(), primary_alt.clone())
        } else {
            return Ok(());
        };

        // 3. Guard against non-reference insertions (SEG_ins) and structural junctions
        let seg_class = cw_hit
            .as_ref()
            .map(|h| h.segment_class)
            .or_else(|| {
                self.crosswalk
                    .segment(&marker.stable_uid)
                    .map(|s| s.segment_class)
            })
            .unwrap_or(SegmentClass::Colinear);

        let is_non_ref_ins = seg_class == SegmentClass::Insertion;
        let is_junction = marker.is_structural_junction;
        let is_knot = seg_class == SegmentClass::Knot;
        let mq_ok = info_mq.map_or(true, |mq| mq >= self.cfg.min_mapq)
            && cw_hit.as_ref().map_or(true, |h| h.mapq >= self.cfg.min_mapq);

        for (col_idx, sample) in samples_view.iter().enumerate() {
            let Some(spec_idx) = self.col_to_spec.get(col_idx).copied().flatten() else {
                continue;
            };
            if !self
                .emitted_markers
                .insert((spec_idx, marker.marker_id.clone()))
            {
                continue;
            }

            if is_non_ref_ins {
                self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                self.output.non_ref_ins_flat_emissions += 1;
                continue;
            }
            if is_junction || is_knot {
                self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                self.output.junction_flat_emissions += 1;
                continue;
            }

            let sample_name = self.samples[spec_idx].vcf_sample_name.as_str();
            let ploidy = self.samples[spec_idx].ploidy.max(1);

            let bed_ok = self
                .bed_mask
                .map_or(true, |m| m.is_callable(sample_name, &chrom, pos_1based));
            let dp_opt = get_sample_int(&sample, header, "DP");
            let dp_ok = dp_opt.map_or(true, |d| d >= self.cfg.min_dp as i32);

            if !bed_ok || !dp_ok || !mq_ok {
                self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                self.output.uncallable_flat_emissions += 1;
                continue;
            }

            // Convert PL -> GL -> AD -> GT:GQ in strict priority order
            if let Some(pl) = get_sample_int_array(&sample, header, "PL") {
                if let Some(gls) = pl_to_ln_gls(&pl, ploidy) {
                    self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                    continue;
                }
            }
            if let Some(gl) = get_sample_float_array(&sample, header, "GL") {
                if let Some(gls) = gl_to_ln_gls(&gl, ploidy) {
                    self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                    continue;
                }
            }
            if let Some(ad) = get_sample_int_array(&sample, header, "AD") {
                if ad.len() >= 2 {
                    if let (Some(n_ref), Some(n_alt)) = (ad[0], ad[1]) {
                        let gls = ad_to_ln_gls(
                            n_ref.max(0) as u64,
                            n_alt.max(0) as u64,
                            ploidy,
                            &allele_a_seq,
                            &allele_b_seq,
                            &self.cfg,
                        )?;
                        self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                        continue;
                    }
                }
            }
            if let Some((dosage, _)) = get_sample_gt_dosage(&sample, header, 1) {
                let gq = get_sample_float(&sample, header, "GQ").unwrap_or(self.cfg.default_gt_gq);
                let gls = gt_gq_to_soft_ln_gls(dosage, gq, ploidy);
                self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                continue;
            }

            // Missing GT / no likelihood fields -> strictly flat 0.0
            self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
            self.output.uncallable_flat_emissions += 1;
        }

        Ok(())
    }

    fn process_gvcf_block<R: VcfRecordTrait>(
        &mut self,
        header: &vcf::Header,
        record: &R,
        chrom: &str,
        start_1based: u64,
        end_1based: u64,
        info_mq: Option<u8>,
    ) -> Result<()> {
        let span_bp = end_1based.saturating_sub(start_1based) + 1;
        let samples_view = record.samples()?;
        let mq_ok = info_mq.map_or(true, |mq| mq >= self.cfg.min_mapq);

        // Identify segment hit for depth accumulation (use midpoint or start)
        let cw_hit = self.crosswalk.lift_ref_pos(chrom, start_1based);

        // Find any catalog markers on `chrom` within `[start_1based, end_1based]`
        let spanning_markers: Vec<(MarkerRecord, Vec<AlleleRecord>)> = self
            .catalog_markers_by_chrom
            .get(chrom)
            .map(|list| {
                let lo = list.partition_point(|x| x.0 < start_1based);
                let mut res = Vec::new();
                for item in &list[lo..] {
                    if item.0 > end_1based {
                        break;
                    }
                    res.push((item.1.clone(), item.2.clone()));
                }
                res
            })
            .unwrap_or_default();

        for (col_idx, sample) in samples_view.iter().enumerate() {
            let Some(spec_idx) = self.col_to_spec.get(col_idx).copied().flatten() else {
                continue;
            };
            let dp_opt = get_sample_int(&sample, header, "DP")
                .or_else(|| get_sample_int(&sample, header, "MIN_DP"));
            let rgq_opt = get_sample_float(&sample, header, "RGQ")
                .or_else(|| get_sample_float(&sample, header, "GQ"));

            let dp_val = dp_opt.unwrap_or(0).max(0) as u32;
            let dp_ok = dp_val >= self.cfg.min_dp;
            let gq_ok = rgq_opt.map_or(true, |q| q >= self.cfg.min_gq);
            let block_callable = mq_ok && dp_ok && gq_ok;

            // Accumulate gVCF depth across the segment for optional soft Z=0 detection
            if let Some(ref hit) = cw_hit {
                if hit.segment_class == SegmentClass::Colinear {
                    let acc = self
                        .segment_depth_acc
                        .entry((spec_idx, hit.stable_uid.clone()))
                        .or_insert((0.0, 0, 0));
                    acc.0 += (dp_val as f64) * (span_bp as f64);
                    acc.1 += span_bp;
                    if block_callable {
                        acc.2 += span_bp;
                    }
                }
            }

            let pl_opt = get_sample_int_array(&sample, header, "PL");
            let gl_opt = get_sample_float_array(&sample, header, "GL");
            let ploidy = self.samples[spec_idx].ploidy.max(1);
            let sample_name = self.samples[spec_idx].vcf_sample_name.clone();

            for (marker, _) in &spanning_markers {
                if !self
                    .emitted_markers
                    .insert((spec_idx, marker.marker_id.clone()))
                {
                    continue;
                }
                let seg_class = self
                    .crosswalk
                    .segment(&marker.stable_uid)
                    .map(|s| s.segment_class)
                    .unwrap_or(SegmentClass::Colinear);

                if seg_class == SegmentClass::Insertion {
                    self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                    self.output.non_ref_ins_flat_emissions += 1;
                    continue;
                }
                if marker.is_structural_junction || seg_class == SegmentClass::Knot {
                    self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                    self.output.junction_flat_emissions += 1;
                    continue;
                }

                let bed_ok = self
                    .bed_mask
                    .map_or(true, |m| m.is_callable(&sample_name, chrom, marker.ref_pos));

                if !block_callable || !bed_ok || !self.cfg.emit_callable_invariant_ref {
                    self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                    self.output.uncallable_flat_emissions += 1;
                    continue;
                }

                if let Some(ref pl) = pl_opt {
                    if let Some(gls) = pl_to_ln_gls(pl, ploidy) {
                        self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                        continue;
                    }
                }
                if let Some(ref gl) = gl_opt {
                    if let Some(gls) = gl_to_ln_gls(gl, ploidy) {
                        self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                        continue;
                    }
                }
                let gq = rgq_opt.unwrap_or(self.cfg.default_ref_gq);
                let gls = gt_gq_to_soft_ln_gls(0, gq, ploidy);
                self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
            }
        }
        Ok(())
    }

    /// Finalize streaming:
    /// 1) Emit callable-BED invariant reference evidence OR strictly flat `0.0` for all
    ///    remaining catalog markers (never hallucinating `0/0` at uncallable sites, `SEG_ins`,
    ///    or structural junctions!).
    /// 2) Optionally compute soft `Z=0` deletion likelihoods from normalized gVCF depth drops.
    pub fn finish(mut self) -> Tier5IngestOutput {
        let all_markers: Vec<MarkerRecord> = self.crosswalk.markers().cloned().collect();
        let n_samples = self.samples.len();

        for marker in &all_markers {
            let seg_class = self
                .crosswalk
                .segment(&marker.stable_uid)
                .map(|s| s.segment_class)
                .unwrap_or(SegmentClass::Colinear);

            for spec_idx in 0..n_samples {
                if !self
                    .emitted_markers
                    .insert((spec_idx, marker.marker_id.clone()))
                {
                    continue;
                }

                if seg_class == SegmentClass::Insertion {
                    self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                    self.output.non_ref_ins_flat_emissions += 1;
                    continue;
                }
                if marker.is_structural_junction || seg_class == SegmentClass::Knot {
                    self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                    self.output.junction_flat_emissions += 1;
                    continue;
                }

                // If a callable BED mask is provided and covers this colinear site (not seen as alt in VCF),
                // emit calibrated reference evidence when `emit_callable_invariant_ref` is true;
                // otherwise ALWAYS emit strictly flat 0.0!
                let sample_name = self.samples[spec_idx].vcf_sample_name.as_str();
                let in_bed = self.bed_mask.map_or(false, |m| {
                    m.is_callable(sample_name, &marker.ref_chrom, marker.ref_pos)
                });
                if in_bed && self.cfg.emit_callable_invariant_ref {
                    let ploidy = self.samples[spec_idx].ploidy.max(1);
                    let gls = gt_gq_to_soft_ln_gls(0, self.cfg.default_ref_gq, ploidy);
                    self.emit_gls(spec_idx, &marker.stable_uid, &marker.marker_id, &gls);
                } else {
                    self.emit_flat(spec_idx, &marker.stable_uid, &marker.marker_id);
                    self.output.uncallable_flat_emissions += 1;
                }
            }
        }

        // Optional soft Z=0 deletion likelihoods from normalized gVCF depth drops
        if self.cfg.emit_soft_z0_from_depth && self.cfg.expected_diploid_dp > 0.0 {
            let mut sorted_acc: Vec<_> = self.segment_depth_acc.into_iter().collect();
            sorted_acc.sort_by(|a, b| a.0.cmp(&b.0));

            for ((spec_idx, uid), (dp_sum, total_bp, callable_bp)) in sorted_acc {
                if total_bp == 0 {
                    continue;
                }
                let mean_dp = dp_sum / (total_bp as f64);
                let mean_norm = mean_dp / self.cfg.expected_diploid_dp;
                let callable_fraction = callable_bp as f64 / total_bp as f64;

                let mu_z0 = (self.cfg.expected_diploid_dp * self.cfg.z0_bg_depth_fraction).max(0.05);
                let mu_z1_c1 = (self.cfg.expected_diploid_dp * 0.5).max(0.5);
                let mu_z1_c2 = self.cfg.expected_diploid_dp.max(1.0);

                let ll_z0 =
                    nb_or_poisson_depth_log_pmf(mean_dp, mu_z0, self.cfg.depth_overdispersion);
                let ll_z1 = arrg_core::logaddexp(
                    nb_or_poisson_depth_log_pmf(mean_dp, mu_z1_c1, self.cfg.depth_overdispersion),
                    nb_or_poisson_depth_log_pmf(mean_dp, mu_z1_c2, self.cfg.depth_overdispersion),
                ) - 2.0f64.ln();

                let spec = &self.samples[spec_idx];
                self.output.presence_evidence.push(SegmentPresenceEvidence {
                    library_id: spec.library_id.clone(),
                    individual_id: spec.individual_id.clone(),
                    stable_uid: uid,
                    log_likelihood_z0: ll_z0,
                    log_likelihood_z1: ll_z1,
                    mean_normalized_depth: mean_norm,
                    callable_fraction,
                });
            }
        }

        self.output
    }
}

/// Detect whether a path is BCF (`.bcf` extension or `"BCF"` magic header).
fn is_bcf_path(path: &Path) -> Result<bool> {
    if path
        .extension()
        .and_then(|e| e.to_str())
        .map_or(false, |e| e.eq_ignore_ascii_case("bcf"))
    {
        return Ok(true);
    }
    let mut f = File::open(path)?;
    let mut magic = [0u8; 3];
    let n = f.read(&mut magic)?;
    Ok(n == 3 && &magic == b"BCF")
}

/// Stream a plain, bgzipped, or indexed VCF/BCF file along `crosswalk`, producing
/// strictly prior-free `LibraryEvidenceRecord`s (plus any attached simple backbone markers).
pub fn ingest_tier5_variants(
    variant_path: impl AsRef<Path>,
    crosswalk: &ReferenceCrosswalk,
    samples: Vec<Tier5SampleSpec>,
    bed_mask: Option<&CallableBedMask>,
    cfg: Tier5Config,
) -> Result<Tier5IngestOutput> {
    let path = variant_path.as_ref();
    let is_bcf = is_bcf_path(path)?;

    if !cfg.regions.is_empty() {
        let regions: Vec<Region> = cfg
            .regions
            .iter()
            .map(|r| {
                r.parse::<Region>()
                    .with_context(|| format!("invalid region '{}'", r))
            })
            .collect::<Result<Vec<_>>>()?;

        if is_bcf {
            let mut reader = match bcf::io::indexed_reader::Builder::default().build_from_path(path)
            {
                Ok(r) => r,
                Err(_) => {
                    let idx = bcf::fs::index(path)
                        .with_context(|| format!("failed to index BCF {}", path.display()))?;
                    bcf::io::indexed_reader::Builder::default()
                        .set_index(idx)
                        .build_from_reader(File::open(path)?)?
                }
            };
            let header = reader.read_header()?;
            let mut proc =
                Tier5StreamProcessor::new(&header, crosswalk, samples, bed_mask, cfg)?;
            for region in &regions {
                let query = reader.query(&header, region)?;
                for rec_res in query {
                    let rec = rec_res?;
                    proc.process_record(&header, &rec)?;
                }
            }
            return Ok(proc.finish());
        } else {
            let mut reader = match vcf::io::indexed_reader::Builder::default().build_from_path(path)
            {
                Ok(r) => r,
                Err(_) => {
                    let idx = vcf::fs::index(path)
                        .with_context(|| format!("failed to index VCF {}", path.display()))?;
                    vcf::io::indexed_reader::Builder::default()
                        .set_index(idx)
                        .build_from_reader(File::open(path)?)?
                }
            };
            let header = reader.read_header()?;
            let mut proc =
                Tier5StreamProcessor::new(&header, crosswalk, samples, bed_mask, cfg)?;
            for region in &regions {
                let query = reader.query(&header, region)?;
                for rec_res in query {
                    let rec = rec_res?;
                    proc.process_record(&header, &rec)?;
                }
            }
            return Ok(proc.finish());
        }
    }

    if is_bcf {
        let mut reader = bcf::io::reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("failed to open BCF {}", path.display()))?;
        let header = reader.read_header()?;
        let mut proc = Tier5StreamProcessor::new(&header, crosswalk, samples, bed_mask, cfg)?;
        let mut rec = vcf::variant::RecordBuf::default();
        while reader.read_record_buf(&header, &mut rec)? > 0 {
            proc.process_record(&header, &rec)?;
        }
        Ok(proc.finish())
    } else {
        let mut reader = vcf::io::reader::Builder::default()
            .build_from_path(path)
            .with_context(|| format!("failed to open VCF {}", path.display()))?;
        let header = reader.read_header()?;
        let mut proc = Tier5StreamProcessor::new(&header, crosswalk, samples, bed_mask, cfg)?;
        let mut rec = vcf::variant::RecordBuf::default();
        while reader.read_record_buf(&header, &mut rec)? > 0 {
            proc.process_record(&header, &rec)?;
        }
        Ok(proc.finish())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_store::write_crosswalk_paf_gz;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use noodles::bgzf;
    use noodles::vcf::variant::io::Write as VcfWrite;
    use std::io::Write;
    use tempfile::tempdir;

    fn sample_segments_and_catalog() -> (
        Vec<SegmentRecord>,
        Vec<CrosswalkPafRecord>,
        Vec<MarkerRecord>,
        Vec<AlleleRecord>,
    ) {
        let segs = vec![
            SegmentRecord {
                stable_uid: StableUid::new("uid_seg_1"),
                segment_label: "SEG_1".into(),
                tskit_left: 0.0,
                tskit_right: 1000.0,
                segment_class: SegmentClass::Colinear,
                knot_class: None,
                repeat_risk: 0.05,
                consensus_order: Some(0),
                group_id: Some("chr1".into()),
                asm_coord_primary: "chr1:0-1000".into(),
            },
            SegmentRecord {
                stable_uid: StableUid::new("uid_seg_ins"),
                segment_label: "SEG_ins".into(),
                tskit_left: 1000.0,
                tskit_right: 1500.0,
                segment_class: SegmentClass::Insertion,
                knot_class: None,
                repeat_risk: 0.10,
                consensus_order: None,
                group_id: Some("chr1".into()),
                asm_coord_primary: "nonref".into(),
            },
        ];

        let paf = vec![CrosswalkPafRecord {
            qname: StableUid::new("uid_seg_1"),
            qlen: 1000,
            qstart: 0,
            qend: 1000,
            strand: '+',
            tname: "chr1".into(),
            tlen: 2000,
            tstart: 0,
            tend: 1000,
            nmatch: 1000,
            alen: 1000,
            mapq: 60,
            identity: 1.0,
            alignment_role: 'P',
            sa_tag: None,
        }];

        let markers = vec![
            MarkerRecord {
                marker_id: MarkerId::new("m_pl"),
                stable_uid: StableUid::new("uid_seg_1"),
                tskit_pos: 100.0,
                ref_chrom: "chr1".into(),
                ref_pos: 101,
                ancestral_allele: Some("A".into()),
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::OutgroupMultiCtmcEbSfs,
                damage_confounded: false,
                is_structural_junction: false,
            },
            MarkerRecord {
                marker_id: MarkerId::new("m_ad"),
                stable_uid: StableUid::new("uid_seg_1"),
                tskit_pos: 200.0,
                ref_chrom: "chr1".into(),
                ref_pos: 201,
                ancestral_allele: Some("C".into()),
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::OutgroupMultiCtmcEbSfs,
                damage_confounded: false,
                is_structural_junction: false,
            },
            MarkerRecord {
                marker_id: MarkerId::new("m_gt"),
                stable_uid: StableUid::new("uid_seg_1"),
                tskit_pos: 300.0,
                ref_chrom: "chr1".into(),
                ref_pos: 301,
                ancestral_allele: Some("G".into()),
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::OutgroupMultiCtmcEbSfs,
                damage_confounded: false,
                is_structural_junction: false,
            },
            // Uncallable / missing marker on chr1
            MarkerRecord {
                marker_id: MarkerId::new("m_uncallable"),
                stable_uid: StableUid::new("uid_seg_1"),
                tskit_pos: 800.0,
                ref_chrom: "chr1".into(),
                ref_pos: 801,
                ancestral_allele: Some("T".into()),
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: false,
                is_structural_junction: false,
            },
            // Structural junction marker (must ALWAYS be flat 0.0!)
            MarkerRecord {
                marker_id: MarkerId::new("m_junc"),
                stable_uid: StableUid::new("uid_seg_1"),
                tskit_pos: 400.0,
                ref_chrom: "chr1".into(),
                ref_pos: 401,
                ancestral_allele: None,
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: false,
                is_structural_junction: true,
            },
            // Non-reference SEG_ins marker (must ALWAYS be flat 0.0!)
            MarkerRecord {
                marker_id: MarkerId::new("m_seg_ins"),
                stable_uid: StableUid::new("uid_seg_ins"),
                tskit_pos: 1100.0,
                ref_chrom: "nonref".into(),
                ref_pos: 100,
                ancestral_allele: None,
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: false,
                is_structural_junction: false,
            },
        ];

        let alleles = vec![
            AlleleRecord {
                allele_id: AlleleId::new("a_pl_0"),
                marker_id: MarkerId::new("m_pl"),
                allele_idx: 0,
                sequence: "A".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_pl_1"),
                marker_id: MarkerId::new("m_pl"),
                allele_idx: 1,
                sequence: "G".into(),
                is_reference: false,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_ad_0"),
                marker_id: MarkerId::new("m_ad"),
                allele_idx: 0,
                sequence: "C".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_ad_1"),
                marker_id: MarkerId::new("m_ad"),
                allele_idx: 1,
                sequence: "A".into(),
                is_reference: false,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_gt_0"),
                marker_id: MarkerId::new("m_gt"),
                allele_idx: 0,
                sequence: "G".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_gt_1"),
                marker_id: MarkerId::new("m_gt"),
                allele_idx: 1,
                sequence: "T".into(),
                is_reference: false,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_unc_0"),
                marker_id: MarkerId::new("m_uncallable"),
                allele_idx: 0,
                sequence: "T".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_unc_1"),
                marker_id: MarkerId::new("m_uncallable"),
                allele_idx: 1,
                sequence: "C".into(),
                is_reference: false,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_j_0"),
                marker_id: MarkerId::new("m_junc"),
                allele_idx: 0,
                sequence: "ACGT".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_j_1"),
                marker_id: MarkerId::new("m_junc"),
                allele_idx: 1,
                sequence: "TGCA".into(),
                is_reference: false,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_ins_0"),
                marker_id: MarkerId::new("m_seg_ins"),
                allele_idx: 0,
                sequence: "A".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a_ins_1"),
                marker_id: MarkerId::new("m_seg_ins"),
                allele_idx: 1,
                sequence: "C".into(),
                is_reference: false,
            },
        ];

        (segs, paf, markers, alleles)
    }

    #[test]
    fn test_tier5_vcf_pl_ad_gtgq_novel_and_strict_flat_masks() {
        let dir = tempdir().unwrap();
        let (segs, paf, markers, alleles) = sample_segments_and_catalog();

        let paf_path = dir.path().join("crosswalk.paf.gz");
        write_crosswalk_paf_gz(&paf_path, &paf).unwrap();
        let paf_loaded = read_crosswalk_paf(&paf_path).unwrap();
        let crosswalk = ReferenceCrosswalk::build(&segs, &paf_loaded, &markers, &alleles);

        // Callable BED covers [0, 550) on chr1 -> excludes m_uncallable (pos 801)!
        let bed_path = dir.path().join("callable.bed.gz");
        {
            let f = File::create(&bed_path).unwrap();
            let mut gz = GzEncoder::new(f, Compression::default());
            writeln!(gz, "chr1\t0\t550").unwrap();
            gz.finish().unwrap();
        }
        let bed_mask = CallableBedMask::from_bed_file(&bed_path, false, None).unwrap();

        let vcf_path = dir.path().join("cohort.vcf");
        {
            let mut f = File::create(&vcf_path).unwrap();
            writeln!(f, "##fileformat=VCFv4.3").unwrap();
            writeln!(f, "##contig=<ID=chr1,length=2000>").unwrap();
            writeln!(f, "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping quality\">").unwrap();
            writeln!(f, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">").unwrap();
            writeln!(f, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">").unwrap();
            writeln!(f, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">").unwrap();
            writeln!(f, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic Depths\">").unwrap();
            writeln!(f, "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred Likelihoods\">").unwrap();
            writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsamp1").unwrap();
            // Existing m_pl with PL
            writeln!(f, "chr1\t101\t.\tA\tG\t99\tPASS\tMQ=60\tGT:DP:PL\t0/1:20:30,0,40").unwrap();
            // Existing m_ad with AD only (10 ref, 10 alt -> b_vcf=0.53 shifts slightly toward alt!)
            writeln!(f, "chr1\t201\t.\tC\tA\t80\tPASS\tMQ=60\tGT:DP:AD\t0/1:20:10,10").unwrap();
            // Existing m_gt with GT:GQ only (soft GL, never +/-inf)
            writeln!(f, "chr1\t301\t.\tG\tT\t70\tPASS\tMQ=60\tGT:DP:GQ\t1/1:15:30").unwrap();
            // Novel simple SNP on backbone (pos 500) passing QC -> attached!
            writeln!(f, "chr1\t500\t.\tA\tC\t60\tPASS\tMQ=60\tGT:DP:PL\t0/1:18:25,0,35").unwrap();
            // Novel paralog-collapsed outlier (DP=200 > 2.5*20) -> rejected!
            writeln!(f, "chr1\t510\t.\tG\tA\t60\tPASS\tMQ=60\tGT:DP:PL\t0/1:200:25,0,35").unwrap();
        }

        let sample_specs = vec![Tier5SampleSpec {
            vcf_sample_name: "samp1".into(),
            individual_id: IndividualId::new("ind_t5"),
            library_id: LibraryId::new("lib_t5"),
            ploidy: 2,
        }];

        let out = ingest_tier5_variants(
            &vcf_path,
            &crosswalk,
            sample_specs,
            Some(&bed_mask),
            Tier5Config::default(),
        )
        .unwrap();

        // Check novel SNP attachment (pos 500 attached, pos 510 paralog rejected)
        assert_eq!(out.attached_markers.len(), 1);
        assert_eq!(out.attached_markers[0].ref_pos, 500);
        assert_eq!(out.attached_alleles.len(), 2);

        let get_dosage_ll = |mid: &str, d: u8| -> f64 {
            out.evidence
                .iter()
                .find(|e| e.marker_id.as_str() == mid && e.dosage == d)
                .unwrap()
                .log_likelihood
        };

        // 1. PL conversion: PL=[30,0,40] -> ll[0] = -3*ln(10), ll[1] = 0.0, ll[2] = -4*ln(10)
        assert!((get_dosage_ll("m_pl", 1) - 0.0).abs() < 1e-9);
        assert!((get_dosage_ll("m_pl", 0) - (-3.0 * std::f64::consts::LN_10)).abs() < 1e-9);

        // 2. AD with b_vcf = 0.53
        let ll_ad_1 = get_dosage_ll("m_ad", 1);
        let ll_ad_0 = get_dosage_ll("m_ad", 0);
        assert!(ll_ad_1 > ll_ad_0);

        // 3. Soft GT:GQ (never +/-inf)
        let ll_gt_2 = get_dosage_ll("m_gt", 2);
        let ll_gt_0 = get_dosage_ll("m_gt", 0);
        assert!(ll_gt_2.is_finite() && ll_gt_0.is_finite());
        assert!(ll_gt_2 > ll_gt_0);

        // 4. Strictly flat 0.0 at uncallable site, SEG_ins, and structural junction!
        for d in 0..=2 {
            assert_eq!(get_dosage_ll("m_uncallable", d), 0.0);
            assert_eq!(get_dosage_ll("m_seg_ins", d), 0.0);
            assert_eq!(get_dosage_ll("m_junc", d), 0.0);
        }
    }

    #[test]
    fn test_tier5_gvcf_blocks_soft_z0_deletion_and_bcf_stream() {
        let dir = tempdir().unwrap();
        let (segs, paf, markers, alleles) = sample_segments_and_catalog();
        let crosswalk = ReferenceCrosswalk::build(&segs, &paf, &markers, &alleles);

        // gVCF with two END/DP blocks:
        // - [1, 350]: DP=1 (uncallable!) covering m_pl(101), m_ad(201), m_gt(301) -> MUST BE FLAT 0.0!
        // - [750, 900]: DP=18 (callable) covering m_uncallable(801) -> gets callable ref GL!
        // Overall segment depth is very low -> soft Z=0 likelihood > Z=1!
        let gvcf_path = dir.path().join("sample.g.vcf");
        {
            let mut f = File::create(&gvcf_path).unwrap();
            writeln!(f, "##fileformat=VCFv4.3").unwrap();
            writeln!(f, "##contig=<ID=chr1,length=2000>").unwrap();
            writeln!(f, "##ALT=<ID=NON_REF,Description=\"Non-ref\">").unwrap();
            writeln!(f, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End pos\">").unwrap();
            writeln!(f, "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"MQ\">").unwrap();
            writeln!(f, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">").unwrap();
            writeln!(f, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">").unwrap();
            writeln!(f, "##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description=\"RGQ\">").unwrap();
            writeln!(f, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsamp1").unwrap();
            writeln!(f, "chr1\t1\t.\tA\t<NON_REF>\t.\tPASS\tEND=350;MQ=60\tGT:DP:RGQ\t0/0:1:2").unwrap();
            writeln!(f, "chr1\t750\t.\tC\t<NON_REF>\t.\tPASS\tEND=900;MQ=60\tGT:DP:RGQ\t0/0:18:30").unwrap();
        }

        let specs = vec![Tier5SampleSpec {
            vcf_sample_name: "samp1".into(),
            individual_id: IndividualId::new("ind_gvcf"),
            library_id: LibraryId::new("lib_gvcf"),
            ploidy: 2,
        }];
        let cfg = Tier5Config {
            min_dp: 5,
            expected_diploid_dp: 30.0,
            ..Default::default()
        };

        let out = ingest_tier5_variants(&gvcf_path, &crosswalk, specs.clone(), None, cfg.clone()).unwrap();

        let get_dosage_ll = |mid: &str, d: u8| -> f64 {
            out.evidence
                .iter()
                .find(|e| e.marker_id.as_str() == mid && e.dosage == d)
                .unwrap()
                .log_likelihood
        };

        // Low-DP gVCF block [1, 350] must yield strictly flat 0.0 (never hallucinate 0/0!)
        for d in 0..=2 {
            assert_eq!(get_dosage_ll("m_pl", d), 0.0);
            assert_eq!(get_dosage_ll("m_ad", d), 0.0);
            assert_eq!(get_dosage_ll("m_gt", d), 0.0);
        }
        // High-DP gVCF block [750, 900] makes m_uncallable(801) callable 0/0!
        assert!(get_dosage_ll("m_uncallable", 0) > get_dosage_ll("m_uncallable", 1));

        // Soft Z=0 presence evidence emitted from gVCF depth drop (weighted mean DP ~ 6.1 vs 30.0)
        assert_eq!(out.presence_evidence.len(), 1);
        let z_ev = &out.presence_evidence[0];
        assert_eq!(z_ev.stable_uid.as_str(), "uid_seg_1");
        assert!(z_ev.mean_normalized_depth < 0.3);
        assert!(z_ev.log_likelihood_z0.is_finite() && z_ev.log_likelihood_z1.is_finite());

        // Now test BCF + indexed VCF.gz round-trip!
        let bcf_path = dir.path().join("sample.bcf");
        {
            let mut rdr = vcf::io::reader::Builder::default()
                .build_from_path(&gvcf_path)
                .unwrap();
            let header = rdr.read_header().unwrap();
            let mut bcf_w = bcf::io::writer::Builder::default()
                .build_from_path(&bcf_path)
                .unwrap();
            bcf_w.write_header(&header).unwrap();
            let mut rec = vcf::variant::RecordBuf::default();
            while rdr.read_record_buf(&header, &mut rec).unwrap() > 0 {
                bcf_w.write_variant_record(&header, &rec).unwrap();
            }
        }
        let bcf_out = ingest_tier5_variants(&bcf_path, &crosswalk, specs.clone(), None, cfg.clone()).unwrap();
        assert_eq!(bcf_out.evidence.len(), out.evidence.len());

        // Indexed BGZF VCF + region query
        let vcf_gz_path = dir.path().join("sample.vcf.gz");
        {
            let mut rdr = vcf::io::reader::Builder::default()
                .build_from_path(&gvcf_path)
                .unwrap();
            let header = rdr.read_header().unwrap();
            let bgzf_w = bgzf::Writer::new(File::create(&vcf_gz_path).unwrap());
            let mut vcf_w = vcf::io::Writer::new(bgzf_w);
            vcf_w.write_header(&header).unwrap();
            let mut rec = vcf::variant::RecordBuf::default();
            while rdr.read_record_buf(&header, &mut rec).unwrap() > 0 {
                vcf_w.write_variant_record(&header, &rec).unwrap();
            }
            vcf_w.into_inner().finish().unwrap();
        }
        let mut idx_cfg = cfg;
        idx_cfg.regions = vec!["chr1:700-950".into()];
        let idx_out = ingest_tier5_variants(&vcf_gz_path, &crosswalk, specs.clone(), None, idx_cfg.clone()).unwrap();
        assert_eq!(idx_out.sites_processed, 1);
        let idx_bcf_out = ingest_tier5_variants(&bcf_path, &crosswalk, specs, None, idx_cfg).unwrap();
        assert_eq!(idx_bcf_out.sites_processed, 1);
    }
}
