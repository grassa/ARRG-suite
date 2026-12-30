use crate::ids::*;
use crate::types::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IndividualRecord {
    pub individual_id: IndividualId,
    pub taxon: String,
    pub population: String,
    pub ploidy: u8,
    pub sex_or_mating_type: Option<String>,
    pub is_outgroup: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SampleRecord {
    pub sample_id: SampleId,
    pub individual_id: IndividualId,
    pub collection_age_gen: f64,
    pub age_sd_gen: f64,
    pub tissue: Option<String>,
    pub voucher_id: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LibraryRecord {
    pub library_id: LibraryId,
    pub sample_id: SampleId,
    pub assay_tier: AssayTier,
    pub data_path: String,
    pub prep_type: String,
    pub mu_depth: f64,
    pub error_rate: f64,
    pub overdispersion_phi: f64,
    pub contam_rate: f64,
    pub is_tier5_external: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DamageProfileRecord {
    pub library_id: LibraryId,
    pub c_to_t_5p_json: String,
    pub g_to_a_3p_json: String,
    pub decay_lambda: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PedigreeEdgeRecord {
    pub offspring_id: IndividualId,
    pub parent_id: IndividualId,
    pub role: PedigreeRole,
    pub selfing_generations: u16,
    pub prior_confidence: f64,
    pub source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RelatednessRecord {
    pub ind_a: IndividualId,
    pub ind_b: IndividualId,
    pub kinship_phi: f64,
    pub k0: f64,
    pub k1: f64,
    pub k2: f64,
    pub ibd_source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ColorOntologyRecord {
    pub physical_color_id: u32,
    pub individual_id: IndividualId,
    pub hap_or_ps_tag: String,
    pub population: String,
    pub taxon: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CatalogReleaseRecord {
    pub release_id: String,
    pub graph_version_id: String,
    pub discovery_cohort_mask_json: String,
    pub mphf_sha256: Sha256Digest,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EpochRecord {
    pub epoch_id: EpochId,
    pub parent_epoch_id: Option<EpochId>,
    pub catalog_release_id: String,
    pub trees_sha256: Sha256Digest,
    pub rmap_sha256: Sha256Digest,
    pub status: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DagArtifactRecord {
    pub artifact_key: String,
    pub kind: String,
    pub sha256: Sha256Digest,
    pub epoch_id: EpochId,
    pub payload_path: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentRecord {
    pub stable_uid: StableUid,
    pub segment_label: String,
    pub tskit_left: f64,
    pub tskit_right: f64,
    pub segment_class: SegmentClass,
    pub knot_class: Option<KnotClass>,
    pub repeat_risk: f64,
    pub consensus_order: Option<u32>,
    pub group_id: Option<String>,
    pub asm_coord_primary: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentStateRecord {
    pub haplotype_id: String,
    pub individual_id: IndividualId,
    pub stable_uid: StableUid,
    pub copy_number: u16,
    pub z_present: u8,
    pub orientation: i8,
    pub copy_index: u16,
    pub contig: String,
    pub order_rank: i32,
    pub post_prob: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdjacencyRecord {
    pub adj_id: String,
    pub seg_a: StableUid,
    pub ext_a: Extremity,
    pub seg_b: StableUid,
    pub ext_b: Extremity,
    pub adjacency_class: AdjacencyClass,
    pub dark_span_len_bp: u64,
    pub dominant_knot_class: Option<KnotClass>,
    pub bp_cluster_id: String,
    pub karyotype_class: String,
    pub post_support: f64,
    pub is_derived_polarized: Option<bool>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RearrangementRecord {
    pub event_id: String,
    pub event_type: RearrangementType,
    pub bp_cluster_id: String,
    pub tskit_left: f64,
    pub tskit_right: f64,
    pub branch_child_node: i32,
    pub branch_parent_node: i32,
    pub t_map_gen: f64,
    pub t_ci_low: f64,
    pub t_ci_high: f64,
    pub herbarium_min_age_bound: f64,
    pub post_support: f64,
    pub is_derived_polarized: Option<bool>,
    pub notes: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentAncestryRecord {
    pub stable_uid: StableUid,
    pub parent_node: i32,
    pub child_node: i32,
    pub transition_type: String,
    pub time_gen: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KnotRecord {
    pub knot_id: KnotId,
    pub stable_uid: StableUid,
    pub knot_class: KnotClass,
    pub entry_unitig: String,
    pub exit_unitig: String,
    pub cyclomatic_density: f64,
    pub max_self_multiplicity: u32,
    pub normalized_depth: f64,
    pub unitig_mass_bp: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MarkerRecord {
    pub marker_id: MarkerId,
    pub stable_uid: StableUid,
    pub tskit_pos: f64,
    pub ref_chrom: String,
    pub ref_pos: u64,
    pub ancestral_allele: Option<String>,
    pub ancestral_prob_json: Option<String>,
    pub polarization_source: PolarizationSource,
    pub damage_confounded: bool,
    pub is_structural_junction: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlleleRecord {
    pub allele_id: AlleleId,
    pub marker_id: MarkerId,
    pub allele_idx: u16,
    pub sequence: String,
    pub is_reference: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SignatureRecord {
    pub signature_id: String,
    pub marker_id: MarkerId,
    pub allele_idx: u16,
    pub kmer_len: u8,
    pub kmer_seq: String,
    pub block_index: u16,
    pub info_score: f64,
    pub is_core_anchor: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MarkerLocusRecord {
    pub marker_id: MarkerId,
    pub graph_version_id: String,
    pub stable_uid: StableUid,
    pub local_offset_bp: u64,
    pub num_alleles: u16,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LibraryEvidenceRecord {
    pub library_id: LibraryId,
    pub individual_id: IndividualId,
    pub stable_uid: StableUid,
    pub marker_id: MarkerId,
    pub dosage: u8,
    pub log_likelihood: f64, // strictly evidence-only GL
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenotypeGlRecord {
    pub stable_uid: StableUid,
    pub marker_id: MarkerId,
    pub individual_id: IndividualId,
    pub dosage: u8,
    pub log_likelihood: f64, // summed strictly over Lambda_i, zero priors
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenotypePosteriorRecord {
    pub stable_uid: StableUid,
    pub marker_id: MarkerId,
    pub individual_id: IndividualId,
    pub prior_family: PriorFamily,
    pub dosage: u8,
    pub gp: f64,
    pub excl_prior: f64,
    pub dosage_ds: f64,
    pub gq: f64,
    pub hap1_allele: Option<u16>,
    pub hap2_allele: Option<u16>,
    pub phase_prob: f64,
    pub phase_set_id: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ColorPhaseOverlayRecord {
    pub stable_uid: StableUid,
    pub allele_id: AlleleId,
    pub individual_id: IndividualId,
    pub hap_slot: u8,
    pub posterior_prob: f64,
    pub phase_block_id: String,
    pub source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReliabilityGateRecord {
    pub individual_id: IndividualId,
    pub stable_uid: Option<StableUid>, // None for global individual score, Some for block-wise scan
    pub delta_gate: f64,
    pub alpha_weight: f64,
    pub loo_ll_arrg: f64,
    pub loo_ll_null: f64,
    pub flagged_anomaly: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RateMapRecord {
    pub interval_id: String,
    pub left: f64,
    pub right: f64,
    pub interval_kind: String, // "segment", "TIGHT", or "DARK_SPAN"
    pub r0_cm_mb: f64,
    pub r0_sd: f64,
    pub delta_m0: f64,
    pub kappa_het: f64,
    pub eta_scale: f64,
    pub identifiability_r0_scale: IdentifiabilityStatus,
    pub identifiability_kappa: IdentifiabilityStatus,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LineageRecord {
    pub child_uid: String,
    pub parent_uid: String,
    pub epoch_from: EpochId,
    pub epoch_to: EpochId,
    pub operation: String, // "identity", "split", "group", "append"
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrosswalkPafRecord {
    pub qname: StableUid,
    pub qlen: u64,
    pub qstart: u64,
    pub qend: u64,
    pub strand: char, // '+' or '-'
    pub tname: String,
    pub tlen: u64,
    pub tstart: u64,
    pub tend: u64,
    pub nmatch: u64,
    pub alen: u64,
    pub mapq: u8,
    pub identity: f64,
    pub alignment_role: char, // 'P' or 'S'
    pub sa_tag: Option<String>,
}

/// Shared contract for pluggable local tree sequence inference (native or external adapter).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockTreeInput {
    pub block_uid: StableUid,
    pub interval: HomologyInterval,
    pub active_haplotypes: Vec<String>,
    pub sample_ages_gen: Vec<f64>,
    pub karyotype_classes: Vec<usize>,
    pub marker_positions: Vec<f64>,
    pub ancestral_probs: Vec<Vec<f64>>,
    /// Per-haplotype-by-marker log emission matrix or allele likelihoods.
    pub haplotype_allele_probs: Vec<Vec<Vec<f64>>>,
    pub recombination_increments: Vec<f64>,
    pub omega_class_rates: Vec<Vec<Vec<f64>>>,
    pub mcmc_samples: usize,
    pub seed: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeEdgeOut {
    pub left: f64,
    pub right: f64,
    pub parent_local: usize,
    pub child_local: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ClassBranchExposure {
    pub interval_idx: usize,
    pub class_id: usize,
    pub expected_n_rec: f64,
    pub expected_branch_len: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BlockTreeOutput {
    pub block_uid: StableUid,
    pub node_times: Vec<f64>,
    pub node_is_sample: Vec<bool>,
    pub edges: Vec<TreeEdgeOut>,
    pub class_exposures: Vec<ClassBranchExposure>,
}

pub trait TreeEngine: Send + Sync {
    fn engine_name(&self) -> &'static str;
    fn infer_block_tree(&self, input: &BlockTreeInput) -> anyhow::Result<BlockTreeOutput>;
}
