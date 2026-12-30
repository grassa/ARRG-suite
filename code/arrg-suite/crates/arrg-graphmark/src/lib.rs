//! `arrg-graphmark`: Graph-native locus discovery, lazy $k$-escalation,
//! CELF submodular signature selection, strictly prior-free genotype log-likelihood
//! engines (Beta-Binomial, decorrelated signature-block, and ploidy diagnostics),
//! MPHF catalog compilation, and Tier 5 external reference VCF/BCF/gVCF ingestion.

pub mod celf;
pub mod gl_models;
pub mod locus;
pub mod tier5_vcf;

pub use celf::{
    celf_optimize_matrix, compute_gc_fraction, default_pairwise_redundancy,
    estimate_tm_celsius, evaluate_objective, is_valid_acgt_kmer, max_homopolymer_run,
    naive_greedy_matrix, select_signatures_celf, solve_exact_qip, stage1_prune,
    AssayDesignConstraints, AssayScoringProfile, CandidateSignature, CelfConfig,
    CelfSelectionResult,
};
pub use gl_models::{
    aggregate_signature_blocks, beta_binomial_gl_vector, check_marker_damage_confounded,
    compute_beta_binomial_evidence, compute_decorrelated_block_evidence,
    decorrelated_block_gl_vector, diagnose_block_ploidy, diagnose_chromosome_ploidies,
    expected_alt_prob_f, is_damage_confounded_alleles, nb_or_poisson_depth_log_pmf,
    BlockObservation, BlockPloidyDiagnostic, BlockPloidyInput, ChromosomePloidyDiagnostic,
    DamageMatrix, LibraryGlParams, MarkerAlleleCounts, SignatureBlockObs, CANDIDATE_PLOIDIES,
};
pub use locus::{
    compile_catalog_mphf, discover_loci_with_lazy_escalation, extract_allele_kmers,
    extract_unique_anchors, is_damage_confounded_pair, reconcile_markers_across_k, AnchorConfig,
    AnchoredPath, DiscoveredLocus, FlankingAnchor, KnotQuarantine, SidecarSequence,
};
pub use tier5_vcf::{
    ad_to_ln_gls, gl_to_ln_gls, gt_gq_to_soft_ln_gls, ingest_tier5_variants, pl_to_ln_gls,
    read_crosswalk_paf, CallableBedMask, CrosswalkHit, ReferenceCrosswalk,
    SegmentPresenceEvidence, Tier5Config, Tier5IngestOutput, Tier5SampleSpec,
};
