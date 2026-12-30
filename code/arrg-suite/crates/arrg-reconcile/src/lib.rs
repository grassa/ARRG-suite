//! Structural reconciliation, PAV/CNV tree pruning, extremity DP, coordinate liftover,
//! and Expected Information Gain experimental design (`arrg-reconcile`).
//!
//! Modules:
//! - [`pav_cnv`]: Exact Felsenstein upward-downward pruning on local trees under single-origin
//!   Dollo gain+loss and reversible continuous-time birth-death (`C in {0..C_max}`).
//! - [`adjacency_dp`]: DeCoSTAR-inspired tree-reconciled dynamic programming over oriented
//!   segment extremities (`Head`/`Tail`), branch-placed `RearrangementRecord` classification,
//!   and herbarium-truncated event-age posterior densities.
//! - [`liftover`]: Deterministic `BED`, `GFF3`, and `bedGraph` coordinate liftover across
//!   assemblies or the split-only homology axis via `CrosswalkPafRecord`s.
//! - [`eig_design`]: Shannon entropy and Expected Information Gain per USD across candidate
//!   `(individual, assay)` pairs, `(i x j)` crosses for `kappa(x)`, and dated herbarium vouchers.

pub mod adjacency_dp;
pub mod eig_design;
pub mod liftover;
pub mod pav_cnv;

pub use adjacency_dp::{
    compute_truncated_event_age_posterior, reconcile_breakpoint_cluster, AdjacencyDpConfig,
    AdjacencyReconcileResult, AdjacencyTipObservation, BreakpointClusterInput, EventAgePosterior,
    ExtremityPairKey,
};
pub use eig_design::{
    evaluate_assay_designs, evaluate_cross_designs, evaluate_herbarium_designs,
    expected_information_gain_bits, rank_all_eig_designs, shannon_entropy_bits,
    total_structural_entropy_bits, AssayDesignScore, AssayKind, AssaySpec, CrossCandidate,
    CrossDesignScore, HerbariumDesignScore, HerbariumVoucherCandidate,
    IndividualStructuralUncertainty, KappaPosteriorGrid, RankedDesignAction,
};
pub use liftover::{
    format_lifted_bed, format_lifted_bedgraph, format_lifted_gff3, parse_bed, parse_bedgraph,
    parse_gff3, BedGraphRecord, BedRecord, CrosswalkLiftover, Gff3Record, LiftedInterval,
    LiftoverDirection, LiftoverFeatureResult, LiftoverStatus,
};
pub use pav_cnv::{
    compute_depth_junction_gls, prune_pav_cnv_on_tree, BirthDeathParams, DolloParams,
    PavCnvModel, PavCnvResult, TipCopyObservation, TreeTopology,
};
