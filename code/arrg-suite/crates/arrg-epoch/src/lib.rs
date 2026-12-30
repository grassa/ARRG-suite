//! Content-addressed dependency DAG, KDE novelty/junction admission gate,
//! split-only coordinate axis ledger, and cross-fitted coordinate-ascent epoch
//! coordinator (`arrg-epoch`, Section 2.5, Alg. 2, Fig. 3B, Fig. 5, Fig. S1).

pub mod axis_ledger;
pub mod coordinator;
pub mod dag;
pub mod gate;

pub use axis_ledger::{verify_split_only_invariants, AxisLedger, FinalizedAxis};
pub use coordinator::{run_epoch_update, EpochConfig, EpochManifest, EpochRunSummary};
pub use dag::{
    compute_artifact_digest, DagNode, DagNodeReport, DagTier, DependencyDag, DirtyPropagationPlan,
    EpochDagReport, SufficientStatDrift,
};
pub use gate::{
    classify_library_admission, norm_cdf, AdmissionConfig, AdmissionLane, BoundaryReflectedKde,
    LibraryAdmissionDecision, PanelNoveltyPoint,
};
