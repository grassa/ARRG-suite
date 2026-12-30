//! Native structure-aware local tree engine and `.trees` assembly (`arrg-tree`).
//!
//! Implements Extension 6:
//! - [`native`]: `NativeArrgTreeEngine` (`arrg_core::TreeEngine`) with `Z=1` carrier filtering,
//!   asymmetric Li-Stephens painting via `arrg_ls::lumpable_forward_backward_haploid`,
//!   heterochronous-aware agglomerative clustering, variational-Gamma node time updates with
//!   spatial root-clade propagation, and localized SINGER-style branch-and-time MCMC rethreading.
//! - [`stitch`]: Reconciliation of shared internal nodes across `TIGHT` and `DARK_SPAN` block
//!   boundaries and assembly of sorted, integrity-checked `arrg_store::TskitTables` `.trees` files.

pub mod native;
pub mod stitch;

pub use native::{
    build_active_block_input, filter_active_carriers, CarrierPartition, DirtyClusterWindow,
    NativeArrgTreeConfig, NativeArrgTreeEngine,
};
pub use stitch::{
    stitch_blocks_to_tskit_tables, write_trees_file, BlockBoundarySpec, BlockTreeResult,
    CohortHaplotypeSpec, StitchConfig, StitchReport, TreeMutationSpec, TreeSiteMutationSpec,
};
