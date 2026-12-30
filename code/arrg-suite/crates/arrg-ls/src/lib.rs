//! Structure-aware continuous-time haplotype copying, forward-backward inference,
//! family-excluded reliability gating, diploid Viterbi phasing with dual decomposition,
//! PBWT donor pruning, and pedigree Lander-Green HMM (`arrg-ls`).

pub mod dual_decomp;
pub mod fb;
pub mod gate;
pub mod kernel;
pub mod pbwt_prune;
pub mod pedigree_hmm;
pub mod viterbi;

pub use dual_decomp::{
    dual_decomposition_diploid_phasing, DualDecompConfig, DualDecompIndividualInput,
    DualDecompOutput, LongRangeEdge, MendelianTrioFactor,
};
pub use fb::{
    exclusive_haploid_allele_priors, local_ancestry_paint, lumpable_forward_backward_diploid,
    lumpable_forward_backward_haploid, lumpable_forward_backward_haploid_log, polyploid_peeling_fb,
    DiploidFbConfig, DiploidFbOutput, HaploidFbOutput, IntervalSpec, LaiConfig, LaiOutput,
    PolyploidFbOutput, PolyploidPeelingConfig,
};
pub use gate::{
    compute_reliability_gate, family_excluded_individuals, GateBlockInput, GateConfig, GateOutput,
};
pub use kernel::{
    compute_class_transition_kernel, compute_class_weights, dense_transition_matrix,
    LogTransitionKernel,
};
pub use pbwt_prune::{
    build_block_pbwt, pbwt_select_active_donors, pbwt_select_active_donors_multi, BlockPbwt,
    PbwtConfig, PbwtSelectionResult,
};
pub use pedigree_hmm::{
    lander_green_trio_hmm, LanderGreenConfig, LanderGreenInterval, LanderGreenOutput,
    LanderGreenSite,
};
pub use viterbi::{
    compute_read_pair_factor, diploid_viterbi, diploid_viterbi_step, max_plus_1d, AdjacentFactor,
    DiploidViterbiConfig, DiploidViterbiOutput, ReadLinkageObservation,
};
