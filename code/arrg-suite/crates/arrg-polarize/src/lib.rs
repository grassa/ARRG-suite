//! Multi-outgroup phylogenetic + Empirical Bayes SFS polarization (`arrg-polarize`).
//!
//! Implements:
//! - [`topology`]: Arbitrary Newick & automatic unrooted ladderized topologies for `M >= 1` outgroups.
//! - [`subst`]: Exact closed-form CTMCs (`JC69`, `K80`, `HKY85`, generalized `K`-state `F81`/`JC69`).
//! - [`align`]: Minimap2 (`-x asm20 --cs`) / AnchorWave PAF driver, colinear CBC chaining to reject WGD paralogs,
//!   and unbiased allele-level scoring emitting exact ambiguity bitmasks.
//! - [`inference`]: Tier 1/2 discovery cohort GL/count aggregation, Nelder-Mead ML branch lengths + `kappa`,
//!   EM Empirical Bayes unfolded SFS (`Phi_{n,k}`), and `rayon` parallel Bayesian polarization.
//! - [`structural_polarize`]: Segment presence/absence (`Z in {0,1}`) and breakpoint karyotype (`Std` vs `Inv`)
//!   polarization with `InferredNoOutgroup` / `SpatialArgInherited` fallbacks.

pub mod align;
pub mod inference;
pub mod structural_polarize;
pub mod subst;
pub mod topology;

pub use align::*;
pub use inference::*;
pub use structural_polarize::*;
pub use subst::*;
pub use topology::*;
