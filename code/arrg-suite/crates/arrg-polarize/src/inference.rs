use crate::align::OutgroupAlleleCall;
use crate::subst::{fill_tip_likelihood_from_mask, iupac_to_dna_mask, DnaBase, SubstModel};
use crate::topology::OutgroupTree;
use anyhow::{bail, Context, Result};
use arrg_core::ids::{IndividualId, MarkerId};
use arrg_core::math::logsumexp;
use arrg_core::schema::{
    AlleleRecord, CatalogReleaseRecord, GenotypeGlRecord, IndividualRecord, LibraryRecord,
    MarkerRecord,
};
use arrg_core::types::PolarizationSource;
use indexmap::IndexMap;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};

/// Tier 1/2 discovery cohort mask controlling which individuals contribute focal allele counts / GLs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiscoveryCohortMask {
    pub allowed_individuals: HashSet<IndividualId>,
    pub ploidies: HashMap<IndividualId, u8>,
}

impl DiscoveryCohortMask {
    pub fn from_ids(
        individuals: impl IntoIterator<Item = (IndividualId, u8)>,
    ) -> Self {
        let mut allowed_individuals = HashSet::new();
        let mut ploidies = HashMap::new();
        for (id, ploidy) in individuals {
            allowed_individuals.insert(id.clone());
            ploidies.insert(id, ploidy.max(1));
        }
        Self {
            allowed_individuals,
            ploidies,
        }
    }

    /// Builds the Tier 1/2 discovery cohort mask from `CatalogReleaseRecord`, `LibraryRecord`s, and `IndividualRecord`s.
    ///
    /// Expects `discovery_cohort_mask_json` to deserialize as either a JSON array of individual IDs
    /// `["ind1", "ind2"]` or a JSON object `{"ind1": true, ...}` (or empty/null to include all Tier 1/2 non-outgroup individuals).
    pub fn from_catalog(
        release: &CatalogReleaseRecord,
        libraries: &[LibraryRecord],
        individuals: &[IndividualRecord],
    ) -> Result<Self> {
        let ind_map: HashMap<&IndividualId, &IndividualRecord> =
            individuals.iter().map(|i| (&i.individual_id, i)).collect();

        // Parse optional mask JSON
        let json_val: serde_json::Value = if release.discovery_cohort_mask_json.trim().is_empty() {
            serde_json::Value::Null
        } else {
            serde_json::from_str(&release.discovery_cohort_mask_json)
                .context("invalid discovery_cohort_mask_json in CatalogReleaseRecord")?
        };

        let explicit_set: Option<HashSet<String>> = match &json_val {
            serde_json::Value::Null => None,
            serde_json::Value::Array(arr) => {
                let mut s = HashSet::new();
                for v in arr {
                    if let Some(id) = v.as_str() {
                        s.insert(id.to_string());
                    }
                }
                Some(s)
            }
            serde_json::Value::Object(map) => {
                let mut s = HashSet::new();
                for (k, v) in map {
                    if v.as_bool().unwrap_or(false) {
                        s.insert(k.clone());
                    }
                }
                Some(s)
            }
            _ => bail!("discovery_cohort_mask_json must be array, object, or null"),
        };

        // Gather individuals that have at least one Tier 1/2 library (`allows_cdbg_discovery()`).
        let mut t12_sample_inds: HashSet<IndividualId> = HashSet::new();
        for lib in libraries {
            if lib.assay_tier.allows_cdbg_discovery() {
                // LibraryRecord links via sample_id; if sample_id matches an individual or prefix, include.
                // Also match directly if sample_id == individual_id or via libraries when caller maps sample->ind.
                t12_sample_inds.insert(IndividualId::new(lib.sample_id.0.clone()));
            }
        }

        let mut allowed_individuals = HashSet::new();
        let mut ploidies = HashMap::new();

        for ind in individuals {
            if ind.is_outgroup {
                continue;
            }
            let in_explicit = explicit_set
                .as_ref()
                .map(|s| s.contains(ind.individual_id.as_str()))
                .unwrap_or(true);
            let has_t12 = if libraries.is_empty() {
                true
            } else {
                t12_sample_inds.contains(&ind.individual_id) || in_explicit
            };
            if in_explicit && has_t12 {
                allowed_individuals.insert(ind.individual_id.clone());
                ploidies.insert(ind.individual_id.clone(), ind.ploidy.max(1));
            }
        }

        // Also include any explicitly masked IDs even if not present in `individuals` slice
        if let Some(s) = explicit_set {
            for id_str in s {
                let id = IndividualId::new(id_str);
                if ind_map.get(&id).map(|i| i.is_outgroup).unwrap_or(false) {
                    continue;
                }
                allowed_individuals.insert(id.clone());
                ploidies.entry(id).or_insert(2);
            }
        }

        Ok(Self {
            allowed_individuals,
            ploidies,
        })
    }

    #[inline]
    pub fn contains(&self, id: &IndividualId) -> bool {
        self.allowed_individuals.contains(id)
    }

    #[inline]
    pub fn ploidy_of(&self, id: &IndividualId) -> u8 {
        self.ploidies.get(id).copied().unwrap_or(2)
    }
}

/// Soft expected allele count summary integrated from prior-free `GenotypeGlRecord`s across the discovery cohort.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GlCohortSummary {
    pub marker_id: MarkerId,
    pub total_chromosomes: usize,
    pub expected_alt_count: f64,
    pub expected_ref_count: f64,
    /// Exact Poisson-Binomial convolution PMF over integer alt counts `0..=total_chromosomes`.
    pub count_distribution: Vec<f64>,
}

/// Integrates prior-free `GenotypeGlRecord`s over `DiscoveryCohortMask` (with flat/zero priors per individual)
/// to compute soft expected allele counts and the exact integer allele-count distribution via DP convolution.
pub fn integrate_gl_allele_counts(
    marker_id: &MarkerId,
    gls: &[GenotypeGlRecord],
    mask: &DiscoveryCohortMask,
) -> Result<GlCohortSummary> {
    let mut by_ind: IndexMap<&IndividualId, Vec<(u8, f64)>> = IndexMap::new();
    for rec in gls {
        if &rec.marker_id != marker_id || !mask.contains(&rec.individual_id) {
            continue;
        }
        by_ind
            .entry(&rec.individual_id)
            .or_default()
            .push((rec.dosage, rec.log_likelihood));
    }

    if by_ind.is_empty() {
        return Ok(GlCohortSummary {
            marker_id: marker_id.clone(),
            total_chromosomes: 0,
            expected_alt_count: 0.0,
            expected_ref_count: 0.0,
            count_distribution: vec![1.0],
        });
    }

    let mut total_chromosomes = 0usize;
    let mut expected_alt = 0.0f64;
    let mut dist = vec![1.0f64];

    for (ind_id, gl_entries) in by_ind {
        let ploidy = mask.ploidy_of(ind_id) as usize;
        let max_d = gl_entries
            .iter()
            .map(|&(d, _)| d as usize)
            .max()
            .unwrap_or(ploidy)
            .max(ploidy);
        let mut log_probs = vec![f64::NEG_INFINITY; max_d + 1];
        for &(d, ll) in &gl_entries {
            let di = d as usize;
            if ll > log_probs[di] {
                log_probs[di] = ll;
            }
        }
        let lse = logsumexp(&log_probs);
        let mut ind_probs = vec![0.0f64; max_d + 1];
        if lse.is_finite() {
            for (d, &lp) in log_probs.iter().enumerate() {
                if lp.is_finite() {
                    ind_probs[d] = (lp - lse).exp();
                }
            }
        } else {
            let u = 1.0 / (max_d + 1) as f64;
            ind_probs.fill(u);
        }

        let ind_exp: f64 = ind_probs
            .iter()
            .enumerate()
            .map(|(d, &p)| d as f64 * p)
            .sum();
        expected_alt += ind_exp;
        total_chromosomes += max_d;

        // Convolve into total allele count distribution
        let mut next_dist = vec![0.0f64; dist.len() + max_d];
        for (k, &pk) in dist.iter().enumerate() {
            if pk == 0.0 {
                continue;
            }
            for (d, &pd) in ind_probs.iter().enumerate() {
                next_dist[k + d] += pk * pd;
            }
        }
        dist = next_dist;
    }

    let sum_d: f64 = dist.iter().sum();
    if sum_d > 0.0 {
        for p in &mut dist {
            *p /= sum_d;
        }
    }

    Ok(GlCohortSummary {
        marker_id: marker_id.clone(),
        total_chromosomes,
        expected_alt_count: expected_alt,
        expected_ref_count: (total_chromosomes as f64 - expected_alt).max(0.0),
        count_distribution: dist,
    })
}

/// Representation of a focal site ready for multi-outgroup phylogenetic + EB-SFS polarization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PolarizeSiteInput {
    pub marker_id: MarkerId,
    /// Candidate allele indices (0..K) and labels (e.g. ["A", "G"]).
    /// For DNA models, each allele must map to a canonical base `0..4`, or use `GeneralizedF81` for K-state.
    pub allele_labels: Vec<String>,
    /// State index (0..num_states) for each candidate allele.
    pub allele_states: Vec<usize>,
    /// Focal chromosome counts (can be fractional/expected from GLs) per candidate allele.
    pub focal_allele_counts: Vec<f64>,
    /// Optional exact/soft SFS distribution over integer minor counts `(n, [(minor_count, weight), ...])`.
    /// When `None`, derived automatically from `focal_allele_counts`.
    pub soft_sfs_bins: Option<(usize, Vec<(usize, f64)>)>,
    /// Outgroup tip bitmasks (length `M = tree.num_outgroups()`). Bit `b` set if state `b` is compatible.
    pub outgroup_masks: Vec<u64>,
    /// Optional explicit per-outgroup tip likelihood vectors (overrides bitmasks if provided).
    pub outgroup_tip_vectors: Option<Vec<Vec<f64>>>,
    /// Multiplicity weight of this site (default 1.0).
    pub site_weight: f64,
}

impl PolarizeSiteInput {
    /// Constructs a standard biallelic DNA SNP site from integer allele counts `(major_base, major_count, minor_base, minor_count)`
    /// and outgroup DNA IUPAC ambiguity masks (`A=1, C=2, G=4, T=8, 0x0F=missing`).
    pub fn biallelic_dna(
        marker_id: impl Into<MarkerId>,
        major_base: DnaBase,
        major_count: usize,
        minor_base: DnaBase,
        minor_count: usize,
        outgroup_dna_masks: Vec<u8>,
    ) -> Self {
        Self {
            marker_id: marker_id.into(),
            allele_labels: vec![
                major_base.to_char().to_string(),
                minor_base.to_char().to_string(),
            ],
            allele_states: vec![major_base as usize, minor_base as usize],
            focal_allele_counts: vec![major_count as f64, minor_count as f64],
            soft_sfs_bins: None,
            outgroup_masks: outgroup_dna_masks.into_iter().map(|m| m as u64).collect(),
            outgroup_tip_vectors: None,
            site_weight: 1.0,
        }
    }

    /// Constructs a biallelic DNA SNP site from IUPAC characters for outgroups (e.g. `['A', 'R', 'N']`).
    pub fn biallelic_dna_iupac(
        marker_id: impl Into<MarkerId>,
        major_base: char,
        major_count: usize,
        minor_base: char,
        minor_count: usize,
        outgroup_iupac: &[char],
    ) -> Result<Self> {
        let maj = DnaBase::from_char(major_base)
            .with_context(|| format!("invalid focal major base '{}'", major_base))?;
        let min = DnaBase::from_char(minor_base)
            .with_context(|| format!("invalid focal minor base '{}'", minor_base))?;
        let masks: Vec<u8> = outgroup_iupac.iter().map(|&c| iupac_to_dna_mask(c)).collect();
        Ok(Self::biallelic_dna(
            marker_id,
            maj,
            major_count,
            min,
            minor_count,
            masks,
        ))
    }

    /// Constructs a site from a `MarkerRecord`, its `AlleleRecord`s, `OutgroupAlleleCall`s,
    /// and a `GlCohortSummary` integrated over the discovery cohort mask.
    pub fn from_gl_and_calls(
        marker: &MarkerRecord,
        alleles: &[AlleleRecord],
        gl_summary: &GlCohortSummary,
        outgroup_calls: &[OutgroupAlleleCall],
        use_dna_4state: bool,
    ) -> Result<Self> {
        let mut sorted: Vec<&AlleleRecord> = alleles.iter().collect();
        sorted.sort_by_key(|a| a.allele_idx);
        if sorted.len() < 2 {
            bail!("marker '{}' has fewer than 2 alleles", marker.marker_id);
        }

        let allele_labels: Vec<String> = sorted.iter().map(|a| a.sequence.clone()).collect();
        let allele_states: Vec<usize> = if use_dna_4state {
            sorted
                .iter()
                .map(|a| {
                    let ch = a.sequence.chars().next().unwrap_or('A');
                    DnaBase::from_char(ch)
                        .map(|b| b as usize)
                        .with_context(|| {
                            format!("allele '{}' is not a single DNA base", a.sequence)
                        })
                })
                .collect::<Result<Vec<_>>>()?
        } else {
            (0..sorted.len()).collect()
        };

        let ref_idx = sorted.iter().position(|a| a.is_reference).unwrap_or(0);
        let alt_idx = if ref_idx == 0 { 1 } else { 0 };
        let mut focal_allele_counts = vec![0.0; sorted.len()];
        focal_allele_counts[ref_idx] = gl_summary.expected_ref_count;
        focal_allele_counts[alt_idx] = gl_summary.expected_alt_count;

        let n = gl_summary.total_chromosomes;
        let soft_sfs_bins = if n >= 2 {
            let mut poly_bins = Vec::new();
            let mut poly_mass = 0.0;
            for k in 1..n {
                let p = gl_summary.count_distribution.get(k).copied().unwrap_or(0.0);
                if p > 1e-12 {
                    poly_bins.push((k, p));
                    poly_mass += p;
                }
            }
            if poly_mass > 0.0 {
                for (_, w) in &mut poly_bins {
                    *w /= poly_mass;
                }
                Some((n, poly_bins))
            } else {
                None
            }
        } else {
            None
        };

        let outgroup_masks: Vec<u64> = outgroup_calls
            .iter()
            .map(|c| {
                if use_dna_4state {
                    c.dna_mask.unwrap_or(0x0F) as u64
                } else {
                    c.allele_mask
                }
            })
            .collect();

        Ok(Self {
            marker_id: marker.marker_id.clone(),
            allele_labels,
            allele_states,
            focal_allele_counts,
            soft_sfs_bins,
            outgroup_masks,
            outgroup_tip_vectors: None,
            site_weight: 1.0,
        })
    }

    /// Returns `(major_idx, minor_idx)` ordered by descending `focal_allele_counts`.
    fn major_minor_indices(&self) -> (usize, usize) {
        let mut order: Vec<usize> = (0..self.allele_states.len()).collect();
        order.sort_by(|&a, &b| {
            self.focal_allele_counts[b]
                .partial_cmp(&self.focal_allele_counts[a])
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.cmp(&b))
        });
        (order[0], order[1])
    }
}

/// Fitted phylogenetic CTMC parameters from Stage 1 ML optimization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FittedPhyloParams {
    pub branch_lengths: Vec<f64>,
    pub kappa: f64,
    pub log_likelihood: f64,
    pub iterations: usize,
}

/// Learned Empirical Bayes Unfolded Site Frequency Spectrum (`Phi_{n, k}`) from Stage 2 EM.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UnfoldedSfs {
    /// Map `sample_size_n -> Vec<f64>` of length `n + 1` where indices `1..n` store `Phi_{n, k}`
    /// (summing to 1.0 across `k = 1..n`).
    pub phi_by_n: BTreeMap<usize, Vec<f64>>,
    pub iterations: usize,
    pub final_log_likelihood: f64,
}

impl UnfoldedSfs {
    pub fn prior_for(&self, n: usize, derived_k: usize) -> f64 {
        if n < 2 || derived_k == 0 || derived_k >= n {
            return if n >= 2 { 1.0 / (n - 1) as f64 } else { 0.5 };
        }
        self.phi_by_n
            .get(&n)
            .and_then(|v| v.get(derived_k).copied())
            .unwrap_or_else(|| 1.0 / (n - 1) as f64)
    }
}

/// Polarization result for a single marker from Stage 3.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MarkerPolarizationResult {
    pub marker_id: MarkerId,
    pub ancestral_allele: String,
    pub ancestral_probs: BTreeMap<String, f64>,
    pub ancestral_prob_json: String,
    pub polarization_source: PolarizationSource,
    pub best_posterior_prob: f64,
}

impl MarkerPolarizationResult {
    /// Applies this polarization result into a `MarkerRecord`.
    pub fn apply_to_marker(&self, marker: &mut MarkerRecord) {
        marker.ancestral_allele = Some(self.ancestral_allele.clone());
        marker.ancestral_prob_json = Some(self.ancestral_prob_json.clone());
        marker.polarization_source = self.polarization_source;
    }
}

/// Configuration for the 3-stage polarization pipeline.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InferenceConfig {
    pub max_nelder_mead_iters: usize,
    pub nelder_mead_tol: f64,
    pub max_em_iters: usize,
    pub em_rel_tol: f64,
    pub dirichlet_pseudocount: f64,
    pub min_branch_len: f64,
    pub max_branch_len: f64,
    pub min_kappa: f64,
    pub max_kappa: f64,
    pub initial_kappa: f64,
}

impl Default for InferenceConfig {
    fn default() -> Self {
        Self {
            max_nelder_mead_iters: 1_500,
            nelder_mead_tol: 1e-6,
            max_em_iters: 500,
            em_rel_tol: 1e-6,
            dirichlet_pseudocount: 1e-8,
            min_branch_len: 1e-6,
            max_branch_len: 5.0,
            min_kappa: 0.05,
            max_kappa: 30.0,
            initial_kappa: 2.0,
        }
    }
}

/// Allocation-free scratch workspace for exact Felsenstein pruning on `OutgroupTree`.
pub struct FelsensteinWorkspace {
    num_states: usize,
    /// Transition matrices `P(d_b)` per branch `b`, flattened `num_branches * K * K`.
    branch_mats: Vec<f64>,
    /// Stationary frequencies `pi[0..K]`.
    pi: Vec<f64>,
    /// Per-node likelihood vectors `node_liks[node * K + state]`.
    node_liks: Vec<f64>,
    /// Scratch buffer for child message `sum_{s'} P(s, s') * L_child(s')`.
    msg: Vec<f64>,
}

impl FelsensteinWorkspace {
    pub fn new(tree: &OutgroupTree, model: &SubstModel) -> Self {
        let k = model.num_states();
        let n_nodes = tree.nodes.len();
        let n_branches = tree.num_branches();
        let mut pi = vec![0.0; k];
        model.fill_stationary(&mut pi);
        Self {
            num_states: k,
            branch_mats: vec![0.0; n_branches * k * k],
            pi,
            node_liks: vec![0.0; n_nodes * k],
            msg: vec![0.0; k],
        }
    }

    /// Precomputes `P(d_b)` for every branch in `tree`.
    pub fn prepare_branches(&mut self, model: &SubstModel, branch_lengths: &[f64], kappa: f64) {
        let kk = self.num_states * self.num_states;
        for (b, &d) in branch_lengths.iter().enumerate() {
            let offset = b * kk;
            model.transition_matrix_into(d, kappa, &mut self.branch_mats[offset..offset + kk]);
        }
    }

    /// Computes exact log-likelihood `ln L(X | A = focal_state, theta)` via Felsenstein pruning
    /// over `tree`, marginalizing internal nodes and tip ambiguity masks with node-level rescaling.
    pub fn eval_log_likelihood_given_anc(
        &mut self,
        tree: &OutgroupTree,
        focal_state: usize,
        outgroup_masks: &[u64],
        outgroup_vecs: Option<&[Vec<f64>]>,
    ) -> f64 {
        let k = self.num_states;
        let kk = k * k;

        // Initialize leaf and internal node likelihoods
        for node in &tree.nodes {
            let base = node.id * k;
            if node.id == tree.focal_node {
                for s in 0..k {
                    self.node_liks[base + s] = if s == focal_state { 1.0 } else { 0.0 };
                }
            } else if !node.is_leaf {
                for s in 0..k {
                    self.node_liks[base + s] = 1.0;
                }
            }
        }

        for (r, &og_node) in tree.outgroup_nodes.iter().enumerate() {
            let base = og_node * k;
            if let Some(vecs) = outgroup_vecs {
                self.node_liks[base..base + k].copy_from_slice(&vecs[r][..k]);
            } else {
                fill_tip_likelihood_from_mask(
                    outgroup_masks[r],
                    k,
                    &mut self.node_liks[base..base + k],
                );
            }
        }

        // Bottom-up post-order pruning toward `tree.root_node`
        let mut log_scale = 0.0f64;
        for &u in &tree.post_order_nodes {
            let children = &tree.children_of[u];
            if children.is_empty() {
                continue;
            }
            let u_base = u * k;
            for &(child, branch_id) in children {
                let mat = &self.branch_mats[branch_id * kk..(branch_id + 1) * kk];
                let c_base = child * k;
                for s in 0..k {
                    let row = &mat[s * k..(s + 1) * k];
                    let mut acc = 0.0;
                    for sp in 0..k {
                        acc += row[sp] * self.node_liks[c_base + sp];
                    }
                    self.msg[s] = acc;
                }
                for s in 0..k {
                    self.node_liks[u_base + s] *= self.msg[s];
                }
            }
            let max_v = self.node_liks[u_base..u_base + k]
                .iter()
                .copied()
                .fold(0.0f64, f64::max);
            if max_v == 0.0 {
                return f64::NEG_INFINITY;
            }
            if max_v < 1e-30 {
                let inv = 1.0 / max_v;
                for s in 0..k {
                    self.node_liks[u_base + s] *= inv;
                }
                log_scale += max_v.ln();
            }
        }

        let root_base = tree.root_node * k;
        let mut root_sum = 0.0;
        for s in 0..k {
            root_sum += self.pi[s] * self.node_liks[root_base + s];
        }
        if root_sum <= 0.0 {
            f64::NEG_INFINITY
        } else {
            log_scale + root_sum.ln()
        }
    }
}

/// Unique phylogenetic configuration `(focal_states, outgroup_masks)` for fast Stage 1 ML.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct UniquePhyloConfig {
    focal_states: Vec<usize>,
    outgroup_masks: Vec<u64>,
}

struct WeightedPhyloConfig {
    focal_states: Vec<usize>,
    outgroup_masks: Vec<u64>,
    weight: f64,
}

/// Unique SFS+phylo configuration for fast Stage 2 EM without recomputing Felsenstein pruning.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct UniqueEmKey {
    n: usize,
    minor_k: usize,
    major_state: usize,
    minor_state: usize,
    outgroup_masks: Vec<u64>,
}

struct CachedEmSite {
    n: usize,
    minor_k: usize,
    weight: f64,
    /// Scaled `L(X | Major, theta_hat)` and `L(X | Minor, theta_hat)` (divided by `exp(max_ln)`).
    l_maj_scaled: f64,
    l_min_scaled: f64,
    log_scale: f64,
}

/// Stage 1: Maximum Likelihood estimation of branch lengths & `kappa` in log-space via Nelder-Mead simplex.
pub fn fit_branch_lengths_ml(
    tree: &OutgroupTree,
    model: &SubstModel,
    sites: &[PolarizeSiteInput],
    cfg: &InferenceConfig,
) -> Result<FittedPhyloParams> {
    if sites.is_empty() {
        bail!("fit_branch_lengths_ml requires at least one site");
    }
    let m = tree.num_outgroups();
    for s in sites {
        if s.outgroup_masks.len() != m {
            bail!(
                "site '{}' has {} outgroup states, expected {} for OutgroupTree",
                s.marker_id,
                s.outgroup_masks.len(),
                m
            );
        }
    }

    // Aggregate unique site configurations (exact tip vectors bypass deduplication via empty mask key)
    let mut exact_vec_sites: Vec<(&PolarizeSiteInput, f64)> = Vec::new();
    let mut config_map: IndexMap<UniquePhyloConfig, f64> = IndexMap::new();
    for s in sites {
        if s.site_weight <= 0.0 {
            continue;
        }
        if s.outgroup_tip_vectors.is_some() {
            exact_vec_sites.push((s, s.site_weight));
        } else {
            let mut fstates = s.allele_states.clone();
            fstates.sort_unstable();
            fstates.dedup();
            let key = UniquePhyloConfig {
                focal_states: fstates,
                outgroup_masks: s.outgroup_masks.clone(),
            };
            *config_map.entry(key).or_insert(0.0) += s.site_weight;
        }
    }

    let configs: Vec<WeightedPhyloConfig> = config_map
        .into_iter()
        .map(|(k, weight)| WeightedPhyloConfig {
            focal_states: k.focal_states,
            outgroup_masks: k.outgroup_masks,
            weight,
        })
        .collect();

    let n_branches = tree.num_branches();
    let has_kappa = model.has_kappa();
    let dim = n_branches + usize::from(has_kappa);

    let lo_b = cfg.min_branch_len.ln();
    let hi_b = cfg.max_branch_len.ln();
    let lo_k = cfg.min_kappa.ln();
    let hi_k = cfg.max_kappa.ln();

    let mut ws = FelsensteinWorkspace::new(tree, model);

    let mut eval_nll = |x: &[f64]| -> f64 {
        let mut branch_lens = vec![0.0; n_branches];
        for i in 0..n_branches {
            branch_lens[i] = x[i].clamp(lo_b, hi_b).exp();
        }
        let kappa = if has_kappa {
            x[n_branches].clamp(lo_k, hi_k).exp()
        } else {
            1.0
        };
        ws.prepare_branches(model, &branch_lens, kappa);

        let mut total_ll = 0.0f64;
        for c in &configs {
            let mut lns = [f64::NEG_INFINITY; 16];
            let count = c.focal_states.len().min(16);
            if count > 16 {
                let v: Vec<f64> = c
                    .focal_states
                    .iter()
                    .map(|&a| ws.eval_log_likelihood_given_anc(tree, a, &c.outgroup_masks, None))
                    .collect();
                let mix_ll = logsumexp(&v) - (v.len() as f64).ln();
                total_ll += c.weight * mix_ll;
            } else {
                for (i, &a) in c.focal_states.iter().enumerate() {
                    lns[i] = ws.eval_log_likelihood_given_anc(tree, a, &c.outgroup_masks, None);
                }
                let mix_ll = logsumexp(&lns[..count]) - (count as f64).ln();
                total_ll += c.weight * mix_ll;
            }
        }
        for (s, w) in &exact_vec_sites {
            let vecs = s.outgroup_tip_vectors.as_deref();
            let v: Vec<f64> = s
                .allele_states
                .iter()
                .map(|&a| ws.eval_log_likelihood_given_anc(tree, a, &s.outgroup_masks, vecs))
                .collect();
            let mix_ll = logsumexp(&v) - (v.len() as f64).ln();
            total_ll += w * mix_ll;
        }

        if total_ll.is_finite() {
            -total_ll
        } else {
            1e30
        }
    };

    let mut x0 = Vec::with_capacity(dim);
    for &d in &tree.default_branch_lengths() {
        x0.push(d.clamp(cfg.min_branch_len, cfg.max_branch_len).ln());
    }
    if has_kappa {
        x0.push(
            cfg.initial_kappa
                .clamp(cfg.min_kappa, cfg.max_kappa)
                .ln(),
        );
    }

    let (best_x1, best_nll1, iters1) = nelder_mead_minimize(
        &mut eval_nll,
        &x0,
        0.5,
        cfg.max_nelder_mead_iters,
        cfg.nelder_mead_tol,
    );
    // Warm polish restart from best point with smaller simplex step
    let (best_x, best_nll, iters2) = nelder_mead_minimize(
        &mut eval_nll,
        &best_x1,
        0.12,
        cfg.max_nelder_mead_iters / 2,
        cfg.nelder_mead_tol,
    );

    let (final_x, final_nll) = if best_nll <= best_nll1 {
        (best_x, best_nll)
    } else {
        (best_x1, best_nll1)
    };

    let branch_lengths: Vec<f64> = (0..n_branches)
        .map(|i| final_x[i].clamp(lo_b, hi_b).exp())
        .collect();
    let kappa = if has_kappa {
        final_x[n_branches].clamp(lo_k, hi_k).exp()
    } else {
        1.0
    };

    Ok(FittedPhyloParams {
        branch_lengths,
        kappa,
        log_likelihood: -final_nll,
        iterations: iters1 + iters2,
    })
}

/// Adaptive Nelder-Mead simplex optimizer (Gao & Han 2012 parameters for n >= 2).
fn nelder_mead_minimize<F>(
    f: &mut F,
    x0: &[f64],
    step: f64,
    max_iters: usize,
    tol: f64,
) -> (Vec<f64>, f64, usize)
where
    F: FnMut(&[f64]) -> f64,
{
    let n = x0.len();
    let mut simplex: Vec<(Vec<f64>, f64)> = Vec::with_capacity(n + 1);
    simplex.push((x0.to_vec(), f(x0)));
    for i in 0..n {
        let mut xi = x0.to_vec();
        xi[i] += step;
        let val = f(&xi);
        simplex.push((xi, val));
    }

    let nf = n as f64;
    let alpha = 1.0;
    let gamma = if n >= 2 { 1.0 + 2.0 / nf } else { 2.0 };
    let rho = if n >= 2 { 0.75 - 1.0 / (2.0 * nf) } else { 0.5 };
    let sigma = if n >= 2 { 1.0 - 1.0 / nf } else { 0.5 };

    let mut centroid = vec![0.0; n];
    let mut trial = vec![0.0; n];
    let mut iters = 0;

    for iter in 0..max_iters {
        iters = iter + 1;
        simplex.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

        let f_best = simplex[0].1;
        let f_worst = simplex[n].1;
        let max_dx = simplex[1..]
            .iter()
            .map(|(v, _)| {
                v.iter()
                    .zip(&simplex[0].0)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0f64, f64::max)
            })
            .fold(0.0f64, f64::max);

        if (f_worst - f_best).abs() < tol && max_dx < tol {
            break;
        }

        // Centroid of best n vertices
        centroid.fill(0.0);
        for (v, _) in &simplex[..n] {
            for j in 0..n {
                centroid[j] += v[j];
            }
        }
        for c in &mut centroid {
            *c /= nf;
        }

        // Reflection
        for j in 0..n {
            trial[j] = centroid[j] + alpha * (centroid[j] - simplex[n].0[j]);
        }
        let f_refl = f(&trial);

        if f_refl >= simplex[0].1 && f_refl < simplex[n - 1].1 {
            simplex[n] = (trial.clone(), f_refl);
            continue;
        }

        // Expansion
        if f_refl < simplex[0].1 {
            let mut exp_pt = vec![0.0; n];
            for j in 0..n {
                exp_pt[j] = centroid[j] + gamma * (trial[j] - centroid[j]);
            }
            let f_exp = f(&exp_pt);
            if f_exp < f_refl {
                simplex[n] = (exp_pt, f_exp);
            } else {
                simplex[n] = (trial.clone(), f_refl);
            }
            continue;
        }

        // Contraction
        if f_refl < simplex[n].1 {
            // Outside contraction
            let mut cont_pt = vec![0.0; n];
            for j in 0..n {
                cont_pt[j] = centroid[j] + rho * (trial[j] - centroid[j]);
            }
            let f_cont = f(&cont_pt);
            if f_cont <= f_refl {
                simplex[n] = (cont_pt, f_cont);
                continue;
            }
        } else {
            // Inside contraction
            let mut cont_pt = vec![0.0; n];
            for j in 0..n {
                cont_pt[j] = centroid[j] - rho * (centroid[j] - simplex[n].0[j]);
            }
            let f_cont = f(&cont_pt);
            if f_cont < simplex[n].1 {
                simplex[n] = (cont_pt, f_cont);
                continue;
            }
        }

        // Shrink
        let best = simplex[0].0.clone();
        for i in 1..=n {
            for j in 0..n {
                simplex[i].0[j] = best[j] + sigma * (simplex[i].0[j] - best[j]);
            }
            simplex[i].1 = f(&simplex[i].0);
        }
    }

    simplex.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
    (simplex[0].0.clone(), simplex[0].1, iters)
}

/// Stage 2: Empirical Bayes Unfolded SFS (`Phi_{n,k}`) via Expectation-Maximization.
///
/// Freezes `phylo_params`, initializes `Phi_{n,k} = 1 / (n - 1)`, applies Dirichlet pseudocount
/// `1e-8`, and iterates until relative marginal log-likelihood improvement `< 1e-6`.
pub fn estimate_sfs_em(
    tree: &OutgroupTree,
    model: &SubstModel,
    phylo_params: &FittedPhyloParams,
    sites: &[PolarizeSiteInput],
    cfg: &InferenceConfig,
) -> Result<UnfoldedSfs> {
    let mut ws = FelsensteinWorkspace::new(tree, model);
    ws.prepare_branches(model, &phylo_params.branch_lengths, phylo_params.kappa);

    // Aggregate unique (n, minor_k, major_state, minor_state, outgroup_masks) entries
    let mut grouped: IndexMap<UniqueEmKey, f64> = IndexMap::new();
    let mut custom_entries: Vec<(usize, usize, f64, f64, f64, f64)> = Vec::new();

    for site in sites {
        if site.site_weight <= 0.0 || site.allele_states.len() < 2 {
            continue;
        }
        let (maj_idx, min_idx) = site.major_minor_indices();
        let maj_state = site.allele_states[maj_idx];
        let min_state = site.allele_states[min_idx];

        let bins: Vec<(usize, usize, f64)> = if let Some((n, ref sbins)) = site.soft_sfs_bins {
            sbins
                .iter()
                .filter(|&&(k, w)| n >= 2 && k >= 1 && k < n && w > 0.0)
                .map(|&(k, w)| (n, k, site.site_weight * w))
                .collect()
        } else {
            let maj_c = site.focal_allele_counts[maj_idx];
            let min_c = site.focal_allele_counts[min_idx];
            let total_f = maj_c + min_c;
            let n = total_f.round() as usize;
            if n < 2 {
                Vec::new()
            } else {
                // Soft fractional split between floor/ceil if expected count is non-integer
                let k_lo = (min_c.floor() as usize).clamp(1, n - 1);
                let k_hi = (min_c.ceil() as usize).clamp(1, n - 1);
                if k_lo == k_hi {
                    vec![(n, k_lo, site.site_weight)]
                } else {
                    let frac = (min_c - k_lo as f64).clamp(0.0, 1.0);
                    vec![
                        (n, k_lo, site.site_weight * (1.0 - frac)),
                        (n, k_hi, site.site_weight * frac),
                    ]
                }
            }
        };

        if let Some(ref vecs) = site.outgroup_tip_vectors {
            let ln_maj = ws.eval_log_likelihood_given_anc(
                tree,
                maj_state,
                &site.outgroup_masks,
                Some(vecs),
            );
            let ln_min = ws.eval_log_likelihood_given_anc(
                tree,
                min_state,
                &site.outgroup_masks,
                Some(vecs),
            );
            let m = ln_maj.max(ln_min);
            if m.is_finite() {
                let lmaj_s = (ln_maj - m).exp();
                let lmin_s = (ln_min - m).exp();
                for (n, minor_k, w) in bins {
                    custom_entries.push((n, minor_k, w, lmaj_s, lmin_s, m));
                }
            }
        } else {
            for (n, minor_k, w) in bins {
                let key = UniqueEmKey {
                    n,
                    minor_k,
                    major_state: maj_state,
                    minor_state: min_state,
                    outgroup_masks: site.outgroup_masks.clone(),
                };
                *grouped.entry(key).or_insert(0.0) += w;
            }
        }
    }

    let mut cached: Vec<CachedEmSite> = Vec::with_capacity(grouped.len() + custom_entries.len());
    // Cache pruning per (major_state, minor_state, outgroup_masks) so identical phylo patterns aren't re-pruned
    let mut phylo_cache: HashMap<(usize, usize, Vec<u64>), (f64, f64, f64)> = HashMap::new();
    for (key, weight) in grouped {
        let pkey = (key.major_state, key.minor_state, key.outgroup_masks);
        let (lmaj_s, lmin_s, m) = *phylo_cache.entry(pkey).or_insert_with_key(|(ms, ns, masks)| {
            let ln_maj = ws.eval_log_likelihood_given_anc(tree, *ms, masks, None);
            let ln_min = ws.eval_log_likelihood_given_anc(tree, *ns, masks, None);
            let mx = ln_maj.max(ln_min);
            if mx.is_finite() {
                ((ln_maj - mx).exp(), (ln_min - mx).exp(), mx)
            } else {
                (0.0, 0.0, 0.0)
            }
        });
        if lmaj_s > 0.0 || lmin_s > 0.0 {
            cached.push(CachedEmSite {
                n: key.n,
                minor_k: key.minor_k,
                weight,
                l_maj_scaled: lmaj_s,
                l_min_scaled: lmin_s,
                log_scale: m,
            });
        }
    }
    for (n, minor_k, weight, l_maj_scaled, l_min_scaled, log_scale) in custom_entries {
        cached.push(CachedEmSite {
            n,
            minor_k,
            weight,
            l_maj_scaled,
            l_min_scaled,
            log_scale,
        });
    }

    // Initialize Phi_{n, k} = 1 / (n - 1) for every observed n >= 2
    let mut phi_by_n: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for item in &cached {
        phi_by_n.entry(item.n).or_insert_with(|| {
            let mut v = vec![0.0; item.n + 1];
            let unif = 1.0 / (item.n - 1) as f64;
            for k in 1..item.n {
                v[k] = unif;
            }
            v
        });
    }

    if phi_by_n.is_empty() {
        return Ok(UnfoldedSfs {
            phi_by_n,
            iterations: 0,
            final_log_likelihood: 0.0,
        });
    }

    let mut expectations: BTreeMap<usize, Vec<f64>> = phi_by_n
        .iter()
        .map(|(&n, _)| (n, vec![0.0; n + 1]))
        .collect();

    let mut prev_ll = f64::NEG_INFINITY;
    let mut final_ll = 0.0;
    let mut iters = 0;

    for iter in 0..cfg.max_em_iters {
        iters = iter + 1;
        for exp_vec in expectations.values_mut() {
            exp_vec.fill(0.0);
        }

        let mut ll = 0.0f64;
        // E-step
        for item in &cached {
            let phi = &phi_by_n[&item.n];
            let phi_maj = phi[item.minor_k];
            let phi_min = phi[item.n - item.minor_k];
            let p_maj = item.l_maj_scaled * phi_maj;
            let p_min = item.l_min_scaled * phi_min;
            let z = p_maj + p_min;
            if z <= 0.0 {
                continue;
            }
            let gamma_maj = p_maj / z;
            let exp_vec = expectations.get_mut(&item.n).unwrap();
            exp_vec[item.minor_k] += item.weight * gamma_maj;
            exp_vec[item.n - item.minor_k] += item.weight * (1.0 - gamma_maj);
            ll += item.weight * (item.log_scale + z.ln());
        }

        final_ll = ll;
        if iter > 0 && prev_ll.is_finite() {
            let rel_imp = (ll - prev_ll) / prev_ll.abs().max(1e-12);
            if rel_imp < cfg.em_rel_tol {
                break;
            }
        }
        prev_ll = ll;

        // M-step with Dirichlet pseudocount 1e-8
        for (&n, phi) in &mut phi_by_n {
            let exp_vec = &expectations[&n];
            let mut sum = 0.0;
            for k in 1..n {
                let val = exp_vec[k] + cfg.dirichlet_pseudocount;
                phi[k] = val;
                sum += val;
            }
            if sum > 0.0 {
                for k in 1..n {
                    phi[k] /= sum;
                }
            }
        }
    }

    Ok(UnfoldedSfs {
        phi_by_n,
        iterations: iters,
        final_log_likelihood: final_ll,
    })
}

/// Stage 3: Parallel Bayesian ancestral state polarization using `rayon`.
pub fn polarize_sites_parallel(
    tree: &OutgroupTree,
    model: &SubstModel,
    phylo_params: &FittedPhyloParams,
    sfs: &UnfoldedSfs,
    sites: &[PolarizeSiteInput],
) -> Vec<MarkerPolarizationResult> {
    let k = model.num_states();
    let full_mask = if k >= 64 { u64::MAX } else { (1u64 << k) - 1 };

    sites
        .par_iter()
        .map_init(
            || {
                let mut ws = FelsensteinWorkspace::new(tree, model);
                ws.prepare_branches(model, &phylo_params.branch_lengths, phylo_params.kappa);
                ws
            },
            |ws, site| {
                let n_out = tree.num_outgroups();
                let mut n_missing_out = 0usize;
                for r in 0..n_out {
                    if let Some(ref vecs) = site.outgroup_tip_vectors {
                        let min_v = vecs[r].iter().copied().fold(f64::INFINITY, f64::min);
                        let max_v = vecs[r].iter().copied().fold(0.0f64, f64::max);
                        if min_v > 0.0 && (max_v - min_v).abs() < 1e-12 {
                            n_missing_out += 1;
                        }
                    } else if (site.outgroup_masks[r] & full_mask) == full_mask
                        || (site.outgroup_masks[r] & full_mask) == 0
                    {
                        n_missing_out += 1;
                    }
                }

                let polarization_source = if n_missing_out == 0 {
                    PolarizationSource::OutgroupMultiCtmcEbSfs
                } else if n_missing_out < n_out {
                    PolarizationSource::OutgroupPartialMissing
                } else {
                    PolarizationSource::InferredNoOutgroup
                };

                let num_alleles = site.allele_states.len();
                let tip_vecs = site.outgroup_tip_vectors.as_deref();
                let mut log_post = vec![f64::NEG_INFINITY; num_alleles];

                if num_alleles == 2 {
                    let (maj_idx, min_idx) = site.major_minor_indices();
                    let ln_maj = ws.eval_log_likelihood_given_anc(
                        tree,
                        site.allele_states[maj_idx],
                        &site.outgroup_masks,
                        tip_vecs,
                    );
                    let ln_min = ws.eval_log_likelihood_given_anc(
                        tree,
                        site.allele_states[min_idx],
                        &site.outgroup_masks,
                        tip_vecs,
                    );

                    // Integrate SFS prior Phi_{n, m}
                    let (prior_maj, prior_min) = if let Some((n, ref bins)) = site.soft_sfs_bins {
                        let mut pm = 0.0;
                        let mut pn = 0.0;
                        let mut wsum = 0.0;
                        for &(m, w) in bins {
                            pm += w * sfs.prior_for(n, m);
                            pn += w * sfs.prior_for(n, n.saturating_sub(m));
                            wsum += w;
                        }
                        if wsum > 0.0 {
                            (pm / wsum, pn / wsum)
                        } else {
                            (0.5, 0.5)
                        }
                    } else {
                        let maj_c = site.focal_allele_counts[maj_idx];
                        let min_c = site.focal_allele_counts[min_idx];
                        let n = (maj_c + min_c).round() as usize;
                        if n >= 2 {
                            let m_lo = (min_c.floor() as usize).clamp(1, n - 1);
                            let m_hi = (min_c.ceil() as usize).clamp(1, n - 1);
                            let frac = (min_c - m_lo as f64).clamp(0.0, 1.0);
                            let pm = (1.0 - frac) * sfs.prior_for(n, m_lo)
                                + frac * sfs.prior_for(n, m_hi);
                            let pn = (1.0 - frac) * sfs.prior_for(n, n - m_lo)
                                + frac * sfs.prior_for(n, n - m_hi);
                            (pm, pn)
                        } else {
                            (0.5, 0.5)
                        }
                    };

                    log_post[maj_idx] = ln_maj + prior_maj.max(1e-15).ln();
                    log_post[min_idx] = ln_min + prior_min.max(1e-15).ln();
                } else {
                    let total_c: f64 = site.focal_allele_counts.iter().sum();
                    let n = total_c.round() as usize;
                    for j in 0..num_alleles {
                        let ln_l = ws.eval_log_likelihood_given_anc(
                            tree,
                            site.allele_states[j],
                            &site.outgroup_masks,
                            tip_vecs,
                        );
                        let derived_k = n.saturating_sub(site.focal_allele_counts[j].round() as usize);
                        let prior = sfs.prior_for(n, derived_k).max(1e-15);
                        log_post[j] = ln_l + prior.ln();
                    }
                }

                let lse = logsumexp(&log_post);
                let mut ancestral_probs = BTreeMap::new();

                for j in 0..num_alleles {
                    let p = if lse.is_finite() && log_post[j].is_finite() {
                        (log_post[j] - lse).exp().clamp(0.0, 1.0)
                    } else {
                        1.0 / num_alleles as f64
                    };
                    *ancestral_probs
                        .entry(site.allele_labels[j].clone())
                        .or_insert(0.0) += p;
                }

                // Re-normalize and clamp so IEEE-754 rounding can never emit p > 1.0 or p < 0.0
                let prob_sum: f64 = ancestral_probs.values().sum();
                if prob_sum.is_finite() && prob_sum > 0.0 {
                    for v in ancestral_probs.values_mut() {
                        *v = (*v / prob_sum).clamp(0.0, 1.0);
                    }
                } else {
                    let u = 1.0 / ancestral_probs.len().max(1) as f64;
                    for v in ancestral_probs.values_mut() {
                        *v = u;
                    }
                }

                let mut ancestral_allele = site.allele_labels[0].clone();
                let mut best_prob = -1.0f64;
                for (label, &p) in &ancestral_probs {
                    if p > best_prob {
                        best_prob = p;
                        ancestral_allele = label.clone();
                    }
                }
                let ancestral_prob_json =
                    serde_json::to_string(&ancestral_probs).unwrap_or_else(|_| "{}".to_string());

                MarkerPolarizationResult {
                    marker_id: site.marker_id.clone(),
                    ancestral_allele,
                    ancestral_probs,
                    ancestral_prob_json,
                    polarization_source,
                    best_posterior_prob: best_prob,
                }
            },
        )
        .collect()
}

/// End-to-end 3-stage pipeline: Stage 1 (ML branch lengths + kappa) -> Stage 2 (EM SFS) -> Stage 3 (Parallel Bayes).
pub fn run_polarization_pipeline(
    tree: &OutgroupTree,
    model: &SubstModel,
    sites: &[PolarizeSiteInput],
    cfg: &InferenceConfig,
) -> Result<(FittedPhyloParams, UnfoldedSfs, Vec<MarkerPolarizationResult>)> {
    let phylo = fit_branch_lengths_ml(tree, model, sites, cfg)?;
    let sfs = estimate_sfs_em(tree, model, &phylo, sites, cfg)?;
    let results = polarize_sites_parallel(tree, model, &phylo, &sfs, sites);
    Ok((phylo, sfs, results))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::subst::DnaBase;
    use arrg_core::ids::StableUid;
    use rand::prelude::*;
    use rand_chacha::ChaCha8Rng;

    fn sample_categorical(probs: &[f64], rng: &mut ChaCha8Rng) -> usize {
        let u: f64 = rng.random();
        let mut acc = 0.0;
        for (i, &p) in probs.iter().enumerate() {
            acc += p;
            if u <= acc {
                return i;
            }
        }
        probs.len() - 1
    }

    fn simulate_hky85_dataset(
        tree: &OutgroupTree,
        pi: [f64; 4],
        true_branches: &[f64],
        true_kappa: f64,
        n_sites: usize,
        n_focal_chroms: usize,
        missing_rate: f64,
        het_rate: f64,
        seed: u64,
    ) -> (Vec<PolarizeSiteInput>, Vec<DnaBase>) {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let model = SubstModel::hky85(pi).unwrap();
        let mats: Vec<Vec<f64>> = true_branches
            .iter()
            .map(|&d| model.transition_matrix(d, true_kappa))
            .collect();

        // Standard neutral unfolded SFS weights ~ 1/k
        let mut sfs_weights: Vec<f64> = (1..n_focal_chroms).map(|k| 1.0 / k as f64).collect();
        let wsum: f64 = sfs_weights.iter().sum();
        for w in &mut sfs_weights {
            *w /= wsum;
        }

        // Precompute directed tree edges outward from root_node for forward simulation
        let mut sites = Vec::with_capacity(n_sites);
        let mut true_ancs = Vec::with_capacity(n_sites);

        for idx in 0..n_sites {
            let mut node_state = vec![0usize; tree.nodes.len()];
            node_state[tree.root_node] = sample_categorical(&pi, &mut rng);

            // Simulate top-down along post_order_edges in reverse
            for edge in tree.post_order_edges.iter().rev() {
                let p_state = node_state[edge.parent];
                let row = &mats[edge.branch_id][p_state * 4..(p_state + 1) * 4];
                node_state[edge.child] = sample_categorical(row, &mut rng);
            }

            let anc = node_state[tree.focal_node];
            let anc_base = match anc {
                0 => DnaBase::A,
                1 => DnaBase::C,
                2 => DnaBase::G,
                _ => DnaBase::T,
            };
            true_ancs.push(anc_base);

            // Sample derived allele count from unfolded SFS (skewed toward low frequency)
            let derived_k = sample_categorical(&sfs_weights, &mut rng) + 1;
            // Sample derived base from HKY85 instantaneous transition rates leaving `anc`
            let mut mut_probs = [0.0f64; 4];
            let p_tiny = model.transition_matrix(1e-3, true_kappa);
            for j in 0..4 {
                if j != anc {
                    mut_probs[j] = p_tiny[anc * 4 + j];
                }
            }
            let msum: f64 = mut_probs.iter().sum();
            for p in &mut mut_probs {
                *p /= msum;
            }
            let der = sample_categorical(&mut_probs, &mut rng);
            let der_base = match der {
                0 => DnaBase::A,
                1 => DnaBase::C,
                2 => DnaBase::G,
                _ => DnaBase::T,
            };

            let anc_count = n_focal_chroms - derived_k;
            let (maj_b, maj_c, min_b, min_c) = if anc_count >= derived_k {
                (anc_base, anc_count, der_base, derived_k)
            } else {
                (der_base, derived_k, anc_base, anc_count)
            };

            let mut masks = Vec::with_capacity(tree.num_outgroups());
            for &og_node in &tree.outgroup_nodes {
                let base_state = node_state[og_node];
                let r: f64 = rng.random();
                if r < missing_rate {
                    masks.push(0x0F); // missing N
                } else if r < missing_rate + het_rate {
                    // heterozygous outgroup: true state OR a random other base
                    let other = (base_state + 1 + rng.random_range(0..3)) % 4;
                    masks.push((1u8 << base_state) | (1u8 << other));
                } else {
                    masks.push(1u8 << base_state);
                }
            }

            sites.push(PolarizeSiteInput::biallelic_dna(
                format!("m{}", idx),
                maj_b,
                maj_c,
                min_b,
                min_c,
                masks,
            ));
        }

        (sites, true_ancs)
    }

    #[test]
    fn test_gc_biased_hky85_recovery_and_accuracy_1_2_3_outgroups() {
        // GC-biased plant genome: AT-rich (pi = [0.34, 0.16, 0.16, 0.34], GC = 0.32), kappa = 3.5
        let pi = [0.34, 0.16, 0.16, 0.34];
        let model = SubstModel::hky85(pi).unwrap();
        let true_kappa = 3.5;

        let configs: Vec<(usize, Vec<f64>)> = vec![
            (1, vec![0.05]),
            (2, vec![0.04, 0.06, 0.14]),
            (3, vec![0.03, 0.05, 0.06, 0.12, 0.22]),
        ];

        for (m, true_branches) in configs {
            let tree = OutgroupTree::ladderized_count(m).unwrap();
            let miss_rate = if m == 1 { 0.03 } else { 0.08 };
            let (sites, true_ancs) = simulate_hky85_dataset(
                &tree,
                pi,
                &true_branches,
                true_kappa,
                4_000,
                20,
                miss_rate, // missing outgroup sites
                0.06,      // 6% heterozygous outgroup sites
                42 + m as u64,
            );

            let cfg = InferenceConfig::default();
            let (phylo, sfs, results) =
                run_polarization_pipeline(&tree, &model, &sites, &cfg).unwrap();

            // Verify branch length & kappa recovery
            let true_sum: f64 = true_branches.iter().sum();
            let est_sum: f64 = phylo.branch_lengths.iter().sum();
            assert!(
                (est_sum - true_sum).abs() < 0.08,
                "M={}: total branch length est={} vs true={}",
                m,
                est_sum,
                true_sum
            );
            assert!(
                (phylo.kappa - true_kappa).abs() < 1.2,
                "M={}: kappa est={} vs true={}",
                m,
                phylo.kappa,
                true_kappa
            );

            // Verify EM SFS convergence: low-frequency bins Phi[n, 1] > high-frequency bins Phi[n, n-1]
            let phi = &sfs.phi_by_n[&20];
            assert!(
                phi[1] > phi[19] * 2.0,
                "M={}: expected unfolded SFS skew Phi[1]={} > 2*Phi[19]={}",
                m,
                phi[1],
                phi[19]
            );
            assert!(sfs.iterations < cfg.max_em_iters);

            // Verify > 95% ancestral polarization accuracy (even with missing & het outgroups!)
            let correct = results
                .iter()
                .zip(&true_ancs)
                .filter(|(res, &t)| res.ancestral_allele == t.to_char().to_string())
                .count();
            let acc = correct as f64 / results.len() as f64;
            assert!(
                acc > 0.95,
                "M={}: expected >95% polarization accuracy, got {:.2}%",
                m,
                acc * 100.0
            );

            // Verify PolarizationSource assignment: partial missing when some outgroups missing
            assert!(results
                .iter()
                .any(|r| r.polarization_source == PolarizationSource::OutgroupMultiCtmcEbSfs));
            if m >= 2 {
                assert!(results
                    .iter()
                    .any(|r| r.polarization_source == PolarizationSource::OutgroupPartialMissing));
            }
        }
    }

    #[test]
    fn test_gl_integration_with_discovery_cohort_mask() {
        let mask = DiscoveryCohortMask::from_ids([
            (IndividualId::new("ind1"), 2),
            (IndividualId::new("ind2"), 2),
        ]);
        let mid = MarkerId::new("m1");
        let suid = StableUid::new("seg1");

        // ind1 is confidently 0/1 (dosage 1); ind2 is uncertain between 0/1 and 1/1;
        // ind3 (outgroup / non-cohort) is excluded by mask!
        let gls = vec![
            GenotypeGlRecord {
                stable_uid: suid.clone(),
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind1"),
                dosage: 0,
                log_likelihood: -20.0,
            },
            GenotypeGlRecord {
                stable_uid: suid.clone(),
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind1"),
                dosage: 1,
                log_likelihood: 0.0,
            },
            GenotypeGlRecord {
                stable_uid: suid.clone(),
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind1"),
                dosage: 2,
                log_likelihood: -20.0,
            },
            GenotypeGlRecord {
                stable_uid: suid.clone(),
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind2"),
                dosage: 0,
                log_likelihood: -15.0,
            },
            GenotypeGlRecord {
                stable_uid: suid.clone(),
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind2"),
                dosage: 1,
                log_likelihood: 0.0,
            },
            GenotypeGlRecord {
                stable_uid: suid.clone(),
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind2"),
                dosage: 2,
                log_likelihood: 0.0,
            },
            GenotypeGlRecord {
                stable_uid: suid,
                marker_id: mid.clone(),
                individual_id: IndividualId::new("ind3_excluded"),
                dosage: 2,
                log_likelihood: 0.0,
            },
        ];

        let summary = integrate_gl_allele_counts(&mid, &gls, &mask).unwrap();
        assert_eq!(summary.total_chromosomes, 4);
        // ind1 E[g]=1.0, ind2 E[g]=1.5 -> total expected alt = 2.5
        assert!((summary.expected_alt_count - 2.5).abs() < 1e-4);
        // Convolution distribution should put ~0.5 at k=2 and ~0.5 at k=3
        assert!((summary.count_distribution[2] - 0.5).abs() < 1e-4);
        assert!((summary.count_distribution[3] - 0.5).abs() < 1e-4);
    }

    #[test]
    fn test_four_outgroups_and_marker_record_update() {
        let tree = OutgroupTree::from_newick(
            "((((F:0.03,O1:0.04):0.05,O2:0.10):0.06,O3:0.15):0.04,O4:0.20);",
            "F",
            Some(&["O1".into(), "O2".into(), "O3".into(), "O4".into()]),
        )
        .unwrap();
        assert_eq!(tree.num_outgroups(), 4);
        assert_eq!(tree.num_branches(), 7); // 2*4 - 1

        let pi = [0.33, 0.17, 0.17, 0.33];
        let model = SubstModel::hky85(pi).unwrap();
        let (sites, true_ancs) = simulate_hky85_dataset(
            &tree,
            pi,
            &tree.default_branch_lengths(),
            3.0,
            2_500,
            16,
            0.05,
            0.05,
            999,
        );

        let (phylo, sfs, results) =
            run_polarization_pipeline(&tree, &model, &sites, &InferenceConfig::default()).unwrap();
        assert_eq!(phylo.branch_lengths.len(), 7);
        assert!(sfs.phi_by_n.contains_key(&16));

        let acc = results
            .iter()
            .zip(&true_ancs)
            .filter(|(r, &a)| r.ancestral_allele == a.to_char().to_string())
            .count() as f64
            / results.len() as f64;
        assert!(acc > 0.96, "M=4 accuracy was {:.2}%", acc * 100.0);

        let mut rec = MarkerRecord {
            marker_id: results[0].marker_id.clone(),
            stable_uid: StableUid::new("seg_test"),
            tskit_pos: 100.0,
            ref_chrom: "chr1".into(),
            ref_pos: 100,
            ancestral_allele: None,
            ancestral_prob_json: None,
            polarization_source: PolarizationSource::InferredNoOutgroup,
            damage_confounded: false,
            is_structural_junction: false,
        };
        results[0].apply_to_marker(&mut rec);
        assert!(rec.ancestral_allele.is_some());
        let probs: BTreeMap<String, f64> =
            serde_json::from_str(rec.ancestral_prob_json.as_ref().unwrap()).unwrap();
        let sum_p: f64 = probs.values().sum();
        assert!((sum_p - 1.0).abs() < 1e-9);
    }

    #[test]
    fn test_ancestral_prob_simplex_strictly_clamped_under_extreme_scores() {
        // Test case where log_post[j] - lse can round slightly above 0.0 -> exp() = 1.0000000000000002
        let tree = OutgroupTree::from_newick(
            "(F:0.01,O1:0.01);",
            "F",
            Some(&["O1".into()]),
        )
        .unwrap();
        let model = SubstModel::hky85([0.25, 0.25, 0.25, 0.25]).unwrap();
        let phylo = FittedPhyloParams {
            branch_lengths: vec![0.001; tree.num_branches()],
            kappa: 2.0,
            log_likelihood: -1.0,
            iterations: 1,
        };
        let sfs = UnfoldedSfs {
            phi_by_n: BTreeMap::new(),
            iterations: 1,
            final_log_likelihood: -1.0,
        };
        let mut sites = Vec::new();
        for i in 0..50 {
            sites.push(PolarizeSiteInput {
                marker_id: MarkerId::new(format!("m_{i}")),
                allele_labels: vec!["A".into(), "T".into()],
                allele_states: vec![0, 3],
                focal_allele_counts: vec![10.0 - (i % 2) as f64, (i % 2) as f64],
                soft_sfs_bins: None,
                outgroup_masks: vec![1u64 << 0], // strongly supports allele A
                outgroup_tip_vectors: None,
                site_weight: 1.0,
            });
        }
        let results = polarize_sites_parallel(&tree, &model, &phylo, &sfs, &sites);
        for res in results {
            let parsed: BTreeMap<String, f64> =
                serde_json::from_str(&res.ancestral_prob_json).unwrap();
            let sum: f64 = parsed.values().sum();
            assert!((sum - 1.0).abs() < 1e-12, "sum={sum}");
            for (k, &p) in &parsed {
                assert!(
                    (0.0..=1.0).contains(&p),
                    "marker {} allele {k} out of [0, 1]: {p}",
                    res.marker_id
                );
            }
            assert!((0.0..=1.0).contains(&res.best_posterior_prob));
        }
    }
}
