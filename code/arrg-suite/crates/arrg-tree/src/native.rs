use anyhow::{ensure, Result};
use arrg_core::{
    seeded_rng, BlockTreeInput, BlockTreeOutput, ClassBranchExposure, HomologyInterval,
    SegmentStateRecord, StableUid, TreeEdgeOut, TreeEngine,
};
use arrg_ls::{lumpable_forward_backward_haploid, IntervalSpec};
use rand::Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// Configuration for [`NativeArrgTreeEngine`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NativeArrgTreeConfig {
    /// Per-bp per-generation mutation rate `mu`.
    pub mutation_rate_per_bp: f64,
    /// Effective diploid population size `N_e` (coalescent time unit scaling `2 * N_e`).
    pub ne_diploid: f64,
    /// Fallback per-bp recombination rate if `recombination_increments` are zero/absent.
    pub default_recomb_rate_per_bp: f64,
    /// Soft Li-Stephens copying error / mutation probability per site.
    pub copy_error_prob: f64,
    /// Default cross-arrangement recombination multiplier `kappa_het` when `omega_class_rates` is empty.
    pub kappa_het: f64,
    /// Weight on copying-affinity penalty `-ln(gamma)` in pairwise painting distance.
    pub copy_affinity_weight: f64,
    /// Prior Gamma shape `alpha_0` for variational branch-length updates.
    pub gamma_shape_alpha0: f64,
    /// Prior Gamma rate `beta_0` for variational branch-length updates.
    pub gamma_rate_beta0: f64,
    /// Number of coordinate-ascent sweeps for variational-Gamma node time inference.
    pub variational_sweeps: usize,
    /// Number of SINGER-style MCMC rethreading iterations when `input.mcmc_samples == 0` is overridden,
    /// or burn-in fraction of `input.mcmc_samples`.
    pub burnin_fraction: f64,
    /// Minimum strictly positive branch length in generations (`t_parent > t_child`).
    pub min_branch_gen: f64,
    /// Numerical tolerance for `arrg_ls` transition kernel series.
    pub ls_eps: f64,
    /// Entropy threshold (in nats, normalized by `ln(A)`) below which a block is treated as polarized.
    pub polarized_entropy_ratio: f64,
    /// Strength of spatial root-clade constraint propagation into adjacent unpolarized blocks.
    pub spatial_root_clade_weight: f64,
}

impl Default for NativeArrgTreeConfig {
    fn default() -> Self {
        Self {
            mutation_rate_per_bp: 1.25e-8,
            ne_diploid: 10_000.0,
            default_recomb_rate_per_bp: 1.0e-8,
            copy_error_prob: 0.005,
            kappa_het: 0.1,
            copy_affinity_weight: 0.02,
            gamma_shape_alpha0: 1.5,
            gamma_rate_beta0: 1e-4,
            variational_sweeps: 16,
            burnin_fraction: 0.25,
            min_branch_gen: 1e-4,
            ls_eps: 1e-15,
            polarized_entropy_ratio: 0.85,
            spatial_root_clade_weight: 0.8,
        }
    }
}

/// Defines a dirty breakpoint cluster window `[center - 3 * l_out, center + 3 * l_out]`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct DirtyClusterWindow {
    pub center: f64,
    pub l_out: f64,
}

impl DirtyClusterWindow {
    pub fn bounds(&self) -> (f64, f64) {
        let half = 3.0 * self.l_out.max(0.0);
        (self.center - half, self.center + half)
    }

    pub fn contains(&self, pos: f64) -> bool {
        let (lo, hi) = self.bounds();
        pos >= lo && pos <= hi
    }
}

/// Partition of cohort haplotypes into active carriers (`Z = 1`) and isolated absent tips (`Z = 0`)
/// for a specific colinear block.
#[derive(Debug, Clone)]
pub struct CarrierPartition {
    pub active_indices: Vec<usize>,
    pub isolated_z0_indices: Vec<usize>,
    pub active_haplotypes: Vec<String>,
    pub isolated_haplotypes: Vec<String>,
}

/// Filters active carriers `{h : Z = 1}` vs isolated tips `{h : Z = 0}` for a colinear block `block_uid`.
///
/// Any haplotype missing from `segment_states` defaults to `Z = 1` (active) unless explicitly marked `z_present == 0`.
pub fn filter_active_carriers(
    all_haplotypes: &[String],
    segment_states: &[SegmentStateRecord],
    block_uid: &StableUid,
) -> CarrierPartition {
    let mut z_map: HashMap<&str, u8> = HashMap::new();
    for st in segment_states {
        if &st.stable_uid == block_uid {
            let entry = z_map.entry(st.haplotype_id.as_str()).or_insert(0);
            if st.z_present > 0 {
                *entry = 1;
            }
        }
    }

    let mut active_indices = Vec::new();
    let mut isolated_z0_indices = Vec::new();
    let mut active_haplotypes = Vec::new();
    let mut isolated_haplotypes = Vec::new();

    for (idx, hap) in all_haplotypes.iter().enumerate() {
        let z = z_map.get(hap.as_str()).copied().unwrap_or(1);
        if z > 0 {
            active_indices.push(idx);
            active_haplotypes.push(hap.clone());
        } else {
            isolated_z0_indices.push(idx);
            isolated_haplotypes.push(hap.clone());
        }
    }

    CarrierPartition {
        active_indices,
        isolated_z0_indices,
        active_haplotypes,
        isolated_haplotypes,
    }
}

/// Builds a filtered `BlockTreeInput` containing only active `{h : Z = 1}` haplotypes for `block_uid`.
pub fn build_active_block_input(
    block_uid: StableUid,
    interval: HomologyInterval,
    all_haplotypes: &[String],
    all_sample_ages_gen: &[f64],
    all_karyotype_classes: &[usize],
    all_haplotype_allele_probs: &[Vec<Vec<f64>>],
    segment_states: &[SegmentStateRecord],
    marker_positions: Vec<f64>,
    ancestral_probs: Vec<Vec<f64>>,
    recombination_increments: Vec<f64>,
    omega_class_rates: Vec<Vec<Vec<f64>>>,
    mcmc_samples: usize,
    seed: u64,
) -> Result<(BlockTreeInput, CarrierPartition)> {
    ensure!(
        all_haplotypes.len() == all_sample_ages_gen.len(),
        "haplotypes length {} != sample_ages_gen length {}",
        all_haplotypes.len(),
        all_sample_ages_gen.len()
    );
    let part = filter_active_carriers(all_haplotypes, segment_states, &block_uid);

    let active_ages = part
        .active_indices
        .iter()
        .map(|&i| all_sample_ages_gen[i])
        .collect();
    let active_classes = if all_karyotype_classes.is_empty() {
        vec![0; part.active_indices.len()]
    } else {
        ensure!(
            all_karyotype_classes.len() == all_haplotypes.len(),
            "karyotype_classes length {} != haplotypes length {}",
            all_karyotype_classes.len(),
            all_haplotypes.len()
        );
        part.active_indices
            .iter()
            .map(|&i| all_karyotype_classes[i])
            .collect()
    };
    let active_probs = if all_haplotype_allele_probs.is_empty() {
        Vec::new()
    } else {
        ensure!(
            all_haplotype_allele_probs.len() == all_haplotypes.len(),
            "haplotype_allele_probs length {} != haplotypes length {}",
            all_haplotype_allele_probs.len(),
            all_haplotypes.len()
        );
        part.active_indices
            .iter()
            .map(|&i| all_haplotype_allele_probs[i].clone())
            .collect()
    };

    let input = BlockTreeInput {
        block_uid,
        interval,
        active_haplotypes: part.active_haplotypes.clone(),
        sample_ages_gen: active_ages,
        karyotype_classes: active_classes,
        marker_positions,
        ancestral_probs,
        haplotype_allele_probs: active_probs,
        recombination_increments,
        omega_class_rates,
        mcmc_samples,
        seed,
    };
    Ok((input, part))
}

/// Native structure-aware local tree engine (Extension 6).
#[derive(Debug, Clone)]
pub struct NativeArrgTreeEngine {
    pub config: NativeArrgTreeConfig,
}

impl Default for NativeArrgTreeEngine {
    fn default() -> Self {
        Self {
            config: NativeArrgTreeConfig::default(),
        }
    }
}

impl NativeArrgTreeEngine {
    pub fn new(config: NativeArrgTreeConfig) -> Self {
        Self { config }
    }

    /// Infers local trees across ordered blocks, propagating root-clade constraints
    /// from strongly polarized blocks into adjacent unpolarized blocks.
    pub fn infer_blocks_with_spatial_propagation(
        &self,
        blocks: &[BlockTreeInput],
    ) -> Result<Vec<BlockTreeOutput>> {
        if blocks.is_empty() {
            return Ok(Vec::new());
        }
        let mut order: Vec<usize> = (0..blocks.len()).collect();
        order.sort_by(|&a, &b| blocks[a].interval.left.total_cmp(&blocks[b].interval.left));

        let mut initial_trees: Vec<Option<BlockTreeOutput>> = vec![None; blocks.len()];
        let mut is_polarized: Vec<bool> = vec![false; blocks.len()];
        let mut basal_clade_haps: Vec<Option<HashSet<String>>> = vec![None; blocks.len()];

        // Pass 1: infer polarized blocks in parallel.
        for &idx in &order {
            let blk = &blocks[idx];
            if self.block_is_polarized(blk) {
                is_polarized[idx] = true;
                let tree = self.infer_block_tree(blk)?;
                basal_clade_haps[idx] = extract_smaller_root_clade(blk, &tree);
                initial_trees[idx] = Some(tree);
            }
        }

        // Pass 2: propagate nearest polarized block's root-clade constraint into unpolarized neighbors.
        let mut results: Vec<Option<BlockTreeOutput>> = initial_trees;
        for pos_in_order in 0..order.len() {
            let idx = order[pos_in_order];
            if is_polarized[idx] {
                continue;
            }
            // Find nearest polarized neighbor in genomic coordinate distance.
            let mid = blocks[idx].interval.midpoint();
            let mut best_neighbor: Option<(f64, usize)> = None;
            for &other_idx in &order {
                if is_polarized[other_idx] && basal_clade_haps[other_idx].is_some() {
                    let dist = (blocks[other_idx].interval.midpoint() - mid).abs();
                    if best_neighbor.map_or(true, |(d, _)| dist < d) {
                        best_neighbor = Some((dist, other_idx));
                    }
                }
            }
            if let Some((_, src_idx)) = best_neighbor {
                let mut adjusted = blocks[idx].clone();
                if let Some(ref clade) = basal_clade_haps[src_idx] {
                    self.apply_root_clade_prior(&mut adjusted, clade);
                }
                let out = self.infer_block_tree_internal(&adjusted, None, basal_clade_haps[src_idx].as_ref())?;
                results[idx] = Some(out);
            } else {
                results[idx] = Some(self.infer_block_tree(&blocks[idx])?);
            }
        }

        Ok(results.into_iter().map(|o| o.expect("all blocks inferred")).collect())
    }

    /// Infers a local tree and runs localized SINGER-style MCMC rethreading specifically
    /// inside dirty breakpoint clusters (`center +- 3 * l_out`).
    pub fn infer_block_tree_with_dirty_clusters(
        &self,
        input: &BlockTreeInput,
        dirty_clusters: &[DirtyClusterWindow],
    ) -> Result<BlockTreeOutput> {
        self.infer_block_tree_internal(input, Some(dirty_clusters), None)
    }

    fn block_is_polarized(&self, input: &BlockTreeInput) -> bool {
        if input.ancestral_probs.is_empty() {
            return false;
        }
        let mut total_ratio = 0.0;
        let mut count = 0usize;
        for ap in &input.ancestral_probs {
            if ap.len() < 2 {
                continue;
            }
            let sum: f64 = ap.iter().map(|&v| v.max(0.0)).sum();
            if sum <= 0.0 {
                continue;
            }
            let max_ent = (ap.len() as f64).ln();
            let mut ent = 0.0;
            for &v in ap {
                let p = (v.max(0.0)) / sum;
                if p > 1e-12 {
                    ent -= p * p.ln();
                }
            }
            total_ratio += ent / max_ent;
            count += 1;
        }
        if count == 0 {
            return false;
        }
        (total_ratio / count as f64) < self.config.polarized_entropy_ratio
    }

    /// Uses the basal clade from an adjacent polarized block to induce soft `ancestral_probs`
    /// in an unpolarized block.
    fn apply_root_clade_prior(&self, target: &mut BlockTreeInput, basal_clade: &HashSet<String>) {
        let l = target.marker_positions.len();
        if l == 0 || target.haplotype_allele_probs.is_empty() {
            return;
        }
        let basal_indices: Vec<usize> = target
            .active_haplotypes
            .iter()
            .enumerate()
            .filter_map(|(i, h)| if basal_clade.contains(h) { Some(i) } else { None })
            .collect();
        if basal_indices.is_empty() {
            return;
        }

        if target.ancestral_probs.len() != l {
            target.ancestral_probs = Vec::with_capacity(l);
            for m in 0..l {
                let n_alleles = target.haplotype_allele_probs[0]
                    .get(m)
                    .map(|v| v.len())
                    .unwrap_or(2)
                    .max(2);
                target
                    .ancestral_probs
                    .push(vec![1.0 / n_alleles as f64; n_alleles]);
            }
        }

        let w = self.config.spatial_root_clade_weight.clamp(0.0, 1.0);
        for m in 0..l {
            let a_len = target.ancestral_probs[m].len();
            if a_len == 0 {
                continue;
            }
            let mut clade_allele = vec![0.0; a_len];
            for &h_idx in &basal_indices {
                if let Some(site_probs) = target
                    .haplotype_allele_probs
                    .get(h_idx)
                    .and_then(|v| v.get(m))
                {
                    let norm = normalize_allele_probs(site_probs);
                    for (a, &p) in norm.iter().enumerate().take(a_len) {
                        clade_allele[a] += p;
                    }
                }
            }
            let c_sum: f64 = clade_allele.iter().sum();
            if c_sum > 0.0 {
                for a in 0..a_len {
                    let prior_a = clade_allele[a] / c_sum;
                    let old_a = target.ancestral_probs[m][a];
                    target.ancestral_probs[m][a] = (1.0 - w) * old_a + w * prior_a;
                }
                let s: f64 = target.ancestral_probs[m].iter().sum();
                if s > 0.0 {
                    for x in &mut target.ancestral_probs[m] {
                        *x /= s;
                    }
                }
            }
        }
    }

    fn infer_block_tree_internal(
        &self,
        input: &BlockTreeInput,
        dirty_clusters: Option<&[DirtyClusterWindow]>,
        root_clade_hint: Option<&HashSet<String>>,
    ) -> Result<BlockTreeOutput> {
        validate_block_input(input)?;
        let n = input.active_haplotypes.len();
        if n == 0 {
            return Ok(BlockTreeOutput {
                block_uid: input.block_uid.clone(),
                node_times: Vec::new(),
                node_is_sample: Vec::new(),
                edges: Vec::new(),
                class_exposures: Vec::new(),
            });
        }
        if n == 1 {
            return Ok(BlockTreeOutput {
                block_uid: input.block_uid.clone(),
                node_times: vec![input.sample_ages_gen[0]],
                node_is_sample: vec![true],
                edges: Vec::new(),
                class_exposures: Vec::new(),
            });
        }

        let norm_probs = normalize_all_haplotype_probs(input);
        let classes: Vec<usize> = if input.karyotype_classes.is_empty() {
            vec![0; n]
        } else {
            input.karyotype_classes.clone()
        };

        // 1. Asymmetric Li-Stephens painting via arrg_ls::lumpable_forward_backward_haploid
        let asym_dist = self.compute_asymmetric_coalescent_distances(input, &norm_probs, &classes)?;

        // 2. Heterochronous-aware agglomerative clustering
        let mut tree = build_heterochronous_tree(
            &asym_dist,
            &input.sample_ages_gen,
            &input.active_haplotypes,
            root_clade_hint,
            self.config.min_branch_gen,
        );

        // 3. Variational-Gamma mutational + coalescent prior updates weighted by ancestral_probs
        self.variational_gamma_time_updates(input, &norm_probs, &mut tree);

        // 4. Localized SINGER-style branch-and-time MCMC rethreading inside dirty clusters (+- 3 l_out)
        let l_intervals = input.marker_positions.len().saturating_sub(1).max(1);
        let dirty_interval_mask = select_dirty_intervals(input, dirty_clusters, l_intervals);

        let (node_times, node_is_sample, final_edges, exposures) = if input.mcmc_samples > 0 {
            self.run_singer_mcmc_rethreading(
                input,
                &norm_probs,
                &classes,
                &mut tree,
                &dirty_interval_mask,
            )?
        } else {
            let edges = tree.to_edges(input.interval.left, input.interval.right);
            let exposures = compute_deterministic_class_exposures(
                &tree,
                &classes,
                &input.recombination_increments,
                l_intervals,
                self.config.default_recomb_rate_per_bp,
                input.interval.len(),
            );
            (tree.node_times, tree.node_is_sample, edges, exposures)
        };

        Ok(BlockTreeOutput {
            block_uid: input.block_uid.clone(),
            node_times,
            node_is_sample,
            edges: final_edges,
            class_exposures: exposures,
        })
    }

    /// Runs asymmetric leave-one-out Li-Stephens painting using
    /// `arrg_ls::lumpable_forward_backward_haploid` across active haplotypes.
    fn compute_asymmetric_coalescent_distances(
        &self,
        input: &BlockTreeInput,
        norm_probs: &[Vec<Vec<f64>>],
        classes: &[usize],
    ) -> Result<Vec<Vec<f64>>> {
        let n = input.active_haplotypes.len();
        let l = input.marker_positions.len();

        if l == 0 || norm_probs.is_empty() {
            let mut dist = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in 0..n {
                    if i != j {
                        dist[i][j] = 1.0 + 0.01 * (input.sample_ages_gen[i] - input.sample_ages_gen[j]).abs();
                    }
                }
            }
            return Ok(dist);
        }

        let site_weights = compute_site_weights(&input.marker_positions, input.interval);
        let total_weight: f64 = site_weights.iter().sum::<f64>().max(1e-12);
        let err = self.config.copy_error_prob.clamp(1e-6, 0.49);

        let paint_one = |target: usize| -> Result<Vec<f64>> {
            let panel_indices: Vec<usize> = (0..n).filter(|&j| j != target).collect();
            let np = panel_indices.len();
            let pi = vec![1.0 / np as f64; np];

            // Build soft emissions e_{t, j} for donor j in panel
            let mut emissions = Vec::with_capacity(l);
            let mut match_matrix = vec![0.0; l * np];

            for t in 0..l {
                let p_i = &norm_probs[target][t];
                let a_len = p_i.len().max(2);
                let mismatch_scale = err / (a_len as f64 - 1.0).max(1.0);
                let mut e_t = Vec::with_capacity(np);
                for (pj, &donor) in panel_indices.iter().enumerate() {
                    let p_j = &norm_probs[donor][t];
                    let p_match: f64 = p_i
                        .iter()
                        .zip(p_j.iter())
                        .map(|(&a, &b)| a * b)
                        .sum::<f64>()
                        .clamp(0.0, 1.0);
                    match_matrix[t * np + pj] = p_match;
                    let emit = (1.0 - err) * p_match + mismatch_scale * (1.0 - p_match);
                    e_t.push(emit.max(1e-12));
                }
                emissions.push(e_t);
            }

            let gamma_post = if l == 1 {
                let mut g = vec![0.0; np];
                let mut z = 0.0;
                for pj in 0..np {
                    g[pj] = pi[pj] * emissions[0][pj];
                    z += g[pj];
                }
                let inv_z = if z > 0.0 { 1.0 / z } else { 1.0 };
                for v in &mut g {
                    *v *= inv_z;
                }
                g
            } else {
                let intervals = build_panel_intervals(
                    input,
                    classes,
                    &panel_indices,
                    l,
                    self.config.default_recomb_rate_per_bp,
                    self.config.kappa_het,
                );
                let out = lumpable_forward_backward_haploid(
                    &emissions,
                    &pi,
                    &intervals,
                    self.config.ls_eps,
                )?;
                out.gamma_post
            };

            let mut row = vec![0.0; n];
            for (pj, &donor) in panel_indices.iter().enumerate() {
                let mut num = 0.0;
                let mut den = 0.0;
                for t in 0..l {
                    let g = gamma_post[t * np + pj];
                    let w = site_weights[t];
                    let p_match = match_matrix[t * np + pj];
                    num += w * g * (1.0 - p_match);
                    den += w * g;
                }
                let avg_gamma = (den / total_weight).clamp(1e-12, 1.0);
                let mismatch_density = num / (den + 1e-12);
                let age_bias = if input.sample_ages_gen[donor] > input.sample_ages_gen[target] {
                    // Older donor is a valid ancestral template; slight preference over reverse direction
                    0.0
                } else {
                    1e-4 * (input.sample_ages_gen[target] - input.sample_ages_gen[donor])
                };
                row[donor] = mismatch_density
                    + self.config.copy_affinity_weight * (-avg_gamma.ln())
                    + age_bias;
            }
            Ok(row)
        };

        let rows: Vec<Vec<f64>> = (0..n)
            .into_par_iter()
            .map(paint_one)
            .collect::<Result<Vec<_>>>()?;
        Ok(rows)
    }

    /// Coordinate-ascent variational-Gamma updates on internal node coalescence times
    /// weighted by `ancestral_probs`.
    fn variational_gamma_time_updates(
        &self,
        input: &BlockTreeInput,
        norm_probs: &[Vec<Vec<f64>>],
        tree: &mut LocalTree,
    ) {
        let n_nodes = tree.node_times.len();
        if n_nodes <= 1 {
            return;
        }

        // Compute soft expected derived mutation counts per tree edge using Felsenstein-style upward
        // allele posteriors weighted by `ancestral_probs`.
        let edge_muts = compute_soft_branch_mutations(input, norm_probs, tree);
        let l_eff = input.interval.len().max(1.0);
        let mut_exposure = (self.config.mutation_rate_per_bp * l_eff).max(1e-9);
        let eps_t = self.config.min_branch_gen;

        let post_order = tree.post_order_internal();
        let pre_order = tree.pre_order_internal();

        for _sweep in 0..self.config.variational_sweeps {
            // Bottom-up & top-down variational Gamma expectation updates
            for &v in &post_order {
                let children = &tree.children[v];
                if children.is_empty() {
                    continue;
                }
                let t_min = children
                    .iter()
                    .map(|&c| tree.node_times[c])
                    .fold(0.0_f64, f64::max)
                    + eps_t;

                let mut m_sum = 0.0;
                for &c in children {
                    m_sum += edge_muts[c];
                }
                let k_lineages = count_active_lineages_at(tree, t_min).max(2) as f64;
                let coal_rate = k_lineages * (k_lineages - 1.0) / (4.0 * self.config.ne_diploid.max(1.0));

                let alpha = self.config.gamma_shape_alpha0 + m_sum;
                let beta = self.config.gamma_rate_beta0 + (children.len() as f64) * mut_exposure + coal_rate;
                let mut t_new = t_min + (alpha / beta.max(1e-12));

                if let Some(p) = tree.parent[v] {
                    // Incorporate upward edge mutation pull while respecting parent bound
                    let m_up = edge_muts[v];
                    let t_from_parent = tree.node_times[p] - ((self.config.gamma_shape_alpha0 + m_up) / (self.config.gamma_rate_beta0 + mut_exposure));
                    if t_from_parent > t_min {
                        t_new = 0.5 * t_new + 0.5 * t_from_parent;
                    }
                    if t_new >= tree.node_times[p] {
                        // Allow parent to push up gently during bottom-up if needed, or clamp
                        t_new = (tree.node_times[p] - eps_t).max(t_min);
                    }
                }
                tree.node_times[v] = t_new.max(t_min);
            }

            // Ensure strict monotonicity top-down in case any child pushed above parent
            for &v in pre_order.iter().rev() {
                let children = &tree.children[v];
                let max_child = children
                    .iter()
                    .map(|&c| tree.node_times[c])
                    .fold(0.0_f64, f64::max);
                if tree.node_times[v] <= max_child {
                    tree.node_times[v] = max_child + eps_t;
                }
            }
        }
    }

    /// Localized SINGER-style branch-and-time MCMC rethreading sampler across dirty breakpoint clusters.
    fn run_singer_mcmc_rethreading(
        &self,
        input: &BlockTreeInput,
        norm_probs: &[Vec<Vec<f64>>],
        classes: &[usize],
        base_tree: &mut LocalTree,
        dirty_interval_mask: &[bool],
    ) -> Result<(Vec<f64>, Vec<bool>, Vec<TreeEdgeOut>, Vec<ClassBranchExposure>)> {
        let n = input.active_haplotypes.len();
        let l = input.marker_positions.len();
        let m_intervals = l.saturating_sub(1).max(1);
        let n_steps = input.mcmc_samples.max(1);
        let burnin = ((n_steps as f64) * self.config.burnin_fraction).floor() as usize;
        let burnin = burnin.min(n_steps.saturating_sub(1));

        let mut rng = seeded_rng(input.seed ^ 0x51A6_E277);
        let mut local_trees: Vec<LocalTree> = vec![base_tree.clone(); m_intervals];
        let mut class_set: BTreeSet<usize> = classes.iter().copied().collect();
        if class_set.is_empty() {
            class_set.insert(0);
        }
        let unique_classes: Vec<usize> = class_set.into_iter().collect();

        // Accumulators for posterior ClassBranchExposure
        let mut sum_branch_len: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); m_intervals];
        let mut sum_n_rec: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); m_intervals];
        let mut post_samples = 0usize;

        // Track edge-existence counts across post-burnin iterations to pick consensus topology
        let active_intervals: Vec<usize> = (0..m_intervals)
            .filter(|&m| dirty_interval_mask.get(m).copied().unwrap_or(true))
            .collect();
        let active_intervals = if active_intervals.is_empty() {
            (0..m_intervals).collect()
        } else {
            active_intervals
        };

        let interval_lengths = compute_interval_lengths(input, m_intervals);
        let l_eff = input.interval.len().max(1.0);
        let mut_rate_total = self.config.mutation_rate_per_bp * l_eff / m_intervals as f64;
        let coal_scale = 1.0 / (2.0 * self.config.ne_diploid.max(1.0));

        // Precompute per-haplotype-pair site mismatch profile for fast rethreading emission scoring
        let site_mismatch = compute_pairwise_site_mismatch(norm_probs, n, l);

        for step in 0..n_steps {
            // 1. Choose a focal haplotype `h` to rethread (branch + time) across active intervals
            let h = step % n;
            let h_age = input.sample_ages_gen[h];
            let h_class = classes[h];

            // For each active interval, detach `h` and score candidate attachment branches
            // using forward-filtering backward-sampling (FFBS) across the dirty window.
            let num_act = active_intervals.len();
            let mut candidates_per_m: Vec<Vec<(usize, f64, f64)>> = Vec::with_capacity(num_act); // (sister_node, join_time_min, join_time_max)
            let mut log_emit_per_m: Vec<Vec<f64>> = Vec::with_capacity(num_act);

            for &m in &active_intervals {
                let t = &local_trees[m];
                let cands = enumerate_rethread_branches(t, h, h_age, self.config.min_branch_gen);
                let mut le = Vec::with_capacity(cands.len());
                let marker_lo = m.min(l.saturating_sub(1));
                let marker_hi = (m + 1).min(l.saturating_sub(1));
                for &(target_node, t_lo, t_hi) in &cands {
                    let sib_leaves = t.descendant_leaves(target_node);
                    let mut mismatch_score = 0.0;
                    if l > 0 && !sib_leaves.is_empty() {
                        let mut sum_mm = 0.0;
                        let mut cnt = 0usize;
                        for &leaf in &sib_leaves {
                            if leaf == h {
                                continue;
                            }
                            sum_mm += site_mismatch[marker_lo * n * n + h * n + leaf];
                            if marker_hi != marker_lo {
                                sum_mm += site_mismatch[marker_hi * n * n + h * n + leaf];
                            }
                            cnt += if marker_hi != marker_lo { 2 } else { 1 };
                        }
                        if cnt > 0 {
                            mismatch_score = sum_mm / cnt as f64;
                        }
                    }
                    let branch_span = (t_hi - t_lo).max(self.config.min_branch_gen);
                    // Coalescent prior + mutational compatibility
                    let log_prior = (branch_span * coal_scale).min(10.0).ln_1p();
                    let log_lik = -5.0 * mismatch_score - 0.5 * (t_lo - h_age).max(0.0) * mut_rate_total;
                    le.push(log_prior + log_lik);
                }
                candidates_per_m.push(cands);
                log_emit_per_m.push(le);
            }

            // Forward pass across active intervals with structure-conditioned SPR switching penalty
            let mut forward_probs: Vec<Vec<f64>> = Vec::with_capacity(num_act);
            for idx in 0..num_act {
                let k_c = candidates_per_m[idx].len();
                let mut log_p = vec![f64::NEG_INFINITY; k_c];
                if idx == 0 {
                    for c in 0..k_c {
                        log_p[c] = log_emit_per_m[0][c];
                    }
                } else {
                    let prev_m = active_intervals[idx - 1];
                    let dm = interval_recomb_rate(
                        input,
                        prev_m,
                        interval_lengths[prev_m],
                        self.config.default_recomb_rate_per_bp,
                    );
                    let p_stay_base = (-dm).exp().clamp(1e-6, 1.0 - 1e-12);
                    let prev_lp = &forward_probs[idx - 1];
                    let prev_cands = &candidates_per_m[idx - 1];

                    for c in 0..k_c {
                        let target_node = candidates_per_m[idx][c].0;
                        let target_class = local_trees[active_intervals[idx]]
                            .dominant_class_of(target_node, classes);
                        let omega_mult = lookup_omega_rate(input, prev_m, h_class, target_class, self.config.kappa_het);
                        let p_switch = (1.0 - p_stay_base) * omega_mult;

                        let mut best_acc = f64::NEG_INFINITY;
                        for pc in 0..prev_cands.len() {
                            let trans = if prev_cands[pc].0 == target_node {
                                p_stay_base.ln()
                            } else {
                                (p_switch / prev_cands.len().max(1) as f64).max(1e-15).ln()
                            };
                            best_acc = arrg_core::logaddexp(best_acc, prev_lp[pc] + trans);
                        }
                        log_p[c] = best_acc + log_emit_per_m[idx][c];
                    }
                }
                let lse = arrg_core::logsumexp(&log_p);
                for v in &mut log_p {
                    *v -= lse;
                }
                forward_probs.push(log_p);
            }

            // Backward sample a branch trajectory & Metropolis-Hastings time proposal
            let mut chosen_cands = vec![0usize; num_act];
            if num_act > 0 {
                chosen_cands[num_act - 1] = sample_categorical_log(&forward_probs[num_act - 1], &mut rng);
                for idx in (0..num_act - 1).rev() {
                    let next_node = candidates_per_m[idx + 1][chosen_cands[idx + 1]].0;
                    let mut back_lp = forward_probs[idx].clone();
                    for (c, cand) in candidates_per_m[idx].iter().enumerate() {
                        if cand.0 == next_node {
                            back_lp[c] += 1.5; // SPR continuity bonus
                        }
                    }
                    chosen_cands[idx] = sample_categorical_log(&back_lp, &mut rng);
                }

                // Apply rethreading + MH branch-time sampling at each active interval
                for (idx, &m) in active_intervals.iter().enumerate() {
                    let (target_node, t_lo, t_hi) = candidates_per_m[idx][chosen_cands[idx]];
                    let t_cur = local_trees[m].parent_join_time_for(h).unwrap_or(0.5 * (t_lo + t_hi));
                    let span = (t_hi - t_lo).max(self.config.min_branch_gen);
                    let u_prop: f64 = rng.random();
                    let t_prop = if t_hi.is_finite() && t_hi < 1e9 {
                        t_lo + u_prop * span
                    } else {
                        t_lo + (-u_prop.max(1e-12).ln()) / coal_scale.max(1e-6)
                    };
                    let t_prop = t_prop.max(t_lo + self.config.min_branch_gen);

                    // Metropolis-Hastings acceptance ratio (coalescent + mutational rate penalty)
                    let log_acc = -coal_scale * (t_prop - t_cur);
                    let accept = log_acc >= 0.0 || rng.random::<f64>().ln() < log_acc;
                    let t_join = if accept {
                        t_prop
                    } else {
                        t_cur.clamp(t_lo + self.config.min_branch_gen, t_hi.max(t_lo + 2.0 * self.config.min_branch_gen))
                    };

                    local_trees[m].rethread_leaf(h, target_node, t_join, self.config.min_branch_gen);
                }
            }

            // 2. Internal node time jitter MH step on a randomly chosen active tree
            if !active_intervals.is_empty() {
                let m = active_intervals[rng.random_range(0..active_intervals.len())];
                jitter_internal_node_times(
                    &mut local_trees[m],
                    &mut rng,
                    coal_scale,
                    self.config.min_branch_gen,
                );
            }

            // 3. Accumulate posterior ClassBranchExposure after burn-in
            if step >= burnin {
                post_samples += 1;
                for m in 0..m_intervals {
                    let len_by_class =
                        compute_tree_class_branch_lengths(&local_trees[m], classes, &unique_classes);
                    for (&c, &bl) in &len_by_class {
                        *sum_branch_len[m].entry(c).or_insert(0.0) += bl;
                    }

                    let dm = interval_recomb_rate(
                        input,
                        m,
                        interval_lengths[m],
                        self.config.default_recomb_rate_per_bp,
                    );
                    let spr_diff = if m + 1 < m_intervals {
                        count_topology_edge_differences(&local_trees[m], &local_trees[m + 1]) as f64
                    } else {
                        0.0
                    };
                    let total_bl: f64 = len_by_class.values().sum::<f64>().max(1e-12);
                    for (&c, &bl) in &len_by_class {
                        let frac = bl / total_bl;
                        let rec_est = dm * bl * coal_scale.max(1e-6) + 0.5 * spr_diff * frac;
                        *sum_n_rec[m].entry(c).or_insert(0.0) += rec_est.max(0.0);
                    }
                }
            }
        }

        // Update base_tree with posterior mean internal node times from the primary/center tree
        let center_m = active_intervals[active_intervals.len() / 2];
        *base_tree = local_trees[center_m].clone();

        // Assemble unified local tree sequence (node_times, node_is_sample, edges) across intervals
        let (node_times, node_is_sample, edges) =
            assemble_local_tree_sequence(input, &local_trees, self.config.min_branch_gen);

        let inv_s = 1.0 / post_samples.max(1) as f64;
        let mut exposures = Vec::with_capacity(m_intervals * unique_classes.len());
        for m in 0..m_intervals {
            for &c in &unique_classes {
                exposures.push(ClassBranchExposure {
                    interval_idx: m,
                    class_id: c,
                    expected_n_rec: sum_n_rec[m].get(&c).copied().unwrap_or(0.0) * inv_s,
                    expected_branch_len: sum_branch_len[m].get(&c).copied().unwrap_or(0.0) * inv_s,
                });
            }
        }

        Ok((node_times, node_is_sample, edges, exposures))
    }
}

impl TreeEngine for NativeArrgTreeEngine {
    fn engine_name(&self) -> &'static str {
        "native_arrg_tree_engine"
    }

    fn infer_block_tree(&self, input: &BlockTreeInput) -> Result<BlockTreeOutput> {
        self.infer_block_tree_internal(input, None, None)
    }
}

/// Internal rooted heterochronous tree representation.
#[derive(Debug, Clone)]
struct LocalTree {
    node_times: Vec<f64>,
    node_is_sample: Vec<bool>,
    parent: Vec<Option<usize>>,
    children: Vec<Vec<usize>>,
    root: usize,
    n_samples: usize,
}

impl LocalTree {
    fn post_order_internal(&self) -> Vec<usize> {
        let mut out = Vec::new();
        fn dfs(u: usize, children: &[Vec<usize>], is_sample: &[bool], out: &mut Vec<usize>) {
            for &c in &children[u] {
                dfs(c, children, is_sample, out);
            }
            if !is_sample[u] {
                out.push(u);
            }
        }
        dfs(self.root, &self.children, &self.node_is_sample, &mut out);
        out
    }

    fn pre_order_internal(&self) -> Vec<usize> {
        let mut out = Vec::new();
        fn dfs(u: usize, children: &[Vec<usize>], is_sample: &[bool], out: &mut Vec<usize>) {
            if !is_sample[u] {
                out.push(u);
            }
            for &c in &children[u] {
                dfs(c, children, is_sample, out);
            }
        }
        dfs(self.root, &self.children, &self.node_is_sample, &mut out);
        out
    }

    fn descendant_leaves(&self, u: usize) -> Vec<usize> {
        let mut leaves = Vec::new();
        let mut stack = vec![u];
        while let Some(cur) = stack.pop() {
            if self.node_is_sample[cur] {
                leaves.push(cur);
            } else {
                for &c in &self.children[cur] {
                    stack.push(c);
                }
            }
        }
        leaves
    }

    fn dominant_class_of(&self, u: usize, classes: &[usize]) -> usize {
        let leaves = self.descendant_leaves(u);
        let mut counts: HashMap<usize, usize> = HashMap::new();
        for leaf in leaves {
            let c = classes.get(leaf).copied().unwrap_or(0);
            *counts.entry(c).or_insert(0) += 1;
        }
        counts
            .into_iter()
            .max_by_key(|&(c, cnt)| (cnt, std::cmp::Reverse(c)))
            .map(|(c, _)| c)
            .unwrap_or(0)
    }

    fn parent_join_time_for(&self, h: usize) -> Option<f64> {
        self.parent[h].map(|p| self.node_times[p])
    }

    fn to_edges(&self, left: f64, right: f64) -> Vec<TreeEdgeOut> {
        let mut edges = Vec::new();
        for child in 0..self.node_times.len() {
            if let Some(p) = self.parent[child] {
                edges.push(TreeEdgeOut {
                    left,
                    right,
                    parent_local: p,
                    child_local: child,
                });
            }
        }
        edges
    }

    /// Rethreads sample `h` onto the branch directly above `target_node` at time `join_time`,
    /// preserving the rooted binary structure and strict `t_parent > t_child` invariant.
    fn rethread_leaf(
        &mut self,
        h: usize,
        target_node: usize,
        join_time: f64,
        eps_t: f64,
    ) {
        let Some(old_p) = self.parent[h] else {
            return;
        };
        if target_node == h || target_node == old_p {
            return;
        }
        // Check that `target_node` is not an ancestor of `old_p`? Wait: `target_node` CAN be anywhere
        // outside `h`, except if `target_node` is `old_p`'s other child, reattaching `h` to `old_p`'s other child
        // is a no-op topology-wise (only changes `old_p` time).
        let sibling_opt = self.children[old_p].iter().copied().find(|&c| c != h);
        if sibling_opt == Some(target_node) {
            let min_t = self.node_times[h].max(self.node_times[target_node]) + eps_t;
            let mut t_new = join_time.max(min_t);
            if let Some(gp) = self.parent[old_p] {
                if t_new >= self.node_times[gp] {
                    t_new = 0.5 * (min_t + self.node_times[gp]);
                }
            }
            if t_new > min_t - 0.5 * eps_t {
                self.node_times[old_p] = t_new;
            }
            return;
        }

        // Step 1: Detach `h` and contract `old_p` (linking `sibling` directly to `gp`)
        let Some(sibling) = sibling_opt else {
            return;
        };
        let old_gp = self.parent[old_p];
        self.children[old_p].clear();
        self.parent[h] = None;
        if let Some(gp) = old_gp {
            for ch in &mut self.children[gp] {
                if *ch == old_p {
                    *ch = sibling;
                }
            }
            self.parent[sibling] = Some(gp);
        } else {
            // `old_p` was the root; `sibling` becomes the temporary root
            self.parent[sibling] = None;
            self.root = sibling;
        }

        // Step 2: Re-insert `old_p` as the new junction above `target_node` and `h`
        let target_parent = self.parent[target_node];
        let min_join = self.node_times[h].max(self.node_times[target_node]) + eps_t;
        let clamped_join = if let Some(tp) = target_parent {
            let max_join = (self.node_times[tp] - eps_t).max(min_join);
            join_time.clamp(min_join, max_join)
        } else {
            join_time.max(min_join)
        };

        self.node_times[old_p] = clamped_join;
        self.children[old_p] = vec![target_node, h];
        self.parent[h] = Some(old_p);
        self.parent[target_node] = Some(old_p);

        if let Some(tp) = target_parent {
            for ch in &mut self.children[tp] {
                if *ch == target_node {
                    *ch = old_p;
                }
            }
            self.parent[old_p] = Some(tp);
            if self.node_times[tp] <= self.node_times[old_p] {
                self.node_times[tp] = self.node_times[old_p] + eps_t;
            }
        } else {
            self.parent[old_p] = None;
            self.root = old_p;
        }

        // Repair any strict parent > child ordering upward just in case
        let mut cur = old_p;
        while let Some(p) = self.parent[cur] {
            if self.node_times[p] <= self.node_times[cur] {
                self.node_times[p] = self.node_times[cur] + eps_t;
            }
            cur = p;
        }
    }
}

fn validate_block_input(input: &BlockTreeInput) -> Result<()> {
    let n = input.active_haplotypes.len();
    ensure!(
        input.sample_ages_gen.len() == n,
        "sample_ages_gen len {} != active_haplotypes len {}",
        input.sample_ages_gen.len(),
        n
    );
    for (i, &age) in input.sample_ages_gen.iter().enumerate() {
        ensure!(
            age.is_finite() && age >= 0.0,
            "sample age {} at index {} must be finite and >= 0",
            age,
            i
        );
    }
    if !input.karyotype_classes.is_empty() {
        ensure!(
            input.karyotype_classes.len() == n,
            "karyotype_classes len {} != active_haplotypes len {}",
            input.karyotype_classes.len(),
            n
        );
    }
    let l = input.marker_positions.len();
    for pair in input.marker_positions.windows(2) {
        ensure!(
            pair[0] < pair[1],
            "marker_positions must be strictly increasing: {} >= {}",
            pair[0],
            pair[1]
        );
    }
    if !input.haplotype_allele_probs.is_empty() {
        ensure!(
            input.haplotype_allele_probs.len() == n,
            "haplotype_allele_probs len {} != active_haplotypes len {}",
            input.haplotype_allele_probs.len(),
            n
        );
        for (h, sites) in input.haplotype_allele_probs.iter().enumerate() {
            ensure!(
                sites.len() == l,
                "haplotype_allele_probs[{h}] len {} != marker_positions len {}",
                sites.len(),
                l
            );
        }
    }
    Ok(())
}

/// Normalizes a site's emission vector (accepting either raw probabilities or log-likelihoods).
fn normalize_allele_probs(vals: &[f64]) -> Vec<f64> {
    if vals.is_empty() {
        return vec![0.5, 0.5];
    }
    let has_negative = vals.iter().any(|&v| v < 0.0);
    if has_negative {
        let max_v = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if !max_v.is_finite() {
            return vec![1.0 / vals.len() as f64; vals.len()];
        }
        let exps: Vec<f64> = vals.iter().map(|&v| (v - max_v).exp()).collect();
        let sum: f64 = exps.iter().sum();
        if sum > 0.0 {
            exps.into_iter().map(|e| e / sum).collect()
        } else {
            vec![1.0 / vals.len() as f64; vals.len()]
        }
    } else {
        let sum: f64 = vals.iter().map(|&v| v.max(0.0)).sum();
        if sum > 0.0 {
            vals.iter().map(|&v| v.max(0.0) / sum).collect()
        } else {
            vec![1.0 / vals.len() as f64; vals.len()]
        }
    }
}

fn normalize_all_haplotype_probs(input: &BlockTreeInput) -> Vec<Vec<Vec<f64>>> {
    input
        .haplotype_allele_probs
        .iter()
        .map(|sites| sites.iter().map(|s| normalize_allele_probs(s)).collect())
        .collect()
}

fn compute_site_weights(marker_positions: &[f64], interval: HomologyInterval) -> Vec<f64> {
    let l = marker_positions.len();
    if l == 0 {
        return Vec::new();
    }
    if l == 1 {
        return vec![interval.len().max(1.0)];
    }
    let mut weights = Vec::with_capacity(l);
    for t in 0..l {
        let left_bound = if t == 0 {
            interval.left.min(marker_positions[0])
        } else {
            0.5 * (marker_positions[t - 1] + marker_positions[t])
        };
        let right_bound = if t + 1 == l {
            interval.right.max(marker_positions[t])
        } else {
            0.5 * (marker_positions[t] + marker_positions[t + 1])
        };
        weights.push((right_bound - left_bound).max(1.0));
    }
    weights
}

fn compute_interval_lengths(input: &BlockTreeInput, m_intervals: usize) -> Vec<f64> {
    if input.marker_positions.len() >= 2 {
        input
            .marker_positions
            .windows(2)
            .map(|w| (w[1] - w[0]).max(1.0))
            .collect()
    } else {
        vec![input.interval.len().max(1.0); m_intervals]
    }
}

fn interval_recomb_rate(
    input: &BlockTreeInput,
    t: usize,
    interval_len: f64,
    default_rate_per_bp: f64,
) -> f64 {
    let r = input
        .recombination_increments
        .get(t)
        .copied()
        .unwrap_or(0.0);
    if r > 0.0 && r.is_finite() {
        r
    } else {
        (default_rate_per_bp * interval_len).max(1e-9)
    }
}

fn lookup_omega_rate(
    input: &BlockTreeInput,
    t: usize,
    c1: usize,
    c2: usize,
    default_kappa_het: f64,
) -> f64 {
    if let Some(mat) = input.omega_class_rates.get(t) {
        if let Some(row) = mat.get(c1) {
            if let Some(&val) = row.get(c2) {
                if val.is_finite() && val >= 0.0 {
                    return val.max(1e-9);
                }
            }
        }
    }
    if c1 == c2 {
        1.0
    } else {
        default_kappa_het.max(1e-6)
    }
}

fn build_panel_intervals(
    input: &BlockTreeInput,
    classes: &[usize],
    panel_indices: &[usize],
    l: usize,
    default_recomb_rate_per_bp: f64,
    kappa_het: f64,
) -> Vec<IntervalSpec> {
    let mut raw_to_dense: BTreeMap<usize, usize> = BTreeMap::new();
    let mut dense_to_raw: Vec<usize> = Vec::new();
    for &idx in panel_indices {
        let raw_c = classes[idx];
        if !raw_to_dense.contains_key(&raw_c) {
            let d = dense_to_raw.len();
            raw_to_dense.insert(raw_c, d);
            dense_to_raw.push(raw_c);
        }
    }
    let k = dense_to_raw.len().max(1);
    let class_map: Vec<usize> = panel_indices
        .iter()
        .map(|&idx| raw_to_dense[&classes[idx]])
        .collect();

    let interval_lengths = compute_interval_lengths(input, l - 1);
    let mut intervals = Vec::with_capacity(l - 1);
    for t in 0..(l - 1) {
        let dm = interval_recomb_rate(input, t, interval_lengths[t], default_recomb_rate_per_bp);
        let mut omega = vec![0.0; k * k];
        for a in 0..k {
            for b in 0..k {
                let ra = dense_to_raw[a];
                let rb = dense_to_raw[b];
                let rate = if let Some(mat) = input.omega_class_rates.get(t) {
                    if let Some(&v) = mat.get(ra).and_then(|r| r.get(rb)) {
                        if v.is_finite() && v > 0.0 {
                            v
                        } else {
                            dm * if ra == rb { 1.0 } else { kappa_het }
                        }
                    } else {
                        dm * if ra == rb { 1.0 } else { kappa_het }
                    }
                } else {
                    dm * if ra == rb { 1.0 } else { kappa_het }
                };
                omega[a * k + b] = rate.max(0.0);
            }
        }
        intervals.push(IntervalSpec {
            k,
            class_map: class_map.clone(),
            omega,
        });
    }
    intervals
}

/// Builds a rooted binary tree via heterochronous-aware asymmetric agglomerative clustering.
fn build_heterochronous_tree(
    asym_dist: &[Vec<f64>],
    sample_ages: &[f64],
    active_haplotypes: &[String],
    root_clade_hint: Option<&HashSet<String>>,
    min_branch_gen: f64,
) -> LocalTree {
    let n = sample_ages.len();
    let total_nodes = 2 * n - 1;
    let mut node_times = vec![0.0; total_nodes];
    let mut node_is_sample = vec![false; total_nodes];
    let mut parent = vec![None; total_nodes];
    let mut children = vec![Vec::new(); total_nodes];

    for i in 0..n {
        node_times[i] = sample_ages[i];
        node_is_sample[i] = true;
    }

    // Active cluster IDs and their member weights & distances
    let mut active: Vec<usize> = (0..n).collect();
    let mut cluster_size = vec![1usize; total_nodes];
    let mut cluster_in_hint = vec![false; total_nodes];
    if let Some(hint) = root_clade_hint {
        for i in 0..n {
            cluster_in_hint[i] = hint.contains(&active_haplotypes[i]);
        }
    }

    let mut d = vec![vec![0.0; total_nodes]; total_nodes];
    for i in 0..n {
        for j in 0..n {
            d[i][j] = asym_dist[i][j];
        }
    }

    for step in 0..(n - 1) {
        let new_node = n + step;
        let is_final_merge = active.len() == 2;
        let mut best_pair = (0usize, 1usize);
        let mut best_score = f64::INFINITY;

        for ai in 0..active.len() {
            for aj in (ai + 1)..active.len() {
                let u = active[ai];
                let v = active[aj];
                // Asymmetric Relate-style merge criterion: younger-to-older directed distance + symmetric average
                let d_dir = if node_times[u] < node_times[v] {
                    0.7 * d[u][v] + 0.3 * d[v][u]
                } else if node_times[v] < node_times[u] {
                    0.7 * d[v][u] + 0.3 * d[u][v]
                } else {
                    0.5 * (d[u][v] + d[v][u])
                };
                // When spatial root-clade hint is active, discourage merging across the basal split prematurely
                let hint_penalty = if !is_final_merge
                    && root_clade_hint.is_some()
                    && cluster_in_hint[u] != cluster_in_hint[v]
                {
                    0.5
                } else {
                    0.0
                };
                let score = d_dir + hint_penalty;
                if score < best_score {
                    best_score = score;
                    best_pair = (ai, aj);
                }
            }
        }

        let (ai, aj) = best_pair;
        let u = active[ai];
        let v = active[aj];

        let max_child_age = node_times[u].max(node_times[v]);
        let coalescent_dt = (best_score.max(0.0) * 500.0).max(min_branch_gen);
        let t_parent = max_child_age + coalescent_dt;

        node_times[new_node] = t_parent;
        parent[u] = Some(new_node);
        parent[v] = Some(new_node);
        children[new_node] = vec![u, v];
        cluster_size[new_node] = cluster_size[u] + cluster_size[v];
        cluster_in_hint[new_node] = cluster_in_hint[u] && cluster_in_hint[v];

        // Update asymmetric distances from `new_node` to all remaining active clusters
        let su = cluster_size[u] as f64;
        let sv = cluster_size[v] as f64;
        let stot = su + sv;
        for &w in &active {
            if w != u && w != v {
                d[new_node][w] = (su * d[u][w] + sv * d[v][w]) / stot;
                d[w][new_node] = (su * d[w][u] + sv * d[w][v]) / stot;
            }
        }

        // Remove `ai` and `aj` (remove higher index first)
        let (first, second) = if ai > aj { (ai, aj) } else { (aj, ai) };
        active.remove(first);
        active.remove(second);
        active.push(new_node);
    }

    LocalTree {
        node_times,
        node_is_sample,
        parent,
        children,
        root: total_nodes - 1,
        n_samples: n,
    }
}

/// Computes expected derived mutations on each edge `c -> parent[c]` via soft upward/downward
/// allele probability flow weighted by `input.ancestral_probs`.
fn compute_soft_branch_mutations(
    input: &BlockTreeInput,
    norm_probs: &[Vec<Vec<f64>>],
    tree: &LocalTree,
) -> Vec<f64> {
    let n_nodes = tree.node_times.len();
    let mut edge_muts = vec![0.0; n_nodes];
    let l = input.marker_positions.len();
    if l == 0 || norm_probs.is_empty() {
        return edge_muts;
    }

    let post_internal = tree.post_order_internal();
    for m in 0..l {
        let a_len = norm_probs[0][m].len().max(2);
        let mut node_dist = vec![vec![0.0; a_len]; n_nodes];
        for h in 0..tree.n_samples {
            let p = &norm_probs[h][m];
            for a in 0..a_len.min(p.len()) {
                node_dist[h][a] = p[a];
            }
        }
        for &u in &post_internal {
            let cs = &tree.children[u];
            if cs.is_empty() {
                continue;
            }
            let mut sum = 0.0;
            for a in 0..a_len {
                let avg: f64 = cs.iter().map(|&c| node_dist[c][a]).sum::<f64>() / cs.len() as f64;
                node_dist[u][a] = avg;
                sum += avg;
            }
            if sum > 0.0 {
                for a in 0..a_len {
                    node_dist[u][a] /= sum;
                }
            }
        }

        // Weight root state by `ancestral_probs[m]` if available
        let anc_weight = if let Some(ap) = input.ancestral_probs.get(m) {
            normalize_allele_probs(ap)
        } else {
            node_dist[tree.root].clone()
        };

        for child in 0..n_nodes {
            if let Some(p) = tree.parent[child] {
                let p_dist = if p == tree.root {
                    &anc_weight
                } else {
                    &node_dist[p]
                };
                // Expected derived state change along branch `p -> child`
                let match_prob: f64 = p_dist
                    .iter()
                    .zip(node_dist[child].iter())
                    .map(|(&a, &b)| a * b)
                    .sum::<f64>()
                    .clamp(0.0, 1.0);
                edge_muts[child] += 1.0 - match_prob;
            }
        }
    }

    edge_muts
}

fn count_active_lineages_at(tree: &LocalTree, t: f64) -> usize {
    let mut cnt = 0usize;
    for child in 0..tree.node_times.len() {
        if let Some(p) = tree.parent[child] {
            if tree.node_times[child] <= t && t < tree.node_times[p] {
                cnt += 1;
            }
        }
    }
    cnt.max(1)
}

fn extract_smaller_root_clade(input: &BlockTreeInput, tree: &BlockTreeOutput) -> Option<HashSet<String>> {
    let n_nodes = tree.node_times.len();
    if n_nodes < 3 || tree.edges.is_empty() {
        return None;
    }
    let root = tree
        .node_times
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))?
        .0;
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); n_nodes];
    let mut seen_edges: HashSet<(usize, usize)> = HashSet::new();
    for e in &tree.edges {
        if seen_edges.insert((e.parent_local, e.child_local)) {
            children[e.parent_local].push(e.child_local);
        }
    }
    if children[root].len() < 2 {
        return None;
    }
    let collect_haps = |start: usize| -> HashSet<String> {
        let mut set = HashSet::new();
        let mut stack = vec![start];
        while let Some(u) = stack.pop() {
            if tree.node_is_sample[u] {
                if let Some(h) = input.active_haplotypes.get(u) {
                    set.insert(h.clone());
                }
            } else {
                for &c in &children[u] {
                    stack.push(c);
                }
            }
        }
        set
    };

    let c0 = collect_haps(children[root][0]);
    let c1 = collect_haps(children[root][1]);
    if c0.is_empty() || c1.is_empty() {
        return None;
    }
    if c0.len() <= c1.len() {
        Some(c0)
    } else {
        Some(c1)
    }
}

fn select_dirty_intervals(
    input: &BlockTreeInput,
    dirty_clusters: Option<&[DirtyClusterWindow]>,
    m_intervals: usize,
) -> Vec<bool> {
    let Some(clusters) = dirty_clusters else {
        return vec![true; m_intervals];
    };
    if clusters.is_empty() || input.marker_positions.len() < 2 {
        return vec![true; m_intervals];
    }
    (0..m_intervals)
        .map(|m| {
            let mid = 0.5 * (input.marker_positions[m] + input.marker_positions[m + 1]);
            clusters.iter().any(|c| c.contains(mid))
        })
        .collect()
}

fn compute_pairwise_site_mismatch(norm_probs: &[Vec<Vec<f64>>], n: usize, l: usize) -> Vec<f64> {
    let mut mm = vec![0.0; l * n * n];
    if l == 0 || norm_probs.is_empty() {
        return mm;
    }
    for t in 0..l {
        for i in 0..n {
            for j in (i + 1)..n {
                let p_match: f64 = norm_probs[i][t]
                    .iter()
                    .zip(norm_probs[j][t].iter())
                    .map(|(&a, &b)| a * b)
                    .sum::<f64>()
                    .clamp(0.0, 1.0);
                let val = 1.0 - p_match;
                mm[t * n * n + i * n + j] = val;
                mm[t * n * n + j * n + i] = val;
            }
        }
    }
    mm
}

fn enumerate_rethread_branches(
    tree: &LocalTree,
    h: usize,
    h_age: f64,
    eps_t: f64,
) -> Vec<(usize, f64, f64)> {
    let mut out = Vec::new();
    for u in 0..tree.node_times.len() {
        if u == h {
            continue;
        }
        // Also skip `old_p` when `h` is one of its children, because `old_p` is the node being moved
        if tree.parent[h] == Some(u) {
            continue;
        }
        let t_u = tree.node_times[u];
        let t_hi = match tree.parent[u] {
            Some(p) if tree.parent[h] == Some(p) => {
                // If `p` is the old parent of `h`, the upper bound after contracting `old_p` is `grandparent`
                tree.parent[p]
                    .map(|gp| tree.node_times[gp])
                    .unwrap_or(f64::INFINITY)
            }
            Some(p) => tree.node_times[p],
            None => f64::INFINITY,
        };
        let t_lo = t_u.max(h_age) + eps_t;
        if t_hi > t_lo {
            out.push((u, t_lo, t_hi));
        }
    }
    if out.is_empty() {
        out.push((tree.root, tree.node_times[tree.root].max(h_age) + eps_t, f64::INFINITY));
    }
    out
}

fn sample_categorical_log(log_probs: &[f64], rng: &mut impl Rng) -> usize {
    if log_probs.is_empty() {
        return 0;
    }
    let max_lp = log_probs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !max_lp.is_finite() {
        return rng.random_range(0..log_probs.len());
    }
    let weights: Vec<f64> = log_probs.iter().map(|&lp| (lp - max_lp).exp()).collect();
    let total: f64 = weights.iter().sum();
    if total <= 0.0 || !total.is_finite() {
        return rng.random_range(0..log_probs.len());
    }
    let mut target = rng.random::<f64>() * total;
    for (idx, &w) in weights.iter().enumerate() {
        if target <= w {
            return idx;
        }
        target -= w;
    }
    weights.len() - 1
}

fn jitter_internal_node_times(
    tree: &mut LocalTree,
    rng: &mut impl Rng,
    coal_scale: f64,
    eps_t: f64,
) {
    let internal = tree.post_order_internal();
    if internal.is_empty() {
        return;
    }
    let u = internal[rng.random_range(0..internal.len())];
    let t_min = tree.children[u]
        .iter()
        .map(|&c| tree.node_times[c])
        .fold(0.0_f64, f64::max)
        + eps_t;
    let t_cur = tree.node_times[u];
    let t_prop = if let Some(p) = tree.parent[u] {
        let t_max = (tree.node_times[p] - eps_t).max(t_min);
        if t_max <= t_min {
            return;
        }
        t_min + rng.random::<f64>() * (t_max - t_min)
    } else {
        let scale = (t_cur - t_min).max(1.0);
        let factor = (0.5_f64 + rng.random::<f64>()).clamp(0.5, 1.5);
        t_min + scale * factor
    };
    let log_acc = -coal_scale * (t_prop - t_cur);
    if log_acc >= 0.0 || rng.random::<f64>().ln() < log_acc {
        tree.node_times[u] = t_prop;
    }
}

/// Partitions every branch length of `tree` across the arrangement classes of its descendant tips
/// so that `sum_c L_c == total_branch_length(tree)`.
fn compute_tree_class_branch_lengths(
    tree: &LocalTree,
    classes: &[usize],
    unique_classes: &[usize],
) -> BTreeMap<usize, f64> {
    let mut totals: BTreeMap<usize, f64> = unique_classes.iter().map(|&c| (c, 0.0)).collect();
    for child in 0..tree.node_times.len() {
        let Some(p) = tree.parent[child] else {
            continue;
        };
        let bl = (tree.node_times[p] - tree.node_times[child]).max(0.0);
        let leaves = tree.descendant_leaves(child);
        if leaves.is_empty() {
            continue;
        }
        let inv = 1.0 / leaves.len() as f64;
        for leaf in leaves {
            let c = classes.get(leaf).copied().unwrap_or(0);
            *totals.entry(c).or_insert(0.0) += bl * inv;
        }
    }
    totals
}

fn count_topology_edge_differences(t1: &LocalTree, t2: &LocalTree) -> usize {
    let clades1: HashSet<Vec<usize>> = (0..t1.node_times.len())
        .filter(|&u| u != t1.root)
        .map(|u| {
            let mut l = t1.descendant_leaves(u);
            l.sort_unstable();
            l
        })
        .collect();
    let clades2: HashSet<Vec<usize>> = (0..t2.node_times.len())
        .filter(|&u| u != t2.root)
        .map(|u| {
            let mut l = t2.descendant_leaves(u);
            l.sort_unstable();
            l
        })
        .collect();
    clades1.symmetric_difference(&clades2).count() / 2
}

fn compute_deterministic_class_exposures(
    tree: &LocalTree,
    classes: &[usize],
    recombination_increments: &[f64],
    m_intervals: usize,
    default_recomb_rate_per_bp: f64,
    block_len: f64,
) -> Vec<ClassBranchExposure> {
    let mut class_set: BTreeSet<usize> = classes.iter().copied().collect();
    if class_set.is_empty() {
        class_set.insert(0);
    }
    let unique_classes: Vec<usize> = class_set.into_iter().collect();
    let len_by_class = compute_tree_class_branch_lengths(tree, classes, &unique_classes);
    let default_dm = (default_recomb_rate_per_bp * (block_len / m_intervals as f64)).max(1e-9);

    let mut out = Vec::with_capacity(m_intervals * unique_classes.len());
    for m in 0..m_intervals {
        let dm = recombination_increments
            .get(m)
            .copied()
            .filter(|&r| r > 0.0 && r.is_finite())
            .unwrap_or(default_dm);
        for &c in &unique_classes {
            let bl = len_by_class.get(&c).copied().unwrap_or(0.0);
            out.push(ClassBranchExposure {
                interval_idx: m,
                class_id: c,
                expected_n_rec: dm * bl,
                expected_branch_len: bl,
            });
        }
    }
    out
}

fn assemble_local_tree_sequence(
    input: &BlockTreeInput,
    local_trees: &[LocalTree],
    eps_t: f64,
) -> (Vec<f64>, Vec<bool>, Vec<TreeEdgeOut>) {
    let m = local_trees.len();
    if m == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let n = input.active_haplotypes.len();
    let mut bounds = Vec::with_capacity(m + 1);
    bounds.push(input.interval.left);
    if input.marker_positions.len() >= 2 && m == input.marker_positions.len() - 1 {
        for w in input.marker_positions.windows(2) {
            let mid = 0.5 * (w[0] + w[1]);
            if mid > *bounds.last().unwrap() && mid < input.interval.right {
                bounds.push(mid);
            } else {
                bounds.push(bounds.last().unwrap() + (input.interval.right - *bounds.last().unwrap()) * 0.5);
            }
        }
    } else {
        let step = input.interval.len() / m as f64;
        for i in 1..m {
            bounds.push(input.interval.left + i as f64 * step);
        }
    }
    bounds.push(input.interval.right);

    let mut out_times: Vec<f64> = input.sample_ages_gen.clone();
    let mut out_is_sample: Vec<bool> = vec![true; n];
    let mut node_dedup: HashMap<(Vec<usize>, i64), usize> = HashMap::new();
    let mut raw_edges: Vec<TreeEdgeOut> = Vec::new();

    for (idx, t) in local_trees.iter().enumerate() {
        let l = bounds[idx];
        let r = bounds[idx + 1];
        if l >= r {
            continue;
        }
        let mut local_to_out = vec![0usize; t.node_times.len()];
        for s in 0..n {
            local_to_out[s] = s;
        }
        for u in t.post_order_internal() {
            let mut mapped_children: Vec<usize> =
                t.children[u].iter().map(|&c| local_to_out[c]).collect();
            mapped_children.sort_unstable();
            let max_child_time = mapped_children
                .iter()
                .map(|&c| out_times[c])
                .fold(0.0_f64, f64::max);
            let safe_time = t.node_times[u].max(max_child_time + eps_t);
            let time_key = (safe_time * 1e6).round() as i64;
            let key = (mapped_children.clone(), time_key);
            let gid = if let Some(&existing) = node_dedup.get(&key) {
                existing
            } else {
                let nid = out_times.len();
                out_times.push(safe_time);
                out_is_sample.push(false);
                node_dedup.insert(key, nid);
                nid
            };
            local_to_out[u] = gid;
        }

        for child in 0..t.node_times.len() {
            if let Some(p) = t.parent[child] {
                raw_edges.push(TreeEdgeOut {
                    left: l,
                    right: r,
                    parent_local: local_to_out[p],
                    child_local: local_to_out[child],
                });
            }
        }
    }

    // Coalesce contiguous intervals with identical (parent_local, child_local)
    raw_edges.sort_by(|a, b| {
        a.parent_local
            .cmp(&b.parent_local)
            .then_with(|| a.child_local.cmp(&b.child_local))
            .then_with(|| a.left.total_cmp(&b.left))
    });

    let mut merged: Vec<TreeEdgeOut> = Vec::with_capacity(raw_edges.len());
    for e in raw_edges {
        if let Some(last) = merged.last_mut() {
            if last.parent_local == e.parent_local
                && last.child_local == e.child_local
                && (last.right - e.left).abs() < 1e-12
            {
                last.right = e.right;
                continue;
            }
        }
        merged.push(e);
    }
    (out_times, out_is_sample, merged)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_synthetic_block(seed: u64, mcmc_samples: usize) -> BlockTreeInput {
        let interval = HomologyInterval::new(0.0, 10_000.0).unwrap();
        let active_haplotypes = vec![
            "h0".to_string(),
            "h1".to_string(),
            "h2_herb".to_string(),
            "h3_div".to_string(),
        ];
        let sample_ages_gen = vec![0.0, 0.0, 80.0, 0.0];
        let karyotype_classes = vec![0, 0, 1, 1];
        let marker_positions = vec![1000.0, 3000.0, 5000.0, 7000.0, 9000.0];
        let ancestral_probs = vec![vec![0.98, 0.02]; 5];

        // h0 and h1 share derived alleles, h2_herb is intermediate, h3_div is divergent
        let hap_probs = vec![
            vec![vec![0.02, 0.98], vec![0.02, 0.98], vec![0.02, 0.98], vec![0.98, 0.02], vec![0.98, 0.02]],
            vec![vec![0.02, 0.98], vec![0.02, 0.98], vec![0.02, 0.98], vec![0.98, 0.02], vec![0.98, 0.02]],
            vec![vec![0.98, 0.02], vec![0.98, 0.02], vec![0.98, 0.02], vec![0.02, 0.98], vec![0.98, 0.02]],
            vec![vec![0.98, 0.02], vec![0.98, 0.02], vec![0.98, 0.02], vec![0.98, 0.02], vec![0.02, 0.98]],
        ];

        BlockTreeInput {
            block_uid: StableUid::new("uid_seg_b0"),
            interval,
            active_haplotypes,
            sample_ages_gen,
            karyotype_classes,
            marker_positions,
            ancestral_probs,
            haplotype_allele_probs: hap_probs,
            recombination_increments: vec![1e-4; 4],
            omega_class_rates: vec![
                vec![vec![1e-4, 1e-5], vec![1e-5, 1e-4]];
                4
            ],
            mcmc_samples,
            seed,
        }
    }

    #[test]
    fn test_filter_active_carriers_z0_z1() {
        let all_haps = vec!["h0".to_string(), "h1_z0".to_string(), "h2".to_string()];
        let uid = StableUid::new("uid_seg_1");
        let states = vec![
            SegmentStateRecord {
                haplotype_id: "h0".to_string(),
                individual_id: "i0".into(),
                stable_uid: uid.clone(),
                copy_number: 1,
                z_present: 1,
                orientation: 1,
                copy_index: 0,
                contig: "c0".to_string(),
                order_rank: 0,
                post_prob: 0.99,
            },
            SegmentStateRecord {
                haplotype_id: "h1_z0".to_string(),
                individual_id: "i1".into(),
                stable_uid: uid.clone(),
                copy_number: 0,
                z_present: 0,
                orientation: 0,
                copy_index: 0,
                contig: "".to_string(),
                order_rank: -1,
                post_prob: 0.98,
            },
            SegmentStateRecord {
                haplotype_id: "h2".to_string(),
                individual_id: "i2".into(),
                stable_uid: uid.clone(),
                copy_number: 1,
                z_present: 1,
                orientation: 1,
                copy_index: 0,
                contig: "c2".to_string(),
                order_rank: 0,
                post_prob: 0.95,
            },
        ];

        let part = filter_active_carriers(&all_haps, &states, &uid);
        assert_eq!(part.active_haplotypes, vec!["h0", "h2"]);
        assert_eq!(part.isolated_haplotypes, vec!["h1_z0"]);
        assert_eq!(part.active_indices, vec![0, 2]);
        assert_eq!(part.isolated_z0_indices, vec![1]);
    }

    #[test]
    fn test_native_tree_engine_heterochronous_and_mcmc() {
        let engine = NativeArrgTreeEngine::default();
        let input = make_synthetic_block(42, 40);
        let out = engine.infer_block_tree(&input).unwrap();

        assert!(out.node_times.len() >= 7);
        assert_eq!(&out.node_is_sample[0..4], &[true, true, true, true]);
        assert!(out.node_is_sample[4..].iter().all(|&s| !s));
        assert_eq!(out.node_times[2], 80.0); // Herbarium tip age preserved

        // Every edge must satisfy t_parent > t_child and valid interval
        for e in &out.edges {
            assert!(
                out.node_times[e.parent_local] > out.node_times[e.child_local],
                "parent {} time {} <= child {} time {}",
                e.parent_local,
                out.node_times[e.parent_local],
                e.child_local,
                out.node_times[e.child_local]
            );
            assert!(e.left >= input.interval.left && e.right <= input.interval.right && e.left < e.right);
        }

        // ClassBranchExposure must cover all 4 intervals x 2 classes with finite >= 0 values
        assert_eq!(out.class_exposures.len(), 8);
        for ex in &out.class_exposures {
            assert!(ex.expected_branch_len.is_finite() && ex.expected_branch_len >= 0.0);
            assert!(ex.expected_n_rec.is_finite() && ex.expected_n_rec >= 0.0);
        }
    }

    #[test]
    fn test_spatial_propagation_into_unpolarized_block() {
        let engine = NativeArrgTreeEngine::default();
        let b_pol = make_synthetic_block(7, 0);
        let mut b_unpol = make_synthetic_block(8, 0);
        b_unpol.block_uid = StableUid::new("uid_seg_b1");
        b_unpol.interval = HomologyInterval::new(10_000.0, 20_000.0).unwrap();
        b_unpol.marker_positions = vec![11000.0, 13000.0, 15000.0, 17000.0, 19000.0];
        b_unpol.ancestral_probs = vec![vec![0.5, 0.5]; 5];

        let outs = engine
            .infer_blocks_with_spatial_propagation(&[b_pol, b_unpol])
            .unwrap();
        assert_eq!(outs.len(), 2);
        for out in &outs {
            assert_eq!(out.node_times.len(), 7);
            for e in &out.edges {
                assert!(out.node_times[e.parent_local] > out.node_times[e.child_local]);
            }
        }
    }

    #[test]
    fn test_dirty_cluster_window_and_small_n_edge_cases() {
        let engine = NativeArrgTreeEngine::default();
        let input = make_synthetic_block(99, 25);
        let dirty = vec![DirtyClusterWindow {
            center: 5000.0,
            l_out: 1000.0, // +- 3000 -> [2000, 8000]
        }];
        let out = engine
            .infer_block_tree_with_dirty_clusters(&input, &dirty)
            .unwrap();
        assert_eq!(out.class_exposures.len(), 8);
        for e in &out.edges {
            assert!(out.node_times[e.parent_local] > out.node_times[e.child_local]);
        }

        // N=1 degenerate block
        let one_hap = BlockTreeInput {
            block_uid: StableUid::new("uid_n1"),
            interval: HomologyInterval::new(0.0, 500.0).unwrap(),
            active_haplotypes: vec!["h0".to_string()],
            sample_ages_gen: vec![12.0],
            karyotype_classes: vec![0],
            marker_positions: vec![250.0],
            ancestral_probs: vec![vec![0.9, 0.1]],
            haplotype_allele_probs: vec![vec![vec![0.9, 0.1]]],
            recombination_increments: Vec::new(),
            omega_class_rates: Vec::new(),
            mcmc_samples: 0,
            seed: 1,
        };
        let out1 = engine.infer_block_tree(&one_hap).unwrap();
        assert_eq!(out1.node_times, vec![12.0]);
        assert!(out1.edges.is_empty());

        // N=2 with L=1 marker
        let two_hap = BlockTreeInput {
            block_uid: StableUid::new("uid_n2"),
            interval: HomologyInterval::new(0.0, 500.0).unwrap(),
            active_haplotypes: vec!["h0".to_string(), "h1".to_string()],
            sample_ages_gen: vec![0.0, 30.0],
            karyotype_classes: vec![0, 1],
            marker_positions: vec![250.0],
            ancestral_probs: vec![vec![0.9, 0.1]],
            haplotype_allele_probs: vec![vec![vec![0.95, 0.05]], vec![vec![0.05, 0.95]]],
            recombination_increments: Vec::new(),
            omega_class_rates: Vec::new(),
            mcmc_samples: 5,
            seed: 2,
        };
        let out2 = engine.infer_block_tree(&two_hap).unwrap();
        assert!(out2.node_times.len() >= 3);
        assert_eq!(out2.node_times[1], 30.0);
        for e in &out2.edges {
            assert!(out2.node_times[e.parent_local] > out2.node_times[e.child_local]);
        }
    }
}
