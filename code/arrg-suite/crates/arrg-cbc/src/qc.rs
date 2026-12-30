//! Extension 2: SFS-Preserving Graph QC.
//!
//! - Dead-end tip clipping & chaotic braid pruning.
//! - Within-library Poisson / Beta-Binomial bubble likelihood-ratio test (LRT)
//!   comparing heterozygote depth ($\mu_l / p_i$) vs library error rate ($e_l$),
//!   preserving true Tier 1/2 singletons (never dropping by cohort allele count).
//! - Upper-tail collapsed-paralog filter quarantining bubbles with excess depth,
//!   severe HWE heterozygote excess, or $> p_i$ read-backed haplotypes per individual.
//! - `discovery_cohort_mask` construction over Tier 1/2 individuals.

use crate::knots::{find_snarls, SnarlBoundary};
use arrg_core::math::{ln_gamma, log_beta_binomial_pmf};
use arrg_core::{AssayTier, IndividualId, IndividualRecord, LibraryId, LibraryRecord, SampleRecord};
use arrg_kmer::{BidirectedCdbg, BidirectedLink, ColorBitset, ColorSetEntry, Orientation};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// Configuration for SFS-preserving graph QC.
#[derive(Debug, Clone)]
pub struct GraphQcConfig {
    /// Maximum length (bp) of dead-end tip unitigs eligible for clipping (`default: 2*k`).
    pub max_tip_len_bp: Option<usize>,
    /// Minimum total support count below which a dead-end tip is clipped.
    pub max_tip_support: u64,
    /// Maximum number of parallel/interwoven low-support unitigs in a local braid before pruning.
    pub max_braid_branches: usize,
    /// Maximum unitig length (bp) considered part of a chaotic braid spur.
    pub max_braid_unitig_len_bp: usize,
    /// Within-library LRT $2 \Delta \ell$ threshold to retain a bubble branch ($\ge \tau_{\mathrm{LRT}}$).
    /// A value of `6.0` corresponds to $\Delta \ell \ge 3.0$ ($p \approx 0.014$ under $\chi^2_1$).
    pub lrt_chi2_threshold: f64,
    /// Minimum normalized total depth ratio ($d / \mu_{\mathrm{expected}}$) for upper-tail paralog flagging.
    pub paralog_depth_ratio_threshold: f64,
    /// Maximum (most negative) inbreeding coefficient $F_{\mathrm{IS}}$ allowed before HWE het-excess flagging.
    pub paralog_min_fis: f64,
    /// Minimum HWE heterozygote-excess $\chi^2$ statistic (paired with negative $F_{\mathrm{IS}}$).
    pub paralog_hwe_chi2_threshold: f64,
    /// Minimum heterozygous individuals required to evaluate HWE excess.
    pub paralog_min_genotyped_individuals: usize,
    /// Whether outgroup individuals (`is_outgroup == true`) are included in discovery mask.
    pub include_outgroups_in_discovery: bool,
}

impl Default for GraphQcConfig {
    fn default() -> Self {
        Self {
            max_tip_len_bp: None,
            max_tip_support: 3,
            max_braid_branches: 4,
            max_braid_unitig_len_bp: 120,
            lrt_chi2_threshold: 6.0,
            paralog_depth_ratio_threshold: 1.75,
            paralog_min_fis: -0.35,
            paralog_hwe_chi2_threshold: 6.63,
            paralog_min_genotyped_individuals: 4,
            include_outgroups_in_discovery: false,
        }
    }
}

/// Per-unitig library-level k-mer / read support observation.
#[derive(Debug, Clone)]
pub struct UnitigLibraryObservation {
    pub unitig_id: u32,
    pub library_id: LibraryId,
    /// Observed k-mer/read support count on this unitig branch in this library.
    pub support_count: u64,
    /// Total locus depth across all competing branches at this locus in this library.
    /// If `None`, estimated as sum of branch counts at the bubble or `library.mu_depth`.
    pub locus_total_depth: Option<u64>,
}

/// Per-bubble individual read-backed haplotype count observation (optional).
#[derive(Debug, Clone)]
pub struct BubbleReadBackedHapObs {
    pub entry_unitig: u32,
    pub exit_unitig: u32,
    pub individual_id: IndividualId,
    pub num_read_backed_haplotypes: u16,
}

/// Reason(s) why a bubble was quarantined as a collapsed paralog.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum ParalogFlagReason {
    ExcessTotalDepth,
    SevereHweHetExcess,
    ExcessReadBackedHaplotypes,
}

/// Quarantine record for a collapsed paralog bubble.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QuarantinedParalog {
    pub entry_unitig: u32,
    pub exit_unitig: u32,
    pub branch_unitigs: Vec<u32>,
    pub mean_depth_ratio: f64,
    pub observed_het_rate: f64,
    pub expected_het_rate: f64,
    pub fis: f64,
    pub hwe_chi2: f64,
    pub max_read_backed_haps: u16,
    pub max_ploidy: u8,
    pub reasons: Vec<ParalogFlagReason>,
}

/// Diagnostic result of the within-library Poisson/Beta-Binomial bubble LRT for one branch.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BubbleBranchLrtResult {
    pub unitig_id: u32,
    pub max_two_delta_ll: f64,
    pub best_library_id: Option<LibraryId>,
    pub supported_by_tier1: bool,
    pub num_supporting_individuals: usize,
    pub retained: bool,
}

/// Serializable `discovery_cohort_mask` tracking which Tier 1/2 individuals contributed
/// to cDBG discovery (stored in `CatalogReleaseRecord::discovery_cohort_mask_json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiscoveryCohortMask {
    pub total_individuals: usize,
    pub included_individuals: Vec<IndividualId>,
    pub tier1_individuals: Vec<IndividualId>,
    pub tier2_individuals: Vec<IndividualId>,
    pub excluded_individuals: Vec<(IndividualId, String)>,
    /// Bitmask aligned with sorted `all_individuals` order.
    pub bitmask: Vec<bool>,
}

impl DiscoveryCohortMask {
    pub fn to_json(&self) -> anyhow::Result<String> {
        Ok(serde_json::to_string(self)?)
    }
}

/// Full output of SFS-preserving Graph QC.
#[derive(Debug, Clone)]
pub struct GraphQcResult {
    pub cleaned_cdbg: BidirectedCdbg,
    pub clipped_tips: Vec<u32>,
    pub pruned_braid_unitigs: Vec<u32>,
    pub pruned_error_branches: Vec<u32>,
    pub preserved_singleton_branches: Vec<u32>,
    pub branch_lrts: Vec<BubbleBranchLrtResult>,
    pub quarantined_paralogs: Vec<QuarantinedParalog>,
    pub quarantined_unitigs: HashSet<u32>,
    pub discovery_cohort_mask: DiscoveryCohortMask,
    /// Mapping from cleaned unitig ID -> original unitig ID.
    pub cleaned_to_orig_unitig: Vec<u32>,
}

/// Build [`DiscoveryCohortMask`] from individuals, samples, and libraries.
/// Only Tier 1 (`T1HapAsm`) and Tier 2 (`T2ModernWgs`) libraries contribute to cDBG discovery.
pub fn build_discovery_cohort_mask(
    individuals: &[IndividualRecord],
    samples: &[SampleRecord],
    libraries: &[LibraryRecord],
    include_outgroups: bool,
) -> DiscoveryCohortMask {
    let mut sample_to_ind: HashMap<&str, &IndividualId> = HashMap::new();
    for s in samples {
        sample_to_ind.insert(s.sample_id.as_str(), &s.individual_id);
    }

    let mut ind_tiers: HashMap<&str, BTreeSet<u8>> = HashMap::new();
    let mut ind_all_tiers: HashMap<&str, BTreeSet<String>> = HashMap::new();
    for lib in libraries {
        if let Some(&ind_id) = sample_to_ind.get(lib.sample_id.as_str()) {
            ind_all_tiers
                .entry(ind_id.as_str())
                .or_default()
                .insert(lib.assay_tier.as_str().to_string());
            if lib.assay_tier.allows_cdbg_discovery() {
                let code = match lib.assay_tier {
                    AssayTier::T1HapAsm => 1,
                    AssayTier::T2ModernWgs => 2,
                    _ => 0,
                };
                if code > 0 {
                    ind_tiers.entry(ind_id.as_str()).or_default().insert(code);
                }
            }
        }
    }

    let mut sorted_inds: Vec<&IndividualRecord> = individuals.iter().collect();
    sorted_inds.sort_by(|a, b| a.individual_id.cmp(&b.individual_id));

    let mut included_individuals = Vec::new();
    let mut tier1_individuals = Vec::new();
    let mut tier2_individuals = Vec::new();
    let mut excluded_individuals = Vec::new();
    let mut bitmask = Vec::with_capacity(sorted_inds.len());

    for ind in &sorted_inds {
        if ind.is_outgroup && !include_outgroups {
            bitmask.push(false);
            excluded_individuals.push((ind.individual_id.clone(), "outgroup".to_string()));
            continue;
        }
        if let Some(tiers) = ind_tiers.get(ind.individual_id.as_str()) {
            bitmask.push(true);
            included_individuals.push(ind.individual_id.clone());
            if tiers.contains(&1) {
                tier1_individuals.push(ind.individual_id.clone());
            }
            if tiers.contains(&2) {
                tier2_individuals.push(ind.individual_id.clone());
            }
        } else {
            bitmask.push(false);
            let reason = ind_all_tiers
                .get(ind.individual_id.as_str())
                .map(|t| {
                    format!(
                        "non_discovery_tiers:[{}]",
                        t.iter().cloned().collect::<Vec<_>>().join(",")
                    )
                })
                .unwrap_or_else(|| "no_libraries".to_string());
            excluded_individuals.push((ind.individual_id.clone(), reason));
        }
    }

    DiscoveryCohortMask {
        total_individuals: sorted_inds.len(),
        included_individuals,
        tier1_individuals,
        tier2_individuals,
        excluded_individuals,
        bitmask,
    }
}

/// Log PMF of `Poisson(k | lambda)`.
#[inline]
fn log_poisson_pmf(k: u64, lambda: f64) -> f64 {
    let lam = lambda.max(1e-12);
    (k as f64) * lam.ln() - lam - ln_gamma((k + 1) as f64)
}

/// Within-library LRT $2(\ell(H_1) - \ell(H_0))$ comparing heterozygote depth ($\mu_l / p_i$)
/// vs library error rate ($e_l$), using Beta-Binomial when `overdispersion_phi > 1e-6` and
/// `n_total >= k_obs`, and Poisson otherwise (or combining both).
pub fn within_library_bubble_lrt(
    k_obs: u64,
    n_total: u64,
    mu_depth: f64,
    error_rate: f64,
    overdispersion_phi: f64,
    ploidy: u8,
) -> f64 {
    let p_i = (ploidy.max(1)) as f64;
    let f_het = (1.0 / p_i).clamp(1e-4, 0.99);
    let err = error_rate.clamp(1e-6, 0.25);

    if n_total >= k_obs && n_total > 0 {
        if overdispersion_phi > 1e-6 && overdispersion_phi < 0.99 {
            let m = (1.0 - overdispersion_phi) / overdispersion_phi;
            let ll_h1 = log_beta_binomial_pmf(k_obs, n_total, f_het * m, (1.0 - f_het) * m);
            let ll_h0 = log_beta_binomial_pmf(k_obs, n_total, err * m, (1.0 - err) * m);
            return 2.0 * (ll_h1 - ll_h0);
        }
        // Binomial / Poisson fallback when phi == 0
        let lam1 = (n_total as f64 * f_het).max(mu_depth * f_het).max(0.5);
        let lam0 = (n_total as f64 * err).max(1e-4);
        return 2.0 * (log_poisson_pmf(k_obs, lam1) - log_poisson_pmf(k_obs, lam0));
    }

    // Pure Poisson depth test against mu_l / p_i vs mu_l * e_l
    let lam1 = (mu_depth * f_het).max(0.5);
    let lam0 = (mu_depth * err).max(1e-4);
    2.0 * (log_poisson_pmf(k_obs, lam1) - log_poisson_pmf(k_obs, lam0))
}

/// Run SFS-preserving Graph QC on `cdbg`.
pub fn run_graph_qc(
    cdbg: &BidirectedCdbg,
    individuals: &[IndividualRecord],
    samples: &[SampleRecord],
    libraries: &[LibraryRecord],
    observations: &[UnitigLibraryObservation],
    read_backed_haps: &[BubbleReadBackedHapObs],
    cfg: &GraphQcConfig,
) -> GraphQcResult {
    let discovery_cohort_mask = build_discovery_cohort_mask(
        individuals,
        samples,
        libraries,
        cfg.include_outgroups_in_discovery,
    );

    // Index metadata
    let mut ind_map: HashMap<&str, &IndividualRecord> = HashMap::new();
    for ind in individuals {
        ind_map.insert(ind.individual_id.as_str(), ind);
    }
    let mut sample_to_ind: HashMap<&str, &str> = HashMap::new();
    for s in samples {
        sample_to_ind.insert(s.sample_id.as_str(), s.individual_id.as_str());
    }
    let mut lib_map: HashMap<&str, &LibraryRecord> = HashMap::new();
    let mut tier1_ind_set: HashSet<&str> = HashSet::new();
    for lib in libraries {
        lib_map.insert(lib.library_id.as_str(), lib);
        if lib.assay_tier == AssayTier::T1HapAsm {
            if let Some(&ind_id) = sample_to_ind.get(lib.sample_id.as_str()) {
                tier1_ind_set.insert(ind_id);
            }
        }
    }

    // Group observations by unitig_id
    let mut obs_by_unitig: HashMap<u32, Vec<&UnitigLibraryObservation>> = HashMap::new();
    for obs in observations {
        obs_by_unitig.entry(obs.unitig_id).or_default().push(obs);
    }

    // Map unitig -> total support count & Tier 1 support check
    let unitig_total_support = |u: u32| -> u64 {
        obs_by_unitig
            .get(&u)
            .map(|v| v.iter().map(|o| o.support_count).sum())
            .unwrap_or_else(|| cdbg.unitig_colors(u).len() as u64)
    };

    let unitig_has_tier1 = |u: u32| -> bool {
        if let Some(obs_list) = obs_by_unitig.get(&u) {
            for o in obs_list {
                if let Some(lib) = lib_map.get(o.library_id.as_str()) {
                    if lib.assay_tier == AssayTier::T1HapAsm && o.support_count > 0 {
                        return true;
                    }
                }
            }
        }
        // Also check color_names for `:H` phased Tier 1 tags
        for &cid in cdbg.unitig_colors(u) {
            if let Some(cname) = cdbg.color_names.get(cid as usize) {
                let ind_part = cname.split(':').next().unwrap_or(cname);
                if tier1_ind_set.contains(ind_part) {
                    return true;
                }
            }
        }
        false
    };

    let mut removed: HashSet<u32> = HashSet::new();

    // 1. Dead-end tip clipping
    let max_tip_len = cfg.max_tip_len_bp.unwrap_or(2 * cdbg.k);
    let mut clipped_tips = Vec::new();
    for u in 0..cdbg.num_unitigs as u32 {
        let len = cdbg.unitig_len(u);
        if len > max_tip_len {
            continue;
        }
        let plus_deg = cdbg.unitig_links_oriented(u, Orientation::Plus).count();
        let minus_deg = cdbg.unitig_links_oriented(u, Orientation::Minus).count();
        // A true tip has degree 0 on one end and >=1 link on the other end whose neighbor
        // has another continuing branch (sibling degree >= 2).
        let is_dead_end = (plus_deg == 0 && minus_deg > 0) || (minus_deg == 0 && plus_deg > 0);
        if !is_dead_end {
            continue;
        }
        let anchor_has_sibling = if plus_deg == 0 {
            cdbg.unitig_links_oriented(u, Orientation::Minus)
                .any(|l| cdbg.unitig_links_oriented(l.to_unitig, l.to_orient.flip()).count() >= 2)
        } else {
            cdbg.unitig_links_oriented(u, Orientation::Plus)
                .any(|l| cdbg.unitig_links_oriented(l.to_unitig, l.to_orient.flip()).count() >= 2)
        };
        if anchor_has_sibling && !unitig_has_tier1(u) && unitig_total_support(u) <= cfg.max_tip_support {
            clipped_tips.push(u);
            removed.insert(u);
        }
    }

    // 2. Chaotic braid pruning
    let snarls: Vec<SnarlBoundary> = find_snarls(cdbg, 128);
    let mut pruned_braid_unitigs = Vec::new();
    for s in &snarls {
        let active_internals: Vec<u32> = s
            .internal_unitigs
            .iter()
            .copied()
            .filter(|u| !removed.contains(u))
            .collect();
        if active_internals.len() > cfg.max_braid_branches {
            // Check if most internal unitigs are short, interwoven, low-support spurs
            let short_low: Vec<u32> = active_internals
                .iter()
                .copied()
                .filter(|&u| {
                    cdbg.unitig_len(u) <= cfg.max_braid_unitig_len_bp
                        && !unitig_has_tier1(u)
                        && unitig_total_support(u) <= cfg.max_tip_support
                })
                .collect();
            if short_low.len() >= cfg.max_braid_branches {
                // Keep at least the highest-support internal unitig connecting entry->exit
                let best_u = active_internals
                    .iter()
                    .copied()
                    .max_by_key(|&u| (unitig_total_support(u), cdbg.unitig_len(u)));
                for u in short_low {
                    if Some(u) != best_u && removed.insert(u) {
                        pruned_braid_unitigs.push(u);
                    }
                }
            }
        }
    }

    // 3. Within-library Poisson / Beta-Binomial bubble LRT (SFS-preserving!)
    let mut branch_lrts = Vec::new();
    let mut pruned_error_branches = Vec::new();
    let mut preserved_singleton_branches = Vec::new();
    let mut tested_branches: HashSet<u32> = HashSet::new();

    for s in &snarls {
        let active_branches: Vec<u32> = s
            .internal_unitigs
            .iter()
            .copied()
            .filter(|u| !removed.contains(u))
            .collect();
        if active_branches.len() < 2 {
            continue;
        }

        // Compute total depth per library across branches of this bubble
        let mut lib_locus_depth: HashMap<String, u64> = HashMap::new();
        for &b in &active_branches {
            if let Some(obs_list) = obs_by_unitig.get(&b) {
                for o in obs_list {
                    *lib_locus_depth.entry(o.library_id.as_str().to_string()).or_insert(0) +=
                        o.support_count;
                }
            }
        }

        for &b in &active_branches {
            if !tested_branches.insert(b) {
                continue;
            }
            let tier1 = unitig_has_tier1(b);
            let mut max_2dll = if tier1 { f64::INFINITY } else { f64::NEG_INFINITY };
            let mut best_lib: Option<LibraryId> = None;
            let mut supporting_inds: BTreeSet<String> = BTreeSet::new();

            if let Some(obs_list) = obs_by_unitig.get(&b) {
                for o in obs_list {
                    let Some(lib) = lib_map.get(o.library_id.as_str()) else {
                        continue;
                    };
                    if !lib.assay_tier.allows_cdbg_discovery() {
                        continue;
                    }
                    let ind_id = sample_to_ind.get(lib.sample_id.as_str()).copied();
                    let ploidy = ind_id
                        .and_then(|id| ind_map.get(id))
                        .map(|r| r.ploidy)
                        .unwrap_or(2);
                    let n_tot = o
                        .locus_total_depth
                        .unwrap_or_else(|| lib_locus_depth.get(lib.library_id.as_str()).copied().unwrap_or(o.support_count));
                    let two_dll = if lib.assay_tier == AssayTier::T1HapAsm && o.support_count > 0 {
                        f64::INFINITY
                    } else {
                        within_library_bubble_lrt(
                            o.support_count,
                            n_tot,
                            lib.mu_depth,
                            lib.error_rate,
                            lib.overdispersion_phi,
                            ploidy,
                        )
                    };
                    if two_dll > max_2dll {
                        max_2dll = two_dll;
                        best_lib = Some(lib.library_id.clone());
                    }
                    if two_dll >= cfg.lrt_chi2_threshold {
                        if let Some(id) = ind_id {
                            supporting_inds.insert(id.to_string());
                        }
                    }
                }
            }

            // If no explicit depth observations were provided for this graph, preserve Tier 1/color branches
            let has_obs = obs_by_unitig.contains_key(&b);
            let retained = if !has_obs {
                tier1 || !cdbg.unitig_colors(b).is_empty()
            } else {
                tier1 || max_2dll >= cfg.lrt_chi2_threshold
            };

            if retained {
                let n_colors = cdbg.unitig_colors(b).len();
                if supporting_inds.len() == 1 || (!has_obs && n_colors == 1) {
                    preserved_singleton_branches.push(b);
                }
            } else if removed.insert(b) {
                pruned_error_branches.push(b);
            }

            branch_lrts.push(BubbleBranchLrtResult {
                unitig_id: b,
                max_two_delta_ll: max_2dll,
                best_library_id: best_lib,
                supported_by_tier1: tier1,
                num_supporting_individuals: supporting_inds.len(),
                retained,
            });
        }
    }

    // 4. Upper-tail collapsed-paralog filter (quarantine, do not delete!)
    let mut rbh_by_bubble: HashMap<(u32, u32), Vec<&BubbleReadBackedHapObs>> = HashMap::new();
    for obs in read_backed_haps {
        rbh_by_bubble
            .entry((obs.entry_unitig, obs.exit_unitig))
            .or_default()
            .push(obs);
    }

    let mut quarantined_paralogs = Vec::new();
    let mut quarantined_unitigs = HashSet::new();

    for s in &snarls {
        let active_branches: Vec<u32> = s
            .internal_unitigs
            .iter()
            .copied()
            .filter(|u| !removed.contains(u))
            .collect();
        if active_branches.len() < 2 {
            continue;
        }

        // Per-individual allele depth across branches at this bubble
        // Map individual_id -> Vec<(branch_idx, count, expected_mu, ploidy)>
        let mut ind_branch_counts: BTreeMap<String, (Vec<u64>, f64, u8)> = BTreeMap::new();
        let mut depth_ratios = Vec::new();

        for (b_idx, &b) in active_branches.iter().enumerate() {
            if let Some(obs_list) = obs_by_unitig.get(&b) {
                for o in obs_list {
                    let Some(lib) = lib_map.get(o.library_id.as_str()) else {
                        continue;
                    };
                    if !lib.assay_tier.allows_cdbg_discovery() || lib.mu_depth <= 0.0 {
                        continue;
                    }
                    let Some(&ind_id) = sample_to_ind.get(lib.sample_id.as_str()) else {
                        continue;
                    };
                    let ploidy = ind_map.get(ind_id).map(|r| r.ploidy).unwrap_or(2);
                    let entry = ind_branch_counts
                        .entry(ind_id.to_string())
                        .or_insert_with(|| (vec![0u64; active_branches.len()], 0.0, ploidy));
                    entry.0[b_idx] += o.support_count;
                    if o.locus_total_depth.is_some() {
                        entry.1 = lib.mu_depth;
                    } else {
                        entry.1 = lib.mu_depth;
                    }
                }
            }
        }

        let mut n_genotyped = 0usize;
        let mut n_het = 0usize;
        let mut allele_totals = vec![0.0f64; active_branches.len()];
        let mut total_alleles_called = 0.0f64;

        for (counts, mu, ploidy) in ind_branch_counts.values() {
            let tot: u64 = counts.iter().sum();
            if *mu > 0.0 && tot > 0 {
                depth_ratios.push(tot as f64 / *mu);
            }
            // Call present alleles (>= max(2, 0.15 * tot))
            let min_call = ((tot as f64) * 0.15).max(2.0) as u64;
            let present: Vec<usize> = counts
                .iter()
                .enumerate()
                .filter(|(_, &c)| c >= min_call)
                .map(|(i, _)| i)
                .collect();
            if present.is_empty() {
                continue;
            }
            if *ploidy == 2 {
                n_genotyped += 1;
                if present.len() >= 2 {
                    n_het += 1;
                    // For HWE, allocate 1 copy each to top 2 alleles
                    let mut ranked: Vec<(usize, u64)> =
                        present.iter().map(|&i| (i, counts[i])).collect();
                    ranked.sort_by(|a, b| b.1.cmp(&a.1));
                    allele_totals[ranked[0].0] += 1.0;
                    allele_totals[ranked[1].0] += 1.0;
                } else {
                    allele_totals[present[0]] += 2.0;
                }
                total_alleles_called += 2.0;
            }
        }

        let mean_depth_ratio = if depth_ratios.is_empty() {
            1.0
        } else {
            depth_ratios.iter().sum::<f64>() / depth_ratios.len() as f64
        };

        let (obs_het, exp_het, fis, hwe_chi2) = if n_genotyped >= cfg.paralog_min_genotyped_individuals
            && total_alleles_called > 0.0
        {
            let h_obs = n_het as f64 / n_genotyped as f64;
            let sum_p2: f64 = allele_totals
                .iter()
                .map(|&c| {
                    let p = c / total_alleles_called;
                    p * p
                })
                .sum();
            let h_exp = (1.0 - sum_p2).max(1e-9);
            let fis = 1.0 - (h_obs / h_exp);
            let exp_het_cnt = h_exp * n_genotyped as f64;
            let exp_hom_cnt = (1.0 - h_exp) * n_genotyped as f64;
            let obs_hom = (n_genotyped - n_het) as f64;
            let chi2 = if exp_het_cnt > 1e-6 && exp_hom_cnt > 1e-6 {
                (n_het as f64 - exp_het_cnt).powi(2) / exp_het_cnt
                    + (obs_hom - exp_hom_cnt).powi(2) / exp_hom_cnt
            } else {
                0.0
            };
            (h_obs, h_exp, fis, chi2)
        } else {
            (0.0, 0.0, 0.0, 0.0)
        };

        // Check > p_i read-backed haplotypes per individual
        let mut max_rbh = 0u16;
        let mut max_ploidy_violated = 2u8;
        let mut rbh_excess = false;
        for key in [(s.entry_unitig, s.exit_unitig), (s.exit_unitig, s.entry_unitig)] {
            if let Some(list) = rbh_by_bubble.get(&key) {
                for obs in list {
                    let ploidy = ind_map
                        .get(obs.individual_id.as_str())
                        .map(|r| r.ploidy)
                        .unwrap_or(2);
                    if obs.num_read_backed_haplotypes > max_rbh {
                        max_rbh = obs.num_read_backed_haplotypes;
                        max_ploidy_violated = ploidy;
                    }
                    if obs.num_read_backed_haplotypes > ploidy as u16 {
                        rbh_excess = true;
                    }
                }
            }
        }

        let mut reasons = Vec::new();
        if !depth_ratios.is_empty() && mean_depth_ratio > cfg.paralog_depth_ratio_threshold {
            reasons.push(ParalogFlagReason::ExcessTotalDepth);
        }
        if n_genotyped >= cfg.paralog_min_genotyped_individuals
            && fis < cfg.paralog_min_fis
            && hwe_chi2 >= cfg.paralog_hwe_chi2_threshold
        {
            reasons.push(ParalogFlagReason::SevereHweHetExcess);
        }
        if rbh_excess {
            reasons.push(ParalogFlagReason::ExcessReadBackedHaplotypes);
        }

        if !reasons.is_empty() {
            for &b in &active_branches {
                quarantined_unitigs.insert(b);
            }
            quarantined_paralogs.push(QuarantinedParalog {
                entry_unitig: s.entry_unitig,
                exit_unitig: s.exit_unitig,
                branch_unitigs: active_branches,
                mean_depth_ratio,
                observed_het_rate: obs_het,
                expected_het_rate: exp_het,
                fis,
                hwe_chi2,
                max_read_backed_haps: max_rbh,
                max_ploidy: max_ploidy_violated,
                reasons,
            });
        }
    }

    let (cleaned_cdbg, cleaned_to_orig_unitig) = rebuild_filtered_cdbg(cdbg, &removed);

    // Remap quarantined_unitigs into cleaned_cdbg unitig ID space as well as preserving original?
    // Let's provide cleaned_cdbg IDs in quarantined_unitigs so downstream consumers of cleaned_cdbg
    // can check `quarantined_unitigs.contains(&u)` directly!
    let mut orig_to_cleaned: HashMap<u32, u32> = HashMap::new();
    for (new_u, &orig_u) in cleaned_to_orig_unitig.iter().enumerate() {
        orig_to_cleaned.insert(orig_u, new_u as u32);
    }
    let cleaned_quarantined: HashSet<u32> = quarantined_unitigs
        .iter()
        .filter_map(|orig_u| orig_to_cleaned.get(orig_u).copied())
        .collect();

    GraphQcResult {
        cleaned_cdbg,
        clipped_tips,
        pruned_braid_unitigs,
        pruned_error_branches,
        preserved_singleton_branches,
        branch_lrts,
        quarantined_paralogs,
        quarantined_unitigs: cleaned_quarantined,
        discovery_cohort_mask,
        cleaned_to_orig_unitig,
    }
}

fn rebuild_filtered_cdbg(orig: &BidirectedCdbg, removed: &HashSet<u32>) -> (BidirectedCdbg, Vec<u32>) {
    let mut orig_to_new: HashMap<u32, u32> = HashMap::new();
    let mut new_to_orig = Vec::new();
    let mut seq_data = Vec::new();
    let mut seq_offsets = Vec::new();
    seq_offsets.push(0);
    let mut unitig_color_set_ids = Vec::new();
    let mut unitig_digests = Vec::new();

    for u in 0..orig.num_unitigs as u32 {
        if removed.contains(&u) {
            continue;
        }
        let new_u = new_to_orig.len() as u32;
        orig_to_new.insert(u, new_u);
        new_to_orig.push(u);
        let s = orig.unitig_seq(u);
        seq_data.extend_from_slice(s);
        seq_offsets.push(seq_data.len() as u64);
        unitig_color_set_ids.push(orig.unitig_color_set_ids[u as usize]);
        unitig_digests.push(orig.unitig_digests[u as usize]);
    }

    let num_unitigs = new_to_orig.len();
    let mut links = Vec::new();
    let mut link_offsets = Vec::with_capacity(num_unitigs + 1);
    link_offsets.push(0);

    for &orig_u in &new_to_orig {
        let mut ul: Vec<BidirectedLink> = orig
            .unitig_links(orig_u)
            .iter()
            .filter_map(|l| {
                orig_to_new.get(&l.to_unitig).map(|&to_u| BidirectedLink {
                    from_orient: l.from_orient,
                    to_unitig: to_u,
                    to_orient: l.to_orient,
                })
            })
            .collect();
        ul.sort();
        ul.dedup();
        links.extend_from_slice(&ul);
        link_offsets.push(links.len() as u64);
    }

    // Ensure color_sets remain intact
    let color_sets: Vec<ColorSetEntry> = orig
        .color_sets
        .iter()
        .map(|cs| {
            let bs = ColorBitset::from_colors(&cs.physical_colors);
            let digest_128 = bs.digest_128();
            ColorSetEntry {
                color_set_id: cs.color_set_id,
                digest_128,
                bitset: bs,
                physical_colors: cs.physical_colors.clone(),
            }
        })
        .collect();

    let cleaned = BidirectedCdbg {
        k: orig.k,
        num_unitigs,
        seq_data,
        seq_offsets,
        links,
        link_offsets,
        unitig_color_set_ids,
        unitig_digests,
        color_sets,
        color_names: orig.color_names.clone(),
    };
    (cleaned, new_to_orig)
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::SampleId;
    use arrg_kmer::{build_cdbg_in_memory, KmerIterU128};

    fn make_ind(id: &str, outgroup: bool) -> IndividualRecord {
        IndividualRecord {
            individual_id: IndividualId::new(id),
            taxon: "Cannabis".into(),
            population: "pop1".into(),
            ploidy: 2,
            sex_or_mating_type: None,
            is_outgroup: outgroup,
        }
    }

    fn make_sample(sid: &str, iid: &str) -> SampleRecord {
        SampleRecord {
            sample_id: SampleId::new(sid),
            individual_id: IndividualId::new(iid),
            collection_age_gen: 0.0,
            age_sd_gen: 0.0,
            tissue: None,
            voucher_id: None,
        }
    }

    fn make_lib(lid: &str, sid: &str, tier: AssayTier, mu: f64, err: f64) -> LibraryRecord {
        LibraryRecord {
            library_id: LibraryId::new(lid),
            sample_id: SampleId::new(sid),
            assay_tier: tier,
            data_path: "".into(),
            prep_type: "wgs".into(),
            mu_depth: mu,
            error_rate: err,
            overdispersion_phi: 0.02,
            contam_rate: 0.0,
            is_tier5_external: false,
        }
    }

    #[test]
    fn test_sfs_singleton_preserved_while_error_branch_pruned() {
        // Construct a 3-way bubble:
        // - ref branch (common)
        // - true singleton branch (carried by ind2 WGS at ~15x out of 30x, i.e. het!)
        // - sequencing error branch (carried at 1x out of 60x with error_rate = 0.01)
        let ref_s = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTCGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let singleton_s = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTTGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let error_s = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTAGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();

        let cdbg = build_cdbg_in_memory(
            11,
            &[
                (0, vec![ref_s.clone()]),
                (1, vec![singleton_s.clone()]),
                (2, vec![error_s.clone()]),
            ],
            vec!["ind1:U".into(), "ind2:U".into(), "ind3:U".into()],
        )
        .unwrap();

        // Find the unitig unique to singleton_s and the one unique to error_s
        let u_singleton = (0..cdbg.num_unitigs as u32)
            .find(|&u| cdbg.unitig_colors(u) == [1])
            .expect("singleton unitig");
        let u_error = (0..cdbg.num_unitigs as u32)
            .find(|&u| cdbg.unitig_colors(u) == [2])
            .expect("error unitig");
        let u_ref = (0..cdbg.num_unitigs as u32)
            .find(|&u| cdbg.unitig_colors(u) == [0])
            .expect("ref unitig");

        let inds = vec![
            make_ind("ind1", false),
            make_ind("ind2", false),
            make_ind("ind3", false),
            make_ind("ind_hist", false),
            make_ind("out1", true),
        ];
        let samples = vec![
            make_sample("s1", "ind1"),
            make_sample("s2", "ind2"),
            make_sample("s3", "ind3"),
            make_sample("s4", "ind_hist"),
            make_sample("s5", "out1"),
        ];
        let libs = vec![
            make_lib("lib1", "s1", AssayTier::T2ModernWgs, 30.0, 0.005),
            make_lib("lib2", "s2", AssayTier::T2ModernWgs, 30.0, 0.005),
            make_lib("lib3", "s3", AssayTier::T2ModernWgs, 60.0, 0.01),
            make_lib("lib4", "s4", AssayTier::T3HistoricWgs, 10.0, 0.02),
            make_lib("lib5", "s5", AssayTier::T1HapAsm, 30.0, 0.0001),
        ];

        let obs = vec![
            UnitigLibraryObservation {
                unitig_id: u_ref,
                library_id: LibraryId::new("lib1"),
                support_count: 30,
                locus_total_depth: Some(30),
            },
            UnitigLibraryObservation {
                unitig_id: u_singleton,
                library_id: LibraryId::new("lib2"),
                support_count: 15,
                locus_total_depth: Some(30),
            },
            UnitigLibraryObservation {
                unitig_id: u_error,
                library_id: LibraryId::new("lib3"),
                support_count: 1,
                locus_total_depth: Some(60),
            },
        ];

        let cfg = GraphQcConfig::default();
        let qc = run_graph_qc(&cdbg, &inds, &samples, &libs, &obs, &[], &cfg);

        assert!(qc.preserved_singleton_branches.contains(&u_singleton));
        assert!(qc.pruned_error_branches.contains(&u_error));
        assert!(!qc.pruned_error_branches.contains(&u_singleton));

        // Verify singleton k-mer survives in cleaned_cdbg while error k-mer is removed
        let cleaned_kmers = qc.cleaned_cdbg.all_canonical_kmers();
        let err_unique_kmer = KmerIterU128::new(cdbg.unitig_seq(u_error), cdbg.k)
            .next()
            .unwrap()
            .canonical;
        let sing_unique_kmer = KmerIterU128::new(cdbg.unitig_seq(u_singleton), cdbg.k)
            .next()
            .unwrap()
            .canonical;
        assert!(cleaned_kmers.contains(&sing_unique_kmer));
        assert!(!cleaned_kmers.contains(&err_unique_kmer));

        // Check discovery_cohort_mask excludes Tier 3 historic and outgroup
        assert_eq!(qc.discovery_cohort_mask.included_individuals.len(), 3);
        assert!(qc
            .discovery_cohort_mask
            .excluded_individuals
            .iter()
            .any(|(id, _)| id.as_str() == "ind_hist"));
        assert!(qc
            .discovery_cohort_mask
            .excluded_individuals
            .iter()
            .any(|(id, _)| id.as_str() == "out1"));
    }

    #[test]
    fn test_collapsed_paralog_quarantine_depth_hwe_and_rbh() {
        let s1 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTCGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let s2 = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTTGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let cdbg = build_cdbg_in_memory(
            11,
            &[(0, vec![s1]), (1, vec![s2])],
            vec!["h1".into(), "h2".into()],
        )
        .unwrap();

        let b0 = (0..cdbg.num_unitigs as u32)
            .find(|&u| cdbg.unitig_colors(u) == [0])
            .unwrap();
        let b1 = (0..cdbg.num_unitigs as u32)
            .find(|&u| cdbg.unitig_colors(u) == [1])
            .unwrap();
        let snarl = &find_snarls(&cdbg, 64)[0];

        let mut inds = Vec::new();
        let mut samples = Vec::new();
        let mut libs = Vec::new();
        let mut obs = Vec::new();
        for i in 0..8 {
            let iid = format!("ind{}", i);
            let sid = format!("sam{}", i);
            let lid = format!("lib{}", i);
            inds.push(make_ind(&iid, false));
            samples.push(make_sample(&sid, &iid));
            libs.push(make_lib(&lid, &sid, AssayTier::T2ModernWgs, 30.0, 0.005));
            // Every individual is 30x + 30x = 60x total (2x expected depth AND 100% heterozygous!)
            obs.push(UnitigLibraryObservation {
                unitig_id: b0,
                library_id: LibraryId::new(&lid),
                support_count: 30,
                locus_total_depth: Some(60),
            });
            obs.push(UnitigLibraryObservation {
                unitig_id: b1,
                library_id: LibraryId::new(&lid),
                support_count: 30,
                locus_total_depth: Some(60),
            });
        }

        let rbh = vec![BubbleReadBackedHapObs {
            entry_unitig: snarl.entry_unitig,
            exit_unitig: snarl.exit_unitig,
            individual_id: IndividualId::new("ind0"),
            num_read_backed_haplotypes: 3, // > diploid ploidy=2
        }];

        let qc = run_graph_qc(
            &cdbg,
            &inds,
            &samples,
            &libs,
            &obs,
            &rbh,
            &GraphQcConfig::default(),
        );
        assert_eq!(qc.quarantined_paralogs.len(), 1);
        let q = &qc.quarantined_paralogs[0];
        assert!(q.reasons.contains(&ParalogFlagReason::ExcessTotalDepth));
        assert!(q.reasons.contains(&ParalogFlagReason::SevereHweHetExcess));
        assert!(q
            .reasons
            .contains(&ParalogFlagReason::ExcessReadBackedHaplotypes));
        assert!(!qc.quarantined_unitigs.is_empty());
    }

    #[test]
    fn test_tip_clipping_and_chaotic_braid_pruning() {
        // Main backbone + short dead-end tip on WGS library + 5-branch chaotic braid
        let backbone = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCATGCCTAGCTCGATCAGACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT".to_vec();
        let tip_seq = b"GCTAGCATGCTTAGCAATGCCGTACTTGACAGTCA".to_vec(); // terminates abruptly with 4bp spur after divergence
        let mut tip_spur = tip_seq[..30].to_vec();
        tip_spur.extend_from_slice(b"GGCCA"); // short dead-end tip <= 2*k

        // Build 5 distinct low-support parallel paths for chaotic braid
        let mut inputs = vec![(0u32, vec![backbone.clone()])];
        inputs.push((1u32, vec![tip_spur]));
        let mut color_names = vec!["ind0:H1".into(), "ind1:U".into()];
        let alts = [
            b"CAGTCATGCCTAGATCGA",
            b"CAGTCATGCCTAGCTCGT",
            b"CAGTCATGCCTAGTTCGG",
            b"CAGTCATGCCTAGGTCGC",
            b"CAGTCATGCCTGGCTCGA",
        ];
        for (idx, alt) in alts.iter().enumerate() {
            let mut s = b"GCTAGCATGCTTAGCAATGCCGTACTTGAC".to_vec();
            s.extend_from_slice(*alt);
            s.extend_from_slice(b"GACTCATGGTGGATCCGATACCAGGTCTAGATGCAACGT");
            let cid = (idx + 2) as u32;
            inputs.push((cid, vec![s]));
            color_names.push(format!("err{}:U", idx));
        }

        let cdbg = build_cdbg_in_memory(11, &inputs, color_names).unwrap();
        let inds = vec![make_ind("ind0", false), make_ind("ind1", false)];
        let samples = vec![make_sample("s0", "ind0"), make_sample("s1", "ind1")];
        let libs = vec![
            make_lib("l0", "s0", AssayTier::T1HapAsm, 30.0, 0.0001),
            make_lib("l1", "s1", AssayTier::T2ModernWgs, 30.0, 0.01),
        ];

        // Tip has 1 support count -> clipped; braid spurs have 1 color -> pruned
        let qc = run_graph_qc(&cdbg, &inds, &samples, &libs, &[], &[], &GraphQcConfig::default());
        assert!(
            !qc.clipped_tips.is_empty() || !qc.pruned_braid_unitigs.is_empty(),
            "expected dead-end tip or chaotic braid unitigs pruned"
        );
        assert!(qc.cleaned_cdbg.num_unitigs < cdbg.num_unitigs);
    }
}
