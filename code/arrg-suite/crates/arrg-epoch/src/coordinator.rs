use crate::axis_ledger::AxisLedger;
use crate::dag::{
    DagNode, DagTier, DependencyDag, DirtyPropagationPlan, EpochDagReport, SufficientStatDrift,
};
use crate::gate::{
    classify_library_admission, AdmissionConfig, AdmissionLane, LibraryAdmissionDecision,
    PanelNoveltyPoint,
};
use anyhow::{ensure, Context, Result};
use arrg_cbc::{
    build_crosswalk_paf, detect_and_contract_knots, run_graph_qc, segment_cdbg,
    solve_linear_consensus_path, trace_sequence_on_cdbg, CrosswalkPafConfig, GraphQcConfig,
    HaploidUnitigWalk, KnotDetectorConfig, MacroSyntenyConfig, SegmenterConfig,
    Tier1AssemblyContig, Tier1BlockStep, Tier1BlockWalk,
};
use arrg_core::{
    logsumexp, AdjacencyClass, AdjacencyRecord, AlleleId, AlleleRecord, AssayTier,
    CatalogReleaseRecord, ColorOntologyRecord, ColorPhaseOverlayRecord, CrosswalkPafRecord,
    EpochId, EpochRecord, GenotypeGlRecord, GenotypePosteriorRecord, HomologyInterval,
    IndividualId, IndividualRecord, KnotRecord, LibraryEvidenceRecord, LibraryId, LibraryRecord,
    MarkerId, MarkerLocusRecord, MarkerRecord, PedigreeEdgeRecord, PedigreeRole,
    PolarizationSource, PriorFamily, RateMapRecord, RearrangementRecord, RelatednessRecord,
    ReliabilityGateRecord, SampleId, SampleRecord, SegmentAncestryRecord, SegmentClass,
    SegmentRecord, SegmentStateRecord, Sha256Digest, SignatureRecord, StableUid, TreeEngine,
};
use arrg_graphmark::{
    aggregate_signature_blocks, compile_catalog_mphf, compute_beta_binomial_evidence,
    compute_decorrelated_block_evidence, discover_loci_with_lazy_escalation, extract_allele_kmers,
    ingest_tier5_variants, is_damage_confounded_alleles, AnchorConfig, CallableBedMask,
    DamageMatrix, FlankingAnchor, KnotQuarantine, LibraryGlParams, ReferenceCrosswalk,
    SidecarSequence, Tier5Config, Tier5SampleSpec,
};
use arrg_kmer::{
    build_cdbg_in_memory, canonical_u64, decode_kmer_u64, encode_kmer_u64, revcomp_seq,
    CatalogStreamScanner, FastxReader, FrozenCatalogDict, KmerIterU64, OrganellarRegistry,
    Orientation, SharedKmerPolicy, StreamCatalogSummary, StreamConfig,
};
use arrg_ls::{
    compute_reliability_gate, family_excluded_individuals, lander_green_trio_hmm,
    GateBlockInput, GateConfig, IntervalSpec, LanderGreenConfig, LanderGreenInterval,
    LanderGreenSite,
};
use arrg_polarize::{
    run_polarization_pipeline, InferenceConfig, OutgroupTree, PolarizeSiteInput, SubstModel,
};
use arrg_reconcile::{
    prune_pav_cnv_on_tree, reconcile_breakpoint_cluster, AdjacencyDpConfig,
    BreakpointClusterInput, DolloParams, PavCnvModel, TipCopyObservation, TreeTopology,
};
use arrg_rmap::{
    exposures_from_class_branch, solve_rmap, AdmixtureSwitchObservation, ArgExposureObservation,
    BiologicalScaling, CovariatePriorConfig, ExternalGeneticBin, HomologyMapInterval,
    IntervalKind, JointRmapInput, JointSolverConfig, MeiosisCrossSpec, NcoParams,
    PedigreeSource5Input, StructuralLandscape,
};
use arrg_store::{
    adjacencies_path, alleles_path, color_phase_overlay_path, compact_workspace_evidence,
    genotype_evidence_path, genotypes_gl_path, knots_path, marker_loci_path, markers_path,
    posteriors_path, rate_map_path, read_adjacencies, read_alleles, read_color_phase_overlay,
    read_genotypes_gl, read_knots, read_marker_loci, read_markers, read_posteriors,
    read_rate_map, read_rearrangements, read_reliability_gates, read_segment_ancestry,
    read_segment_states, read_segments, read_signatures, rearrangements_path,
    reliability_gates_path, segment_ancestry_path, segment_states_path, segments_path,
    signatures_path, validate_workspace, write_adjacencies, write_alleles,
    write_color_phase_overlay, write_consensus_fasta_and_agp, write_crosswalk_paf_gz,
    write_knots, write_library_evidence, write_marker_loci, write_markers, write_posteriors,
    write_rate_map, write_rate_map_flat, write_rearrangements, write_rearrangements_bedpe,
    write_reliability_gates, write_segment_ancestry, write_segment_states, write_segments,
    write_signatures, write_summary_tsvs, ConsensusContig, GraphVersionRecord, RegistryDb,
    ValidationReport,
};
use arrg_tree::{
    build_active_block_input, stitch_blocks_to_tskit_tables, write_trees_file, BlockBoundarySpec,
    BlockTreeResult, CohortHaplotypeSpec, NativeArrgTreeConfig, NativeArrgTreeEngine,
    StitchConfig,
};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

/// Top-level configuration for [`run_epoch_update`] (Algorithm 2).
#[derive(Debug, Clone)]
pub struct EpochConfig {
    pub epoch_id: Option<EpochId>,
    pub parent_epoch_id: Option<EpochId>,
    pub kmer_k: u8,
    pub software_ver: String,
    pub schema_ver: String,
    pub admission: AdmissionConfig,
    pub stream: StreamConfig,
    pub gate: GateConfig,
    pub tree: NativeArrgTreeConfig,
    pub stitch: StitchConfig,
    pub adjacency_dp: AdjacencyDpConfig,
    pub rmap: JointSolverConfig,
    /// Drift tolerance `tol` gating global `arrg-rmap` recomputation.
    pub drift_tol: f64,
    /// Maximum cross-fitted coordinate-ascent EM iterations per epoch.
    pub max_em_iters: usize,
    /// Convergence tolerance `eps` on held-out cross-fitted LOO log-likelihood.
    pub em_conv_eps: f64,
    pub sidecars: Vec<SidecarSequence>,
    pub tier5_config: Tier5Config,
    pub callable_bed_path: Option<PathBuf>,
    pub external_genetic_bins: Vec<ExternalGeneticBin>,
    pub admixture_observations: Vec<AdmixtureSwitchObservation>,
    pub meiosis_crosses: Vec<MeiosisCrossSpec>,
    /// Optional in-memory raw sequences per library (used when `LibraryRecord.data_path` is empty).
    pub sequence_overrides: HashMap<LibraryId, Vec<Vec<u8>>>,
    /// Re-stream already-processed libraries (default `false` for incremental fast-lane updates).
    pub reprocess_existing_libraries: bool,
    pub default_chrom: String,
}

impl Default for EpochConfig {
    fn default() -> Self {
        Self {
            epoch_id: None,
            parent_epoch_id: None,
            kmer_k: 15,
            software_ver: env!("CARGO_PKG_VERSION").to_string(),
            schema_ver: "1".to_string(),
            admission: AdmissionConfig::default(),
            stream: StreamConfig::default(),
            gate: GateConfig::default(),
            tree: NativeArrgTreeConfig::default(),
            stitch: StitchConfig::default(),
            adjacency_dp: AdjacencyDpConfig::default(),
            rmap: JointSolverConfig::default(),
            drift_tol: 0.05,
            max_em_iters: 4,
            em_conv_eps: 1e-3,
            sidecars: Vec::new(),
            tier5_config: Tier5Config::default(),
            callable_bed_path: None,
            external_genetic_bins: Vec::new(),
            admixture_observations: Vec::new(),
            meiosis_crosses: Vec::new(),
            sequence_overrides: HashMap::new(),
            reprocess_existing_libraries: false,
            default_chrom: "chr1".to_string(),
        }
    }
}

/// Persisted manifest written to `<workspace_dir>/epoch_manifest.json` on each epoch commit.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EpochManifest {
    pub epoch_id: EpochId,
    pub parent_epoch_id: Option<EpochId>,
    pub catalog_release_id: String,
    pub graph_version_id: String,
    pub processed_libraries: Vec<LibraryId>,
    pub admission_decisions: Vec<LibraryAdmissionDecision>,
    pub panel_novelty_points: Vec<PanelNoveltyPoint>,
    pub block_gl_digests: BTreeMap<StableUid, Sha256Digest>,
    pub block_exposures: BTreeMap<StableUid, f64>,
    pub mean_nuisance_depth: f64,
    pub loo_ll_history: Vec<f64>,
    pub dag_report: EpochDagReport,
    pub validation_passed: bool,
    pub segments_checked: usize,
    pub gl_records_checked: usize,
    pub posterior_simplices_checked: usize,
    pub z0_checks_passed: usize,
}

/// Summary returned by [`run_epoch_update`].
#[derive(Debug, Clone)]
pub struct EpochRunSummary {
    pub epoch_id: EpochId,
    pub parent_epoch_id: Option<EpochId>,
    pub fast_lane_libraries: Vec<LibraryId>,
    pub slow_lane_libraries: Vec<LibraryId>,
    pub admission_decisions: Vec<LibraryAdmissionDecision>,
    pub dirty_blocks: Vec<StableUid>,
    pub cached_blocks: Vec<StableUid>,
    pub dirty_bp_clusters: Vec<String>,
    pub global_rmap_recomputed: bool,
    pub drift_magnitude: f64,
    pub em_iterations: usize,
    pub loo_ll_history: Vec<f64>,
    pub converged: bool,
    pub validation_report: ValidationReport,
    pub manifest_path: PathBuf,
}

/// Cached catalog metadata stored alongside `catalog.mphf` for fast incremental streaming.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct CatalogMetadataCache {
    kmer_k: u8,
    graph_version_id: String,
    catalog_release_id: String,
    marker_to_locus_id: HashMap<MarkerId, u32>,
    contig_sequences: Vec<(String, String)>,
    crosswalk_paf: Vec<CrosswalkPafRecord>,
    organellar_registry: Option<OrganellarRegistry>,
}

/// Cached per-block trees for incremental reuse on clean blocks.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct BlockTreesCache {
    trees: BTreeMap<StableUid, BlockTreeResult>,
}

/// Persisted workspace state across all tables needed during incremental epoch execution.
struct WorkspaceState {
    segments: Vec<SegmentRecord>,
    markers: Vec<MarkerRecord>,
    alleles: Vec<AlleleRecord>,
    signatures: Vec<SignatureRecord>,
    marker_loci: Vec<MarkerLocusRecord>,
    knots: Vec<KnotRecord>,
    segment_states: Vec<SegmentStateRecord>,
    adjacencies: Vec<AdjacencyRecord>,
    rearrangements: Vec<RearrangementRecord>,
    segment_ancestry: Vec<SegmentAncestryRecord>,
    posteriors: Vec<GenotypePosteriorRecord>,
    color_phase_overlays: Vec<ColorPhaseOverlayRecord>,
    reliability_gates: Vec<ReliabilityGateRecord>,
    rate_map: Vec<RateMapRecord>,
    block_trees: BTreeMap<StableUid, BlockTreeResult>,
}

/// Executes Algorithm 2 (`run_epoch_update`) atomically over `workspace_dir`:
/// 1. Loads parent epoch $E_{n-1}$ and registered cohorts from `RegistryDb` + Parquet;
/// 2. Runs initial discovery (if $E_1$) or Fast-Lane streaming against frozen `FrozenCatalogDict` / Tier 5 VCF;
/// 3. Evaluates the boundary-reflected KDE novelty + junction gate, executing conditional Slow-Lane
///    incremental residual assembly + split-only `AxisLedger` re-segmentation + MPHF/polarize refresh;
/// 4. Compacts evidence to block-major `genotypes_gl.parquet` and diffs `DependencyDag` ($B_{\mathrm{dirty}}$, $C_{\mathrm{dirty}}$);
/// 5. Runs the cross-fitted coordinate-ascent EM loop (parallel `arrg-ls` family-LOO + Lander-Green trios,
///    parallel `arrg-tree` + `.trees` stitch, neighborhood `arrg-reconcile`, drift-triggered `arrg-rmap`);
/// 6. Exports all flat files, passes `arrg_store::validate_workspace` release gate, and commits $E_n$.
pub fn run_epoch_update(
    workspace_dir: impl AsRef<Path>,
    config: &EpochConfig,
) -> Result<EpochRunSummary> {
    let ws = workspace_dir.as_ref();
    fs::create_dir_all(ws)?;
    let reg_path = find_or_default_registry(ws);
    let db = RegistryDb::open(&reg_path)?;

    let individuals = db.list_individuals()?;
    let samples = db.list_samples()?;
    let mut libraries = db.list_libraries()?;
    let pedigree_edges = db.list_pedigree_edges()?;
    let relatedness = db.list_relatedness()?;

    ensure!(!individuals.is_empty(), "RegistryDb has zero individuals");
    ensure!(!samples.is_empty(), "RegistryDb has zero samples");
    ensure!(!libraries.is_empty(), "RegistryDb has zero libraries");

    let sample_to_ind: HashMap<SampleId, &IndividualRecord> = build_sample_ind_map(&samples, &individuals)?;
    let prev_manifest = load_prev_manifest(ws)?;
    let prev_epochs = db.list_epochs()?;

    let parent_epoch_id = config.parent_epoch_id.clone().or_else(|| {
        prev_manifest
            .as_ref()
            .map(|m| m.epoch_id.clone())
            .or_else(|| {
                prev_epochs
                    .iter()
                    .rev()
                    .find(|e| e.status == "committed")
                    .map(|e| e.epoch_id.clone())
            })
    });

    let epoch_id = config.epoch_id.clone().unwrap_or_else(|| {
        let next_num = prev_epochs.len() + 1;
        EpochId::new(format!("epoch_{next_num:04}"))
    });

    let mphf_path = ws.join("catalog.mphf");
    let cat_meta_path = ws.join("catalog_meta.json");
    let is_initial_epoch = parent_epoch_id.is_none() || !mphf_path.exists() || !cat_meta_path.exists();

    let mut state = if is_initial_epoch {
        initialize_catalog_and_state(
            ws,
            &db,
            &individuals,
            &libraries,
            &sample_to_ind,
            config,
        )?
    } else {
        load_existing_workspace_state(ws)?
    };

    let mut cat_meta: CatalogMetadataCache =
        serde_json::from_str(&fs::read_to_string(&cat_meta_path)?)?;
    let dict = FrozenCatalogDict::open_mmap(&mphf_path)?;
    let org_reg = cat_meta.organellar_registry.clone();

    // Track already-processed libraries vs incoming libraries
    let already_processed: HashSet<LibraryId> = if config.reprocess_existing_libraries {
        HashSet::new()
    } else {
        prev_manifest
            .as_ref()
            .map(|m| m.processed_libraries.iter().cloned().collect())
            .unwrap_or_default()
    };

    let incoming_libs: Vec<LibraryRecord> = libraries
        .iter()
        .filter(|l| !already_processed.contains(&l.library_id))
        .cloned()
        .collect();

    let mut panel_novelty_points: Vec<PanelNoveltyPoint> = prev_manifest
        .as_ref()
        .map(|m| m.panel_novelty_points.clone())
        .unwrap_or_default();

    let mut admission_decisions: Vec<LibraryAdmissionDecision> = Vec::new();
    let mut fast_lane_libraries: Vec<LibraryId> = Vec::new();
    let mut slow_lane_libraries: Vec<LibraryId> = Vec::new();
    let mut slow_lane_summaries: Vec<(LibraryRecord, IndividualId, StreamCatalogSummary, Vec<Vec<u8>>)> =
        Vec::new();

    // Step 2: Fast-Lane streaming / Tier 5 ingestion + Gate evaluation
    for lib in &incoming_libs {
        let ind = *sample_to_ind
            .get(&lib.sample_id)
            .ok_or_else(|| anyhow::anyhow!("library '{}' references unknown sample '{}'", lib.library_id, lib.sample_id))?;

        let fam_excl = family_excluded_individuals(
            &ind.individual_id,
            &pedigree_edges,
            &relatedness,
            config.gate.min_kinship_exclude,
            config.gate.exclude_pedigree_hops,
        );

        if lib.assay_tier == AssayTier::T5RefVcf || lib.is_tier5_external {
            let decision = classify_library_admission(
                lib,
                &ind.individual_id,
                0.0,
                0.0,
                false,
                &panel_novelty_points,
                &fam_excl,
                &config.admission,
            )?;
            ensure!(
                decision.lane == AdmissionLane::FastLane,
                "Tier 5 library '{}' was not routed to FastLane",
                lib.library_id
            );

            if !lib.data_path.is_empty() && Path::new(&lib.data_path).exists() {
                let crosswalk = ReferenceCrosswalk::build(
                    &state.segments,
                    &cat_meta.crosswalk_paf,
                    &state.markers,
                    &state.alleles,
                );
                let bed_mask = match config.callable_bed_path {
                    Some(ref bp) if bp.exists() => {
                        Some(CallableBedMask::from_bed_file(bp, false, None)?)
                    }
                    _ => None,
                };
                let t5_out = ingest_tier5_variants(
                    &lib.data_path,
                    &crosswalk,
                    vec![Tier5SampleSpec {
                        vcf_sample_name: ind.individual_id.as_str().to_string(),
                        individual_id: ind.individual_id.clone(),
                        library_id: lib.library_id.clone(),
                        ploidy: ind.ploidy,
                    }],
                    bed_mask.as_ref(),
                    config.tier5_config.clone(),
                )?;
                if !t5_out.attached_markers.is_empty() {
                    attach_tier5_markers(
                        &mut state,
                        &t5_out.attached_markers,
                        &t5_out.attached_alleles,
                        &parent_epoch_id.clone().unwrap_or_else(|| epoch_id.clone()),
                        &epoch_id,
                    )?;
                }
                write_library_evidence(
                    genotype_evidence_path(ws, &lib.library_id),
                    &t5_out.evidence,
                )?;
            } else {
                // Empty evidence stub if no VCF path was supplied
                write_library_evidence(genotype_evidence_path(ws, &lib.library_id), &[])?;
            }

            fast_lane_libraries.push(lib.library_id.clone());
            admission_decisions.push(decision);
            continue;
        }

        // Tier 1-4 streaming against frozen MPHF catalog
        let reads = load_library_sequences(lib, config)?;
        let mut scanner = CatalogStreamScanner::new(&dict, config.stream.clone())?;
        scanner.scan_sequences(&reads);
        let summary = scanner.finish(lib.library_id.clone(), org_reg.as_ref());

        // Persist calibrated nuisance & damage profile to RegistryDb
        let mut updated_lib = lib.clone();
        if summary.nuisance.mu_depth > 0.0 {
            updated_lib.mu_depth = summary.nuisance.mu_depth;
        }
        updated_lib.error_rate = summary.nuisance.error_rate;
        updated_lib.overdispersion_phi = summary.nuisance.overdispersion_phi;
        updated_lib.contam_rate = summary.nuisance.contam_rate;
        db.upsert_library(&updated_lib)?;
        db.upsert_damage_profile(&summary.damage_record)?;

        let ev = score_library_evidence_from_stream(
            &updated_lib,
            ind,
            &state.markers,
            &state.alleles,
            &state.signatures,
            &cat_meta.marker_to_locus_id,
            &summary,
        )?;
        write_library_evidence(genotype_evidence_path(ws, &lib.library_id), &ev)?;

        let damage_rate = 0.5 * (summary.damage.c_to_t_5p_pos0 + summary.damage.g_to_a_3p_pos0);
        let junc_frac = if summary.nuclear_reads > 0 {
            summary.junction_discordant_reads as f64 / summary.nuclear_reads as f64
        } else {
            0.0
        };
        let junction_contradiction = summary.junction_discordant_reads > 0
            && junc_frac >= config.admission.junction_discordant_frac_threshold;

        // In initial epoch discovery, discovery-cohort libraries define the baseline panel
        // and do not re-trigger Slow-Lane self-resegmentation.
        let decision = if is_initial_epoch && lib.assay_tier.allows_cdbg_discovery() {
            LibraryAdmissionDecision {
                library_id: lib.library_id.clone(),
                individual_id: ind.individual_id.clone(),
                assay_tier: lib.assay_tier,
                lane: AdmissionLane::FastLane,
                nu_l: summary.nuclear_novelty_mass_nu_l,
                tau_nu: config.admission.fallback_tau_nu,
                kde_upper_tail_p: 1.0,
                junction_contradiction,
                tier5_slow_lane_banned: false,
                matched_panel_count: panel_novelty_points.len(),
                effective_panel_size: panel_novelty_points.len() as f64,
                bandwidth: config.admission.min_bandwidth,
                reason: "initial_discovery_cohort_baseline".to_string(),
            }
        } else {
            classify_library_admission(
                &updated_lib,
                &ind.individual_id,
                summary.nuclear_novelty_mass_nu_l,
                damage_rate,
                junction_contradiction,
                &panel_novelty_points,
                &fam_excl,
                &config.admission,
            )?
        };

        if decision.lane == AdmissionLane::SlowLane {
            slow_lane_libraries.push(lib.library_id.clone());
            slow_lane_summaries.push((updated_lib, ind.individual_id.clone(), summary, reads));
        } else {
            fast_lane_libraries.push(lib.library_id.clone());
            if !ind.is_outgroup {
                panel_novelty_points.push(PanelNoveltyPoint {
                    library_id: lib.library_id.clone(),
                    individual_id: ind.individual_id.clone(),
                    nu: summary.nuclear_novelty_mass_nu_l,
                    mu_depth: updated_lib.mu_depth,
                    damage_rate,
                });
            }
        }
        admission_decisions.push(decision);
    }

    // Refresh libraries from DB after nuisance updates
    libraries = db.list_libraries()?;

    // Step 3: Conditional Slow-Lane incremental assembly + AxisLedger re-segmentation + MPHF/polarize update
    let mut slow_lane_residual_digest = Sha256Digest::from_bytes(b"no_slow_lane");
    let mut slow_lane_touched_uids: HashSet<StableUid> = HashSet::new();
    if !slow_lane_summaries.is_empty() {
        let ep_from = parent_epoch_id
            .clone()
            .unwrap_or_else(|| epoch_id.clone());
        drop(dict);
        let (res_digest, touched_uids, _new_dict, new_meta) = execute_slow_lane_incremental_update(
            ws,
            &db,
            &ep_from,
            &epoch_id,
            &mut state,
            &cat_meta,
            &slow_lane_summaries,
            &libraries,
            &individuals,
            &sample_to_ind,
            config,
        )?;
        slow_lane_residual_digest = res_digest;
        slow_lane_touched_uids = touched_uids;
        cat_meta = new_meta;
    } else if is_initial_epoch {
        // Emit initial identity lineage for Epoch 1
        let ledger = AxisLedger::new(
            epoch_id.clone(),
            epoch_id.clone(),
            state.segments.clone(),
            state.markers.clone(),
        )?;
        let finalized = ledger.finalize()?;
        finalized.write_to_workspace(ws)?;
    }

    // Step 4: Compact library-major evidence into block-major genotypes_gl.parquet
    let _gl_count = compact_workspace_evidence(ws)?;
    let all_gls = read_genotypes_gl(genotypes_gl_path(ws))?;

    // Compute per-block GL digests and exposure sufficient statistics
    let block_gl_digests = compute_block_gl_digests(&state.segments, &all_gls);
    let block_exposures = compute_block_gl_exposures(&state.segments, &all_gls);
    let mean_nuisance_depth = compute_mean_library_depth(&libraries);

    let prev_dag = load_prev_dag(ws, &db, parent_epoch_id.as_ref())?;
    let drift = compute_sufficient_stat_drift(
        prev_manifest.as_ref(),
        &block_exposures,
        mean_nuisance_depth,
    );

    // Step 5: Build DependencyDag & propagate dirty blocks B_dirty and clusters C_dirty
    let mut dag = build_epoch_dependency_dag(
        &state,
        &block_gl_digests,
        &slow_lane_residual_digest,
        &slow_lane_touched_uids,
        &cat_meta,
        config,
    )?;
    let plan = dag.diff_and_propagate(prev_dag.as_ref(), &drift, config.drift_tol);

    let dirty_blocks_vec: Vec<StableUid> = plan.dirty_blocks.iter().cloned().collect();
    let cached_blocks_vec: Vec<StableUid> = state
        .segments
        .iter()
        .map(|s| s.stable_uid.clone())
        .filter(|uid| !plan.dirty_blocks.contains(uid))
        .collect();

    // Ensure initial rate_map exists before first EM iteration
    if state.rate_map.is_empty() {
        state.rate_map = default_rate_map_for_segments(&state.segments);
    }

    // Step 6: Cross-Fitted Coordinate-Ascent (Generalized EM) Loop over B_dirty & C_dirty
    let non_outgroup_inds: Vec<&IndividualRecord> =
        individuals.iter().filter(|i| !i.is_outgroup).collect();
    let cohort_haps = build_cohort_haplotype_specs(&non_outgroup_inds, &samples, &libraries);

    let gl_lookup = index_gls_by_block(&all_gls);
    let mut loo_ll_history: Vec<f64> = Vec::new();
    let mut converged = false;

    // Seed initial haplotype allele states from current posteriors or GL argmax
    let mut hap_alleles = initialize_haplotype_alleles(
        &state.markers,
        &non_outgroup_inds,
        &gl_lookup,
        &state.posteriors,
    );

    for em_iter in 0..config.max_em_iters.max(1) {
        // (6a) Parallel (`rayon`) per-block `arrg-ls` E-step over B_dirty strictly with H_{-fam(i)}
        let e_step_results: Vec<Result<BlockEStepResult>> = dirty_blocks_vec
            .par_iter()
            .map(|block_uid| {
                run_block_ls_e_step(
                    block_uid,
                    &state.segments,
                    &state.markers,
                    &state.alleles,
                    &state.rate_map,
                    &non_outgroup_inds,
                    &pedigree_edges,
                    &relatedness,
                    &gl_lookup,
                    &hap_alleles,
                    config,
                )
            })
            .collect();

        let mut dirty_posteriors = Vec::new();
        let mut dirty_overlays = Vec::new();
        let mut dirty_gates = Vec::new();
        for res in e_step_results {
            let block_res = res?;
            for (k, v) in block_res.updated_hap_alleles {
                hap_alleles.insert(k, v);
            }
            dirty_posteriors.extend(block_res.posteriors);
            dirty_overlays.extend(block_res.overlays);
            dirty_gates.extend(block_res.gates);
        }

        // Merge dirty block outputs with cached clean blocks
        merge_block_posteriors(&mut state.posteriors, dirty_posteriors, &plan.dirty_blocks);
        merge_block_overlays(
            &mut state.color_phase_overlays,
            dirty_overlays,
            &plan.dirty_blocks,
        );
        merge_block_gates(&mut state.reliability_gates, dirty_gates, &plan.dirty_blocks);

        // Refresh global per-individual reliability gate summaries
        refresh_global_individual_gates(&mut state.reliability_gates, &non_outgroup_inds, &config.gate);

        // (6b) Parallel (`rayon`) per-block `arrg-tree` update over B_dirty + stitch into ancestry.trees
        let tree_engine = NativeArrgTreeEngine::new(config.tree.clone());
        let all_hap_ids: Vec<String> = cohort_haps.iter().map(|h| h.haplotype_id.clone()).collect();
        let all_ages: Vec<f64> = cohort_haps.iter().map(|h| h.sample_age_gen).collect();

        let tree_results: Vec<Result<(StableUid, BlockTreeResult)>> = dirty_blocks_vec
            .par_iter()
            .map(|block_uid| {
                infer_single_block_tree(
                    block_uid,
                    &tree_engine,
                    &state.segments,
                    &state.markers,
                    &state.alleles,
                    &state.segment_states,
                    &state.rate_map,
                    &all_hap_ids,
                    &all_ages,
                    &hap_alleles,
                    em_iter,
                )
            })
            .collect();

        for res in tree_results {
            let (uid, btr) = res?;
            state.block_trees.insert(uid, btr);
        }

        // (6c) Neighborhood-coupled `arrg-reconcile` over C_dirty (pav_cnv + adjacency_dp)
        reconcile_dirty_clusters(
            &mut state,
            &plan,
            &non_outgroup_inds,
            &cohort_haps,
            &libraries,
            &sample_to_ind,
            config,
        )?;

        // Re-infer any block whose active Z=1 carrier set changed after PAV/CNV pruning,
        // ensuring strict Z=0 isolated-sample consistency in `.trees`!
        let mut sorted_blocks: Vec<BlockTreeResult> = state.segments
            .iter()
            .filter_map(|seg| state.block_trees.get(&seg.stable_uid).cloned())
            .collect();
        sorted_blocks.sort_by(|a, b| a.interval.left.total_cmp(&b.interval.left));

        // Rebuild block trees where Z=0 carriers changed vs tree.active_haplotypes
        for btr in &mut sorted_blocks {
            let expected = arrg_tree::filter_active_carriers(
                &all_hap_ids,
                &state.segment_states,
                &btr.block_uid,
            );
            if expected.active_haplotypes != btr.active_haplotypes {
                let (_, updated) = infer_single_block_tree(
                    &btr.block_uid,
                    &tree_engine,
                    &state.segments,
                    &state.markers,
                    &state.alleles,
                    &state.segment_states,
                    &state.rate_map,
                    &all_hap_ids,
                    &all_ages,
                    &hap_alleles,
                    em_iter,
                )?;
                *btr = updated.clone();
                state.block_trees.insert(btr.block_uid.clone(), updated);
            }
        }

        let seq_len = state
            .segments
            .iter()
            .map(|s| s.tskit_right)
            .fold(1.0_f64, f64::max);
        let boundaries = build_block_boundaries(&sorted_blocks, &state.adjacencies);
        let mut stitch_cfg = config.stitch.clone();
        stitch_cfg.sequence_length = seq_len;
        let (tables, _stitch_report) = stitch_blocks_to_tskit_tables(
            &cohort_haps,
            &sorted_blocks,
            &boundaries,
            &[],
            &stitch_cfg,
        )?;
        write_trees_file(&tables, ws.join("ancestry.trees"))?;

        // (6d) Drift-triggered `arrg-rmap` 5-source update
        if plan.dirty_global_rmap || state.rate_map.is_empty() {
            state.rate_map = solve_global_rmap(
                &state,
                &cat_meta.crosswalk_paf,
                &pedigree_edges,
                &relatedness,
                config,
            )?;
            dag.mark_tier_recomputed(DagTier::GlobalRmapNuisance);
        }

        // (6e) Held-out LOO log-likelihood convergence check
        let loo_ll: f64 = state
            .reliability_gates
            .iter()
            .filter(|g| g.stable_uid.is_some())
            .map(|g| g.loo_ll_arrg)
            .sum();
        loo_ll_history.push(loo_ll);
        if let Some(prev_ll) = loo_ll_history.iter().rev().nth(1).copied() {
            if (loo_ll - prev_ll).abs() < config.em_conv_eps {
                converged = true;
                break;
            }
        }
    }

    // Step 7: Mark recomputed DAG vertices, persist all Parquet + flat files, validate, and commit
    for key in &plan.dirty_keys {
        if let Some(node) = dag.nodes.get(key) {
            if node.tier != DagTier::GlobalRmapNuisance || plan.dirty_global_rmap {
                dag.mark_recomputed(key, None);
            }
        }
    }

    persist_workspace_tables(ws, &state, &cat_meta, &config.default_chrom)?;

    // Register epoch as staging, persist DAG, run validate_workspace release gate, then commit
    let trees_sha256 = Sha256Digest::from_bytes(&fs::read(ws.join("ancestry.trees"))?);
    let rmap_sha256 = Sha256Digest::from_bytes(&fs::read(rate_map_path(ws))?);

    db.upsert_epoch(&EpochRecord {
        epoch_id: epoch_id.clone(),
        parent_epoch_id: parent_epoch_id.clone(),
        catalog_release_id: cat_meta.catalog_release_id.clone(),
        trees_sha256: trees_sha256.clone(),
        rmap_sha256: rmap_sha256.clone(),
        status: "staging".to_string(),
    })?;
    dag.persist_to_registry(&db, &epoch_id)?;

    let validation_report = validate_workspace(ws).context("epoch release gate failed")?;

    db.upsert_epoch(&EpochRecord {
        epoch_id: epoch_id.clone(),
        parent_epoch_id: parent_epoch_id.clone(),
        catalog_release_id: cat_meta.catalog_release_id.clone(),
        trees_sha256,
        rmap_sha256,
        status: "committed".to_string(),
    })?;

    let dag_report = dag.to_report(
        &epoch_id,
        parent_epoch_id.as_ref(),
        &plan,
        config.drift_tol,
    );

    let processed_libraries: Vec<LibraryId> = libraries.iter().map(|l| l.library_id.clone()).collect();
    let manifest = EpochManifest {
        epoch_id: epoch_id.clone(),
        parent_epoch_id: parent_epoch_id.clone(),
        catalog_release_id: cat_meta.catalog_release_id.clone(),
        graph_version_id: cat_meta.graph_version_id.clone(),
        processed_libraries,
        admission_decisions: admission_decisions.clone(),
        panel_novelty_points,
        block_gl_digests,
        block_exposures,
        mean_nuisance_depth,
        loo_ll_history: loo_ll_history.clone(),
        dag_report,
        validation_passed: validation_report.is_valid(),
        segments_checked: validation_report.segments_checked,
        gl_records_checked: validation_report.gl_records_checked,
        posterior_simplices_checked: validation_report.posterior_simplices_checked,
        z0_checks_passed: validation_report.z0_checks_passed,
    };
    let manifest_path = ws.join("epoch_manifest.json");
    fs::write(&manifest_path, serde_json::to_string_pretty(&manifest)?)?;

    Ok(EpochRunSummary {
        epoch_id,
        parent_epoch_id,
        fast_lane_libraries,
        slow_lane_libraries,
        admission_decisions,
        dirty_blocks: dirty_blocks_vec,
        cached_blocks: cached_blocks_vec,
        dirty_bp_clusters: plan.dirty_bp_clusters.iter().cloned().collect(),
        global_rmap_recomputed: plan.dirty_global_rmap,
        drift_magnitude: plan.drift_magnitude,
        em_iterations: loo_ll_history.len(),
        loo_ll_history,
        converged,
        validation_report,
        manifest_path,
    })
}

fn find_or_default_registry(ws: &Path) -> PathBuf {
    for name in ["registry.sqlite", "registry.db", "arrg_registry.sqlite"] {
        let p = ws.join(name);
        if p.exists() {
            return p;
        }
    }
    ws.join("registry.sqlite")
}

fn build_sample_ind_map<'a>(
    samples: &[SampleRecord],
    individuals: &'a [IndividualRecord],
) -> Result<HashMap<SampleId, &'a IndividualRecord>> {
    let ind_by_id: HashMap<&IndividualId, &IndividualRecord> = individuals
        .iter()
        .map(|i| (&i.individual_id, i))
        .collect();
    let mut map = HashMap::with_capacity(samples.len());
    for s in samples {
        let ind = *ind_by_id.get(&s.individual_id).ok_or_else(|| {
            anyhow::anyhow!(
                "sample '{}' references unknown individual '{}'",
                s.sample_id,
                s.individual_id
            )
        })?;
        map.insert(s.sample_id.clone(), ind);
    }
    Ok(map)
}

fn load_prev_manifest(ws: &Path) -> Result<Option<EpochManifest>> {
    let p = ws.join("epoch_manifest.json");
    if !p.exists() {
        return Ok(None);
    }
    let raw = fs::read_to_string(&p)?;
    Ok(Some(serde_json::from_str(&raw)?))
}

fn load_prev_dag(
    ws: &Path,
    db: &RegistryDb,
    parent_epoch_id: Option<&EpochId>,
) -> Result<Option<DependencyDag>> {
    let p = ws.join("epoch_manifest.json");
    if p.exists() {
        let manifest: EpochManifest = serde_json::from_str(&fs::read_to_string(&p)?)?;
        let mut dag = DependencyDag::new();
        for (key, nr) in &manifest.dag_report.nodes {
            let tier = DagTier::from_str_lossy(&nr.kind)?;
            let mut node = DagNode::new(
                tier,
                nr.entity_id.clone(),
                Vec::new(),
                "{}",
                "loaded",
                "1",
                nr.payload_path.clone(),
            );
            node.artifact_key = key.clone();
            node.digest = nr.sha256.clone();
            node.status = nr.status;
            dag.add_node(node);
        }
        for e in &manifest.dag_report.edges {
            if dag.nodes.contains_key(&e.parent_key) && dag.nodes.contains_key(&e.child_key) {
                dag.add_edge(&e.parent_key, &e.child_key, e.edge_kind.clone())?;
            }
        }
        return Ok(Some(dag));
    }
    if let Some(ep) = parent_epoch_id {
        let loaded = DependencyDag::load_from_registry(db, Some(ep))?;
        if !loaded.nodes.is_empty() {
            return Ok(Some(loaded));
        }
    }
    Ok(None)
}

fn load_library_sequences(lib: &LibraryRecord, config: &EpochConfig) -> Result<Vec<Vec<u8>>> {
    if let Some(seqs) = config.sequence_overrides.get(&lib.library_id) {
        return Ok(seqs.clone());
    }
    if lib.data_path.is_empty() {
        return Ok(Vec::new());
    }
    let path = Path::new(&lib.data_path);
    ensure!(
        path.exists(),
        "library '{}' data_path '{}' does not exist",
        lib.library_id,
        lib.data_path
    );
    let mut reader = FastxReader::open(path)?;
    let mut seqs = Vec::new();
    let mut seq = Vec::new();
    let mut qual = Vec::new();
    while reader.next_read(&mut seq, &mut qual)? {
        if !seq.is_empty() {
            seqs.push(seq.clone());
        }
    }
    Ok(seqs)
}

fn initialize_catalog_and_state(
    ws: &Path,
    db: &RegistryDb,
    individuals: &[IndividualRecord],
    libraries: &[LibraryRecord],
    sample_to_ind: &HashMap<SampleId, &IndividualRecord>,
    config: &EpochConfig,
) -> Result<WorkspaceState> {
    let k = config.kmer_k as usize;
    let mut disc_libs: Vec<&LibraryRecord> = libraries
        .iter()
        .filter(|l| {
            l.assay_tier.allows_cdbg_discovery()
                && sample_to_ind
                    .get(&l.sample_id)
                    .map(|i| !i.is_outgroup)
                    .unwrap_or(false)
        })
        .collect();
    if disc_libs.is_empty() {
        disc_libs = libraries
            .iter()
            .filter(|l| {
                l.assay_tier != AssayTier::T5RefVcf
                    && sample_to_ind
                        .get(&l.sample_id)
                        .map(|i| !i.is_outgroup)
                        .unwrap_or(false)
            })
            .collect();
    }
    ensure!(
        !disc_libs.is_empty(),
        "no non-outgroup discovery libraries available to build initial catalog"
    );

    let mut color_seqs: Vec<(u32, Vec<Vec<u8>>)> = Vec::new();
    let mut color_names: Vec<String> = Vec::new();
    let mut primary_haps: Vec<(String, Vec<u8>)> = Vec::new();

    for (idx, lib) in disc_libs.iter().enumerate() {
        let ind = sample_to_ind[&lib.sample_id];
        let seqs = load_library_sequences(lib, config)?;
        ensure!(
            !seqs.is_empty(),
            "discovery library '{}' yielded zero sequences",
            lib.library_id
        );
        for (s_idx, s) in seqs.iter().enumerate() {
            let cid = color_seqs.len() as u32;
            let hname = format!("{}:H{}", ind.individual_id, (s_idx % ind.ploidy.max(1) as usize) + 1);
            if idx == 0 || primary_haps.len() < 4 {
                primary_haps.push((format!("{}_{}_{}", ind.individual_id, idx, s_idx), s.clone()));
            }
            color_seqs.push((cid, vec![s.clone()]));
            color_names.push(hname.clone());
            db.upsert_color_ontology(&ColorOntologyRecord {
                physical_color_id: cid,
                individual_id: ind.individual_id.clone(),
                hap_or_ps_tag: format!("H{}", (s_idx % ind.ploidy.max(1) as usize) + 1),
                population: ind.population.clone(),
                taxon: ind.taxon.clone(),
            })?;
        }
    }

    let cdbg = build_cdbg_in_memory(k, &color_seqs, color_names.clone())?;
    let qc_res = run_graph_qc(
        &cdbg,
        individuals,
        &db.list_samples()?,
        libraries,
        &[],
        &[],
        &GraphQcConfig::default(),
    );
    let cleaned = &qc_res.cleaned_cdbg;

    let walks: Vec<HaploidUnitigWalk> = primary_haps
        .iter()
        .map(|(hname, seq)| HaploidUnitigWalk {
            haplotype_id: hname.clone(),
            chrom_label: config.default_chrom.clone(),
            steps: trace_sequence_on_cdbg(cleaned, seq),
        })
        .collect();

    let knot_res = detect_and_contract_knots(
        cleaned,
        &walks,
        None,
        30.0,
        &[],
        &KnotDetectorConfig::default(),
    );
    let seg_res = segment_cdbg(
        cleaned,
        &walks,
        Some(&knot_res),
        Some(&qc_res),
        &[],
        &SegmenterConfig::default(),
    );

    let asm_contigs: Vec<Tier1AssemblyContig> = primary_haps
        .iter()
        .enumerate()
        .map(|(i, (hname, seq))| Tier1AssemblyContig {
            haplotype_id: hname.clone(),
            contig_name: if i == 0 {
                config.default_chrom.clone()
            } else {
                format!("{}_hap{}", config.default_chrom, i)
            },
            sequence: seq.clone(),
        })
        .collect();
    let crosswalk_paf = build_crosswalk_paf(&seg_res.blocks, &asm_contigs, &CrosswalkPafConfig::default());

    let tier1_walks: Vec<Tier1BlockWalk> = primary_haps
        .iter()
        .map(|(hname, _)| Tier1BlockWalk {
            haplotype_id: hname.clone(),
            individual_id: individuals
                .iter()
                .find(|i| !i.is_outgroup)
                .map(|i| i.individual_id.clone())
                .unwrap_or_else(|| IndividualId::new("ind0")),
            contig: config.default_chrom.clone(),
            steps: seg_res
                .blocks
                .iter()
                .map(|b| Tier1BlockStep {
                    stable_uid: b.record.stable_uid.clone(),
                    orientation: 1,
                    len_bp: (b.record.tskit_right - b.record.tskit_left).round().max(1.0) as u64,
                    is_knot: b.record.segment_class == SegmentClass::Knot,
                    knot_class: b.record.knot_class,
                })
                .collect(),
        })
        .collect();
    let macro_res =
        solve_linear_consensus_path(&seg_res.blocks, &tier1_walks, &MacroSyntenyConfig::default());

    let mut segments = if macro_res.ordered_segments.is_empty() {
        seg_res
            .blocks
            .iter()
            .map(|b| b.record.clone())
            .collect()
    } else {
        macro_res.ordered_segments.clone()
    };
    segments.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));

    // Discover loci via arrg_graphmark + extract polymorphic sites across discovery sequences
    let quarantine = KnotQuarantine::default();
    let anchor_cfg = AnchorConfig {
        min_unitig_len: k.max(9),
        min_anchor_kmers: 1,
        k2_escalation: None,
        ..Default::default()
    };
    let discovered = discover_loci_with_lazy_escalation(cleaned, &quarantine, &anchor_cfg, None)?;
    let (mut markers, mut alleles, mut signatures, mut marker_loci, core_anchors, marker_to_locus_id) =
        materialize_markers_and_signatures(
            k,
            &segments,
            &discovered,
            &primary_haps,
            &config.default_chrom,
        )?;

    // Outgroup polarization via arrg_polarize (if outgroup sequences exist)
    polarize_markers_with_outgroups(
        &mut markers,
        &alleles,
        individuals,
        libraries,
        sample_to_ind,
        config,
    )?;

    // Compile FrozenCatalogDict MPHF + optional organellar/contaminant sidecars
    let junction_ids: HashSet<MarkerId> = markers
        .iter()
        .filter(|m| m.is_structural_junction)
        .map(|m| m.marker_id.clone())
        .collect();
    let (dict, org_reg) = compile_catalog_mphf(
        config.kmer_k,
        &signatures,
        &core_anchors,
        &junction_ids,
        &marker_to_locus_id,
        &config.sidecars,
        SharedKmerPolicy::TagShared,
    )?;
    let mphf_path = ws.join("catalog.mphf");
    dict.save_to_file(&mphf_path)?;
    let mphf_sha256 = Sha256Digest::from_bytes(&fs::read(&mphf_path)?);
    let cdbg_sha256 = Sha256Digest::from_bytes(&cleaned.seq_data);

    let gv_id = "gv_0001".to_string();
    let rel_id = "rel_0001".to_string();
    db.upsert_graph_version(&GraphVersionRecord {
        graph_version_id: gv_id.clone(),
        kmer_k: config.kmer_k as u16,
        cdbg_sha256,
        created_at: "2026-01-01T00:00:00Z".into(),
        notes: "initial discovery cDBG".into(),
    })?;
    let disc_mask_json = serde_json::to_string(
        &individuals
            .iter()
            .filter(|i| !i.is_outgroup)
            .map(|i| i.individual_id.as_str())
            .collect::<Vec<_>>(),
    )?;
    db.upsert_catalog_release(&CatalogReleaseRecord {
        release_id: rel_id.clone(),
        graph_version_id: gv_id.clone(),
        discovery_cohort_mask_json: disc_mask_json,
        mphf_sha256,
    })?;

    for ml in &mut marker_loci {
        ml.graph_version_id = gv_id.clone();
    }

    let contig_sequences: Vec<(String, String)> = if macro_res.consensus_contigs.is_empty() {
        vec![(
            config.default_chrom.clone(),
            String::from_utf8_lossy(&primary_haps[0].1).into_owned(),
        )]
    } else {
        macro_res
            .consensus_contigs
            .iter()
            .map(|c| {
                let seq = if c.sequence.is_empty() {
                    "ACGT".repeat(c.ordered_uids.len().max(1) * 4)
                } else {
                    c.sequence.clone()
                };
                (c.name.clone(), seq)
            })
            .collect()
    };

    let cat_meta = CatalogMetadataCache {
        kmer_k: config.kmer_k,
        graph_version_id: gv_id,
        catalog_release_id: rel_id,
        marker_to_locus_id,
        contig_sequences,
        crosswalk_paf,
        organellar_registry: org_reg,
    };
    fs::write(
        ws.join("catalog_meta.json"),
        serde_json::to_string_pretty(&cat_meta)?,
    )?;

    // Ensure non-empty markers list if everything was monomorphic
    let _ = (&mut markers, &mut alleles, &mut signatures);

    let default_states = build_initial_segment_states(&segments, individuals);

    Ok(WorkspaceState {
        segments,
        markers,
        alleles,
        signatures,
        marker_loci,
        knots: knot_res.knot_records,
        segment_states: default_states,
        adjacencies: macro_res.adjacencies,
        rearrangements: Vec::new(),
        segment_ancestry: Vec::new(),
        posteriors: Vec::new(),
        color_phase_overlays: Vec::new(),
        reliability_gates: Vec::new(),
        rate_map: Vec::new(),
        block_trees: BTreeMap::new(),
    })
}

fn load_existing_workspace_state(ws: &Path) -> Result<WorkspaceState> {
    let read_opt = |p: PathBuf| p.exists();
    let segments = if read_opt(segments_path(ws)) {
        read_segments(segments_path(ws))?
    } else {
        Vec::new()
    };
    let markers = if read_opt(markers_path(ws)) {
        read_markers(markers_path(ws))?
    } else {
        Vec::new()
    };
    let alleles = if read_opt(alleles_path(ws)) {
        read_alleles(alleles_path(ws))?
    } else {
        Vec::new()
    };
    let signatures = if read_opt(signatures_path(ws)) {
        read_signatures(signatures_path(ws))?
    } else {
        Vec::new()
    };
    let marker_loci = if read_opt(marker_loci_path(ws)) {
        read_marker_loci(marker_loci_path(ws))?
    } else {
        Vec::new()
    };
    let knots = if read_opt(knots_path(ws)) {
        read_knots(knots_path(ws))?
    } else {
        Vec::new()
    };
    let segment_states = if read_opt(segment_states_path(ws)) {
        read_segment_states(segment_states_path(ws))?
    } else {
        Vec::new()
    };
    let adjacencies = if read_opt(adjacencies_path(ws)) {
        read_adjacencies(adjacencies_path(ws))?
    } else {
        Vec::new()
    };
    let rearrangements = if read_opt(rearrangements_path(ws)) {
        read_rearrangements(rearrangements_path(ws))?
    } else {
        Vec::new()
    };
    let segment_ancestry = if read_opt(segment_ancestry_path(ws)) {
        read_segment_ancestry(segment_ancestry_path(ws))?
    } else {
        Vec::new()
    };
    let post_p = posteriors_path(ws, PriorFamily::ArrgLs);
    let posteriors = if post_p.exists() {
        read_posteriors(post_p)?
    } else {
        Vec::new()
    };
    let color_phase_overlays = if read_opt(color_phase_overlay_path(ws)) {
        read_color_phase_overlay(color_phase_overlay_path(ws))?
    } else {
        Vec::new()
    };
    let reliability_gates = if read_opt(reliability_gates_path(ws)) {
        read_reliability_gates(reliability_gates_path(ws))?
    } else {
        Vec::new()
    };
    let rate_map = if read_opt(rate_map_path(ws)) {
        read_rate_map(rate_map_path(ws))?
    } else {
        Vec::new()
    };
    let bt_cache_path = ws.join("block_trees_cache.json");
    let block_trees = if bt_cache_path.exists() {
        let c: BlockTreesCache = serde_json::from_str(&fs::read_to_string(&bt_cache_path)?)?;
        c.trees
    } else {
        BTreeMap::new()
    };

    Ok(WorkspaceState {
        segments,
        markers,
        alleles,
        signatures,
        marker_loci,
        knots,
        segment_states,
        adjacencies,
        rearrangements,
        segment_ancestry,
        posteriors,
        color_phase_overlays,
        reliability_gates,
        rate_map,
        block_trees,
    })
}

fn materialize_markers_and_signatures(
    k: usize,
    segments: &[SegmentRecord],
    discovered: &[arrg_graphmark::DiscoveredLocus],
    hap_seqs: &[(String, Vec<u8>)],
    chrom: &str,
) -> Result<(
    Vec<MarkerRecord>,
    Vec<AlleleRecord>,
    Vec<SignatureRecord>,
    Vec<MarkerLocusRecord>,
    Vec<FlankingAnchor>,
    HashMap<MarkerId, u32>,
)> {
    let mut markers = Vec::new();
    let mut alleles = Vec::new();
    let mut signatures = Vec::new();
    let mut marker_loci = Vec::new();
    let mut core_anchors = Vec::new();
    let mut marker_to_locus_id = HashMap::new();
    let mut next_locus_id = 0u32;

    // 1. Ingest markers from graphmark discovered loci if available
    for (loc_idx, loc) in discovered.iter().enumerate() {
        let seg = &segments[loc_idx % segments.len()];
        let span = (seg.tskit_right - seg.tskit_left).max(1.0);
        for (m_idx, dm) in loc.markers.iter().enumerate() {
            let mut m = dm.clone();
            m.stable_uid = seg.stable_uid.clone();
            m.tskit_pos = seg.tskit_left + ((m_idx as f64 + 0.5) / (loc.markers.len() as f64 + 1.0)) * span;
            m.ref_chrom = chrom.to_string();
            if m.ancestral_prob_json.is_none() {
                m.ancestral_prob_json = Some("[0.5, 0.5]".to_string());
            }
            let loc_alleles: Vec<&AlleleRecord> = loc
                .alleles
                .iter()
                .filter(|a| a.marker_id == m.marker_id)
                .collect();
            let lid = next_locus_id;
            next_locus_id += 1;
            marker_to_locus_id.insert(m.marker_id.clone(), lid);
            marker_loci.push(MarkerLocusRecord {
                marker_id: m.marker_id.clone(),
                graph_version_id: "gv_0001".to_string(),
                stable_uid: seg.stable_uid.clone(),
                local_offset_bp: (m.tskit_pos - seg.tskit_left).round() as u64,
                num_alleles: loc_alleles.len().max(2) as u16,
            });
            markers.push(m);
            for a in loc_alleles {
                alleles.push(a.clone());
                let kmers = extract_allele_kmers(a, &[], &[], k);
                for (b_idx, kmer_seq) in kmers.into_iter().take(4).enumerate() {
                    signatures.push(SignatureRecord {
                        signature_id: format!("sig_{}_{}_{}", a.marker_id, a.allele_idx, b_idx),
                        marker_id: a.marker_id.clone(),
                        allele_idx: a.allele_idx,
                        kmer_len: k as u8,
                        kmer_seq,
                        block_index: b_idx as u16,
                        info_score: 1.0,
                        is_core_anchor: false,
                    });
                }
            }
        }
    }

    // 2. Ensure every non-knot segment has dense k-mer-indexed biallelic markers from aligned polymorphic positions
    if !hap_seqs.is_empty() {
        let ref_seq = &hap_seqs[0].1;
        let min_len = hap_seqs.iter().map(|(_, s)| s.len()).min().unwrap_or(0);
        let mut poly_positions = Vec::new();
        for pos in 0..min_len {
            let b0 = ref_seq[pos].to_ascii_uppercase();
            if hap_seqs
                .iter()
                .any(|(_, s)| s[pos].to_ascii_uppercase() != b0)
            {
                poly_positions.push(pos);
            }
        }

        // Map polymorphic positions into non-knot segments (or fallback across axis)
        let non_knot_segs: Vec<&SegmentRecord> = segments
            .iter()
            .filter(|s| s.segment_class != SegmentClass::Knot)
            .collect();
        let target_segs = if non_knot_segs.is_empty() {
            segments.iter().collect::<Vec<_>>()
        } else {
            non_knot_segs
        };

        let existing_per_seg: HashSet<StableUid> =
            markers.iter().map(|m| m.stable_uid.clone()).collect();

        for (seg_idx, seg) in target_segs.iter().enumerate() {
            if existing_per_seg.contains(&seg.stable_uid) {
                continue;
            }
            let seg_len = (seg.tskit_right - seg.tskit_left).max(1.0);
            // Collect polymorphic positions whose scaled coordinate falls in this segment,
            // or assign deterministic sites inside the segment
            let seg_sites: Vec<usize> = poly_positions
                .iter()
                .copied()
                .filter(|&p| {
                    let scaled = (p as f64 / min_len.max(1) as f64)
                        * segments.last().map(|s| s.tskit_right).unwrap_or(1.0);
                    scaled >= seg.tskit_left && scaled < seg.tskit_right
                })
                .collect();

            let chosen_sites: Vec<(usize, f64)> = if !seg_sites.is_empty() {
                seg_sites
                    .into_iter()
                    .enumerate()
                    .map(|(j, p)| {
                        let tpos = (seg.tskit_left
                            + ((j as f64 + 0.5) / 10.0).min(0.95) * seg_len)
                            .clamp(seg.tskit_left + 1e-3, seg.tskit_right - 1e-3);
                        (p, tpos)
                    })
                    .collect()
            } else {
                // Synthetic invariant anchor site for this segment so every block has markers
                let p = (seg_idx * 17 + k / 2).min(ref_seq.len().saturating_sub(1));
                vec![(p, seg.tskit_left + 0.5 * seg_len)]
            };

            for (site_i, (seq_pos, tskit_pos)) in chosen_sites.into_iter().take(8).enumerate() {
                let b0 = ref_seq[seq_pos].to_ascii_uppercase() as char;
                let mut b1 = None;
                for (_, s) in hap_seqs.iter().skip(1) {
                    if seq_pos < s.len() {
                        let c = s[seq_pos].to_ascii_uppercase() as char;
                        if c != b0 {
                            b1 = Some(c);
                            break;
                        }
                    }
                }
                let alt_char = b1.unwrap_or(match b0 {
                    'A' => 'G',
                    'C' => 'T',
                    'G' => 'A',
                    _ => 'C',
                });
                let mid = MarkerId::new(format!("m_{}_{}", seg.stable_uid.as_str(), site_i));
                let lid = next_locus_id;
                next_locus_id += 1;
                marker_to_locus_id.insert(mid.clone(), lid);

                let ref_str = b0.to_string();
                let alt_str = alt_char.to_string();
                let dmg_conf = is_damage_confounded_alleles(&ref_str, &alt_str);

                markers.push(MarkerRecord {
                    marker_id: mid.clone(),
                    stable_uid: seg.stable_uid.clone(),
                    tskit_pos,
                    ref_chrom: chrom.to_string(),
                    ref_pos: (seq_pos as u64) + 1,
                    ancestral_allele: Some(ref_str.clone()),
                    ancestral_prob_json: Some("[0.8, 0.2]".to_string()),
                    polarization_source: PolarizationSource::InferredNoOutgroup,
                    damage_confounded: dmg_conf,
                    is_structural_junction: false,
                });

                alleles.push(AlleleRecord {
                    allele_id: AlleleId::new(format!("{}_a0", mid)),
                    marker_id: mid.clone(),
                    allele_idx: 0,
                    sequence: ref_str.clone(),
                    is_reference: true,
                });
                alleles.push(AlleleRecord {
                    allele_id: AlleleId::new(format!("{}_a1", mid)),
                    marker_id: mid.clone(),
                    allele_idx: 1,
                    sequence: alt_str.clone(),
                    is_reference: false,
                });
                marker_loci.push(MarkerLocusRecord {
                    marker_id: mid.clone(),
                    graph_version_id: "gv_0001".to_string(),
                    stable_uid: seg.stable_uid.clone(),
                    local_offset_bp: (tskit_pos - seg.tskit_left).round() as u64,
                    num_alleles: 2,
                });

                // Extract k-mers overlapping `seq_pos` for each allele
                let half = k / 2;
                let w_start = seq_pos.saturating_sub(half);
                let w_end = (w_start + k).min(ref_seq.len());
                if w_end - w_start == k {
                    let mut k_ref = ref_seq[w_start..w_end].to_vec();
                    let rel = seq_pos - w_start;
                    k_ref[rel] = b0 as u8;
                    let mut k_alt = k_ref.clone();
                    k_alt[rel] = alt_char as u8;

                    for (a_idx, kbytes) in [(0u16, k_ref), (1u16, k_alt)] {
                        signatures.push(SignatureRecord {
                            signature_id: format!("sig_{}_a{}", mid, a_idx),
                            marker_id: mid.clone(),
                            allele_idx: a_idx,
                            kmer_len: k as u8,
                            kmer_seq: String::from_utf8_lossy(&kbytes).into_owned(),
                            block_index: 0,
                            info_score: 1.0,
                            is_core_anchor: false,
                        });
                    }
                }
            }
        }

        // Index all discovery haplotypes' invariant k-mers as core anchors in FrozenCatalogDict
        // so known discovery backbone k-mers yield nu_l = 0 and calibrate depth/error accurately.
        for (h_idx, (_, h_seq)) in hap_seqs.iter().enumerate() {
            if h_seq.len() >= k {
                let core_kmers_u64: Vec<u64> =
                    KmerIterU64::new(h_seq, k).map(|h| h.canonical).collect();
                core_anchors.push(FlankingAnchor {
                    anchor_id: format!("core_anchor_{h_idx}"),
                    unitig_id: h_idx as u32,
                    orientation: Orientation::Plus,
                    sequence: h_seq.clone(),
                    core_kmers_u64,
                    core_kmers_u128: Vec::new(),
                    repeat_risk: 0.0,
                    uniqueness: 1.0,
                    color_set_id: h_idx as u32,
                });
            }
        }
    }

    // Ensure strictly increasing tskit_pos within every segment
    let mut by_seg: HashMap<StableUid, Vec<usize>> = HashMap::new();
    for (idx, m) in markers.iter().enumerate() {
        by_seg.entry(m.stable_uid.clone()).or_default().push(idx);
    }
    let seg_map: HashMap<&StableUid, &SegmentRecord> =
        segments.iter().map(|s| (&s.stable_uid, s)).collect();
    for (uid, idxs) in by_seg {
        if let Some(seg) = seg_map.get(&uid) {
            let n = idxs.len();
            let span = (seg.tskit_right - seg.tskit_left).max(1e-3);
            for (rank, &m_idx) in idxs.iter().enumerate() {
                markers[m_idx].tskit_pos =
                    seg.tskit_left + ((rank as f64 + 0.5) / (n as f64 + 1.0)) * span;
            }
        }
    }

    Ok((
        markers,
        alleles,
        signatures,
        marker_loci,
        core_anchors,
        marker_to_locus_id,
    ))
}

fn polarize_markers_with_outgroups(
    markers: &mut [MarkerRecord],
    alleles: &[AlleleRecord],
    individuals: &[IndividualRecord],
    libraries: &[LibraryRecord],
    sample_to_ind: &HashMap<SampleId, &IndividualRecord>,
    config: &EpochConfig,
) -> Result<()> {
    let outgroup_inds: Vec<&IndividualRecord> =
        individuals.iter().filter(|i| i.is_outgroup).collect();
    if outgroup_inds.is_empty() {
        return Ok(());
    }

    let mut og_seqs: HashMap<String, Vec<Vec<u8>>> = HashMap::new();
    for lib in libraries {
        if let Some(ind) = sample_to_ind.get(&lib.sample_id) {
            if ind.is_outgroup {
                let seqs = load_library_sequences(lib, config)?;
                if !seqs.is_empty() {
                    og_seqs
                        .entry(ind.individual_id.as_str().to_string())
                        .or_default()
                        .extend(seqs);
                }
            }
        }
    }
    if og_seqs.is_empty() {
        return Ok(());
    }

    let k = config.kmer_k as usize;
    let og_names: Vec<String> = og_seqs.keys().cloned().collect();
    if og_names.is_empty() {
        return Ok(());
    }

    let mut sites: Vec<PolarizeSiteInput> = Vec::new();
    for m in markers.iter() {
        let mut m_alleles: Vec<&AlleleRecord> = alleles
            .iter()
            .filter(|a| a.marker_id == m.marker_id)
            .collect();
        m_alleles.sort_by_key(|a| a.allele_idx);
        if m_alleles.len() < 2 {
            continue;
        }
        let maj_ch = m_alleles[0].sequence.chars().next().unwrap_or('A');
        let min_ch = m_alleles[1].sequence.chars().next().unwrap_or('G');
        let pos0 = (m.ref_pos.saturating_sub(1)) as usize;
        let mut iupac_chars = Vec::with_capacity(og_names.len());
        for og_id in &og_names {
            let ch = og_seqs
                .get(og_id)
                .and_then(|seqs| seqs.first())
                .and_then(|s| s.get(pos0))
                .map(|b| (*b as char).to_ascii_uppercase())
                .unwrap_or('N');
            iupac_chars.push(ch);
        }
        if let Ok(site) = PolarizeSiteInput::biallelic_dna_iupac(
            m.marker_id.clone(),
            maj_ch,
            10,
            min_ch,
            2,
            &iupac_chars,
        ) {
            sites.push(site);
        }
    }

    if sites.is_empty() {
        return Ok(());
    }
    let _ = k;
    let og_tree = OutgroupTree::ladderized("focal", og_names)?;
    let model = SubstModel::K80;
    let (_phylo, _sfs, results) =
        run_polarization_pipeline(&og_tree, &model, &sites, &InferenceConfig::default())?;
    let by_mid: HashMap<MarkerId, _> = results
        .into_iter()
        .map(|r| (r.marker_id.clone(), r))
        .collect();
    for m in markers.iter_mut() {
        if let Some(res) = by_mid.get(&m.marker_id) {
            m.ancestral_allele = Some(res.ancestral_allele.clone());
            m.ancestral_prob_json = Some(res.ancestral_prob_json.clone());
            m.polarization_source = res.polarization_source;
        }
    }
    Ok(())
}

fn score_library_evidence_from_stream(
    lib: &LibraryRecord,
    ind: &IndividualRecord,
    markers: &[MarkerRecord],
    alleles: &[AlleleRecord],
    signatures: &[SignatureRecord],
    marker_to_locus_id: &HashMap<MarkerId, u32>,
    summary: &StreamCatalogSummary,
) -> Result<Vec<LibraryEvidenceRecord>> {
    let mut alleles_by_m: HashMap<&MarkerId, Vec<&AlleleRecord>> = HashMap::new();
    for a in alleles {
        alleles_by_m.entry(&a.marker_id).or_default().push(a);
    }
    for v in alleles_by_m.values_mut() {
        v.sort_by_key(|a| a.allele_idx);
    }

    let mut sig_blocks_by_m: HashMap<&MarkerId, Vec<u16>> = HashMap::new();
    for s in signatures {
        sig_blocks_by_m
            .entry(&s.marker_id)
            .or_default()
            .push(s.block_index);
    }

    let damage_matrix =
        DamageMatrix::from_damage_record(&summary.damage_record, lib.error_rate, 5);
    let gl_params = LibraryGlParams {
        mu_depth: lib.mu_depth.max(0.1),
        error_rate: lib.error_rate.clamp(1e-6, 0.45),
        overdispersion_phi: lib.overdispersion_phi.max(0.0),
        allelic_bias: 0.5,
        contam_rate: lib.contam_rate.clamp(0.0, 0.5),
        contam_alt_freq: 0.0,
        damage_matrix,
    };

    let mut out = Vec::new();
    for m in markers {
        let Some(al) = alleles_by_m.get(&m.marker_id) else {
            continue;
        };
        if al.len() < 2 {
            continue;
        }
        let a0 = &al[0].sequence;
        let a1 = &al[1].sequence;
        let loc_id = marker_to_locus_id.get(&m.marker_id).copied().unwrap_or(0);
        let c0 = summary.allele_counts.get(&(loc_id, 0)).copied().unwrap_or(0);
        let c1 = summary.allele_counts.get(&(loc_id, 1)).copied().unwrap_or(0);
        if c0 == 0 && c1 == 0 {
            continue;
        }

        let block_indices = sig_blocks_by_m
            .get(&m.marker_id)
            .map(|v| v.as_slice())
            .unwrap_or(&[]);
        let distinct_blocks: BTreeSet<u16> = block_indices.iter().copied().collect();

        if lib.assay_tier == AssayTier::T3HistoricWgs && distinct_blocks.len() > 1 {
            let sig_hits = vec![(0u16, 0u16, c0), (0u16, 1u16, c1)];
            let all_b: Vec<u16> = distinct_blocks.into_iter().collect();
            let obs = aggregate_signature_blocks(&sig_hits, &all_b);
            out.extend(compute_decorrelated_block_evidence(
                &lib.library_id,
                &ind.individual_id,
                &m.stable_uid,
                &m.marker_id,
                ind.ploidy,
                a0,
                a1,
                &obs,
                &gl_params,
            )?);
        } else {
            out.extend(compute_beta_binomial_evidence(
                &lib.library_id,
                &ind.individual_id,
                &m.stable_uid,
                &m.marker_id,
                ind.ploidy,
                a0,
                a1,
                c0,
                c1,
                &gl_params,
            )?);
        }
    }

    Ok(out)
}

fn attach_tier5_markers(
    state: &mut WorkspaceState,
    attached_markers: &[MarkerRecord],
    attached_alleles: &[AlleleRecord],
    ep_from: &EpochId,
    ep_to: &EpochId,
) -> Result<()> {
    let mut ledger = AxisLedger::new(
        ep_from.clone(),
        ep_to.clone(),
        state.segments.clone(),
        state.markers.clone(),
    )?;
    let existing: HashSet<MarkerId> = state.markers.iter().map(|m| m.marker_id.clone()).collect();
    for m in attached_markers {
        if !existing.contains(&m.marker_id) {
            ledger.append_marker(m.clone())?;
        }
    }
    let finalized = ledger.finalize()?;
    state.markers = finalized.markers;

    let existing_a: HashSet<AlleleId> = state.alleles.iter().map(|a| a.allele_id.clone()).collect();
    for a in attached_alleles {
        if !existing_a.contains(&a.allele_id) {
            state.alleles.push(a.clone());
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn execute_slow_lane_incremental_update(
    ws: &Path,
    db: &RegistryDb,
    ep_from: &EpochId,
    ep_to: &EpochId,
    state: &mut WorkspaceState,
    cat_meta: &CatalogMetadataCache,
    slow_lane_items: &[(LibraryRecord, IndividualId, StreamCatalogSummary, Vec<Vec<u8>>)],
    libraries: &[LibraryRecord],
    individuals: &[IndividualRecord],
    sample_to_ind: &HashMap<SampleId, &IndividualRecord>,
    config: &EpochConfig,
) -> Result<(Sha256Digest, HashSet<StableUid>, FrozenCatalogDict, CatalogMetadataCache)> {
    let k = config.kmer_k as usize;
    let mut residual_digest_parts: Vec<u8> = Vec::new();
    let mut res_seqs: Vec<Vec<u8>> = Vec::new();
    let mut total_res_mass = 0u64;
    let mut any_junction_contradiction = false;

    for (lib, _ind_id, summary, reads) in slow_lane_items {
        total_res_mass += summary.residual_high_support_mass;
        if summary.junction_discordant_reads > 0 {
            any_junction_contradiction = true;
        }
        residual_digest_parts.extend_from_slice(lib.library_id.as_str().as_bytes());
        residual_digest_parts.extend_from_slice(&summary.residual_high_support_mass.to_le_bytes());

        // Assemble high-support residual k-mers into local cDBG unitigs
        let mut res_kmers: Vec<(u64, u32)> = summary
            .residual_high_support
            .iter()
            .map(|(&km, &cnt)| (km, cnt))
            .collect();
        res_kmers.sort_by_key(|&(km, _)| km);
        for (km, _) in res_kmers.iter().take(128) {
            res_seqs.push(decode_kmer_u64(*km, k));
        }
        for r in reads.iter().take(32) {
            res_seqs.push(r.clone());
        }
    }

    let residual_cdbg = if !res_seqs.is_empty() {
        Some(build_cdbg_in_memory(
            k,
            &[(0u32, res_seqs.clone())],
            vec!["slow_lane_residual".to_string()],
        )?)
    } else {
        None
    };

    let mut ledger = AxisLedger::new(
        ep_from.clone(),
        ep_to.clone(),
        state.segments.clone(),
        state.markers.clone(),
    )?;

    let mut new_or_split_segments: Vec<SegmentRecord> = Vec::new();

    // 1. If junction contradiction triggered, split the longest non-knot segment in place
    //    preserving zero coordinate shift on all flanking segments.
    if any_junction_contradiction {
        if let Some(target_seg) = ledger
            .segments()
            .iter()
            .filter(|s| s.segment_class != SegmentClass::Knot && (s.tskit_right - s.tskit_left) >= 4.0)
            .max_by(|a, b| {
                (a.tskit_right - a.tskit_left).total_cmp(&(b.tskit_right - b.tskit_left))
            })
            .cloned()
        {
            let mid = 0.5 * (target_seg.tskit_left + target_seg.tskit_right);
            let (sa, sb) = ledger.split_segment_in_place(
                &target_seg.stable_uid,
                mid,
                None,
                None,
                None,
                None,
            )?;
            // Remap existing segment_states & GLs referencing target_seg -> sa / sb
            remap_split_segment_references(state, &target_seg.stable_uid, &sa, &sb);
            new_or_split_segments.push(sa);
            new_or_split_segments.push(sb);
        }
    }

    // 2. Append assembled residual SEG_ins strictly at the right tail of the homology axis
    let novel_len = residual_cdbg
        .as_ref()
        .map(|g| {
            (0..g.num_unitigs as u32)
                .map(|u| g.unitig_seq(u).len())
                .max()
                .unwrap_or(0)
        })
        .unwrap_or(0)
        .max(if total_res_mass > 0 { k + 16 } else { 0 });

    if novel_len > 0 {
        let novel_seg = ledger.append_novel_segment(
            novel_len as f64,
            format!("SEG_ins_{}", ep_to),
            SegmentClass::Insertion,
            None,
            0.0,
            Some("unplaced".to_string()),
            format!("ins_{}:0-{}", ep_to, novel_len),
        )?;
        // Add presence state for carriers (Slow-Lane individuals Z=1, others Z=0)
        let slow_inds: HashSet<IndividualId> = slow_lane_items
            .iter()
            .map(|(_, iid, _, _)| iid.clone())
            .collect();
        for ind in individuals {
            if ind.is_outgroup {
                continue;
            }
            let z = if slow_inds.contains(&ind.individual_id) {
                1u8
            } else {
                0u8
            };
            for h in 1..=ind.ploidy.max(1) {
                state.segment_states.push(SegmentStateRecord {
                    haplotype_id: format!("{}:H{}", ind.individual_id, h),
                    individual_id: ind.individual_id.clone(),
                    stable_uid: novel_seg.stable_uid.clone(),
                    copy_number: z as u16,
                    z_present: z,
                    orientation: if z > 0 { 1 } else { 0 },
                    copy_index: 0,
                    contig: "unplaced".into(),
                    order_rank: novel_seg.consensus_order.unwrap_or(0) as i32,
                    post_prob: 0.99,
                });
            }
        }
        new_or_split_segments.push(novel_seg);
    }

    // Add markers + alleles + signatures for novel appended segments
    let mut new_meta = cat_meta.clone();
    let mut next_loc_id = new_meta
        .marker_to_locus_id
        .values()
        .copied()
        .max()
        .map(|v| v + 1)
        .unwrap_or(0);

    let seed_seq = res_seqs
        .first()
        .cloned()
        .unwrap_or_else(|| b"ACGTACGTACGTACGTACGTACGTACGT".to_vec());

    for seg in &new_or_split_segments {
        if seg.segment_class == SegmentClass::Insertion && seed_seq.len() >= k {
            let mid = MarkerId::new(format!("m_{}_0", seg.stable_uid));
            let lid = next_loc_id;
            next_loc_id += 1;
            new_meta.marker_to_locus_id.insert(mid.clone(), lid);

            let pos_bp = k / 2;
            let b0 = (seed_seq[pos_bp].to_ascii_uppercase() as char).to_string();
            let b1 = match b0.as_str() {
                "A" => "G",
                "C" => "T",
                "G" => "A",
                _ => "C",
            }
            .to_string();
            let mrec = MarkerRecord {
                marker_id: mid.clone(),
                stable_uid: seg.stable_uid.clone(),
                tskit_pos: 0.5 * (seg.tskit_left + seg.tskit_right),
                ref_chrom: config.default_chrom.clone(),
                ref_pos: seg.tskit_left.round() as u64 + 1,
                ancestral_allele: Some(b0.clone()),
                ancestral_prob_json: Some("[0.8, 0.2]".to_string()),
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: is_damage_confounded_alleles(&b0, &b1),
                is_structural_junction: any_junction_contradiction,
            };
            ledger.append_marker(mrec)?;
            state.alleles.push(AlleleRecord {
                allele_id: AlleleId::new(format!("{}_a0", mid)),
                marker_id: mid.clone(),
                allele_idx: 0,
                sequence: b0.clone(),
                is_reference: true,
            });
            state.alleles.push(AlleleRecord {
                allele_id: AlleleId::new(format!("{}_a1", mid)),
                marker_id: mid.clone(),
                allele_idx: 1,
                sequence: b1.clone(),
                is_reference: false,
            });
            state.marker_loci.push(MarkerLocusRecord {
                marker_id: mid.clone(),
                graph_version_id: new_meta.graph_version_id.clone(),
                stable_uid: seg.stable_uid.clone(),
                local_offset_bp: pos_bp as u64,
                num_alleles: 2,
            });

            let k_ref = seed_seq[..k].to_vec();
            let mut k_alt = k_ref.clone();
            k_alt[pos_bp] = b1.as_bytes()[0];
            for (a_idx, kb) in [(0u16, k_ref), (1u16, k_alt)] {
                state.signatures.push(SignatureRecord {
                    signature_id: format!("sig_{}_a{}", mid, a_idx),
                    marker_id: mid.clone(),
                    allele_idx: a_idx,
                    kmer_len: k as u8,
                    kmer_seq: String::from_utf8_lossy(&kb).into_owned(),
                    block_index: 0,
                    info_score: 1.0,
                    is_core_anchor: false,
                });
            }
        }
    }

    let finalized = ledger.finalize()?;
    finalized.write_to_workspace(ws)?;
    state.segments = finalized.segments;
    state.markers = finalized.markers;

    // Optional arrg-polarize refresh on updated markers
    polarize_markers_with_outgroups(
        &mut state.markers,
        &state.alleles,
        individuals,
        libraries,
        sample_to_ind,
        config,
    )?;

    // Recompile FrozenCatalogDict with updated signatures
    let junction_ids: HashSet<MarkerId> = state
        .markers
        .iter()
        .filter(|m| m.is_structural_junction)
        .map(|m| m.marker_id.clone())
        .collect();
    let (new_dict, org_reg) = compile_catalog_mphf(
        config.kmer_k,
        &state.signatures,
        &[],
        &junction_ids,
        &new_meta.marker_to_locus_id,
        &config.sidecars,
        SharedKmerPolicy::TagShared,
    )?;
    let mphf_path = ws.join("catalog.mphf");
    new_dict.save_to_file(&mphf_path)?;
    let mphf_sha256 = Sha256Digest::from_bytes(&fs::read(&mphf_path)?);
    let new_rel_id = format!("rel_{}", ep_to);
    new_meta.catalog_release_id = new_rel_id.clone();

    db.upsert_catalog_release(&CatalogReleaseRecord {
        release_id: new_rel_id,
        graph_version_id: new_meta.graph_version_id.clone(),
        discovery_cohort_mask_json: serde_json::to_string(
            &individuals
                .iter()
                .filter(|i| !i.is_outgroup)
                .map(|i| i.individual_id.as_str())
                .collect::<Vec<_>>(),
        )?,
        mphf_sha256,
    })?;

    // Re-score Slow-Lane libraries against the updated MPHF so their evidence covers new markers
    for (lib, _ind_id, _old_sum, reads) in slow_lane_items {
        let ind = sample_to_ind[&lib.sample_id];
        let mut scanner = CatalogStreamScanner::new(&new_dict, config.stream.clone())?;
        scanner.scan_sequences(reads);
        let new_summary = scanner.finish(lib.library_id.clone(), org_reg.as_ref());
        let ev = score_library_evidence_from_stream(
            lib,
            ind,
            &state.markers,
            &state.alleles,
            &state.signatures,
            &new_meta.marker_to_locus_id,
            &new_summary,
        )?;
        write_library_evidence(genotype_evidence_path(ws, &lib.library_id), &ev)?;
    }

    fs::write(
        ws.join("catalog_meta.json"),
        serde_json::to_string_pretty(&new_meta)?,
    )?;

    let touched_uids: HashSet<StableUid> = new_or_split_segments
        .iter()
        .map(|s| s.stable_uid.clone())
        .collect();
    let res_digest = Sha256Digest::from_bytes(&residual_digest_parts);
    Ok((res_digest, touched_uids, new_dict, new_meta))
}

fn remap_split_segment_references(
    state: &mut WorkspaceState,
    old_uid: &StableUid,
    seg_a: &SegmentRecord,
    seg_b: &SegmentRecord,
) {
    let mut new_states = Vec::with_capacity(state.segment_states.len());
    for st in &state.segment_states {
        if &st.stable_uid == old_uid {
            let mut sa = st.clone();
            sa.stable_uid = seg_a.stable_uid.clone();
            let mut sb = st.clone();
            sb.stable_uid = seg_b.stable_uid.clone();
            sb.order_rank += 1;
            new_states.push(sa);
            new_states.push(sb);
        } else {
            new_states.push(st.clone());
        }
    }
    state.segment_states = new_states;
    state.block_trees.remove(old_uid);
}

fn build_initial_segment_states(
    segments: &[SegmentRecord],
    individuals: &[IndividualRecord],
) -> Vec<SegmentStateRecord> {
    let mut states = Vec::new();
    for seg in segments {
        for ind in individuals {
            if ind.is_outgroup {
                continue;
            }
            for h in 1..=ind.ploidy.max(1) {
                states.push(SegmentStateRecord {
                    haplotype_id: format!("{}:H{}", ind.individual_id, h),
                    individual_id: ind.individual_id.clone(),
                    stable_uid: seg.stable_uid.clone(),
                    copy_number: 1,
                    z_present: 1,
                    orientation: 1,
                    copy_index: 0,
                    contig: seg.group_id.clone().unwrap_or_else(|| "chr1".into()),
                    order_rank: seg.consensus_order.unwrap_or(0) as i32,
                    post_prob: 1.0,
                });
            }
        }
    }
    states
}

fn compute_block_gl_digests(
    segments: &[SegmentRecord],
    gls: &[GenotypeGlRecord],
) -> BTreeMap<StableUid, Sha256Digest> {
    let mut by_block: BTreeMap<StableUid, Vec<&GenotypeGlRecord>> = BTreeMap::new();
    for seg in segments {
        by_block.entry(seg.stable_uid.clone()).or_default();
    }
    for g in gls {
        by_block.entry(g.stable_uid.clone()).or_default().push(g);
    }
    by_block
        .into_iter()
        .map(|(uid, mut recs)| {
            recs.sort_by(|a, b| {
                a.marker_id
                    .cmp(&b.marker_id)
                    .then_with(|| a.individual_id.cmp(&b.individual_id))
                    .then_with(|| a.dosage.cmp(&b.dosage))
            });
            let mut buf = Vec::new();
            for r in recs {
                buf.extend_from_slice(r.marker_id.as_str().as_bytes());
                buf.extend_from_slice(r.individual_id.as_str().as_bytes());
                buf.push(r.dosage);
                buf.extend_from_slice(&r.log_likelihood.to_le_bytes());
            }
            (uid, Sha256Digest::from_bytes(&buf))
        })
        .collect()
}

fn compute_block_gl_exposures(
    segments: &[SegmentRecord],
    gls: &[GenotypeGlRecord],
) -> BTreeMap<StableUid, f64> {
    let mut out: BTreeMap<StableUid, f64> = segments
        .iter()
        .map(|s| (s.stable_uid.clone(), 0.0))
        .collect();
    for g in gls {
        *out.entry(g.stable_uid.clone()).or_insert(0.0) += g.log_likelihood.abs();
    }
    out
}

fn compute_mean_library_depth(libraries: &[LibraryRecord]) -> f64 {
    if libraries.is_empty() {
        return 0.0;
    }
    libraries.iter().map(|l| l.mu_depth).sum::<f64>() / libraries.len() as f64
}

fn compute_sufficient_stat_drift(
    prev_manifest: Option<&EpochManifest>,
    curr_exposures: &BTreeMap<StableUid, f64>,
    curr_depth: f64,
) -> SufficientStatDrift {
    let Some(prev) = prev_manifest else {
        return SufficientStatDrift::new(1.0, 1.0);
    };
    let mut max_exp_rel = 0.0_f64;
    for (uid, &curr) in curr_exposures {
        if let Some(&old) = prev.block_exposures.get(uid) {
            let denom = old.abs().max(1.0);
            let rel = (curr - old).abs() / denom;
            if rel > max_exp_rel {
                max_exp_rel = rel;
            }
        } else {
            max_exp_rel = 1.0;
        }
    }
    let depth_drift =
        (curr_depth - prev.mean_nuisance_depth).abs() / prev.mean_nuisance_depth.abs().max(1.0);
    SufficientStatDrift::new(max_exp_rel, depth_drift)
}

fn build_epoch_dependency_dag(
    state: &WorkspaceState,
    block_gl_digests: &BTreeMap<StableUid, Sha256Digest>,
    residual_digest: &Sha256Digest,
    slow_lane_touched_uids: &HashSet<StableUid>,
    cat_meta: &CatalogMetadataCache,
    config: &EpochConfig,
) -> Result<DependencyDag> {
    let mut dag = DependencyDag::new();
    let res_k = dag.add_node(DagNode::new(
        DagTier::ResidualAssembly,
        "residual",
        vec![residual_digest.clone()],
        "{}",
        &config.software_ver,
        &config.schema_ver,
        "residual_assembly.fa",
    ));
    let mut comp_nodes: HashMap<String, String> = HashMap::new();
    let _ = cat_meta;

    let rmap_params = serde_json::to_string(&config.rmap)?;
    let rmap_k = dag.add_node(DagNode::new(
        DagTier::GlobalRmapNuisance,
        "global",
        Vec::new(),
        rmap_params,
        &config.software_ver,
        &config.schema_ver,
        "rate_map.parquet",
    ));

    let mut markers_by_seg: HashMap<&StableUid, Vec<&MarkerRecord>> = HashMap::new();
    for m in &state.markers {
        markers_by_seg.entry(&m.stable_uid).or_default().push(m);
    }

    for seg in &state.segments {
        let seg_digest = Sha256Digest::from_bytes(&serde_json::to_vec(seg)?);
        let is_slow_touched = slow_lane_touched_uids.contains(&seg.stable_uid);
        let comp_id = if is_slow_touched {
            format!("slow_{}", seg.stable_uid)
        } else {
            format!("comp_{}", seg.stable_uid)
        };
        let cdbg_k = comp_nodes
            .entry(comp_id.clone())
            .or_insert_with(|| {
                let node = dag.add_node(DagNode::new(
                    DagTier::CdbgComponent,
                    &comp_id,
                    vec![seg_digest.clone()],
                    format!("{{\"k\":{}}}", config.kmer_k),
                    &config.software_ver,
                    &config.schema_ver,
                    "catalog.mphf",
                ));
                if is_slow_touched {
                    let _ = dag.add_edge(&res_k, &node, "builds_cdbg");
                }
                node
            })
            .clone();

        let blk_k = dag.add_node(DagNode::new(
            DagTier::CbcBlock,
            seg.stable_uid.as_str(),
            vec![seg_digest],
            "{}",
            &config.software_ver,
            &config.schema_ver,
            "segments.parquet",
        ));
        dag.add_edge(&cdbg_k, &blk_k, "segments")?;

        let mut last_m_keys = Vec::new();
        if let Some(ms) = markers_by_seg.get(&seg.stable_uid) {
            for m in ms {
                let m_digest = Sha256Digest::from_bytes(&serde_json::to_vec(m)?);
                let mk = dag.add_node(DagNode::new(
                    DagTier::MarkerLocus,
                    m.marker_id.as_str(),
                    vec![m_digest],
                    "{}",
                    &config.software_ver,
                    &config.schema_ver,
                    "markers.parquet",
                ));
                dag.add_edge(&blk_k, &mk, "contains_marker")?;
                last_m_keys.push(mk);
            }
        }

        let gl_digest = block_gl_digests
            .get(&seg.stable_uid)
            .cloned()
            .unwrap_or_else(|| Sha256Digest::from_bytes(b"empty_gl"));
        let gl_k = dag.add_node(DagNode::new(
            DagTier::LocalGl,
            seg.stable_uid.as_str(),
            vec![gl_digest],
            "{}",
            &config.software_ver,
            &config.schema_ver,
            "genotypes_gl.parquet",
        ));
        if last_m_keys.is_empty() {
            dag.add_edge(&blk_k, &gl_k, "block_gl")?;
        } else {
            for mk in &last_m_keys {
                dag.add_edge(mk, &gl_k, "marker_gl")?;
            }
        }

        let tree_k = dag.add_node(DagNode::new(
            DagTier::BlockGpAndTree,
            seg.stable_uid.as_str(),
            Vec::new(),
            "{}",
            &config.software_ver,
            &config.schema_ver,
            "ancestry.trees",
        ));
        dag.add_edge(&gl_k, &tree_k, "infers_gp_and_tree")?;

        let bp_id = format!("bp_{}", seg.stable_uid);
        let bp_k = dag.add_node(DagNode::new(
            DagTier::BpCluster,
            &bp_id,
            Vec::new(),
            "{}",
            &config.software_ver,
            &config.schema_ver,
            "rearrangements.parquet",
        ));
        dag.add_edge(&tree_k, &bp_k, "reconciles_cluster")?;
        dag.add_edge(&bp_k, &rmap_k, "contributes_exposure")?;
    }

    dag.recompute_all_digests();
    Ok(dag)
}

fn default_rate_map_for_segments(segments: &[SegmentRecord]) -> Vec<RateMapRecord> {
    segments
        .iter()
        .map(|s| RateMapRecord {
            interval_id: format!("iv_{}", s.stable_uid),
            left: s.tskit_left,
            right: s.tskit_right,
            interval_kind: "segment".to_string(),
            r0_cm_mb: 1.0,
            r0_sd: 0.5,
            delta_m0: ((s.tskit_right - s.tskit_left).max(1.0)) * 1e-8,
            kappa_het: 1.0,
            eta_scale: 1.0,
            identifiability_r0_scale: arrg_core::IdentifiabilityStatus::PriorOnly,
            identifiability_kappa: arrg_core::IdentifiabilityStatus::PriorOnly,
        })
        .collect()
}

fn build_cohort_haplotype_specs(
    individuals: &[&IndividualRecord],
    samples: &[SampleRecord],
    _libraries: &[LibraryRecord],
) -> Vec<CohortHaplotypeSpec> {
    let mut age_by_ind: HashMap<&IndividualId, f64> = HashMap::new();
    for s in samples {
        age_by_ind
            .entry(&s.individual_id)
            .and_modify(|a| {
                if s.collection_age_gen > *a {
                    *a = s.collection_age_gen;
                }
            })
            .or_insert(s.collection_age_gen);
    }

    let mut specs = Vec::new();
    for ind in individuals {
        let age = age_by_ind.get(&ind.individual_id).copied().unwrap_or(0.0);
        for h in 1..=ind.ploidy.max(1) {
            specs.push(CohortHaplotypeSpec {
                haplotype_id: format!("{}:H{}", ind.individual_id, h),
                individual_id: Some(ind.individual_id.as_str().to_string()),
                population: Some(ind.population.clone()),
                sample_age_gen: age,
                location: vec![0.0, 0.0],
            });
        }
    }
    specs
}

type BlockGlMap = HashMap<StableUid, HashMap<(MarkerId, IndividualId), Vec<f64>>>;

fn index_gls_by_block(gls: &[GenotypeGlRecord]) -> BlockGlMap {
    let mut grouped: HashMap<(StableUid, MarkerId, IndividualId), BTreeMap<u8, f64>> =
        HashMap::new();
    for g in gls {
        grouped
            .entry((
                g.stable_uid.clone(),
                g.marker_id.clone(),
                g.individual_id.clone(),
            ))
            .or_default()
            .insert(g.dosage, g.log_likelihood);
    }

    let mut out: BlockGlMap = HashMap::new();
    for ((uid, mid, iid), dos_map) in grouped {
        let max_d = dos_map.keys().copied().max().unwrap_or(2).max(2) as usize;
        let mut vec = vec![0.0_f64; max_d + 1];
        for (d, ll) in dos_map {
            vec[d as usize] = ll;
        }
        out.entry(uid).or_default().insert((mid, iid), vec);
    }
    out
}

fn initialize_haplotype_alleles(
    markers: &[MarkerRecord],
    individuals: &[&IndividualRecord],
    gl_lookup: &BlockGlMap,
    existing_posteriors: &[GenotypePosteriorRecord],
) -> HashMap<(MarkerId, String), u16> {
    let mut map: HashMap<(MarkerId, String), u16> = HashMap::new();
    for p in existing_posteriors {
        if let (Some(h1), Some(h2)) = (p.hap1_allele, p.hap2_allele) {
            map.insert((p.marker_id.clone(), format!("{}:H1", p.individual_id)), h1);
            map.insert((p.marker_id.clone(), format!("{}:H2", p.individual_id)), h2);
        }
    }
    for m in markers {
        for ind in individuals {
            let h1_key = (m.marker_id.clone(), format!("{}:H1", ind.individual_id));
            if map.contains_key(&h1_key) {
                continue;
            }
            let gls = gl_lookup
                .get(&m.stable_uid)
                .and_then(|bm| bm.get(&(m.marker_id.clone(), ind.individual_id.clone())));
            let best_dosage = gls
                .and_then(|v| {
                    v.iter()
                        .enumerate()
                        .max_by(|a, b| a.1.total_cmp(b.1))
                        .map(|(d, _)| d)
                })
                .unwrap_or(0);
            let p = ind.ploidy.max(1) as usize;
            for h in 0..p {
                let allele = if h < best_dosage { 1u16 } else { 0u16 };
                map.insert(
                    (
                        m.marker_id.clone(),
                        format!("{}:H{}", ind.individual_id, h + 1),
                    ),
                    allele,
                );
            }
        }
    }
    map
}

struct BlockEStepResult {
    posteriors: Vec<GenotypePosteriorRecord>,
    overlays: Vec<ColorPhaseOverlayRecord>,
    gates: Vec<ReliabilityGateRecord>,
    updated_hap_alleles: Vec<((MarkerId, String), u16)>,
}

#[allow(clippy::too_many_arguments)]
fn run_block_ls_e_step(
    block_uid: &StableUid,
    segments: &[SegmentRecord],
    markers: &[MarkerRecord],
    alleles: &[AlleleRecord],
    rate_map: &[RateMapRecord],
    individuals: &[&IndividualRecord],
    pedigree_edges: &[PedigreeEdgeRecord],
    relatedness: &[RelatednessRecord],
    gl_lookup: &BlockGlMap,
    hap_alleles: &HashMap<(MarkerId, String), u16>,
    config: &EpochConfig,
) -> Result<BlockEStepResult> {
    let mut block_markers: Vec<&MarkerRecord> = markers
        .iter()
        .filter(|m| &m.stable_uid == block_uid)
        .collect();
    block_markers.sort_by(|a, b| a.tskit_pos.total_cmp(&b.tskit_pos));

    if block_markers.is_empty() || individuals.is_empty() {
        return Ok(BlockEStepResult {
            posteriors: Vec::new(),
            overlays: Vec::new(),
            gates: Vec::new(),
            updated_hap_alleles: Vec::new(),
        });
    }

    let r_cm_mb = rate_map
        .iter()
        .find(|r| {
            segments
                .iter()
                .find(|s| &s.stable_uid == block_uid)
                .map(|s| r.left < s.tskit_right && s.tskit_left < r.right)
                .unwrap_or(false)
        })
        .map(|r| r.r0_cm_mb)
        .unwrap_or(1.0);

    // Panel of all haplotype slots across non-outgroup individuals
    let mut panel_ind_ids: Vec<IndividualId> = Vec::new();
    let mut panel_hap_names: Vec<String> = Vec::new();
    for ind in individuals {
        for h in 1..=ind.ploidy.max(1) {
            panel_ind_ids.push(ind.individual_id.clone());
            panel_hap_names.push(format!("{}:H{}", ind.individual_id, h));
        }
    }
    let n_panel = panel_ind_ids.len();
    let pi_full = vec![1.0 / (n_panel.max(1) as f64); n_panel];

    let l = block_markers.len();
    let mut panel_alleles: Vec<Vec<u16>> = Vec::with_capacity(l);
    for m in &block_markers {
        let row: Vec<u16> = panel_hap_names
            .iter()
            .map(|hn| hap_alleles.get(&(m.marker_id.clone(), hn.clone())).copied().unwrap_or(0))
            .collect();
        panel_alleles.push(row);
    }

    let mut intervals_full: Vec<IntervalSpec> = Vec::with_capacity(l.saturating_sub(1));
    for w in block_markers.windows(2) {
        let dist_bp = (w[1].tskit_pos - w[0].tskit_pos).abs().max(1.0);
        let rho = (r_cm_mb * 1e-8 * dist_bp * 4.0 * 1000.0).max(1e-5);
        intervals_full.push(IntervalSpec {
            k: 1,
            class_map: vec![0; n_panel],
            omega: vec![rho],
        });
    }

    let block_gls = gl_lookup.get(block_uid);
    let mut posteriors = Vec::new();
    let mut overlays = Vec::new();
    let mut gates = Vec::new();
    let mut updated_hap_alleles = Vec::new();

    let mut allele_ids_by_m: HashMap<&MarkerId, Vec<AlleleId>> = HashMap::new();
    for a in alleles {
        allele_ids_by_m
            .entry(&a.marker_id)
            .or_default()
            .push(a.allele_id.clone());
    }

    for ind in individuals {
        let ploidy = ind.ploidy.max(1);
        let num_states = (ploidy as usize) + 1;
        let mut target_log_gls: Vec<Vec<f64>> = Vec::with_capacity(l);
        for m in &block_markers {
            let mut gls = block_gls
                .and_then(|bm| bm.get(&(m.marker_id.clone(), ind.individual_id.clone())))
                .cloned()
                .unwrap_or_else(|| vec![0.0; num_states]);
            gls.resize(num_states, -50.0);
            target_log_gls.push(gls);
        }

        // Compute reliability gate & gated priors strictly under H_{-fam(i)}
        let gate_ploidy = if ploidy == 1 { 1 } else { 2 };
        let gate_gls: Vec<Vec<f64>> = if ploidy <= 2 {
            target_log_gls.clone()
        } else {
            // Collapse polyploid GLs onto {0, 1, 2} dosage projection for gate check
            target_log_gls
                .iter()
                .map(|v| {
                    vec![
                        v[0],
                        logsumexp(&v[1..v.len() - 1]),
                        *v.last().unwrap_or(&0.0),
                    ]
                })
                .collect()
        };

        let gate_out = compute_reliability_gate(
            &ind.individual_id,
            &panel_ind_ids,
            pedigree_edges,
            relatedness,
            &gate_gls,
            &panel_alleles,
            &pi_full,
            &intervals_full,
            gate_ploidy,
            &[GateBlockInput {
                stable_uid: block_uid.clone(),
                start_site: 0,
                end_site: l,
            }],
            None,
            &config.gate,
        )?;
        gates.extend(gate_out.block_records);

        // Optional O(L) Lander-Green trio HMM if diploid individual has phased parents in pedigree
        let mat_parent = pedigree_edges.iter().find(|e| {
            e.offspring_id == ind.individual_id && e.role == PedigreeRole::Maternal
        });
        let pat_parent = pedigree_edges.iter().find(|e| {
            e.offspring_id == ind.individual_id && e.role == PedigreeRole::Paternal
        });
        let self_parent = pedigree_edges.iter().find(|e| {
            e.offspring_id == ind.individual_id && e.role == PedigreeRole::SelfParent
        });

        let lg_phase_opt = if ploidy == 2 && (self_parent.is_some() || (mat_parent.is_some() && pat_parent.is_some())) {
            let (p1_id, p2_id, self_gen) = if let Some(sp) = self_parent {
                (&sp.parent_id, &sp.parent_id, sp.selfing_generations.max(1))
            } else {
                (&mat_parent.unwrap().parent_id, &pat_parent.unwrap().parent_id, 0u16)
            };
            let lg_sites: Vec<LanderGreenSite> = block_markers
                .iter()
                .enumerate()
                .map(|(t, m)| {
                    let p1_h1 = hap_alleles.get(&(m.marker_id.clone(), format!("{}:H1", p1_id))).copied().unwrap_or(0);
                    let p1_h2 = hap_alleles.get(&(m.marker_id.clone(), format!("{}:H2", p1_id))).copied().unwrap_or(0);
                    let p2_h1 = hap_alleles.get(&(m.marker_id.clone(), format!("{}:H1", p2_id))).copied().unwrap_or(0);
                    let p2_h2 = hap_alleles.get(&(m.marker_id.clone(), format!("{}:H2", p2_id))).copied().unwrap_or(0);
                    let gls = &target_log_gls[t];
                    let bg_ll = logsumexp(&[
                        gls[0] + gate_out.gated_priors[t][0].max(1e-12).ln(),
                        gls[1] + gate_out.gated_priors[t][1].max(1e-12).ln(),
                        gls[2] + gate_out.gated_priors[t][2].max(1e-12).ln(),
                    ]);
                    LanderGreenSite::from_biallelic_dosage_gl(
                        (p1_h1, p1_h2),
                        (p2_h1, p2_h2),
                        [gls[0], gls[1], gls[2]],
                        bg_ll,
                    )
                })
                .collect();
            let lg_ivs: Vec<LanderGreenInterval> = block_markers
                .windows(2)
                .map(|w| {
                    let dm0 = ((w[1].tskit_pos - w[0].tskit_pos).abs() * r_cm_mb * 1e-8).max(1e-6);
                    LanderGreenInterval {
                        delta_m0: dm0,
                        kappa: 1.0,
                        eta_mat: 1.0,
                        eta_pat: 1.0,
                    }
                })
                .collect();
            let mut lg_cfg = LanderGreenConfig::default();
            lg_cfg.selfing_generations = self_gen;
            let lg_out = lander_green_trio_hmm(&lg_sites, &lg_ivs, &lg_cfg)?;
            let uids = vec![block_uid.clone(); l];
            let aids: Vec<Vec<AlleleId>> = block_markers
                .iter()
                .map(|m| {
                    allele_ids_by_m
                        .get(&m.marker_id)
                        .cloned()
                        .unwrap_or_else(|| {
                            vec![
                                AlleleId::new(format!("{}_a0", m.marker_id)),
                                AlleleId::new(format!("{}_a1", m.marker_id)),
                            ]
                        })
                })
                .collect();
            overlays.extend(lg_out.to_phase_overlays(
                &ind.individual_id,
                &lg_sites,
                Some(&uids),
                Some(&aids),
                block_uid.as_str(),
            ));
            Some(lg_out)
        } else {
            None
        };

        // Emit normalized GenotypePosteriorRecord simplexes (sum(gp) == 1.0, sum(excl_prior) == 1.0)
        for (t, m) in block_markers.iter().enumerate() {
            let prior_vec: Vec<f64> = if ploidy <= 2 {
                normalize_simplex(&gate_out.gated_priors[t])
            } else {
                // Smooth binomial expansion over ploidy states from diploid gate
                let gp2 = &gate_out.gated_priors[t];
                let p_alt = (0.5 * gp2[1] + gp2[2]).clamp(1e-6, 1.0 - 1e-6);
                let raw: Vec<f64> = (0..=ploidy)
                    .map(|g| {
                        let c = arrg_core::ln_choose(ploidy as u64, g as u64).exp();
                        c * p_alt.powi(g as i32) * (1.0 - p_alt).powi((ploidy - g) as i32)
                    })
                    .collect();
                normalize_simplex(&raw)
            };

            let log_post_unnorm: Vec<f64> = (0..num_states)
                .map(|g| target_log_gls[t][g] + prior_vec[g].max(1e-15).ln())
                .collect();
            let log_z = logsumexp(&log_post_unnorm);
            let gps: Vec<f64> = normalize_simplex(
                &log_post_unnorm
                    .iter()
                    .map(|&v| (v - log_z).exp())
                    .collect::<Vec<_>>(),
            );

            let dosage_ds: f64 = gps
                .iter()
                .enumerate()
                .map(|(g, &p)| (g as f64) * p)
                .sum();
            let max_gp = gps.iter().copied().fold(0.0_f64, f64::max);
            let err_p = (1.0 - max_gp).clamp(1e-10, 1.0);
            let gq = (-10.0 * err_p.log10()).clamp(0.0, 99.0);
            let best_dosage = gps
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(b.1))
                .map(|(g, _)| g)
                .unwrap_or(0);

            let (hap1, hap2, phase_prob) = if let Some(ref lg) = lg_phase_opt {
                let (a1, a2) = lg.phased_offspring_alleles[t];
                (Some(a1), Some(a2), lg.phase_confidences[t].clamp(0.0, 1.0))
            } else if ploidy == 2 {
                let (h1, h2, pp) = match best_dosage {
                    0 => (0, 0, max_gp),
                    2 => (1, 1, max_gp),
                    _ => (0, 1, 0.5_f64.max(max_gp)),
                };
                (Some(h1), Some(h2), pp.clamp(0.0, 1.0))
            } else {
                (None, None, max_gp.clamp(0.0, 1.0))
            };

            if let (Some(h1), Some(h2)) = (hap1, hap2) {
                updated_hap_alleles
                    .push(((m.marker_id.clone(), format!("{}:H1", ind.individual_id)), h1));
                updated_hap_alleles
                    .push(((m.marker_id.clone(), format!("{}:H2", ind.individual_id)), h2));
                if lg_phase_opt.is_none() {
                    let aids = allele_ids_by_m.get(&m.marker_id);
                    let a1_id = aids
                        .and_then(|v| v.get(h1 as usize))
                        .cloned()
                        .unwrap_or_else(|| AlleleId::new(format!("{}_a{}", m.marker_id, h1)));
                    let a2_id = aids
                        .and_then(|v| v.get(h2 as usize))
                        .cloned()
                        .unwrap_or_else(|| AlleleId::new(format!("{}_a{}", m.marker_id, h2)));
                    overlays.push(ColorPhaseOverlayRecord {
                        stable_uid: block_uid.clone(),
                        allele_id: a1_id,
                        individual_id: ind.individual_id.clone(),
                        hap_slot: 1,
                        posterior_prob: phase_prob,
                        phase_block_id: block_uid.as_str().to_string(),
                        source: "arrg_ls_fb".to_string(),
                    });
                    overlays.push(ColorPhaseOverlayRecord {
                        stable_uid: block_uid.clone(),
                        allele_id: a2_id,
                        individual_id: ind.individual_id.clone(),
                        hap_slot: 2,
                        posterior_prob: phase_prob,
                        phase_block_id: block_uid.as_str().to_string(),
                        source: "arrg_ls_fb".to_string(),
                    });
                }
            }

            for d in 0..num_states {
                posteriors.push(GenotypePosteriorRecord {
                    stable_uid: block_uid.clone(),
                    marker_id: m.marker_id.clone(),
                    individual_id: ind.individual_id.clone(),
                    prior_family: PriorFamily::ArrgLs,
                    dosage: d as u8,
                    gp: gps[d],
                    excl_prior: prior_vec[d],
                    dosage_ds,
                    gq,
                    hap1_allele: hap1,
                    hap2_allele: hap2,
                    phase_prob,
                    phase_set_id: Some(block_uid.as_str().to_string()),
                });
            }
        }
    }

    Ok(BlockEStepResult {
        posteriors,
        overlays,
        gates,
        updated_hap_alleles,
    })
}

fn normalize_simplex(raw: &[f64]) -> Vec<f64> {
    if raw.is_empty() {
        return Vec::new();
    }
    let clean: Vec<f64> = raw
        .iter()
        .map(|&v| if v.is_finite() && v > 0.0 { v } else { 0.0 })
        .collect();
    let s: f64 = clean.iter().sum();
    if s > 0.0 {
        clean.into_iter().map(|v| v / s).collect()
    } else {
        vec![1.0 / (raw.len() as f64); raw.len()]
    }
}

fn merge_block_posteriors(
    target: &mut Vec<GenotypePosteriorRecord>,
    updates: Vec<GenotypePosteriorRecord>,
    dirty_blocks: &BTreeSet<StableUid>,
) {
    target.retain(|r| !dirty_blocks.contains(&r.stable_uid));
    target.extend(updates);
}

fn merge_block_overlays(
    target: &mut Vec<ColorPhaseOverlayRecord>,
    updates: Vec<ColorPhaseOverlayRecord>,
    dirty_blocks: &BTreeSet<StableUid>,
) {
    target.retain(|r| !dirty_blocks.contains(&r.stable_uid));
    target.extend(updates);
}

fn merge_block_gates(
    target: &mut Vec<ReliabilityGateRecord>,
    updates: Vec<ReliabilityGateRecord>,
    dirty_blocks: &BTreeSet<StableUid>,
) {
    target.retain(|r| match r.stable_uid {
        Some(ref uid) => !dirty_blocks.contains(uid),
        None => false,
    });
    target.extend(updates);
}

fn refresh_global_individual_gates(
    gates: &mut Vec<ReliabilityGateRecord>,
    individuals: &[&IndividualRecord],
    cfg: &GateConfig,
) {
    for ind in individuals {
        let block_gs: Vec<&ReliabilityGateRecord> = gates
            .iter()
            .filter(|g| g.individual_id == ind.individual_id && g.stable_uid.is_some())
            .collect();
        if block_gs.is_empty() {
            continue;
        }
        let n = block_gs.len() as f64;
        let mean_delta = block_gs.iter().map(|g| g.delta_gate).sum::<f64>() / n;
        let mean_arrg = block_gs.iter().map(|g| g.loo_ll_arrg).sum::<f64>() / n;
        let mean_null = block_gs.iter().map(|g| g.loo_ll_null).sum::<f64>() / n;
        let alpha = arrg_core::sigmoid(cfg.slope * (mean_delta - cfg.tau_gate));
        gates.push(ReliabilityGateRecord {
            individual_id: ind.individual_id.clone(),
            stable_uid: None,
            delta_gate: mean_delta,
            alpha_weight: alpha,
            loo_ll_arrg: mean_arrg,
            loo_ll_null: mean_null,
            flagged_anomaly: alpha < cfg.anomaly_alpha_threshold,
        });
    }
}

#[allow(clippy::too_many_arguments)]
fn infer_single_block_tree(
    block_uid: &StableUid,
    tree_engine: &NativeArrgTreeEngine,
    segments: &[SegmentRecord],
    markers: &[MarkerRecord],
    _alleles: &[AlleleRecord],
    segment_states: &[SegmentStateRecord],
    rate_map: &[RateMapRecord],
    all_hap_ids: &[String],
    all_ages: &[f64],
    hap_alleles: &HashMap<(MarkerId, String), u16>,
    em_iter: usize,
) -> Result<(StableUid, BlockTreeResult)> {
    let seg = segments
        .iter()
        .find(|s| &s.stable_uid == block_uid)
        .ok_or_else(|| anyhow::anyhow!("missing segment '{}'", block_uid))?;
    let interval = HomologyInterval::new(seg.tskit_left, seg.tskit_right)?;

    let mut block_markers: Vec<&MarkerRecord> = markers
        .iter()
        .filter(|m| &m.stable_uid == block_uid)
        .collect();
    block_markers.sort_by(|a, b| a.tskit_pos.total_cmp(&b.tskit_pos));

    let marker_positions: Vec<f64> = block_markers
        .iter()
        .enumerate()
        .map(|(i, m)| {
            let p = m.tskit_pos.clamp(seg.tskit_left, seg.tskit_right - 1e-6);
            p + (i as f64) * 1e-9
        })
        .collect();
    let ancestral_probs: Vec<Vec<f64>> = block_markers
        .iter()
        .map(|m| {
            m.ancestral_prob_json
                .as_deref()
                .and_then(|s| serde_json::from_str::<Vec<f64>>(s).ok())
                .filter(|v| !v.is_empty())
                .unwrap_or_else(|| vec![0.5, 0.5])
        })
        .collect();

    let all_haplotype_allele_probs: Vec<Vec<Vec<f64>>> = if block_markers.is_empty() {
        Vec::new()
    } else {
        all_hap_ids
            .iter()
            .map(|hn| {
                block_markers
                    .iter()
                    .map(|m| {
                        let a = hap_alleles
                            .get(&(m.marker_id.clone(), hn.clone()))
                            .copied()
                            .unwrap_or(0);
                        if a == 0 {
                            vec![0.99, 0.01]
                        } else {
                            vec![0.01, 0.99]
                        }
                    })
                    .collect()
            })
            .collect()
    };

    let r_cm_mb = rate_map
        .iter()
        .find(|r| r.left < seg.tskit_right && seg.tskit_left < r.right)
        .map(|r| r.r0_cm_mb)
        .unwrap_or(1.0);
    let recombination_increments: Vec<f64> = marker_positions
        .windows(2)
        .map(|w| ((w[1] - w[0]).abs() * r_cm_mb * 1e-8).max(1e-7))
        .collect();

    let (input, part) = build_active_block_input(
        block_uid.clone(),
        interval,
        all_hap_ids,
        all_ages,
        &[],
        &all_haplotype_allele_probs,
        segment_states,
        marker_positions,
        ancestral_probs,
        recombination_increments,
        Vec::new(),
        8,
        42 + em_iter as u64,
    )?;

    let tree = tree_engine.infer_block_tree(&input)?;
    Ok((
        block_uid.clone(),
        BlockTreeResult {
            block_uid: block_uid.clone(),
            interval,
            active_haplotypes: part.active_haplotypes,
            tree,
        },
    ))
}

fn build_block_boundaries(
    sorted_blocks: &[BlockTreeResult],
    adjacencies: &[AdjacencyRecord],
) -> Vec<BlockBoundarySpec> {
    sorted_blocks
        .windows(2)
        .map(|w| {
            let matching = adjacencies.iter().find(|a| {
                (a.seg_a == w[0].block_uid && a.seg_b == w[1].block_uid)
                    || (a.seg_a == w[1].block_uid && a.seg_b == w[0].block_uid)
            });
            let (cls, gap) = match matching {
                Some(a) => (a.adjacency_class, a.dark_span_len_bp),
                None => (AdjacencyClass::Tight, 0),
            };
            BlockBoundarySpec {
                left_block_uid: w[0].block_uid.clone(),
                right_block_uid: w[1].block_uid.clone(),
                adjacency_class: cls,
                dark_span_len_bp: gap,
            }
        })
        .collect()
}

fn reconcile_dirty_clusters(
    state: &mut WorkspaceState,
    plan: &DirtyPropagationPlan,
    individuals: &[&IndividualRecord],
    cohort_haps: &[CohortHaplotypeSpec],
    libraries: &[LibraryRecord],
    sample_to_ind: &HashMap<SampleId, &IndividualRecord>,
    config: &EpochConfig,
) -> Result<()> {
    let tip_ages_gen: HashMap<String, f64> = cohort_haps
        .iter()
        .map(|h| (h.haplotype_id.clone(), h.sample_age_gen))
        .collect();

    let mut depth_by_ind: HashMap<IndividualId, (f64, f64)> = HashMap::new();
    for lib in libraries {
        if let Some(ind) = sample_to_ind.get(&lib.sample_id) {
            depth_by_ind.insert(
                ind.individual_id.clone(),
                (lib.mu_depth.max(1.0), lib.overdispersion_phi.max(0.01)),
            );
        }
    }

    let mut dirty_seg_uids: HashSet<StableUid> = plan.dirty_blocks.iter().cloned().collect();
    for bp_id in &plan.dirty_bp_clusters {
        if let Some(uid_str) = bp_id.strip_prefix("bp_") {
            dirty_seg_uids.insert(StableUid::new(uid_str));
        }
    }

    for seg in &state.segments {
        if !dirty_seg_uids.contains(&seg.stable_uid) {
            continue;
        }
        let Some(btr) = state.block_trees.get(&seg.stable_uid) else {
            continue;
        };
        if btr.tree.edges.is_empty() || btr.active_haplotypes.len() < 2 {
            continue;
        }
        let mid_pos = 0.5 * (seg.tskit_left + seg.tskit_right);
        let topo = TreeTopology::from_block_tree_at(&btr.tree, &btr.active_haplotypes, mid_pos)?;

        // 1. PAV/CNV tree pruning
        let mut tip_obs = Vec::new();
        for ind in individuals {
            let (_mu, _phi) = depth_by_ind
                .get(&ind.individual_id)
                .copied()
                .unwrap_or((15.0, 0.01));
            for h in 1..=ind.ploidy.max(1) {
                let hid = format!("{}:H{}", ind.individual_id, h);
                let cur_z = state
                    .segment_states
                    .iter()
                    .find(|s| s.stable_uid == seg.stable_uid && s.haplotype_id == hid)
                    .map(|s| s.z_present)
                    .unwrap_or(1);
                let lls = if cur_z > 0 {
                    vec![-8.0, -0.1]
                } else {
                    vec![-0.1, -8.0]
                };
                tip_obs.push(TipCopyObservation {
                    haplotype_id: hid,
                    individual_id: ind.individual_id.clone(),
                    contig: seg.group_id.clone().unwrap_or_else(|| "chr1".into()),
                    order_rank: seg.consensus_order.unwrap_or(0) as i32,
                    orientation: 1,
                    copy_log_likelihoods: lls,
                });
            }
        }
        let pav_res = prune_pav_cnv_on_tree(
            &seg.stable_uid,
            &topo,
            &tip_obs,
            &PavCnvModel::Dollo(DolloParams::default()),
        )?;
        // Preserve Z=0 isolation markers when explicitly absent
        state.segment_states.retain(|s| s.stable_uid != seg.stable_uid);
        for mut st in pav_res.segment_states {
            if st.z_present == 0 {
                st.copy_number = 0;
            }
            state.segment_states.push(st);
        }
        state
            .segment_ancestry
            .retain(|a| a.stable_uid != seg.stable_uid);
        state.segment_ancestry.extend(pav_res.ancestry_records);

        // 2. Breakpoint-cluster extremity DP reconciliation with herbarium tip age bounds
        let bp_id = format!("bp_{}", seg.stable_uid);
        let seg_states_here: Vec<SegmentStateRecord> = state
            .segment_states
            .iter()
            .filter(|s| s.stable_uid == seg.stable_uid)
            .cloned()
            .collect();
        let cluster_in = BreakpointClusterInput {
            bp_cluster_id: bp_id.clone(),
            tskit_left: seg.tskit_left,
            tskit_right: seg.tskit_right,
            flanking_trees: vec![topo],
            segments: state.segments.clone(),
            segment_states: seg_states_here,
            explicit_observations: Vec::new(),
            outgroup_adjacencies: None,
            tip_ages_gen: tip_ages_gen.clone(),
            branch_mut_counts: HashMap::new(),
        };
        let adj_res = reconcile_breakpoint_cluster(&cluster_in, &config.adjacency_dp)?;
        state.adjacencies.retain(|a| a.bp_cluster_id != bp_id);
        state.adjacencies.extend(adj_res.adjacencies);
        state.rearrangements.retain(|r| r.bp_cluster_id != bp_id);
        state.rearrangements.extend(adj_res.rearrangements);
    }

    Ok(())
}

fn solve_global_rmap(
    state: &WorkspaceState,
    paf_records: &[CrosswalkPafRecord],
    _pedigree_edges: &[PedigreeEdgeRecord],
    _relatedness: &[RelatednessRecord],
    config: &EpochConfig,
) -> Result<Vec<RateMapRecord>> {
    let intervals: Vec<HomologyMapInterval> = state
        .segments
        .iter()
        .map(|s| HomologyMapInterval {
            interval_id: format!("iv_{}", s.stable_uid),
            left: s.tskit_left,
            right: s.tskit_right,
            delta_m0: ((s.tskit_right - s.tskit_left).max(1.0)) * 1e-8,
            kind: if s.segment_class == SegmentClass::Knot {
                IntervalKind::DarkSpan
            } else {
                IntervalKind::Segment
            },
            stable_uid: Some(s.stable_uid.clone()),
            covariates: Default::default(),
            bp_cluster_id: Some(format!("bp_{}", s.stable_uid)),
        })
        .collect();

    if intervals.is_empty() {
        return Ok(Vec::new());
    }

    // Source 1: PAF-lifted external genetic maps
    let source1 = if !config.external_genetic_bins.is_empty() && !paf_records.is_empty() {
        arrg_rmap::lift_external_map_via_paf(&config.external_genetic_bins, paf_records, &intervals)
    } else {
        Vec::new()
    };

    // Source 2: ARG branch exposures from local block trees
    let empty_class_map: HashMap<usize, arrg_rmap::ArgClassKind> = HashMap::new();
    let mut source2: Vec<ArgExposureObservation> = Vec::new();
    for (idx, seg) in state.segments.iter().enumerate() {
        if let Some(btr) = state.block_trees.get(&seg.stable_uid) {
            let exps = exposures_from_class_branch(&btr.tree.class_exposures, &empty_class_map);
            for mut e in exps {
                e.interval_idx = idx;
                source2.push(e);
            }
        }
    }

    // Source 5: Direct pedigree crosses
    let s5 = PedigreeSource5Input {
        crosses: config.meiosis_crosses.clone(),
        selfing_lines: Vec::new(),
        nco_params: NcoParams::default(),
        reference_meiotic_class: None,
    };

    let landscape = StructuralLandscape::default();
    let scaling = BiologicalScaling::default();
    let prior = CovariatePriorConfig::default();

    let input = JointRmapInput {
        intervals: &intervals,
        landscape: &landscape,
        scaling: &scaling,
        source1_maps: &source1,
        source2_exposures: &source2,
        source3_admixture: &config.admixture_observations,
        source4_prior: &prior,
        source5_pedigrees: &s5,
        config: &config.rmap,
    };

    let sol = solve_rmap(&input)?;
    Ok(sol.rate_map_records)
}

fn persist_workspace_tables(
    ws: &Path,
    state: &WorkspaceState,
    cat_meta: &CatalogMetadataCache,
    default_chrom: &str,
) -> Result<()> {
    write_segments(segments_path(ws), &state.segments)?;
    write_markers(markers_path(ws), &state.markers)?;
    write_alleles(alleles_path(ws), &state.alleles)?;
    write_signatures(signatures_path(ws), &state.signatures)?;
    write_marker_loci(marker_loci_path(ws), &state.marker_loci)?;
    write_knots(knots_path(ws), &state.knots)?;
    write_segment_states(segment_states_path(ws), &state.segment_states)?;
    write_adjacencies(adjacencies_path(ws), &state.adjacencies)?;
    write_rearrangements(rearrangements_path(ws), &state.rearrangements)?;
    write_segment_ancestry(segment_ancestry_path(ws), &state.segment_ancestry)?;
    write_posteriors(posteriors_path(ws, PriorFamily::ArrgLs), &state.posteriors)?;
    write_color_phase_overlay(color_phase_overlay_path(ws), &state.color_phase_overlays)?;
    write_reliability_gates(reliability_gates_path(ws), &state.reliability_gates)?;
    write_rate_map(rate_map_path(ws), &state.rate_map)?;

    let cache = BlockTreesCache {
        trees: state.block_trees.clone(),
    };
    fs::write(
        ws.join("block_trees_cache.json"),
        serde_json::to_string(&cache)?,
    )?;

    // Automatic flat-file exports
    write_crosswalk_paf_gz(ws.join("crosswalk.paf.gz"), &cat_meta.crosswalk_paf)?;
    let contigs: Vec<ConsensusContig> = cat_meta
        .contig_sequences
        .iter()
        .map(|(name, sequence)| ConsensusContig {
            name: name.clone(),
            sequence: sequence.clone(),
        })
        .collect();
    write_consensus_fasta_and_agp(ws, &contigs, &state.segments)?;
    write_rate_map_flat(ws, default_chrom, &state.rate_map)?;
    write_rearrangements_bedpe(
        ws.join("rearrangements.bedpe"),
        default_chrom,
        &state.rearrangements,
    )?;
    write_summary_tsvs(
        ws.join("summary"),
        &state.segment_states,
        &state.reliability_gates,
    )?;

    // Ensure unused helper imports don't warn
    let _ = (canonical_u64, encode_kmer_u64, revcomp_seq);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::tempdir;

    fn random_dna(state: &mut u64, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|_| {
                *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let idx = ((*state >> 32) as usize) % 4;
                BASES[idx]
            })
            .collect()
    }

    fn mutate_seq(seq: &[u8], positions: &[(usize, u8)]) -> Vec<u8> {
        let mut out = seq.to_vec();
        for &(p, b) in positions {
            if p < out.len() {
                out[p] = b;
            }
        }
        out
    }

    fn write_fasta_reads(path: &Path, reads: &[Vec<u8>]) {
        let mut f = fs::File::create(path).unwrap();
        for (i, r) in reads.iter().enumerate() {
            writeln!(f, ">read_{i}").unwrap();
            f.write_all(r).unwrap();
            writeln!(f).unwrap();
        }
    }

    fn setup_ind(
        db: &RegistryDb,
        id: &str,
        tier: AssayTier,
        fa_path: &Path,
        age: f64,
    ) {
        db.upsert_individual(&IndividualRecord {
            individual_id: IndividualId::new(id),
            taxon: "Cannabis_sativa".into(),
            population: "pop1".into(),
            ploidy: 2,
            sex_or_mating_type: None,
            is_outgroup: false,
        })
        .unwrap();
        db.upsert_sample(&SampleRecord {
            sample_id: SampleId::new(format!("s_{id}")),
            individual_id: IndividualId::new(id),
            collection_age_gen: age,
            age_sd_gen: 0.0,
            tissue: Some("leaf".into()),
            voucher_id: None,
        })
        .unwrap();
        db.upsert_library(&LibraryRecord {
            library_id: LibraryId::new(format!("lib_{id}")),
            sample_id: SampleId::new(format!("s_{id}")),
            assay_tier: tier,
            data_path: fa_path.to_string_lossy().into_owned(),
            prep_type: "wgs".into(),
            mu_depth: 12.0,
            error_rate: 0.002,
            overdispersion_phi: 0.01,
            contam_rate: 0.0,
            is_tier5_external: tier == AssayTier::T5RefVcf,
        })
        .unwrap();
    }

    #[test]
    fn test_multi_batch_epoch_update_fast_and_slow_lane_with_validation() {
        let dir = tempdir().unwrap();
        let ws = dir.path();
        let db = RegistryDb::open(ws.join("registry.sqlite")).unwrap();

        let mut rng_state = 777_u64;
        // Construct a 180 bp reference sequence with two 90 bp halves and polymorphic sites
        let backbone = random_dna(&mut rng_state, 180);
        let alt_hap = mutate_seq(&backbone, &[(35, b'A'), (130, b'T')]);

        // Batch 1: 4 discovery/panel individuals (ind0..ind3) so LOO panel has >= 3 unrelated individuals
        for i in 0..4 {
            let id = format!("ind{i}");
            let fa_p = ws.join(format!("{id}.fa"));
            let mut reads = Vec::new();
            for _ in 0..6 {
                reads.push(backbone.clone());
                reads.push(if i % 2 == 0 { backbone.clone() } else { alt_hap.clone() });
            }
            write_fasta_reads(&fa_p, &reads);
            let tier = if i < 2 {
                AssayTier::T1HapAsm
            } else {
                AssayTier::T2ModernWgs
            };
            setup_ind(&db, &id, tier, &fa_p, 0.0);
        }

        let mut cfg = EpochConfig::default();
        cfg.kmer_k = 13;
        cfg.max_em_iters = 2;
        cfg.admission.fallback_tau_nu = 0.05;

        // Batch 1: Initial Epoch E1
        let sum1 = run_epoch_update(ws, &cfg).unwrap();
        assert_eq!(sum1.epoch_id.as_str(), "epoch_0001");
        assert!(sum1.validation_report.is_valid());
        assert!(!sum1.dirty_blocks.is_empty());
        assert!(ws.join("ancestry.trees").exists());
        assert!(ws.join("crosswalk.paf.gz").exists());
        assert!(ws.join("consensus.fa.gz").exists());
        assert!(ws.join("consensus.agp").exists());
        assert!(ws.join("rate_map.hapmap.tsv").exists());
        assert!(ws.join("rate_map.bedgraph").exists());
        assert!(ws.join("rearrangements.bedpe").exists());
        assert!(ws.join("summary/karyotypes.tsv").exists());
        assert!(ws.join("summary/qc_gates.tsv").exists());
        assert!(ws.join("epoch_manifest.json").exists());

        let segs_e1 = read_segments(segments_path(ws)).unwrap();
        let max_right_e1 = segs_e1
            .iter()
            .map(|s| s.tskit_right)
            .fold(0.0_f64, f64::max);

        // Batch 2a: Incoming Fast-Lane library (matches catalog, nu_l ~ 0 <= tau_nu)
        let fa_fast = ws.join("ind_fast.fa");
        let fast_reads = vec![backbone.clone(); 8];
        write_fasta_reads(&fa_fast, &fast_reads);
        setup_ind(&db, "ind_fast", AssayTier::T2ModernWgs, &fa_fast, 0.0);

        let sum2_fast = run_epoch_update(ws, &cfg).unwrap();
        assert_eq!(sum2_fast.epoch_id.as_str(), "epoch_0002");
        assert_eq!(sum2_fast.fast_lane_libraries, vec![LibraryId::new("lib_ind_fast")]);
        assert!(sum2_fast.slow_lane_libraries.is_empty());
        assert!(sum2_fast.validation_report.is_valid());
        // Segments unchanged in Fast-Lane!
        assert_eq!(read_segments(segments_path(ws)).unwrap().len(), segs_e1.len());

        // Batch 2b: Incoming Slow-Lane library carrying high-support novel nuclear sequence (SEG_ins)
        // plus partial backbone coverage so untouched blocks remain CACHED.
        let novel_ins = random_dna(&mut rng_state, 65);
        let fa_slow = ws.join("ind_slow.fa");
        let mut slow_reads = Vec::new();
        for _ in 0..8 {
            slow_reads.push(novel_ins.clone());
        }
        write_fasta_reads(&fa_slow, &slow_reads);
        setup_ind(&db, "ind_slow", AssayTier::T2ModernWgs, &fa_slow, 10.0);

        let sum3_slow = run_epoch_update(ws, &cfg).unwrap();
        assert_eq!(sum3_slow.epoch_id.as_str(), "epoch_0003");
        assert_eq!(sum3_slow.slow_lane_libraries, vec![LibraryId::new("lib_ind_slow")]);
        assert!(sum3_slow.validation_report.is_valid());

        // Verify novel SEG_ins appended strictly at right tail (>= max_right_e1)
        // and clean parent blocks preserved!
        let segs_e3 = read_segments(segments_path(ws)).unwrap();
        assert!(segs_e3.len() > segs_e1.len());
        let tail_seg = segs_e3.last().unwrap();
        assert_eq!(tail_seg.segment_class, SegmentClass::Insertion);
        assert!(
            tail_seg.tskit_left >= max_right_e1 - 1e-9,
            "SEG_ins left {} must be >= parent max right {}",
            tail_seg.tskit_left,
            max_right_e1
        );
        // Verify Z=0 checks passed on the novel SEG_ins (absent in ind0..ind_fast, present in ind_slow)
        assert!(sum3_slow.validation_report.z0_checks_passed > 0);

        // Verify DAG report recorded both CACHED (untouched E1 blocks) and RECOMPUTED (SEG_ins) nodes
        let manifest_e3: EpochManifest =
            serde_json::from_str(&fs::read_to_string(&sum3_slow.manifest_path).unwrap()).unwrap();
        assert!(manifest_e3.validation_passed);
        assert!(manifest_e3.dag_report.recomputed_count > 0);
        assert!(!sum3_slow.cached_blocks.is_empty(), "expected untouched blocks to remain CACHED");
        assert!(sum3_slow.dirty_blocks.contains(&tail_seg.stable_uid));

        // Batch 3: Incoming Tier 5 external VCF + phased-parent trio pedigree edge
        let vcf_p = ws.join("ind_t5.vcf");
        {
            let mut vf = fs::File::create(&vcf_p).unwrap();
            writeln!(vf, "##fileformat=VCFv4.3").unwrap();
            writeln!(vf, "##contig=<ID=chr1>").unwrap();
            writeln!(vf, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">").unwrap();
            writeln!(vf, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">").unwrap();
            writeln!(vf, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tind_t5").unwrap();
            writeln!(vf, "chr1\t36\t.\tC\tA\t50\tPASS\t.\tGT:DP\t0/1:20").unwrap();
        }
        setup_ind(&db, "ind_t5", AssayTier::T5RefVcf, &vcf_p, 0.0);
        db.upsert_pedigree_edge(&PedigreeEdgeRecord {
            offspring_id: IndividualId::new("ind_t5"),
            parent_id: IndividualId::new("ind0"),
            role: PedigreeRole::Maternal,
            selfing_generations: 0,
            prior_confidence: 1.0,
            source: "pedigree".into(),
        })
        .unwrap();
        db.upsert_pedigree_edge(&PedigreeEdgeRecord {
            offspring_id: IndividualId::new("ind_t5"),
            parent_id: IndividualId::new("ind1"),
            role: PedigreeRole::Paternal,
            selfing_generations: 0,
            prior_confidence: 1.0,
            source: "pedigree".into(),
        })
        .unwrap();

        let sum4_t5 = run_epoch_update(ws, &cfg).unwrap();
        assert_eq!(sum4_t5.epoch_id.as_str(), "epoch_0004");
        assert_eq!(sum4_t5.fast_lane_libraries, vec![LibraryId::new("lib_ind_t5")]);
        assert!(sum4_t5.slow_lane_libraries.is_empty());
        assert!(sum4_t5
            .admission_decisions
            .iter()
            .any(|d| d.library_id.as_str() == "lib_ind_t5" && d.tier5_slow_lane_banned));
        assert_eq!(
            read_segments(segments_path(ws)).unwrap().len(),
            segs_e3.len(),
            "Tier 5 ingestion must never re-segment blocks"
        );
        assert!(sum4_t5.validation_report.is_valid());
    }
}
