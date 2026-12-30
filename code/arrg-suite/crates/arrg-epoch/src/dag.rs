use anyhow::{bail, ensure, Result};
use arrg_core::{DagArtifactRecord, DagStatus, EpochId, Sha256Digest, StableUid};
use arrg_store::{DagEdgeRecord, RegistryDb};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// Canonical 4-tier parallelism & causal lineage tiers in $\mathcal{G}_{\mathrm{dep}}$.
///
/// Exact causal ordering:
/// `residual_assembly -> cdbg_component -> cbc_block (beta) -> marker_locus (m) -> local_gl -> block_gp_and_tree (T_beta) -> bp_cluster (c) -> global_rmap_nuisance`
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DagTier {
    ResidualAssembly,
    CdbgComponent,
    CbcBlock,
    MarkerLocus,
    LocalGl,
    BlockGpAndTree,
    BpCluster,
    GlobalRmapNuisance,
}

impl DagTier {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::ResidualAssembly => "residual_assembly",
            Self::CdbgComponent => "cdbg_component",
            Self::CbcBlock => "cbc_block",
            Self::MarkerLocus => "marker_locus",
            Self::LocalGl => "local_gl",
            Self::BlockGpAndTree => "block_gp_and_tree",
            Self::BpCluster => "bp_cluster",
            Self::GlobalRmapNuisance => "global_rmap_nuisance",
        }
    }

    pub fn from_str_lossy(s: &str) -> Result<Self> {
        match s {
            "residual_assembly" => Ok(Self::ResidualAssembly),
            "cdbg_component" => Ok(Self::CdbgComponent),
            "cbc_block" => Ok(Self::CbcBlock),
            "marker_locus" => Ok(Self::MarkerLocus),
            "local_gl" => Ok(Self::LocalGl),
            "block_gp_and_tree" => Ok(Self::BlockGpAndTree),
            "bp_cluster" => Ok(Self::BpCluster),
            "global_rmap_nuisance" => Ok(Self::GlobalRmapNuisance),
            other => bail!("unknown DAG tier kind '{}'", other),
        }
    }

    /// Parallelism tier (1 = graph/assembly, 2 = block/locus/GL, 3 = tree/reconcile, 4 = global rmap/nuisance).
    pub fn parallelism_tier(&self) -> u8 {
        match self {
            Self::ResidualAssembly | Self::CdbgComponent => 1,
            Self::CbcBlock | Self::MarkerLocus | Self::LocalGl => 2,
            Self::BlockGpAndTree | Self::BpCluster => 3,
            Self::GlobalRmapNuisance => 4,
        }
    }

    /// Causal rank in `0..8` along the linear tier chain.
    pub fn causal_rank(&self) -> u8 {
        match self {
            Self::ResidualAssembly => 0,
            Self::CdbgComponent => 1,
            Self::CbcBlock => 2,
            Self::MarkerLocus => 3,
            Self::LocalGl => 4,
            Self::BlockGpAndTree => 5,
            Self::BpCluster => 6,
            Self::GlobalRmapNuisance => 7,
        }
    }

    /// Formats a canonical artifact key `<kind>:<entity_id>`.
    pub fn artifact_key(&self, entity_id: &str) -> String {
        format!("{}:{}", self.as_str(), entity_id)
    }
}

/// Computes `h(v) = SHA256(input_digests, params_json, software_ver, schema_ver)` deterministically.
pub fn compute_artifact_digest(
    input_digests: &[Sha256Digest],
    params_json: &str,
    software_ver: &str,
    schema_ver: &str,
) -> Sha256Digest {
    let mut sorted_inputs: Vec<&str> = input_digests.iter().map(|d| d.as_str()).collect();
    sorted_inputs.sort_unstable();

    let count_bytes = (sorted_inputs.len() as u64).to_le_bytes();
    let mut parts: Vec<&[u8]> = Vec::with_capacity(sorted_inputs.len() + 4);
    parts.push(&count_bytes);
    for d in sorted_inputs {
        parts.push(d.as_bytes());
    }
    parts.push(params_json.as_bytes());
    parts.push(software_ver.as_bytes());
    parts.push(schema_ver.as_bytes());
    Sha256Digest::from_parts(parts)
}

/// A content-addressed artifact vertex $v \in V_{\mathrm{art}}$ in $\mathcal{G}_{\mathrm{dep}}$.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DagNode {
    pub artifact_key: String,
    pub tier: DagTier,
    pub entity_id: String,
    pub direct_inputs: Vec<Sha256Digest>,
    pub params_json: String,
    pub software_ver: String,
    pub schema_ver: String,
    pub payload_path: String,
    pub digest: Sha256Digest,
    pub status: DagStatus,
}

impl DagNode {
    pub fn new(
        tier: DagTier,
        entity_id: impl Into<String>,
        direct_inputs: Vec<Sha256Digest>,
        params_json: impl Into<String>,
        software_ver: impl Into<String>,
        schema_ver: impl Into<String>,
        payload_path: impl Into<String>,
    ) -> Self {
        let entity_id = entity_id.into();
        let params_json = params_json.into();
        let software_ver = software_ver.into();
        let schema_ver = schema_ver.into();
        let payload_path = payload_path.into();
        let artifact_key = tier.artifact_key(&entity_id);
        let digest =
            compute_artifact_digest(&direct_inputs, &params_json, &software_ver, &schema_ver);
        Self {
            artifact_key,
            tier,
            entity_id,
            direct_inputs,
            params_json,
            software_ver,
            schema_ver,
            payload_path,
            digest,
            status: DagStatus::Dirty,
        }
    }
}

/// Sufficient-statistic drift summary controlling global `arrg-rmap` recomputation.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct SufficientStatDrift {
    pub exposure_drift: f64,
    pub nuisance_drift: f64,
}

impl SufficientStatDrift {
    pub fn new(exposure_drift: f64, nuisance_drift: f64) -> Self {
        Self {
            exposure_drift: exposure_drift.abs(),
            nuisance_drift: nuisance_drift.abs(),
        }
    }

    pub fn max_drift(&self) -> f64 {
        self.exposure_drift.max(self.nuisance_drift)
    }

    pub fn exceeds(&self, tol: f64) -> bool {
        !self.max_drift().is_finite() || self.max_drift() >= tol
    }
}

/// Result of diffing a new `DependencyDag` against a parent epoch's `DependencyDag`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct DirtyPropagationPlan {
    pub dirty_keys: BTreeSet<String>,
    pub dirty_blocks: BTreeSet<StableUid>,
    pub dirty_bp_clusters: BTreeSet<String>,
    pub dirty_global_rmap: bool,
    pub drift_exceeds_tol: bool,
    pub drift_magnitude: f64,
    pub node_statuses: BTreeMap<String, DagStatus>,
}

/// Per-node provenance entry recorded in `epoch_manifest.json`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DagNodeReport {
    pub artifact_key: String,
    pub kind: String,
    pub parallelism_tier: u8,
    pub entity_id: String,
    pub sha256: Sha256Digest,
    pub status: DagStatus,
    pub payload_path: String,
}

/// Full DAG provenance report for an epoch (`epoch_manifest.json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EpochDagReport {
    pub epoch_id: EpochId,
    pub parent_epoch_id: Option<EpochId>,
    pub nodes: BTreeMap<String, DagNodeReport>,
    pub edges: Vec<DagEdgeRecord>,
    pub dirty_blocks: Vec<StableUid>,
    pub dirty_bp_clusters: Vec<String>,
    pub global_rmap_recomputed: bool,
    pub drift_magnitude: f64,
    pub drift_tol: f64,
    pub cached_count: usize,
    pub dirty_count: usize,
    pub recomputed_count: usize,
}

/// Content-addressed dependency DAG $\mathcal{G}_{\mathrm{dep}} = (V_{\mathrm{art}}, E_{\mathrm{dep}})$.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct DependencyDag {
    pub nodes: BTreeMap<String, DagNode>,
    pub children: BTreeMap<String, BTreeSet<String>>,
    pub parents: BTreeMap<String, BTreeSet<String>>,
    pub edge_kinds: BTreeMap<(String, String), String>,
}

impl DependencyDag {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_node(&mut self, node: DagNode) -> String {
        let key = node.artifact_key.clone();
        self.children.entry(key.clone()).or_default();
        self.parents.entry(key.clone()).or_default();
        self.nodes.insert(key.clone(), node);
        key
    }

    /// Adds a directed causal edge `parent_key -> child_key`, enforcing strict causal tier ordering.
    pub fn add_edge(
        &mut self,
        parent_key: &str,
        child_key: &str,
        edge_kind: impl Into<String>,
    ) -> Result<()> {
        let p = self
            .nodes
            .get(parent_key)
            .ok_or_else(|| anyhow::anyhow!("missing parent DAG node '{}'", parent_key))?;
        let c = self
            .nodes
            .get(child_key)
            .ok_or_else(|| anyhow::anyhow!("missing child DAG node '{}'", child_key))?;
        ensure!(
            p.tier.causal_rank() < c.tier.causal_rank(),
            "DAG edge {} ({}) -> {} ({}) violates causal tier ordering",
            parent_key,
            p.tier.as_str(),
            child_key,
            c.tier.as_str()
        );
        self.children
            .entry(parent_key.to_string())
            .or_default()
            .insert(child_key.to_string());
        self.parents
            .entry(child_key.to_string())
            .or_default()
            .insert(parent_key.to_string());
        self.edge_kinds.insert(
            (parent_key.to_string(), child_key.to_string()),
            edge_kind.into(),
        );
        Ok(())
    }

    /// Returns nodes in topological causal order (`tier.causal_rank()`, then `artifact_key`).
    pub fn topological_keys(&self) -> Vec<String> {
        let mut keys: Vec<String> = self.nodes.keys().cloned().collect();
        keys.sort_by(|a, b| {
            let na = &self.nodes[a];
            let nb = &self.nodes[b];
            na.tier
                .causal_rank()
                .cmp(&nb.tier.causal_rank())
                .then_with(|| a.cmp(b))
        });
        keys
    }

    /// Recomputes every vertex digest `h(v)` in topological order by combining its
    /// direct inputs with the current digests of all parent vertices.
    pub fn recompute_all_digests(&mut self) {
        let order = self.topological_keys();
        for key in order {
            let parent_digests: Vec<Sha256Digest> = self
                .parents
                .get(&key)
                .into_iter()
                .flat_map(|ps| ps.iter())
                .filter_map(|pk| self.nodes.get(pk).map(|n| n.digest.clone()))
                .collect();

            if let Some(node) = self.nodes.get_mut(&key) {
                let mut all_inputs = node.direct_inputs.clone();
                all_inputs.extend(parent_digests);
                node.digest = compute_artifact_digest(
                    &all_inputs,
                    &node.params_json,
                    &node.software_ver,
                    &node.schema_ver,
                );
            }
        }
    }

    /// Diffs this DAG against `previous`, propagating dirty invalidations to reachable
    /// descendants (`B_dirty`, `C_dirty`) and gating `global_rmap_nuisance` on `drift >= tol`.
    pub fn diff_and_propagate(
        &mut self,
        previous: Option<&DependencyDag>,
        drift: &SufficientStatDrift,
        drift_tol: f64,
    ) -> DirtyPropagationPlan {
        self.recompute_all_digests();

        let drift_exceeds_tol = drift.exceeds(drift_tol);
        let mut dirty_roots: BTreeSet<String> = BTreeSet::new();

        for (key, node) in &self.nodes {
            let prev_node = previous.and_then(|p| p.nodes.get(key));
            let changed = match prev_node {
                None => true,
                Some(prev) => {
                    if node.tier == DagTier::GlobalRmapNuisance {
                        // Global rmap is drift-gated unless its own direct configuration/version/inputs changed.
                        let own_changed = compute_artifact_digest(
                            &node.direct_inputs,
                            &node.params_json,
                            &node.software_ver,
                            &node.schema_ver,
                        ) != compute_artifact_digest(
                            &prev.direct_inputs,
                            &prev.params_json,
                            &prev.software_ver,
                            &prev.schema_ver,
                        );
                        own_changed || drift_exceeds_tol
                    } else {
                        prev.digest != node.digest
                    }
                }
            };
            if changed {
                dirty_roots.insert(key.clone());
            }
        }

        // BFS over causal descendants, gating GlobalRmapNuisance on `drift_exceeds_tol`
        // (unless it was already directly added to `dirty_roots`).
        let mut dirty_keys: BTreeSet<String> = BTreeSet::new();
        let mut queue: VecDeque<String> = dirty_roots.iter().cloned().collect();
        while let Some(cur) = queue.pop_front() {
            if !dirty_keys.insert(cur.clone()) {
                continue;
            }
            if let Some(ch_set) = self.children.get(&cur) {
                for ch in ch_set {
                    if let Some(ch_node) = self.nodes.get(ch) {
                        if ch_node.tier == DagTier::GlobalRmapNuisance
                            && !dirty_roots.contains(ch)
                            && !drift_exceeds_tol
                        {
                            continue;
                        }
                    }
                    if !dirty_keys.contains(ch) {
                        queue.push_back(ch.clone());
                    }
                }
            }
        }

        let mut dirty_blocks = BTreeSet::new();
        let mut dirty_bp_clusters = BTreeSet::new();
        let mut dirty_global_rmap = false;
        let mut node_statuses = BTreeMap::new();

        for (key, node) in &mut self.nodes {
            if dirty_keys.contains(key) {
                node.status = DagStatus::Dirty;
                match node.tier {
                    DagTier::CbcBlock
                    | DagTier::MarkerLocus
                    | DagTier::LocalGl
                    | DagTier::BlockGpAndTree => {
                        if let Some(block_uid) = extract_block_uid(node, &self.parents, &dirty_keys)
                        {
                            dirty_blocks.insert(block_uid);
                        }
                    }
                    DagTier::BpCluster => {
                        dirty_bp_clusters.insert(node.entity_id.clone());
                    }
                    DagTier::GlobalRmapNuisance => {
                        dirty_global_rmap = true;
                    }
                    _ => {}
                }
                if node.tier == DagTier::CbcBlock || node.tier == DagTier::BlockGpAndTree {
                    dirty_blocks.insert(StableUid::new(node.entity_id.clone()));
                }
            } else {
                node.status = DagStatus::Cached;
            }
            node_statuses.insert(key.clone(), node.status);
        }

        // Also ensure any block UID linked to a dirty marker/local_gl is in `dirty_blocks`.
        for key in &dirty_keys {
            if let Some(node) = self.nodes.get(key) {
                if node.tier == DagTier::CbcBlock || node.tier == DagTier::BlockGpAndTree {
                    dirty_blocks.insert(StableUid::new(node.entity_id.clone()));
                } else if node.tier == DagTier::MarkerLocus || node.tier == DagTier::LocalGl {
                    for pkey in self.parents.get(key).into_iter().flatten() {
                        if let Some(pnode) = self.nodes.get(pkey) {
                            if pnode.tier == DagTier::CbcBlock {
                                dirty_blocks.insert(StableUid::new(pnode.entity_id.clone()));
                            }
                        }
                    }
                }
            }
        }

        DirtyPropagationPlan {
            dirty_keys,
            dirty_blocks,
            dirty_bp_clusters,
            dirty_global_rmap,
            drift_exceeds_tol,
            drift_magnitude: drift.max_drift(),
            node_statuses,
        }
    }

    /// Marks an artifact vertex as `DagStatus::Recomputed` after execution.
    pub fn mark_recomputed(&mut self, artifact_key: &str, updated_digest: Option<Sha256Digest>) {
        if let Some(node) = self.nodes.get_mut(artifact_key) {
            if let Some(d) = updated_digest {
                node.digest = d;
            }
            node.status = DagStatus::Recomputed;
        }
    }

    /// Marks all `Dirty` nodes in `tier` (or matching `entity_id`) as `Recomputed`.
    pub fn mark_tier_recomputed(&mut self, tier: DagTier) {
        for node in self.nodes.values_mut() {
            if node.tier == tier && node.status == DagStatus::Dirty {
                node.status = DagStatus::Recomputed;
            }
        }
    }

    /// Persists all vertices (`dag_artifacts`) and causal edges (`dag_edges`) to `RegistryDb`.
    /// Caller must ensure `epoch_id` is already present in `epochs`.
    pub fn persist_to_registry(&self, db: &RegistryDb, epoch_id: &EpochId) -> Result<()> {
        for node in self.nodes.values() {
            db.upsert_dag_artifact(&DagArtifactRecord {
                artifact_key: node.artifact_key.clone(),
                kind: node.tier.as_str().to_string(),
                sha256: node.digest.clone(),
                epoch_id: epoch_id.clone(),
                payload_path: node.payload_path.clone(),
            })?;
        }
        for ((parent_key, child_key), edge_kind) in &self.edge_kinds {
            db.upsert_dag_edge(&DagEdgeRecord {
                parent_key: parent_key.clone(),
                child_key: child_key.clone(),
                edge_kind: edge_kind.clone(),
            })?;
        }
        Ok(())
    }

    /// Reconstructs a `DependencyDag` from `RegistryDb` (`dag_artifacts` + `dag_edges`).
    pub fn load_from_registry(db: &RegistryDb, epoch_id: Option<&EpochId>) -> Result<Self> {
        let artifacts = db.list_dag_artifacts(epoch_id)?;
        let edges = db.list_dag_edges()?;
        let mut dag = Self::new();
        for rec in artifacts {
            let tier = DagTier::from_str_lossy(&rec.kind)?;
            let prefix = format!("{}:", tier.as_str());
            let entity_id = rec
                .artifact_key
                .strip_prefix(&prefix)
                .unwrap_or(&rec.artifact_key)
                .to_string();
            let mut node = DagNode::new(
                tier,
                entity_id,
                Vec::new(),
                "{}",
                "loaded",
                "1",
                rec.payload_path,
            );
            node.artifact_key = rec.artifact_key;
            node.digest = rec.sha256;
            node.status = DagStatus::Cached;
            dag.add_node(node);
        }
        for e in edges {
            if dag.nodes.contains_key(&e.parent_key) && dag.nodes.contains_key(&e.child_key) {
                dag.add_edge(&e.parent_key, &e.child_key, e.edge_kind)?;
            }
        }
        Ok(dag)
    }

    /// Builds a structured `EpochDagReport` suitable for `epoch_manifest.json`.
    pub fn to_report(
        &self,
        epoch_id: &EpochId,
        parent_epoch_id: Option<&EpochId>,
        plan: &DirtyPropagationPlan,
        drift_tol: f64,
    ) -> EpochDagReport {
        let mut nodes = BTreeMap::new();
        let mut cached_count = 0usize;
        let mut dirty_count = 0usize;
        let mut recomputed_count = 0usize;
        for (key, node) in &self.nodes {
            match node.status {
                DagStatus::Cached => cached_count += 1,
                DagStatus::Dirty => dirty_count += 1,
                DagStatus::Recomputed => recomputed_count += 1,
            }
            nodes.insert(
                key.clone(),
                DagNodeReport {
                    artifact_key: key.clone(),
                    kind: node.tier.as_str().to_string(),
                    parallelism_tier: node.tier.parallelism_tier(),
                    entity_id: node.entity_id.clone(),
                    sha256: node.digest.clone(),
                    status: node.status,
                    payload_path: node.payload_path.clone(),
                },
            );
        }
        let edges = self
            .edge_kinds
            .iter()
            .map(|((p, c), k)| DagEdgeRecord {
                parent_key: p.clone(),
                child_key: c.clone(),
                edge_kind: k.clone(),
            })
            .collect();

        EpochDagReport {
            epoch_id: epoch_id.clone(),
            parent_epoch_id: parent_epoch_id.cloned(),
            nodes,
            edges,
            dirty_blocks: plan.dirty_blocks.iter().cloned().collect(),
            dirty_bp_clusters: plan.dirty_bp_clusters.iter().cloned().collect(),
            global_rmap_recomputed: plan.dirty_global_rmap,
            drift_magnitude: plan.drift_magnitude,
            drift_tol,
            cached_count,
            dirty_count,
            recomputed_count,
        }
    }
}

fn extract_block_uid(
    node: &DagNode,
    _parents: &BTreeMap<String, BTreeSet<String>>,
    _dirty_keys: &BTreeSet<String>,
) -> Option<StableUid> {
    if matches!(node.tier, DagTier::CbcBlock | DagTier::BlockGpAndTree) {
        Some(StableUid::new(node.entity_id.clone()))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::{CatalogReleaseRecord, EpochRecord};
    use arrg_store::GraphVersionRecord;

    fn build_four_block_dag(block_payloads: [&str; 4], rmap_params: &str) -> DependencyDag {
        let mut dag = DependencyDag::new();
        let res_k = dag.add_node(DagNode::new(
            DagTier::ResidualAssembly,
            "res",
            vec![Sha256Digest::from_bytes(b"res_v1")],
            "{}",
            "0.1.0",
            "1",
            "residual.fa",
        ));
        let cdbg_k = dag.add_node(DagNode::new(
            DagTier::CdbgComponent,
            "comp0",
            vec![Sha256Digest::from_bytes(b"cdbg_v1")],
            "{}",
            "0.1.0",
            "1",
            "cdbg.gfa",
        ));
        dag.add_edge(&res_k, &cdbg_k, "builds_cdbg").unwrap();

        let rmap_k = dag.add_node(DagNode::new(
            DagTier::GlobalRmapNuisance,
            "global",
            vec![],
            rmap_params,
            "0.1.0",
            "1",
            "rate_map.parquet",
        ));

        for idx in 1..=4usize {
            let bid = format!("block_{idx}");
            let blk_k = dag.add_node(DagNode::new(
                DagTier::CbcBlock,
                &bid,
                vec![Sha256Digest::from_bytes(format!("seg_{idx}").as_bytes())],
                "{}",
                "0.1.0",
                "1",
                "segments.parquet",
            ));
            let m_k = dag.add_node(DagNode::new(
                DagTier::MarkerLocus,
                format!("m_{idx}"),
                vec![Sha256Digest::from_bytes(format!("marker_{idx}").as_bytes())],
                "{}",
                "0.1.0",
                "1",
                "markers.parquet",
            ));
            let gl_k = dag.add_node(DagNode::new(
                DagTier::LocalGl,
                format!("gl_{idx}"),
                vec![Sha256Digest::from_bytes(block_payloads[idx - 1].as_bytes())],
                "{}",
                "0.1.0",
                "1",
                "genotypes_gl.parquet",
            ));
            let tree_k = dag.add_node(DagNode::new(
                DagTier::BlockGpAndTree,
                &bid,
                vec![],
                "{}",
                "0.1.0",
                "1",
                "ancestry.trees",
            ));
            let bp_k = dag.add_node(DagNode::new(
                DagTier::BpCluster,
                format!("bp_{idx}"),
                vec![],
                "{}",
                "0.1.0",
                "1",
                "rearrangements.parquet",
            ));

            dag.add_edge(&cdbg_k, &blk_k, "segments").unwrap();
            dag.add_edge(&blk_k, &m_k, "contains").unwrap();
            dag.add_edge(&m_k, &gl_k, "evidence").unwrap();
            dag.add_edge(&gl_k, &tree_k, "infers").unwrap();
            dag.add_edge(&tree_k, &bp_k, "reconciles").unwrap();
            dag.add_edge(&bp_k, &rmap_k, "exposures").unwrap();
        }
        dag.recompute_all_digests();
        dag
    }

    #[test]
    fn test_dag_sha256_invalidation_isolates_block2_and_skips_rmap_below_tol() {
        let mut dag1 = build_four_block_dag(["gl1", "gl2", "gl3", "gl4"], "{\"tol\":0.05}");
        let plan1 = dag1.diff_and_propagate(None, &SufficientStatDrift::new(0.1, 0.0), 0.05);
        assert_eq!(plan1.dirty_blocks.len(), 4);
        assert!(plan1.dirty_global_rmap);
        for k in dag1.nodes.keys().cloned().collect::<Vec<_>>() {
            dag1.mark_recomputed(&k, None);
        }

        // Persist Epoch 1 to RegistryDb and verify reload
        let db = RegistryDb::open_in_memory().unwrap();
        db.upsert_graph_version(&GraphVersionRecord {
            graph_version_id: "gv1".into(),
            kmer_k: 21,
            cdbg_sha256: Sha256Digest::from_bytes(b"cdbg"),
            created_at: "2026-01-01T00:00:00Z".into(),
            notes: "".into(),
        })
        .unwrap();
        db.upsert_catalog_release(&CatalogReleaseRecord {
            release_id: "rel1".into(),
            graph_version_id: "gv1".into(),
            discovery_cohort_mask_json: "[]".into(),
            mphf_sha256: Sha256Digest::from_bytes(b"mphf"),
        })
        .unwrap();
        db.upsert_epoch(&EpochRecord {
            epoch_id: EpochId::new("ep1"),
            parent_epoch_id: None,
            catalog_release_id: "rel1".into(),
            trees_sha256: Sha256Digest::from_bytes(b"t1"),
            rmap_sha256: Sha256Digest::from_bytes(b"r1"),
            status: "committed".into(),
        })
        .unwrap();
        dag1.persist_to_registry(&db, &EpochId::new("ep1")).unwrap();
        let loaded = DependencyDag::load_from_registry(&db, Some(&EpochId::new("ep1"))).unwrap();
        assert_eq!(loaded.nodes.len(), dag1.nodes.len());

        // Epoch 2: mutate ONLY block 2 GLs, with drift < tol (0.01 < 0.05)
        let mut dag2 = build_four_block_dag(["gl1", "gl2_mutated", "gl3", "gl4"], "{\"tol\":0.05}");
        let plan2 = dag2.diff_and_propagate(
            Some(&dag1),
            &SufficientStatDrift::new(0.01, 0.005),
            0.05,
        );

        assert_eq!(plan2.dirty_blocks.len(), 1);
        assert!(plan2.dirty_blocks.contains(&StableUid::new("block_2")));
        assert_eq!(plan2.dirty_bp_clusters.len(), 1);
        assert!(plan2.dirty_bp_clusters.contains("bp_2"));
        assert!(!plan2.dirty_global_rmap, "global rmap must be skipped when drift < tol");

        // Verify blocks 1, 3, 4 and global_rmap_nuisance are CACHED
        for b in [1, 3, 4] {
            assert_eq!(
                dag2.nodes[&format!("cbc_block:block_{b}")].status,
                DagStatus::Cached
            );
            assert_eq!(
                dag2.nodes[&format!("block_gp_and_tree:block_{b}")].status,
                DagStatus::Cached
            );
            assert_eq!(
                dag2.nodes[&format!("bp_cluster:bp_{b}")].status,
                DagStatus::Cached
            );
        }
        assert_eq!(
            dag2.nodes["global_rmap_nuisance:global"].status,
            DagStatus::Cached
        );
        assert_eq!(
            dag2.nodes["local_gl:gl_2"].status,
            DagStatus::Dirty
        );
        assert_eq!(
            dag2.nodes["block_gp_and_tree:block_2"].status,
            DagStatus::Dirty
        );
        assert_eq!(dag2.nodes["bp_cluster:bp_2"].status, DagStatus::Dirty);

        // Now verify drift >= tol triggers global_rmap_nuisance
        let mut dag3 = build_four_block_dag(["gl1", "gl2_mutated", "gl3", "gl4"], "{\"tol\":0.05}");
        let plan3 = dag3.diff_and_propagate(
            Some(&dag1),
            &SufficientStatDrift::new(0.08, 0.0),
            0.05,
        );
        assert!(plan3.dirty_global_rmap);
        assert_eq!(
            dag3.nodes["global_rmap_nuisance:global"].status,
            DagStatus::Dirty
        );
    }
}
