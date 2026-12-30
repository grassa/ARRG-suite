use anyhow::{Context, Result};
use arrg_core::{
    AssayTier, CatalogReleaseRecord, ColorOntologyRecord, DagArtifactRecord, DamageProfileRecord,
    EpochId, EpochRecord, IndividualId, IndividualRecord, LibraryId, LibraryRecord,
    PedigreeEdgeRecord, PedigreeRole, RelatednessRecord, SampleId, SampleRecord, Sha256Digest,
};
use rusqlite::{params, Connection, OptionalExtension};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, VecDeque};
use std::path::Path;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ColorSetRollupRecord {
    pub rollup_id: String,
    pub physical_color_id: u32,
    pub logical_set_name: String,
    pub scope: String,
    pub member_colors_json: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GraphVersionRecord {
    pub graph_version_id: String,
    pub kmer_k: u16,
    pub cdbg_sha256: Sha256Digest,
    pub created_at: String,
    pub notes: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DagEdgeRecord {
    pub parent_key: String,
    pub child_key: String,
    pub edge_kind: String,
}

pub struct RegistryDb {
    conn: Connection,
}

const SCHEMA_SQL: &str = r#"
CREATE TABLE IF NOT EXISTS individuals (
    individual_id TEXT PRIMARY KEY,
    taxon TEXT NOT NULL,
    population TEXT NOT NULL,
    ploidy INTEGER NOT NULL CHECK (ploidy >= 1),
    sex_or_mating_type TEXT,
    is_outgroup INTEGER NOT NULL DEFAULT 0
);

CREATE TABLE IF NOT EXISTS samples (
    sample_id TEXT PRIMARY KEY,
    individual_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    collection_age_gen REAL NOT NULL CHECK (collection_age_gen >= 0.0),
    age_sd_gen REAL NOT NULL CHECK (age_sd_gen >= 0.0),
    tissue TEXT,
    voucher_id TEXT
);

CREATE TABLE IF NOT EXISTS libraries (
    library_id TEXT PRIMARY KEY,
    sample_id TEXT NOT NULL REFERENCES samples(sample_id) ON DELETE CASCADE,
    assay_tier TEXT NOT NULL,
    data_path TEXT NOT NULL,
    prep_type TEXT NOT NULL,
    mu_depth REAL NOT NULL,
    error_rate REAL NOT NULL,
    overdispersion_phi REAL NOT NULL,
    contam_rate REAL NOT NULL,
    is_tier5_external INTEGER NOT NULL DEFAULT 0
);

CREATE TABLE IF NOT EXISTS damage_profiles (
    library_id TEXT PRIMARY KEY REFERENCES libraries(library_id) ON DELETE CASCADE,
    c_to_t_5p_json TEXT NOT NULL,
    g_to_a_3p_json TEXT NOT NULL,
    decay_lambda REAL NOT NULL
);

CREATE TABLE IF NOT EXISTS pedigree_edges (
    offspring_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    parent_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    role TEXT NOT NULL,
    selfing_generations INTEGER NOT NULL DEFAULT 0,
    prior_confidence REAL NOT NULL DEFAULT 1.0,
    source TEXT NOT NULL,
    PRIMARY KEY (offspring_id, parent_id, role)
);

CREATE TABLE IF NOT EXISTS relatedness_graph (
    ind_a TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    ind_b TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    kinship_phi REAL NOT NULL,
    k0 REAL NOT NULL,
    k1 REAL NOT NULL,
    k2 REAL NOT NULL,
    ibd_source TEXT NOT NULL,
    PRIMARY KEY (ind_a, ind_b)
);

CREATE TABLE IF NOT EXISTS color_ontology (
    physical_color_id INTEGER PRIMARY KEY,
    individual_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    hap_or_ps_tag TEXT NOT NULL,
    population TEXT NOT NULL,
    taxon TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS color_set_rollups (
    rollup_id TEXT PRIMARY KEY,
    physical_color_id INTEGER NOT NULL REFERENCES color_ontology(physical_color_id) ON DELETE CASCADE,
    logical_set_name TEXT NOT NULL,
    scope TEXT NOT NULL,
    member_colors_json TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS graph_versions (
    graph_version_id TEXT PRIMARY KEY,
    kmer_k INTEGER NOT NULL CHECK (kmer_k >= 1),
    cdbg_sha256 TEXT NOT NULL,
    created_at TEXT NOT NULL,
    notes TEXT NOT NULL DEFAULT ''
);

CREATE TABLE IF NOT EXISTS catalog_releases (
    release_id TEXT PRIMARY KEY,
    graph_version_id TEXT NOT NULL REFERENCES graph_versions(graph_version_id) ON DELETE RESTRICT,
    discovery_cohort_mask_json TEXT NOT NULL,
    mphf_sha256 TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS epochs (
    epoch_id TEXT PRIMARY KEY,
    parent_epoch_id TEXT REFERENCES epochs(epoch_id) ON DELETE SET NULL,
    catalog_release_id TEXT NOT NULL REFERENCES catalog_releases(release_id) ON DELETE RESTRICT,
    trees_sha256 TEXT NOT NULL,
    rmap_sha256 TEXT NOT NULL,
    status TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS dag_artifacts (
    artifact_key TEXT PRIMARY KEY,
    kind TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    epoch_id TEXT NOT NULL REFERENCES epochs(epoch_id) ON DELETE CASCADE,
    payload_path TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS dag_edges (
    parent_key TEXT NOT NULL REFERENCES dag_artifacts(artifact_key) ON DELETE CASCADE,
    child_key TEXT NOT NULL REFERENCES dag_artifacts(artifact_key) ON DELETE CASCADE,
    edge_kind TEXT NOT NULL DEFAULT 'depends_on',
    PRIMARY KEY (parent_key, child_key)
);
"#;

impl RegistryDb {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let conn = Connection::open(path)
            .with_context(|| format!("failed to open registry sqlite at {}", path.display()))?;
        Self::init_conn(conn)
    }

    pub fn open_in_memory() -> Result<Self> {
        let conn = Connection::open_in_memory()?;
        Self::init_conn(conn)
    }

    fn init_conn(conn: Connection) -> Result<Self> {
        conn.pragma_update(None, "journal_mode", "WAL")?;
        conn.pragma_update(None, "synchronous", "NORMAL")?;
        conn.pragma_update(None, "foreign_keys", "ON")?;
        conn.execute_batch(SCHEMA_SQL)?;
        Ok(Self { conn })
    }

    pub fn conn(&self) -> &Connection {
        &self.conn
    }

    /// Runs `PRAGMA foreign_key_check;` and returns human-readable violation strings (empty if clean).
    pub fn check_foreign_key_integrity(&self) -> Result<Vec<String>> {
        let mut stmt = self.conn.prepare("PRAGMA foreign_key_check;")?;
        let rows = stmt.query_map([], |row| {
            let table: String = row.get(0)?;
            let rowid: i64 = row.get(1)?;
            let parent: String = row.get(2)?;
            let fkid: i64 = row.get(3)?;
            Ok(format!(
                "FK violation in table '{}' rowid {} -> parent '{}' (fkid={})",
                table, rowid, parent, fkid
            ))
        })?;
        let mut out = Vec::new();
        for r in rows {
            out.push(r?);
        }
        Ok(out)
    }

    // --- individuals ---
    pub fn upsert_individual(&self, rec: &IndividualRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO individuals (individual_id, taxon, population, ploidy, sex_or_mating_type, is_outgroup)
            VALUES (?1, ?2, ?3, ?4, ?5, ?6)
            ON CONFLICT(individual_id) DO UPDATE SET
                taxon = excluded.taxon,
                population = excluded.population,
                ploidy = excluded.ploidy,
                sex_or_mating_type = excluded.sex_or_mating_type,
                is_outgroup = excluded.is_outgroup
            "#,
            params![
                rec.individual_id.as_str(),
                rec.taxon,
                rec.population,
                rec.ploidy as i64,
                rec.sex_or_mating_type,
                if rec.is_outgroup { 1i64 } else { 0i64 },
            ],
        )?;
        Ok(())
    }

    pub fn get_individual(&self, id: &IndividualId) -> Result<Option<IndividualRecord>> {
        self.conn
            .query_row(
                "SELECT individual_id, taxon, population, ploidy, sex_or_mating_type, is_outgroup FROM individuals WHERE individual_id = ?1",
                params![id.as_str()],
                |r| {
                    Ok(IndividualRecord {
                        individual_id: IndividualId::new(r.get::<_, String>(0)?),
                        taxon: r.get(1)?,
                        population: r.get(2)?,
                        ploidy: r.get::<_, i64>(3)? as u8,
                        sex_or_mating_type: r.get(4)?,
                        is_outgroup: r.get::<_, i64>(5)? != 0,
                    })
                },
            )
            .optional()
            .map_err(Into::into)
    }

    pub fn list_individuals(&self) -> Result<Vec<IndividualRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT individual_id, taxon, population, ploidy, sex_or_mating_type, is_outgroup FROM individuals ORDER BY individual_id",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(IndividualRecord {
                individual_id: IndividualId::new(r.get::<_, String>(0)?),
                taxon: r.get(1)?,
                population: r.get(2)?,
                ploidy: r.get::<_, i64>(3)? as u8,
                sex_or_mating_type: r.get(4)?,
                is_outgroup: r.get::<_, i64>(5)? != 0,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- samples ---
    pub fn upsert_sample(&self, rec: &SampleRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO samples (sample_id, individual_id, collection_age_gen, age_sd_gen, tissue, voucher_id)
            VALUES (?1, ?2, ?3, ?4, ?5, ?6)
            ON CONFLICT(sample_id) DO UPDATE SET
                individual_id = excluded.individual_id,
                collection_age_gen = excluded.collection_age_gen,
                age_sd_gen = excluded.age_sd_gen,
                tissue = excluded.tissue,
                voucher_id = excluded.voucher_id
            "#,
            params![
                rec.sample_id.as_str(),
                rec.individual_id.as_str(),
                rec.collection_age_gen,
                rec.age_sd_gen,
                rec.tissue,
                rec.voucher_id,
            ],
        )?;
        Ok(())
    }

    pub fn list_samples(&self) -> Result<Vec<SampleRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT sample_id, individual_id, collection_age_gen, age_sd_gen, tissue, voucher_id FROM samples ORDER BY sample_id",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(SampleRecord {
                sample_id: SampleId::new(r.get::<_, String>(0)?),
                individual_id: IndividualId::new(r.get::<_, String>(1)?),
                collection_age_gen: r.get(2)?,
                age_sd_gen: r.get(3)?,
                tissue: r.get(4)?,
                voucher_id: r.get(5)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- libraries ---
    pub fn upsert_library(&self, rec: &LibraryRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO libraries (library_id, sample_id, assay_tier, data_path, prep_type, mu_depth, error_rate, overdispersion_phi, contam_rate, is_tier5_external)
            VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10)
            ON CONFLICT(library_id) DO UPDATE SET
                sample_id = excluded.sample_id,
                assay_tier = excluded.assay_tier,
                data_path = excluded.data_path,
                prep_type = excluded.prep_type,
                mu_depth = excluded.mu_depth,
                error_rate = excluded.error_rate,
                overdispersion_phi = excluded.overdispersion_phi,
                contam_rate = excluded.contam_rate,
                is_tier5_external = excluded.is_tier5_external
            "#,
            params![
                rec.library_id.as_str(),
                rec.sample_id.as_str(),
                rec.assay_tier.as_str(),
                rec.data_path,
                rec.prep_type,
                rec.mu_depth,
                rec.error_rate,
                rec.overdispersion_phi,
                rec.contam_rate,
                if rec.is_tier5_external { 1i64 } else { 0i64 },
            ],
        )?;
        Ok(())
    }

    pub fn list_libraries(&self) -> Result<Vec<LibraryRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT library_id, sample_id, assay_tier, data_path, prep_type, mu_depth, error_rate, overdispersion_phi, contam_rate, is_tier5_external FROM libraries ORDER BY library_id",
        )?;
        let rows = stmt.query_map([], |r| {
            let tier_s: String = r.get(2)?;
            Ok(LibraryRecord {
                library_id: LibraryId::new(r.get::<_, String>(0)?),
                sample_id: SampleId::new(r.get::<_, String>(1)?),
                assay_tier: AssayTier::from_str_lossy(&tier_s),
                data_path: r.get(3)?,
                prep_type: r.get(4)?,
                mu_depth: r.get(5)?,
                error_rate: r.get(6)?,
                overdispersion_phi: r.get(7)?,
                contam_rate: r.get(8)?,
                is_tier5_external: r.get::<_, i64>(9)? != 0,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- damage_profiles ---
    pub fn upsert_damage_profile(&self, rec: &DamageProfileRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO damage_profiles (library_id, c_to_t_5p_json, g_to_a_3p_json, decay_lambda)
            VALUES (?1, ?2, ?3, ?4)
            ON CONFLICT(library_id) DO UPDATE SET
                c_to_t_5p_json = excluded.c_to_t_5p_json,
                g_to_a_3p_json = excluded.g_to_a_3p_json,
                decay_lambda = excluded.decay_lambda
            "#,
            params![
                rec.library_id.as_str(),
                rec.c_to_t_5p_json,
                rec.g_to_a_3p_json,
                rec.decay_lambda,
            ],
        )?;
        Ok(())
    }

    pub fn get_damage_profile(&self, library_id: &LibraryId) -> Result<Option<DamageProfileRecord>> {
        self.conn
            .query_row(
                "SELECT library_id, c_to_t_5p_json, g_to_a_3p_json, decay_lambda FROM damage_profiles WHERE library_id = ?1",
                params![library_id.as_str()],
                |r| {
                    Ok(DamageProfileRecord {
                        library_id: LibraryId::new(r.get::<_, String>(0)?),
                        c_to_t_5p_json: r.get(1)?,
                        g_to_a_3p_json: r.get(2)?,
                        decay_lambda: r.get(3)?,
                    })
                },
            )
            .optional()
            .map_err(Into::into)
    }

    // --- pedigree_edges ---
    pub fn upsert_pedigree_edge(&self, rec: &PedigreeEdgeRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO pedigree_edges (offspring_id, parent_id, role, selfing_generations, prior_confidence, source)
            VALUES (?1, ?2, ?3, ?4, ?5, ?6)
            ON CONFLICT(offspring_id, parent_id, role) DO UPDATE SET
                selfing_generations = excluded.selfing_generations,
                prior_confidence = excluded.prior_confidence,
                source = excluded.source
            "#,
            params![
                rec.offspring_id.as_str(),
                rec.parent_id.as_str(),
                rec.role.as_str(),
                rec.selfing_generations as i64,
                rec.prior_confidence,
                rec.source,
            ],
        )?;
        Ok(())
    }

    pub fn list_pedigree_edges(&self) -> Result<Vec<PedigreeEdgeRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT offspring_id, parent_id, role, selfing_generations, prior_confidence, source FROM pedigree_edges ORDER BY offspring_id, parent_id, role",
        )?;
        let rows = stmt.query_map([], |r| {
            let role_s: String = r.get(2)?;
            Ok(PedigreeEdgeRecord {
                offspring_id: IndividualId::new(r.get::<_, String>(0)?),
                parent_id: IndividualId::new(r.get::<_, String>(1)?),
                role: PedigreeRole::from_str_lossy(&role_s),
                selfing_generations: r.get::<_, i64>(3)? as u16,
                prior_confidence: r.get(4)?,
                source: r.get(5)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- relatedness_graph ---
    pub fn upsert_relatedness(&self, rec: &RelatednessRecord) -> Result<()> {
        let (a, b) = if rec.ind_a.as_str() <= rec.ind_b.as_str() {
            (rec.ind_a.as_str(), rec.ind_b.as_str())
        } else {
            (rec.ind_b.as_str(), rec.ind_a.as_str())
        };
        self.conn.execute(
            r#"
            INSERT INTO relatedness_graph (ind_a, ind_b, kinship_phi, k0, k1, k2, ibd_source)
            VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7)
            ON CONFLICT(ind_a, ind_b) DO UPDATE SET
                kinship_phi = excluded.kinship_phi,
                k0 = excluded.k0,
                k1 = excluded.k1,
                k2 = excluded.k2,
                ibd_source = excluded.ibd_source
            "#,
            params![a, b, rec.kinship_phi, rec.k0, rec.k1, rec.k2, rec.ibd_source],
        )?;
        Ok(())
    }

    pub fn list_relatedness(&self) -> Result<Vec<RelatednessRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT ind_a, ind_b, kinship_phi, k0, k1, k2, ibd_source FROM relatedness_graph ORDER BY ind_a, ind_b",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(RelatednessRecord {
                ind_a: IndividualId::new(r.get::<_, String>(0)?),
                ind_b: IndividualId::new(r.get::<_, String>(1)?),
                kinship_phi: r.get(2)?,
                k0: r.get(3)?,
                k1: r.get(4)?,
                k2: r.get(5)?,
                ibd_source: r.get(6)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- color_ontology ---
    pub fn upsert_color_ontology(&self, rec: &ColorOntologyRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO color_ontology (physical_color_id, individual_id, hap_or_ps_tag, population, taxon)
            VALUES (?1, ?2, ?3, ?4, ?5)
            ON CONFLICT(physical_color_id) DO UPDATE SET
                individual_id = excluded.individual_id,
                hap_or_ps_tag = excluded.hap_or_ps_tag,
                population = excluded.population,
                taxon = excluded.taxon
            "#,
            params![
                rec.physical_color_id as i64,
                rec.individual_id.as_str(),
                rec.hap_or_ps_tag,
                rec.population,
                rec.taxon,
            ],
        )?;
        Ok(())
    }

    pub fn list_color_ontology(&self) -> Result<Vec<ColorOntologyRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT physical_color_id, individual_id, hap_or_ps_tag, population, taxon FROM color_ontology ORDER BY physical_color_id",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(ColorOntologyRecord {
                physical_color_id: r.get::<_, i64>(0)? as u32,
                individual_id: IndividualId::new(r.get::<_, String>(1)?),
                hap_or_ps_tag: r.get(2)?,
                population: r.get(3)?,
                taxon: r.get(4)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- color_set_rollups ---
    pub fn upsert_color_set_rollup(&self, rec: &ColorSetRollupRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO color_set_rollups (rollup_id, physical_color_id, logical_set_name, scope, member_colors_json)
            VALUES (?1, ?2, ?3, ?4, ?5)
            ON CONFLICT(rollup_id) DO UPDATE SET
                physical_color_id = excluded.physical_color_id,
                logical_set_name = excluded.logical_set_name,
                scope = excluded.scope,
                member_colors_json = excluded.member_colors_json
            "#,
            params![
                rec.rollup_id,
                rec.physical_color_id as i64,
                rec.logical_set_name,
                rec.scope,
                rec.member_colors_json,
            ],
        )?;
        Ok(())
    }

    pub fn list_color_set_rollups(&self) -> Result<Vec<ColorSetRollupRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT rollup_id, physical_color_id, logical_set_name, scope, member_colors_json FROM color_set_rollups ORDER BY rollup_id",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(ColorSetRollupRecord {
                rollup_id: r.get(0)?,
                physical_color_id: r.get::<_, i64>(1)? as u32,
                logical_set_name: r.get(2)?,
                scope: r.get(3)?,
                member_colors_json: r.get(4)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- graph_versions ---
    pub fn upsert_graph_version(&self, rec: &GraphVersionRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO graph_versions (graph_version_id, kmer_k, cdbg_sha256, created_at, notes)
            VALUES (?1, ?2, ?3, ?4, ?5)
            ON CONFLICT(graph_version_id) DO UPDATE SET
                kmer_k = excluded.kmer_k,
                cdbg_sha256 = excluded.cdbg_sha256,
                created_at = excluded.created_at,
                notes = excluded.notes
            "#,
            params![
                rec.graph_version_id,
                rec.kmer_k as i64,
                rec.cdbg_sha256.as_str(),
                rec.created_at,
                rec.notes,
            ],
        )?;
        Ok(())
    }

    pub fn list_graph_versions(&self) -> Result<Vec<GraphVersionRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT graph_version_id, kmer_k, cdbg_sha256, created_at, notes FROM graph_versions ORDER BY graph_version_id",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(GraphVersionRecord {
                graph_version_id: r.get(0)?,
                kmer_k: r.get::<_, i64>(1)? as u16,
                cdbg_sha256: Sha256Digest(r.get(2)?),
                created_at: r.get(3)?,
                notes: r.get(4)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- catalog_releases ---
    pub fn upsert_catalog_release(&self, rec: &CatalogReleaseRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO catalog_releases (release_id, graph_version_id, discovery_cohort_mask_json, mphf_sha256)
            VALUES (?1, ?2, ?3, ?4)
            ON CONFLICT(release_id) DO UPDATE SET
                graph_version_id = excluded.graph_version_id,
                discovery_cohort_mask_json = excluded.discovery_cohort_mask_json,
                mphf_sha256 = excluded.mphf_sha256
            "#,
            params![
                rec.release_id,
                rec.graph_version_id,
                rec.discovery_cohort_mask_json,
                rec.mphf_sha256.as_str(),
            ],
        )?;
        Ok(())
    }

    pub fn get_catalog_release(&self, release_id: &str) -> Result<Option<CatalogReleaseRecord>> {
        self.conn
            .query_row(
                "SELECT release_id, graph_version_id, discovery_cohort_mask_json, mphf_sha256 FROM catalog_releases WHERE release_id = ?1",
                params![release_id],
                |r| {
                    Ok(CatalogReleaseRecord {
                        release_id: r.get(0)?,
                        graph_version_id: r.get(1)?,
                        discovery_cohort_mask_json: r.get(2)?,
                        mphf_sha256: Sha256Digest(r.get(3)?),
                    })
                },
            )
            .optional()
            .map_err(Into::into)
    }

    // --- epochs ---
    pub fn upsert_epoch(&self, rec: &EpochRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO epochs (epoch_id, parent_epoch_id, catalog_release_id, trees_sha256, rmap_sha256, status)
            VALUES (?1, ?2, ?3, ?4, ?5, ?6)
            ON CONFLICT(epoch_id) DO UPDATE SET
                parent_epoch_id = excluded.parent_epoch_id,
                catalog_release_id = excluded.catalog_release_id,
                trees_sha256 = excluded.trees_sha256,
                rmap_sha256 = excluded.rmap_sha256,
                status = excluded.status
            "#,
            params![
                rec.epoch_id.as_str(),
                rec.parent_epoch_id.as_ref().map(|e| e.as_str()),
                rec.catalog_release_id,
                rec.trees_sha256.as_str(),
                rec.rmap_sha256.as_str(),
                rec.status,
            ],
        )?;
        Ok(())
    }

    pub fn list_epochs(&self) -> Result<Vec<EpochRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT epoch_id, parent_epoch_id, catalog_release_id, trees_sha256, rmap_sha256, status FROM epochs ORDER BY epoch_id",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(EpochRecord {
                epoch_id: EpochId::new(r.get::<_, String>(0)?),
                parent_epoch_id: r.get::<_, Option<String>>(1)?.map(EpochId::new),
                catalog_release_id: r.get(2)?,
                trees_sha256: Sha256Digest(r.get(3)?),
                rmap_sha256: Sha256Digest(r.get(4)?),
                status: r.get(5)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- dag_artifacts ---
    pub fn upsert_dag_artifact(&self, rec: &DagArtifactRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO dag_artifacts (artifact_key, kind, sha256, epoch_id, payload_path)
            VALUES (?1, ?2, ?3, ?4, ?5)
            ON CONFLICT(artifact_key) DO UPDATE SET
                kind = excluded.kind,
                sha256 = excluded.sha256,
                epoch_id = excluded.epoch_id,
                payload_path = excluded.payload_path
            "#,
            params![
                rec.artifact_key,
                rec.kind,
                rec.sha256.as_str(),
                rec.epoch_id.as_str(),
                rec.payload_path,
            ],
        )?;
        Ok(())
    }

    pub fn list_dag_artifacts(&self, epoch_id: Option<&EpochId>) -> Result<Vec<DagArtifactRecord>> {
        let sql = match epoch_id {
            Some(_) => "SELECT artifact_key, kind, sha256, epoch_id, payload_path FROM dag_artifacts WHERE epoch_id = ?1 ORDER BY artifact_key",
            None => "SELECT artifact_key, kind, sha256, epoch_id, payload_path FROM dag_artifacts ORDER BY artifact_key",
        };
        let mut stmt = self.conn.prepare(sql)?;
        let map_row = |r: &rusqlite::Row<'_>| {
            Ok(DagArtifactRecord {
                artifact_key: r.get(0)?,
                kind: r.get(1)?,
                sha256: Sha256Digest(r.get(2)?),
                epoch_id: EpochId::new(r.get::<_, String>(3)?),
                payload_path: r.get(4)?,
            })
        };
        let rows = match epoch_id {
            Some(ep) => stmt.query_map(params![ep.as_str()], map_row)?,
            None => stmt.query_map([], map_row)?,
        };
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    // --- dag_edges ---
    pub fn upsert_dag_edge(&self, rec: &DagEdgeRecord) -> Result<()> {
        self.conn.execute(
            r#"
            INSERT INTO dag_edges (parent_key, child_key, edge_kind)
            VALUES (?1, ?2, ?3)
            ON CONFLICT(parent_key, child_key) DO UPDATE SET
                edge_kind = excluded.edge_kind
            "#,
            params![rec.parent_key, rec.child_key, rec.edge_kind],
        )?;
        Ok(())
    }

    pub fn list_dag_edges(&self) -> Result<Vec<DagEdgeRecord>> {
        let mut stmt = self.conn.prepare(
            "SELECT parent_key, child_key, edge_kind FROM dag_edges ORDER BY parent_key, child_key",
        )?;
        let rows = stmt.query_map([], |r| {
            Ok(DagEdgeRecord {
                parent_key: r.get(0)?,
                child_key: r.get(1)?,
                edge_kind: r.get(2)?,
            })
        })?;
        rows.collect::<std::result::Result<Vec<_>, _>>()
            .map_err(Into::into)
    }

    /// Returns the family-LOO exclusion set for `ind_id`: `ind_id` itself, clonal ramets
    /// (transitively), 1st- and 2nd-degree pedigree relatives (parents, offspring, full/half
    /// siblings, grandparents, grandchildren, aunts/uncles, nieces/nephews), and all
    /// pairs with `kinship_phi >= 0.088` in `relatedness_graph`.
    pub fn family_exclusion_set(&self, ind_id: &IndividualId) -> Result<BTreeSet<IndividualId>> {
        let edges = self.list_pedigree_edges()?;
        let relatedness = self.list_relatedness()?;

        // 1. Collect clonal equivalence component around ind_id (undirected over ClonalRamet)
        let mut clones: BTreeSet<IndividualId> = BTreeSet::new();
        clones.insert(ind_id.clone());
        let mut queue: VecDeque<IndividualId> = VecDeque::new();
        queue.push_back(ind_id.clone());
        while let Some(cur) = queue.pop_front() {
            for e in &edges {
                if e.role == PedigreeRole::ClonalRamet {
                    if &e.offspring_id == &cur && clones.insert(e.parent_id.clone()) {
                        queue.push_back(e.parent_id.clone());
                    }
                    if &e.parent_id == &cur && clones.insert(e.offspring_id.clone()) {
                        queue.push_back(e.offspring_id.clone());
                    }
                }
            }
        }

        // Helper closures over biological parent/offspring pedigree edges (excluding ClonalRamet)
        let parents_of = |id: &IndividualId| -> Vec<IndividualId> {
            edges
                .iter()
                .filter(|e| e.role != PedigreeRole::ClonalRamet && &e.offspring_id == id)
                .map(|e| e.parent_id.clone())
                .collect()
        };
        let offspring_of = |id: &IndividualId| -> Vec<IndividualId> {
            edges
                .iter()
                .filter(|e| e.role != PedigreeRole::ClonalRamet && &e.parent_id == id)
                .map(|e| e.offspring_id.clone())
                .collect()
        };

        let mut excluded: BTreeSet<IndividualId> = clones.clone();

        for anchor in &clones {
            let p1 = parents_of(anchor);
            let c1 = offspring_of(anchor);

            // 1st-degree: parents and offspring
            for p in &p1 {
                excluded.insert(p.clone());
                // Siblings (full and half): other offspring of parent p
                for sib in offspring_of(p) {
                    excluded.insert(sib.clone());
                    // 2nd-degree: nieces/nephews (offspring of siblings)
                    for niece in offspring_of(&sib) {
                        excluded.insert(niece);
                    }
                }
                // 2nd-degree: grandparents (parents of parent p)
                for gp in parents_of(p) {
                    excluded.insert(gp.clone());
                    // 2nd-degree: aunts/uncles (other offspring of grandparent gp)
                    for aunt_uncle in offspring_of(&gp) {
                        excluded.insert(aunt_uncle);
                    }
                }
            }

            for c in &c1 {
                excluded.insert(c.clone());
                // 2nd-degree: grandchildren
                for gc in offspring_of(c) {
                    excluded.insert(gc);
                }
            }
        }

        // Expand clones of any excluded relative as well (clonal ramets of relatives are genetically identical to that relative)
        let snapshot: Vec<IndividualId> = excluded.iter().cloned().collect();
        let mut q2: VecDeque<IndividualId> = snapshot.into_iter().collect();
        while let Some(cur) = q2.pop_front() {
            for e in &edges {
                if e.role == PedigreeRole::ClonalRamet {
                    if &e.offspring_id == &cur && excluded.insert(e.parent_id.clone()) {
                        q2.push_back(e.parent_id.clone());
                    }
                    if &e.parent_id == &cur && excluded.insert(e.offspring_id.clone()) {
                        q2.push_back(e.offspring_id.clone());
                    }
                }
            }
        }

        // 2. Empirical relatedness graph (kinship_phi >= 0.088 -> >= 2nd degree or clone)
        let anchors: Vec<IndividualId> = clones.into_iter().collect();
        for r in &relatedness {
            if r.kinship_phi >= 0.088 {
                if anchors.contains(&r.ind_a) {
                    excluded.insert(r.ind_b.clone());
                }
                if anchors.contains(&r.ind_b) {
                    excluded.insert(r.ind_a.clone());
                }
            }
        }

        Ok(excluded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    fn make_ind(id: &str) -> IndividualRecord {
        IndividualRecord {
            individual_id: IndividualId::new(id),
            taxon: "Cannabis_sativa".into(),
            population: "popA".into(),
            ploidy: 2,
            sex_or_mating_type: None,
            is_outgroup: false,
        }
    }

    #[test]
    fn test_registry_wal_fk_and_family_loo() {
        let dir = tempdir().unwrap();
        let db = RegistryDb::open(dir.path().join("registry.sqlite")).unwrap();

        let mode: String = db
            .conn()
            .query_row("PRAGMA journal_mode;", [], |r| r.get(0))
            .unwrap();
        assert_eq!(mode.to_ascii_lowercase(), "wal");

        for id in [
            "gp", "parent1", "parent2", "aunt", "target", "sib", "niece", "child", "grandchild",
            "clone", "kin2", "unrelated",
        ] {
            db.upsert_individual(&make_ind(id)).unwrap();
        }

        // Sample + library + damage profile + graph/release/epoch/dag
        db.upsert_sample(&SampleRecord {
            sample_id: SampleId::new("s_target"),
            individual_id: IndividualId::new("target"),
            collection_age_gen: 0.0,
            age_sd_gen: 0.0,
            tissue: Some("leaf".into()),
            voucher_id: None,
        })
        .unwrap();
        db.upsert_library(&LibraryRecord {
            library_id: LibraryId::new("lib1"),
            sample_id: SampleId::new("s_target"),
            assay_tier: AssayTier::T2ModernWgs,
            data_path: "/tmp/lib1.fq.gz".into(),
            prep_type: "paired".into(),
            mu_depth: 15.0,
            error_rate: 0.002,
            overdispersion_phi: 0.01,
            contam_rate: 0.0,
            is_tier5_external: false,
        })
        .unwrap();
        db.upsert_damage_profile(&DamageProfileRecord {
            library_id: LibraryId::new("lib1"),
            c_to_t_5p_json: "[0.01,0.005]".into(),
            g_to_a_3p_json: "[0.01,0.005]".into(),
            decay_lambda: 0.35,
        })
        .unwrap();

        db.upsert_graph_version(&GraphVersionRecord {
            graph_version_id: "gv1".into(),
            kmer_k: 31,
            cdbg_sha256: Sha256Digest::from_bytes(b"cdbg"),
            created_at: "2026-01-01T00:00:00Z".into(),
            notes: "init".into(),
        })
        .unwrap();
        db.upsert_catalog_release(&CatalogReleaseRecord {
            release_id: "rel1".into(),
            graph_version_id: "gv1".into(),
            discovery_cohort_mask_json: r#"{"discovery":["target"]}"#.into(),
            mphf_sha256: Sha256Digest::from_bytes(b"mphf"),
        })
        .unwrap();
        db.upsert_epoch(&EpochRecord {
            epoch_id: EpochId::new("ep1"),
            parent_epoch_id: None,
            catalog_release_id: "rel1".into(),
            trees_sha256: Sha256Digest::from_bytes(b"trees"),
            rmap_sha256: Sha256Digest::from_bytes(b"rmap"),
            status: "COMPLETED".into(),
        })
        .unwrap();
        db.upsert_dag_artifact(&DagArtifactRecord {
            artifact_key: "art1".into(),
            kind: "trees".into(),
            sha256: Sha256Digest::from_bytes(b"art1"),
            epoch_id: EpochId::new("ep1"),
            payload_path: "arg.trees".into(),
        })
        .unwrap();
        db.upsert_dag_artifact(&DagArtifactRecord {
            artifact_key: "art2".into(),
            kind: "rmap".into(),
            sha256: Sha256Digest::from_bytes(b"art2"),
            epoch_id: EpochId::new("ep1"),
            payload_path: "rate_map.parquet".into(),
        })
        .unwrap();
        db.upsert_dag_edge(&DagEdgeRecord {
            parent_key: "art1".into(),
            child_key: "art2".into(),
            edge_kind: "depends_on".into(),
        })
        .unwrap();
        db.upsert_color_ontology(&ColorOntologyRecord {
            physical_color_id: 1,
            individual_id: IndividualId::new("target"),
            hap_or_ps_tag: "h0".into(),
            population: "popA".into(),
            taxon: "Cannabis_sativa".into(),
        })
        .unwrap();
        db.upsert_color_set_rollup(&ColorSetRollupRecord {
            rollup_id: "r1".into(),
            physical_color_id: 1,
            logical_set_name: "popA_set".into(),
            scope: "population".into(),
            member_colors_json: "[1]".into(),
        })
        .unwrap();

        // Pedigree edges
        let ped = [
            ("parent1", "gp", PedigreeRole::Maternal),
            ("aunt", "gp", PedigreeRole::Maternal),
            ("target", "parent1", PedigreeRole::Maternal),
            ("target", "parent2", PedigreeRole::Paternal),
            ("sib", "parent1", PedigreeRole::Maternal),
            ("niece", "sib", PedigreeRole::Maternal),
            ("child", "target", PedigreeRole::Maternal),
            ("grandchild", "child", PedigreeRole::Maternal),
            ("clone", "target", PedigreeRole::ClonalRamet),
        ];
        for (off, par, role) in ped {
            db.upsert_pedigree_edge(&PedigreeEdgeRecord {
                offspring_id: IndividualId::new(off),
                parent_id: IndividualId::new(par),
                role,
                selfing_generations: 0,
                prior_confidence: 1.0,
                source: "pedigree".into(),
            })
            .unwrap();
        }

        // Relatedness edges: kin2 >= 0.088 included, unrelated < 0.088 excluded
        db.upsert_relatedness(&RelatednessRecord {
            ind_a: IndividualId::new("target"),
            ind_b: IndividualId::new("kin2"),
            kinship_phi: 0.125,
            k0: 0.5,
            k1: 0.5,
            k2: 0.0,
            ibd_source: "king".into(),
        })
        .unwrap();
        db.upsert_relatedness(&RelatednessRecord {
            ind_a: IndividualId::new("target"),
            ind_b: IndividualId::new("unrelated"),
            kinship_phi: 0.01,
            k0: 0.96,
            k1: 0.04,
            k2: 0.0,
            ibd_source: "king".into(),
        })
        .unwrap();

        assert!(db.check_foreign_key_integrity().unwrap().is_empty());

        let excl = db.family_exclusion_set(&IndividualId::new("target")).unwrap();
        for expected in [
            "target",
            "clone",
            "parent1",
            "parent2",
            "gp",
            "aunt",
            "sib",
            "niece",
            "child",
            "grandchild",
            "kin2",
        ] {
            assert!(excl.contains(&IndividualId::new(expected)), "missing {}", expected);
        }
        assert!(!excl.contains(&IndividualId::new("unrelated")));
    }
}
