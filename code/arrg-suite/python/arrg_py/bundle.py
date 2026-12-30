"""ARRG workspace bundle loader, lazy/eager ZSTD Parquet accessors, and invariant validator."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import math
from pathlib import Path
import sqlite3
from typing import Any
from urllib.parse import quote

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import tskit

from .runner import ArrgCli, ArrgCliError

COMMITTED_EPOCH_STATUSES = frozenset(
    {"COMMITTED", "COMPLETED", "FINALIZED", "SUCCEEDED", "READY"}
)

PARQUET_TABLE_FILES: dict[str, str] = {
    "segments": "segments.parquet",
    "segment_states": "segment_states.parquet",
    "adjacencies": "adjacencies.parquet",
    "rearrangements": "rearrangements.parquet",
    "segment_ancestry": "segment_ancestry.parquet",
    "markers": "markers.parquet",
    "alleles": "alleles.parquet",
    "signatures": "signatures.parquet",
    "marker_loci": "marker_loci.parquet",
    "knots": "knots.parquet",
    "genotypes_gl": "genotypes_gl.parquet",
    "posteriors_flat": "posteriors_flat.parquet",
    "posteriors_pop": "posteriors_pop.parquet",
    "posteriors_arrg_ls": "posteriors_arrg_ls.parquet",
    "color_phase_overlay": "color_phase_overlay.parquet",
    "reliability_gates": "reliability_gates.parquet",
    "rate_map": "rate_map.parquet",
    "segment_lineage": "segment_lineage.parquet",
    "marker_lineage": "marker_lineage.parquet",
}

_POSTERIOR_SCHEMA = pa.schema(
    [
        pa.field("stable_uid", pa.utf8(), nullable=False),
        pa.field("marker_id", pa.utf8(), nullable=False),
        pa.field("individual_id", pa.utf8(), nullable=False),
        pa.field("prior_family", pa.utf8(), nullable=False),
        pa.field("dosage", pa.uint8(), nullable=False),
        pa.field("gp", pa.float64(), nullable=False),
        pa.field("excl_prior", pa.float64(), nullable=False),
        pa.field("dosage_ds", pa.float64(), nullable=False),
        pa.field("gq", pa.float64(), nullable=False),
        pa.field("hap1_allele", pa.uint16(), nullable=True),
        pa.field("hap2_allele", pa.uint16(), nullable=True),
        pa.field("phase_prob", pa.float64(), nullable=False),
        pa.field("phase_set_id", pa.utf8(), nullable=True),
    ]
)

_LINEAGE_SCHEMA = pa.schema(
    [
        pa.field("child_uid", pa.utf8(), nullable=False),
        pa.field("parent_uid", pa.utf8(), nullable=False),
        pa.field("epoch_from", pa.utf8(), nullable=False),
        pa.field("epoch_to", pa.utf8(), nullable=False),
        pa.field("operation", pa.utf8(), nullable=False),
    ]
)

TABLE_SCHEMAS: dict[str, pa.Schema] = {
    "markers": pa.schema(
        [
            pa.field("marker_id", pa.utf8(), nullable=False),
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("tskit_pos", pa.float64(), nullable=False),
            pa.field("ref_chrom", pa.utf8(), nullable=False),
            pa.field("ref_pos", pa.uint64(), nullable=False),
            pa.field("ancestral_allele", pa.utf8(), nullable=True),
            pa.field("ancestral_prob_json", pa.utf8(), nullable=True),
            pa.field("polarization_source", pa.utf8(), nullable=False),
            pa.field("damage_confounded", pa.bool_(), nullable=False),
            pa.field("is_structural_junction", pa.bool_(), nullable=False),
        ]
    ),
    "alleles": pa.schema(
        [
            pa.field("allele_id", pa.utf8(), nullable=False),
            pa.field("marker_id", pa.utf8(), nullable=False),
            pa.field("allele_idx", pa.uint16(), nullable=False),
            pa.field("sequence", pa.utf8(), nullable=False),
            pa.field("is_reference", pa.bool_(), nullable=False),
        ]
    ),
    "signatures": pa.schema(
        [
            pa.field("signature_id", pa.utf8(), nullable=False),
            pa.field("marker_id", pa.utf8(), nullable=False),
            pa.field("allele_idx", pa.uint16(), nullable=False),
            pa.field("kmer_len", pa.uint8(), nullable=False),
            pa.field("kmer_seq", pa.utf8(), nullable=False),
            pa.field("block_index", pa.uint16(), nullable=False),
            pa.field("info_score", pa.float64(), nullable=False),
            pa.field("is_core_anchor", pa.bool_(), nullable=False),
        ]
    ),
    "marker_loci": pa.schema(
        [
            pa.field("marker_id", pa.utf8(), nullable=False),
            pa.field("graph_version_id", pa.utf8(), nullable=False),
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("local_offset_bp", pa.uint64(), nullable=False),
            pa.field("num_alleles", pa.uint16(), nullable=False),
        ]
    ),
    "knots": pa.schema(
        [
            pa.field("knot_id", pa.utf8(), nullable=False),
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("knot_class", pa.utf8(), nullable=False),
            pa.field("entry_unitig", pa.utf8(), nullable=False),
            pa.field("exit_unitig", pa.utf8(), nullable=False),
            pa.field("cyclomatic_density", pa.float64(), nullable=False),
            pa.field("max_self_multiplicity", pa.uint32(), nullable=False),
            pa.field("normalized_depth", pa.float64(), nullable=False),
            pa.field("unitig_mass_bp", pa.uint64(), nullable=False),
        ]
    ),
    "color_phase_overlay": pa.schema(
        [
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("allele_id", pa.utf8(), nullable=False),
            pa.field("individual_id", pa.utf8(), nullable=False),
            pa.field("hap_slot", pa.uint8(), nullable=False),
            pa.field("posterior_prob", pa.float64(), nullable=False),
            pa.field("phase_block_id", pa.utf8(), nullable=False),
            pa.field("source", pa.utf8(), nullable=False),
        ]
    ),
    "segments": pa.schema(
        [
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("segment_label", pa.utf8(), nullable=False),
            pa.field("tskit_left", pa.float64(), nullable=False),
            pa.field("tskit_right", pa.float64(), nullable=False),
            pa.field("segment_class", pa.utf8(), nullable=False),
            pa.field("knot_class", pa.utf8(), nullable=True),
            pa.field("repeat_risk", pa.float64(), nullable=False),
            pa.field("consensus_order", pa.uint32(), nullable=True),
            pa.field("group_id", pa.utf8(), nullable=True),
            pa.field("asm_coord_primary", pa.utf8(), nullable=False),
        ]
    ),
    "segment_states": pa.schema(
        [
            pa.field("haplotype_id", pa.utf8(), nullable=False),
            pa.field("individual_id", pa.utf8(), nullable=False),
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("copy_number", pa.uint16(), nullable=False),
            pa.field("z_present", pa.uint8(), nullable=False),
            pa.field("orientation", pa.int8(), nullable=False),
            pa.field("copy_index", pa.uint16(), nullable=False),
            pa.field("contig", pa.utf8(), nullable=False),
            pa.field("order_rank", pa.int32(), nullable=False),
            pa.field("post_prob", pa.float64(), nullable=False),
        ]
    ),
    "adjacencies": pa.schema(
        [
            pa.field("adj_id", pa.utf8(), nullable=False),
            pa.field("seg_a", pa.utf8(), nullable=False),
            pa.field("ext_a", pa.utf8(), nullable=False),
            pa.field("seg_b", pa.utf8(), nullable=False),
            pa.field("ext_b", pa.utf8(), nullable=False),
            pa.field("adjacency_class", pa.utf8(), nullable=False),
            pa.field("dark_span_len_bp", pa.uint64(), nullable=False),
            pa.field("dominant_knot_class", pa.utf8(), nullable=True),
            pa.field("bp_cluster_id", pa.utf8(), nullable=False),
            pa.field("karyotype_class", pa.utf8(), nullable=False),
            pa.field("post_support", pa.float64(), nullable=False),
            pa.field("is_derived_polarized", pa.bool_(), nullable=True),
        ]
    ),
    "rearrangements": pa.schema(
        [
            pa.field("event_id", pa.utf8(), nullable=False),
            pa.field("event_type", pa.utf8(), nullable=False),
            pa.field("bp_cluster_id", pa.utf8(), nullable=False),
            pa.field("tskit_left", pa.float64(), nullable=False),
            pa.field("tskit_right", pa.float64(), nullable=False),
            pa.field("branch_child_node", pa.int32(), nullable=False),
            pa.field("branch_parent_node", pa.int32(), nullable=False),
            pa.field("t_map_gen", pa.float64(), nullable=False),
            pa.field("t_ci_low", pa.float64(), nullable=False),
            pa.field("t_ci_high", pa.float64(), nullable=False),
            pa.field("herbarium_min_age_bound", pa.float64(), nullable=False),
            pa.field("post_support", pa.float64(), nullable=False),
            pa.field("is_derived_polarized", pa.bool_(), nullable=True),
            pa.field("notes", pa.utf8(), nullable=False),
        ]
    ),
    "segment_ancestry": pa.schema(
        [
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("parent_node", pa.int32(), nullable=False),
            pa.field("child_node", pa.int32(), nullable=False),
            pa.field("transition_type", pa.utf8(), nullable=False),
            pa.field("time_gen", pa.float64(), nullable=False),
        ]
    ),
    "genotypes_gl": pa.schema(
        [
            pa.field("stable_uid", pa.utf8(), nullable=False),
            pa.field("marker_id", pa.utf8(), nullable=False),
            pa.field("individual_id", pa.utf8(), nullable=False),
            pa.field("dosage", pa.uint8(), nullable=False),
            pa.field("log_likelihood", pa.float64(), nullable=False),
        ]
    ),
    "posteriors_flat": _POSTERIOR_SCHEMA,
    "posteriors_pop": _POSTERIOR_SCHEMA,
    "posteriors_arrg_ls": _POSTERIOR_SCHEMA,
    "reliability_gates": pa.schema(
        [
            pa.field("individual_id", pa.utf8(), nullable=False),
            pa.field("stable_uid", pa.utf8(), nullable=True),
            pa.field("delta_gate", pa.float64(), nullable=False),
            pa.field("alpha_weight", pa.float64(), nullable=False),
            pa.field("loo_ll_arrg", pa.float64(), nullable=False),
            pa.field("loo_ll_null", pa.float64(), nullable=False),
            pa.field("flagged_anomaly", pa.bool_(), nullable=False),
        ]
    ),
    "rate_map": pa.schema(
        [
            pa.field("interval_id", pa.utf8(), nullable=False),
            pa.field("left", pa.float64(), nullable=False),
            pa.field("right", pa.float64(), nullable=False),
            pa.field("interval_kind", pa.utf8(), nullable=False),
            pa.field("r0_cm_mb", pa.float64(), nullable=False),
            pa.field("r0_sd", pa.float64(), nullable=False),
            pa.field("delta_m0", pa.float64(), nullable=False),
            pa.field("kappa_het", pa.float64(), nullable=False),
            pa.field("eta_scale", pa.float64(), nullable=False),
            pa.field("identifiability_r0_scale", pa.utf8(), nullable=False),
            pa.field("identifiability_kappa", pa.utf8(), nullable=False),
        ]
    ),
    "segment_lineage": _LINEAGE_SCHEMA,
    "marker_lineage": _LINEAGE_SCHEMA,
}

LIBRARY_EVIDENCE_SCHEMA = pa.schema(
    [
        pa.field("library_id", pa.utf8(), nullable=False),
        pa.field("individual_id", pa.utf8(), nullable=False),
        pa.field("stable_uid", pa.utf8(), nullable=False),
        pa.field("marker_id", pa.utf8(), nullable=False),
        pa.field("dosage", pa.uint8(), nullable=False),
        pa.field("log_likelihood", pa.float64(), nullable=False),
    ]
)

_FORBIDDEN_GL_COLUMNS = frozenset(
    {"gp", "excl_prior", "gt", "prior", "prior_family", "dosage_ds", "gq"}
)


@dataclass(frozen=True)
class EpochInfo:
    """Metadata row for a resolved ARRG epoch from `registry.sqlite`."""

    epoch_id: str
    parent_epoch_id: str | None
    catalog_release_id: str
    trees_sha256: str
    rmap_sha256: str
    status: str


@dataclass
class ValidationReport:
    """Structural and statistical invariant report matching `arrg-store::validate`."""

    backend: str = "python"
    sqlite_checked: bool = False
    trees_checked: bool = False
    segments_checked: int = 0
    gl_records_checked: int = 0
    posterior_simplices_checked: int = 0
    rearrangements_checked: int = 0
    z0_checks_passed: int = 0
    violations: list[str] = field(default_factory=list)

    @property
    def is_valid(self) -> bool:
        return len(self.violations) == 0

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["is_valid"] = self.is_valid
        return d


def _open_sqlite_readonly(path: Path) -> sqlite3.Connection:
    resolved = path.resolve()
    uri = f"file:{quote(str(resolved))}?mode=ro"
    conn = sqlite3.connect(uri, uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def _find_registry_path(workspace_dir: Path) -> Path | None:
    for name in ("registry.sqlite", "registry.db", "arrg_registry.sqlite"):
        candidate = workspace_dir / name
        if candidate.is_file():
            return candidate
    return None


def _resolve_epoch_row(
    conn: sqlite3.Connection, epoch_id: str | None
) -> EpochInfo | None:
    cur = conn.execute(
        "SELECT name FROM sqlite_master WHERE type='table' AND name='epochs'"
    )
    if cur.fetchone() is None:
        if epoch_id is not None:
            raise KeyError(f"Requested epoch '{epoch_id}' but 'epochs' table does not exist")
        return None

    rows = conn.execute(
        "SELECT rowid, epoch_id, parent_epoch_id, catalog_release_id, trees_sha256, rmap_sha256, status "
        "FROM epochs ORDER BY rowid ASC"
    ).fetchall()
    if not rows:
        if epoch_id is not None:
            raise KeyError(f"Requested epoch '{epoch_id}' not found in empty epochs table")
        return None

    def _to_info(r: sqlite3.Row) -> EpochInfo:
        return EpochInfo(
            epoch_id=str(r["epoch_id"]),
            parent_epoch_id=str(r["parent_epoch_id"]) if r["parent_epoch_id"] is not None else None,
            catalog_release_id=str(r["catalog_release_id"]),
            trees_sha256=str(r["trees_sha256"]),
            rmap_sha256=str(r["rmap_sha256"]),
            status=str(r["status"]),
        )

    if epoch_id is not None:
        for r in rows:
            if r["epoch_id"] == epoch_id:
                return _to_info(r)
        raise KeyError(f"Epoch '{epoch_id}' not found in registry")

    committed = [
        r for r in rows if str(r["status"]).upper() in COMMITTED_EPOCH_STATUSES
    ]
    pool = committed if committed else rows
    parent_ids = {r["parent_epoch_id"] for r in pool if r["parent_epoch_id"] is not None}
    leaves = [r for r in pool if r["epoch_id"] not in parent_ids]
    chosen = leaves[-1] if leaves else pool[-1]
    return _to_info(chosen)


def _load_dag_artifact_paths(
    conn: sqlite3.Connection, epoch_id: str | None
) -> list[dict[str, str]]:
    cur = conn.execute(
        "SELECT name FROM sqlite_master WHERE type='table' AND name='dag_artifacts'"
    )
    if cur.fetchone() is None:
        return []
    if epoch_id is not None:
        rows = conn.execute(
            "SELECT artifact_key, kind, sha256, epoch_id, payload_path "
            "FROM dag_artifacts WHERE epoch_id = ? ORDER BY rowid ASC",
            (epoch_id,),
        ).fetchall()
    else:
        rows = conn.execute(
            "SELECT artifact_key, kind, sha256, epoch_id, payload_path "
            "FROM dag_artifacts ORDER BY rowid ASC"
        ).fetchall()
    return [dict(r) for r in rows]


def _resolve_existing_path(
    rel_or_abs: str | Path,
    search_dirs: list[Path],
) -> Path | None:
    p = Path(rel_or_abs)
    if p.is_absolute():
        return p if p.exists() else None
    for d in search_dirs:
        cand = d / p
        if cand.exists():
            return cand
    return None


def _parse_node_haplotype_id(metadata: bytes | str) -> str | None:
    if not metadata:
        return None
    if isinstance(metadata, (bytes, bytearray)):
        try:
            text = bytes(metadata).decode("utf-8")
        except UnicodeDecodeError:
            return None
    else:
        text = str(metadata)
    text_stripped = text.strip()
    if not text_stripped:
        return None
    try:
        parsed = json.loads(text_stripped)
        if isinstance(parsed, dict) and isinstance(parsed.get("haplotype_id"), str):
            return parsed["haplotype_id"]
    except (json.JSONDecodeError, TypeError):
        pass
    return text_stripped


def _check_prob_01(val: float, label: str, violations: list[str]) -> None:
    if not isinstance(val, (int, float)) or not math.isfinite(val) or val < 0.0 or val > 1.0:
        violations.append(f"{label} is not a valid probability in [0, 1]: {val}")


def _check_json_prob_simplex(json_str: str, label: str, violations: list[str]) -> None:
    try:
        parsed = json.loads(json_str)
    except (json.JSONDecodeError, TypeError) as exc:
        violations.append(f"{label}: invalid JSON '{json_str}': {exc}")
        return
    if isinstance(parsed, list):
        probs = [float(x) for x in parsed if isinstance(x, (int, float))]
    elif isinstance(parsed, dict):
        probs = [float(x) for x in parsed.values() if isinstance(x, (int, float))]
    else:
        violations.append(f"{label}: ancestral_prob_json must be array or object")
        return
    if not probs:
        violations.append(f"{label}: empty probability simplex")
        return
    total = 0.0
    for p in probs:
        _check_prob_01(p, label, violations)
        total += p
    if abs(total - 1.0) > 1e-4:
        violations.append(
            f"{label}: probability simplex sums to {total} (expected 1.0)"
        )


class ArrgBundle:
    """In-memory handle to a committed ARRG epoch workspace (`.trees`, Parquet, SQLite)."""

    def __init__(
        self,
        workspace_dir: Path,
        epoch_dir: Path,
        registry_path: Path | None,
        epoch: EpochInfo | None,
        trees_path: Path,
        trees: tskit.TreeSequence,
        table_paths: dict[str, Path],
        *,
        eager: bool = False,
    ) -> None:
        self.workspace_dir = workspace_dir
        self.epoch_dir = epoch_dir
        self.registry_path = registry_path
        self.epoch = epoch
        self.trees_path = trees_path
        self.trees = trees
        self._table_paths = dict(table_paths)
        self._tables: dict[str, pa.Table] = {}
        if eager:
            for name in self._table_paths:
                self._tables[name] = pq.read_table(self._table_paths[name])

    @property
    def epoch_id(self) -> str | None:
        return self.epoch.epoch_id if self.epoch is not None else None

    @property
    def ts(self) -> tskit.TreeSequence:
        """Alias for `self.trees`."""
        return self.trees

    def available_tables(self) -> list[str]:
        return sorted(self._table_paths.keys())

    def has_table(self, name: str) -> bool:
        return name in self._table_paths

    def table_path(self, name: str) -> Path:
        if name not in PARQUET_TABLE_FILES:
            raise KeyError(f"Unknown ARRG table '{name}'")
        if name not in self._table_paths:
            raise FileNotFoundError(
                f"Parquet table '{name}' ({PARQUET_TABLE_FILES[name]}) not found in {self.epoch_dir}"
            )
        return self._table_paths[name]

    def table(self, name: str, *, allow_missing: bool = False) -> pa.Table:
        """Return a `pyarrow.Table` (loaded lazily via `pyarrow.parquet.read_table` and cached)."""
        if name not in PARQUET_TABLE_FILES:
            raise KeyError(f"Unknown ARRG table '{name}'")
        if name in self._tables:
            return self._tables[name]
        if name not in self._table_paths:
            if allow_missing:
                return TABLE_SCHEMAS[name].empty_table()
            raise FileNotFoundError(
                f"Parquet table '{name}' ({PARQUET_TABLE_FILES[name]}) not found in {self.epoch_dir}"
            )
        tbl = pq.read_table(self._table_paths[name])
        self._tables[name] = tbl
        return tbl

    def _optional_table(self, name: str) -> pa.Table | None:
        if not self.has_table(name):
            return None
        return self.table(name)

    def to_pandas(self, name: str, *, allow_missing: bool = False) -> pd.DataFrame:
        """Load table `name` and convert to a `pandas.DataFrame`."""
        return self.table(name, allow_missing=allow_missing).to_pandas()

    # --- Lazy/eager Parquet table properties (return pyarrow.Table or None if absent) ---

    @property
    def segments(self) -> pa.Table | None:
        return self._optional_table("segments")

    @property
    def segment_states(self) -> pa.Table | None:
        return self._optional_table("segment_states")

    @property
    def adjacencies(self) -> pa.Table | None:
        return self._optional_table("adjacencies")

    @property
    def rearrangements(self) -> pa.Table | None:
        return self._optional_table("rearrangements")

    @property
    def segment_ancestry(self) -> pa.Table | None:
        return self._optional_table("segment_ancestry")

    @property
    def markers(self) -> pa.Table | None:
        return self._optional_table("markers")

    @property
    def alleles(self) -> pa.Table | None:
        return self._optional_table("alleles")

    @property
    def signatures(self) -> pa.Table | None:
        return self._optional_table("signatures")

    @property
    def marker_loci(self) -> pa.Table | None:
        return self._optional_table("marker_loci")

    @property
    def knots(self) -> pa.Table | None:
        return self._optional_table("knots")

    @property
    def genotypes_gl(self) -> pa.Table | None:
        return self._optional_table("genotypes_gl")

    @property
    def posteriors_flat(self) -> pa.Table | None:
        return self._optional_table("posteriors_flat")

    @property
    def posteriors_pop(self) -> pa.Table | None:
        return self._optional_table("posteriors_pop")

    @property
    def posteriors_arrg_ls(self) -> pa.Table | None:
        return self._optional_table("posteriors_arrg_ls")

    @property
    def color_phase_overlay(self) -> pa.Table | None:
        return self._optional_table("color_phase_overlay")

    @property
    def reliability_gates(self) -> pa.Table | None:
        return self._optional_table("reliability_gates")

    @property
    def rate_map(self) -> pa.Table | None:
        return self._optional_table("rate_map")

    @property
    def segment_lineage(self) -> pa.Table | None:
        return self._optional_table("segment_lineage")

    @property
    def marker_lineage(self) -> pa.Table | None:
        return self._optional_table("marker_lineage")

    def genotype_evidence_paths(self) -> dict[str, Path]:
        out: dict[str, Path] = {}
        for base in (self.epoch_dir, self.workspace_dir):
            ev_dir = base / "genotype_evidence"
            if ev_dir.is_dir():
                for p in sorted(ev_dir.glob("*.parquet")):
                    out.setdefault(p.stem, p)
        return out

    def read_registry_table(self, sql_table: str) -> pd.DataFrame:
        """Read a table from `registry.sqlite` in read-only mode as a DataFrame."""
        if self.registry_path is None:
            raise FileNotFoundError(
                f"No SQLite registry found in workspace {self.workspace_dir}"
            )
        allowed = {
            "individuals",
            "samples",
            "libraries",
            "damage_profiles",
            "pedigree_edges",
            "relatedness_graph",
            "color_ontology",
            "color_set_rollups",
            "graph_versions",
            "catalog_releases",
            "epochs",
            "dag_artifacts",
            "dag_edges",
        }
        if sql_table not in allowed:
            raise KeyError(f"Unknown SQLite registry table '{sql_table}'")
        conn = _open_sqlite_readonly(self.registry_path)
        try:
            exists = conn.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                (sql_table,),
            ).fetchone()
            if exists is None:
                return pd.DataFrame()
            return pd.read_sql_query(f'SELECT * FROM "{sql_table}"', conn)
        finally:
            conn.close()

    def _discover_flat_files(self) -> dict[str, str]:
        flat_files: dict[str, str] = {}
        if self.registry_path is not None:
            flat_files["registry"] = str(self.registry_path)
        flat_files["trees"] = str(self.trees_path)
        for name, p in sorted(self._table_paths.items()):
            flat_files[name] = str(p)
        for lib_id, p in sorted(self.genotype_evidence_paths().items()):
            flat_files[f"genotype_evidence/{lib_id}"] = str(p)

        flat_globs = (
            "*.fa.gz",
            "*.fa.gz.fai",
            "*.agp",
            "*.bed",
            "*.bedpe",
            "*.paf.gz",
            "*.vcf.gz",
            "*.gfa",
            "*.tsv",
            "*.pvar",
            "*.psam",
        )
        for search_dir in (self.epoch_dir, self.workspace_dir):
            if not search_dir.is_dir():
                continue
            for pat in flat_globs:
                for p in sorted(search_dir.glob(pat)):
                    flat_files.setdefault(p.name, str(p))
        return flat_files

    def summary(self) -> dict[str, Any]:
        """Return cohort/epoch counts, tree sequence stats, and resolved flat-file paths."""
        cohort_counts: dict[str, int] = {}
        epoch_counts: dict[str, int] = {}
        if self.registry_path is not None:
            conn = _open_sqlite_readonly(self.registry_path)
            try:
                for tbl, key in (
                    ("individuals", "n_individuals"),
                    ("samples", "n_samples"),
                    ("libraries", "n_libraries"),
                    ("pedigree_edges", "n_pedigree_edges"),
                    ("relatedness_graph", "n_relatedness_pairs"),
                ):
                    row = conn.execute(
                        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                        (tbl,),
                    ).fetchone()
                    if row is not None:
                        cohort_counts[key] = int(
                            conn.execute(f'SELECT COUNT(*) FROM "{tbl}"').fetchone()[0]
                        )
                    else:
                        cohort_counts[key] = 0

                if (
                    conn.execute(
                        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='individuals'"
                    ).fetchone()
                    is not None
                ):
                    cohort_counts["n_outgroups"] = int(
                        conn.execute(
                            "SELECT COUNT(*) FROM individuals WHERE is_outgroup != 0"
                        ).fetchone()[0]
                    )
                for tbl, key in (
                    ("epochs", "n_epochs"),
                    ("catalog_releases", "n_catalog_releases"),
                    ("graph_versions", "n_graph_versions"),
                    ("dag_artifacts", "n_dag_artifacts"),
                ):
                    row = conn.execute(
                        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                        (tbl,),
                    ).fetchone()
                    epoch_counts[key] = (
                        int(conn.execute(f'SELECT COUNT(*) FROM "{tbl}"').fetchone()[0])
                        if row is not None
                        else 0
                    )
            finally:
                conn.close()

        table_row_counts: dict[str, int] = {}
        for name, p in sorted(self._table_paths.items()):
            if name in self._tables:
                table_row_counts[name] = self._tables[name].num_rows
            else:
                table_row_counts[name] = pq.read_metadata(p).num_rows

        return {
            "workspace_dir": str(self.workspace_dir),
            "epoch_dir": str(self.epoch_dir),
            "epoch_id": self.epoch.epoch_id if self.epoch is not None else None,
            "epoch_status": self.epoch.status if self.epoch is not None else None,
            "parent_epoch_id": self.epoch.parent_epoch_id if self.epoch is not None else None,
            "catalog_release_id": self.epoch.catalog_release_id if self.epoch is not None else None,
            "cohort": cohort_counts,
            "epochs": epoch_counts,
            "trees": {
                "sequence_length": float(self.trees.sequence_length),
                "num_trees": int(self.trees.num_trees),
                "num_samples": int(self.trees.num_samples),
                "num_nodes": int(self.trees.num_nodes),
                "num_edges": int(self.trees.num_edges),
                "num_sites": int(self.trees.num_sites),
                "num_mutations": int(self.trees.num_mutations),
                "time_units": self.trees.time_units,
            },
            "table_row_counts": table_row_counts,
            "flat_files": self._discover_flat_files(),
        }

    def validate(
        self, *, prefer_cli: bool = False, strict: bool = False
    ) -> ValidationReport:
        """Validate workspace structural invariants via `arrg validate` or Python checks.

        Mirrors `crates/arrg-store/src/validate.rs`.
        """
        if prefer_cli:
            try:
                cli = ArrgCli()
                res = cli.validate(self.epoch_dir)
                if "arrg-cli stub" not in res.stdout:
                    return ValidationReport(
                        backend="cli",
                        sqlite_checked=self.registry_path is not None,
                        trees_checked=True,
                        violations=[] if res.returncode == 0 else [res.stderr or res.stdout],
                    )
            except (FileNotFoundError, ArrgCliError) as exc:
                if isinstance(exc, ArrgCliError) and "arrg-cli stub" not in exc.stdout:
                    report = ValidationReport(
                        backend="cli",
                        violations=[exc.stderr or exc.stdout or str(exc)],
                    )
                    if strict:
                        raise ValueError("; ".join(report.violations)) from exc
                    return report

        report = ValidationReport(backend="python")

        # 1. SQLite FK integrity (read-only)
        if self.registry_path is not None and self.registry_path.is_file():
            conn = _open_sqlite_readonly(self.registry_path)
            try:
                fk_rows = conn.execute("PRAGMA foreign_key_check;").fetchall()
                for row in fk_rows:
                    report.violations.append(
                        f"FK violation in table '{row[0]}' rowid {row[1]} -> parent '{row[2]}' (fkid={row[3]})"
                    )
                report.sqlite_checked = True
            finally:
                conn.close()
        else:
            report.violations.append(
                f"missing SQLite registry in {self.workspace_dir}"
            )

        # 2. Tree sequence basic structural invariants
        seq_len = float(self.trees.sequence_length)
        node_times = self.trees.nodes_time
        for e in self.trees.edges():
            if not (0.0 <= e.left < e.right <= seq_len):
                report.violations.append(
                    f"tskit edge ({e.parent}->{e.child}) invalid interval [{e.left}, {e.right}) for sequence_length={seq_len}"
                )
            if node_times[e.parent] <= node_times[e.child]:
                report.violations.append(
                    f"tskit edge ({e.parent}->{e.child}) violates parent.time > child.time ({node_times[e.parent]} <= {node_times[e.child]})"
                )
        report.trees_checked = True

        # 3. Non-overlapping split-only segments inside [0, sequence_length]
        seg_bounds: dict[str, tuple[float, float]] = {}
        if self.segments is not None:
            segs_df = self.segments.to_pandas()
            report.segments_checked = len(segs_df)
            intervals: list[tuple[str, float, float]] = []
            for row in segs_df.itertuples(index=False):
                uid = str(row.stable_uid)
                left = float(row.tskit_left)
                right = float(row.tskit_right)
                if not math.isfinite(left) or not math.isfinite(right) or left < 0.0 or left >= right:
                    report.violations.append(
                        f"segment '{uid}' has invalid interval [{left}, {right})"
                    )
                if right > seq_len:
                    report.violations.append(
                        f"segment '{uid}' right {right} exceeds tskit.sequence_length {seq_len}"
                    )
                seg_bounds[uid] = (left, right)
                intervals.append((uid, left, right))
            intervals.sort(key=lambda x: (x[1], x[2]))
            for (u0, l0, r0), (u1, l1, r1) in zip(intervals, intervals[1:]):
                if r0 > l1:
                    report.violations.append(
                        f"overlapping segments '{u0}' [{l0}, {r0}) and '{u1}' [{l1}, {r1})"
                    )

        # 4. Prior-free, GT-free finite genotypes_gl + library evidence
        if self.genotypes_gl is not None:
            gl_tbl = self.genotypes_gl
            for col_name in gl_tbl.column_names:
                if col_name.lower() in _FORBIDDEN_GL_COLUMNS:
                    report.violations.append(
                        f"genotypes_gl.parquet must be prior-free and GT-free, found forbidden column '{col_name}'"
                    )
            gl_df = gl_tbl.to_pandas()
            report.gl_records_checked += len(gl_df)
            for row in gl_df.itertuples(index=False):
                ll = float(row.log_likelihood)
                if not math.isfinite(ll):
                    report.violations.append(
                        f"non-finite GL log_likelihood {ll} for ({row.stable_uid}, {row.marker_id}, {row.individual_id}, dosage={row.dosage})"
                    )

        for lib_id, ev_path in self.genotype_evidence_paths().items():
            ev_df = pq.read_table(ev_path).to_pandas()
            report.gl_records_checked += len(ev_df)
            for row in ev_df.itertuples(index=False):
                ll = float(row.log_likelihood)
                if not math.isfinite(ll):
                    report.violations.append(
                        f"non-finite library evidence log_likelihood {ll} in {lib_id} ({row.marker_id}, dosage={row.dosage})"
                    )

        # 5. Probability simplices on posteriors_*, markers, color_phase_overlay, adjacencies
        for post_name in ("posteriors_flat", "posteriors_pop", "posteriors_arrg_ls"):
            tbl = self._optional_table(post_name)
            if tbl is None:
                continue
            df = tbl.to_pandas()
            groups: dict[tuple[str, str, str, str], list[tuple[float, float]]] = {}
            for row in df.itertuples(index=False):
                uid = str(row.stable_uid)
                mid = str(row.marker_id)
                iid = str(row.individual_id)
                fam = str(row.prior_family)
                gp = float(row.gp)
                excl = float(row.excl_prior)
                phase_p = float(row.phase_prob)
                _check_prob_01(gp, f"posteriors gp ({uid}/{mid}/{iid})", report.violations)
                _check_prob_01(excl, f"posteriors excl_prior ({uid}/{mid}/{iid})", report.violations)
                _check_prob_01(phase_p, f"posteriors phase_prob ({uid}/{mid}/{iid})", report.violations)
                if not math.isfinite(float(row.dosage_ds)) or not math.isfinite(float(row.gq)):
                    report.violations.append(
                        f"non-finite dosage_ds/gq in {post_name} for ({uid}, {mid}, {iid})"
                    )
                groups.setdefault((uid, mid, iid, fam), []).append((gp, excl))
            for (uid, mid, iid, fam), vals in groups.items():
                report.posterior_simplices_checked += 1
                gp_sum = sum(v[0] for v in vals)
                if abs(gp_sum - 1.0) > 1e-4:
                    report.violations.append(
                        f"posterior gp simplex for ({uid}, {mid}, {iid}, fam={fam}) sums to {gp_sum} (expected 1.0)"
                    )
                excl_sum = sum(v[1] for v in vals)
                if excl_sum > 0.0 and abs(excl_sum - 1.0) > 1e-4:
                    report.violations.append(
                        f"posterior excl_prior simplex for ({uid}, {mid}, {iid}, fam={fam}) sums to {excl_sum} (expected 1.0)"
                    )

        if self.markers is not None:
            m_df = self.markers.to_pandas()
            for row in m_df.itertuples(index=False):
                apj = row.ancestral_prob_json
                if apj is not None and not (isinstance(apj, float) and math.isnan(apj)):
                    _check_json_prob_simplex(
                        str(apj),
                        f"marker '{row.marker_id}' ancestral_prob_json",
                        report.violations,
                    )

        if self.color_phase_overlay is not None:
            cpo_df = self.color_phase_overlay.to_pandas()
            for row in cpo_df.itertuples(index=False):
                _check_prob_01(
                    float(row.posterior_prob),
                    f"color_phase_overlay ({row.stable_uid}/{row.individual_id})",
                    report.violations,
                )

        if self.adjacencies is not None:
            adj_df = self.adjacencies.to_pandas()
            for row in adj_df.itertuples(index=False):
                _check_prob_01(
                    float(row.post_support),
                    f"adjacency '{row.adj_id}' post_support",
                    report.violations,
                )

        # 6. Z=0 isolated-sample consistency in .trees + segment_states validity
        if self.segment_states is not None:
            hap_to_node: dict[str, int] = {}
            for node in self.trees.nodes():
                if node.flags & tskit.NODE_IS_SAMPLE:
                    hid = _parse_node_haplotype_id(node.metadata)
                    if hid is not None:
                        hap_to_node[hid] = node.id

            edges_by_node: dict[int, list[tuple[float, float]]] = {}
            for edge in self.trees.edges():
                edges_by_node.setdefault(edge.parent, []).append((edge.left, edge.right))
                edges_by_node.setdefault(edge.child, []).append((edge.left, edge.right))

            ss_df = self.segment_states.to_pandas()
            for row in ss_df.itertuples(index=False):
                hid = str(row.haplotype_id)
                uid = str(row.stable_uid)
                z = int(row.z_present)
                cn = int(row.copy_number)
                _check_prob_01(
                    float(row.post_prob),
                    f"segment_state ({hid}/{uid})",
                    report.violations,
                )
                if z not in (0, 1):
                    report.violations.append(
                        f"segment_state ({hid}/{uid}) has invalid z_present={z} (must be 0 or 1)"
                    )
                if z == 0 and cn != 0:
                    report.violations.append(
                        f"segment_state ({hid}/{uid}) has z_present=0 but copy_number={cn}"
                    )
                if z == 0 and hid in hap_to_node and uid in seg_bounds:
                    nid = hap_to_node[hid]
                    s_left, s_right = seg_bounds[uid]
                    has_overlap = any(
                        e_left < s_right and e_right > s_left
                        for (e_left, e_right) in edges_by_node.get(nid, ())
                    )
                    if has_overlap:
                        report.violations.append(
                            f"Z=0 isolated-sample violation: haplotype '{hid}' (node {nid}) has edges in [{s_left}, {s_right}) for segment '{uid}'"
                        )
                    else:
                        report.z0_checks_passed += 1

        # 7. Herbarium tip bound consistency + rate_map bounds
        if self.rearrangements is not None:
            r_df = self.rearrangements.to_pandas()
            report.rearrangements_checked = len(r_df)
            for row in r_df.itertuples(index=False):
                eid = str(row.event_id)
                _check_prob_01(
                    float(row.post_support),
                    f"rearrangement '{eid}' post_support",
                    report.violations,
                )
                t_map = float(row.t_map_gen)
                t_lo = float(row.t_ci_low)
                t_hi = float(row.t_ci_high)
                h_bound = float(row.herbarium_min_age_bound)
                if not all(math.isfinite(v) for v in (t_map, t_lo, t_hi, h_bound)):
                    report.violations.append(
                        f"rearrangement '{eid}' has non-finite timing fields"
                    )
                    continue
                if h_bound < 0.0:
                    report.violations.append(
                        f"rearrangement '{eid}' has negative herbarium_min_age_bound {h_bound}"
                    )
                if t_map < h_bound:
                    report.violations.append(
                        f"herbarium tip bound violation in rearrangement '{eid}': t_map_gen={t_map} < herbarium_min_age_bound={h_bound}"
                    )
                if t_lo > t_map or t_map > t_hi:
                    report.violations.append(
                        f"rearrangement '{eid}' has inconsistent CI [{t_lo}, {t_hi}] for t_map_gen={t_map}"
                    )
                r_left = float(row.tskit_left)
                r_right = float(row.tskit_right)
                if (
                    not math.isfinite(r_left)
                    or not math.isfinite(r_right)
                    or r_left < 0.0
                    or r_left >= r_right
                    or r_right > seq_len
                ):
                    report.violations.append(
                        f"rearrangement '{eid}' interval [{r_left}, {r_right}) outside [0, {seq_len})"
                    )

        if self.rate_map is not None:
            rm_df = self.rate_map.to_pandas()
            for row in rm_df.itertuples(index=False):
                iid = str(row.interval_id)
                rm_l = float(row.left)
                rm_r = float(row.right)
                if not math.isfinite(rm_l) or not math.isfinite(rm_r) or rm_l < 0.0 or rm_l >= rm_r:
                    report.violations.append(
                        f"rate_map interval '{iid}' has invalid bounds [{rm_l}, {rm_r})"
                    )
                if rm_r > seq_len:
                    report.violations.append(
                        f"rate_map interval '{iid}' right {rm_r} exceeds sequence_length {seq_len}"
                    )

        if strict and not report.is_valid:
            raise ValueError(
                f"Workspace validation failed with {len(report.violations)} violation(s):\n- "
                + "\n- ".join(report.violations)
            )
        return report


def open_epoch(
    workspace_dir: str | Path,
    epoch_id: str | None = None,
    *,
    eager: bool = False,
) -> ArrgBundle:
    """Open an ARRG workspace at the latest committed (or requested) epoch.

    Reads `registry.sqlite` read-only, loads `ancestry.trees` (or fallback `.trees`)
    via `tskit.load`, and wires lazy or eager `pyarrow.parquet.read_table` accessors
    for all workspace Parquet tables.
    """
    ws = Path(workspace_dir).expanduser().resolve()
    if not ws.is_dir():
        raise FileNotFoundError(f"ARRG workspace directory does not exist: {ws}")

    registry_path = _find_registry_path(ws)
    epoch_info: EpochInfo | None = None
    dag_artifacts: list[dict[str, str]] = []

    if registry_path is not None:
        conn = _open_sqlite_readonly(registry_path)
        try:
            epoch_info = _resolve_epoch_row(conn, epoch_id)
            dag_artifacts = _load_dag_artifact_paths(
                conn, epoch_info.epoch_id if epoch_info is not None else epoch_id
            )
        finally:
            conn.close()
    elif epoch_id is not None:
        raise FileNotFoundError(
            f"Requested epoch '{epoch_id}' but no SQLite registry found in {ws}"
        )

    epoch_dir = ws
    if epoch_info is not None:
        candidate_ep_dir = ws / "epochs" / epoch_info.epoch_id
        if candidate_ep_dir.is_dir():
            epoch_dir = candidate_ep_dir

    search_dirs = [epoch_dir, ws] if epoch_dir != ws else [ws]

    # Resolve ancestry.trees path (DAG artifact -> canonical ancestry.trees -> fallbacks)
    trees_path: Path | None = None
    for art in dag_artifacts:
        if art.get("kind", "").lower() in ("trees", "ancestry", "ancestry_trees"):
            resolved = _resolve_existing_path(art["payload_path"], search_dirs)
            if resolved is not None:
                trees_path = resolved
                break

    if trees_path is None:
        for name in ("ancestry.trees", "arg.trees", "arrg.trees", "trees.trees"):
            resolved = _resolve_existing_path(name, search_dirs)
            if resolved is not None:
                trees_path = resolved
                break

    if trees_path is None:
        for d in search_dirs:
            candidates = sorted(p for p in d.glob("*.trees") if p.is_file())
            if candidates:
                trees_path = candidates[0]
                break

    if trees_path is None:
        raise FileNotFoundError(
            f"Could not find ancestry.trees (or any *.trees file) in {search_dirs}"
        )

    trees = tskit.load(str(trees_path))

    # Resolve Parquet table paths (DAG artifacts take precedence, then epoch_dir, then ws)
    table_paths: dict[str, Path] = {}
    for art in dag_artifacts:
        kind = art.get("kind", "")
        if kind in PARQUET_TABLE_FILES:
            resolved = _resolve_existing_path(art["payload_path"], search_dirs)
            if resolved is not None:
                table_paths[kind] = resolved

    for tbl_name, filename in PARQUET_TABLE_FILES.items():
        if tbl_name not in table_paths:
            resolved = _resolve_existing_path(filename, search_dirs)
            if resolved is not None:
                table_paths[tbl_name] = resolved

    return ArrgBundle(
        workspace_dir=ws,
        epoch_dir=epoch_dir,
        registry_path=registry_path,
        epoch=epoch_info,
        trees_path=trees_path,
        trees=trees,
        table_paths=table_paths,
        eager=eager,
    )
