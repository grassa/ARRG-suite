"""Unit tests for arrg_py (`bundle`, `runner`, and `adapters`)."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sqlite3
import stat
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import tskit

PYTHON_DIR = Path(__file__).resolve().parents[2]
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from arrg_py import (  # noqa: E402
    ArrgBundle,
    ArrgCli,
    ArrgCliError,
    BlockTreeAdapterConfig,
    PARQUET_TABLE_FILES,
    SingerSubprocessAdapter,
    SingerUnavailableError,
    TABLE_SCHEMAS,
    TsinferTsdateAdapter,
    open_epoch,
    run_adapter_cli,
)


_REGISTRY_DDL = """
PRAGMA foreign_keys = ON;
CREATE TABLE individuals (
    individual_id TEXT PRIMARY KEY,
    taxon TEXT NOT NULL,
    population TEXT NOT NULL,
    ploidy INTEGER NOT NULL CHECK (ploidy >= 1),
    sex_or_mating_type TEXT,
    is_outgroup INTEGER NOT NULL DEFAULT 0
);
CREATE TABLE samples (
    sample_id TEXT PRIMARY KEY,
    individual_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    collection_age_gen REAL NOT NULL CHECK (collection_age_gen >= 0.0),
    age_sd_gen REAL NOT NULL CHECK (age_sd_gen >= 0.0),
    tissue TEXT,
    voucher_id TEXT
);
CREATE TABLE libraries (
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
CREATE TABLE pedigree_edges (
    offspring_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    parent_id TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    role TEXT NOT NULL,
    selfing_generations INTEGER NOT NULL DEFAULT 0,
    prior_confidence REAL NOT NULL DEFAULT 1.0,
    source TEXT NOT NULL,
    PRIMARY KEY (offspring_id, parent_id, role)
);
CREATE TABLE relatedness_graph (
    ind_a TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    ind_b TEXT NOT NULL REFERENCES individuals(individual_id) ON DELETE CASCADE,
    kinship_phi REAL NOT NULL,
    k0 REAL NOT NULL,
    k1 REAL NOT NULL,
    k2 REAL NOT NULL,
    ibd_source TEXT NOT NULL,
    PRIMARY KEY (ind_a, ind_b)
);
CREATE TABLE graph_versions (
    graph_version_id TEXT PRIMARY KEY,
    kmer_k INTEGER NOT NULL CHECK (kmer_k >= 1),
    cdbg_sha256 TEXT NOT NULL,
    created_at TEXT NOT NULL,
    notes TEXT NOT NULL DEFAULT ''
);
CREATE TABLE catalog_releases (
    release_id TEXT PRIMARY KEY,
    graph_version_id TEXT NOT NULL REFERENCES graph_versions(graph_version_id) ON DELETE RESTRICT,
    discovery_cohort_mask_json TEXT NOT NULL,
    mphf_sha256 TEXT NOT NULL
);
CREATE TABLE epochs (
    epoch_id TEXT PRIMARY KEY,
    parent_epoch_id TEXT REFERENCES epochs(epoch_id) ON DELETE SET NULL,
    catalog_release_id TEXT NOT NULL REFERENCES catalog_releases(release_id) ON DELETE RESTRICT,
    trees_sha256 TEXT NOT NULL,
    rmap_sha256 TEXT NOT NULL,
    status TEXT NOT NULL
);
CREATE TABLE dag_artifacts (
    artifact_key TEXT PRIMARY KEY,
    kind TEXT NOT NULL,
    sha256 TEXT NOT NULL,
    epoch_id TEXT NOT NULL REFERENCES epochs(epoch_id) ON DELETE CASCADE,
    payload_path TEXT NOT NULL
);
"""


def _write_zstd_table(path: Path, name: str, rows: list[dict]) -> None:
    schema = TABLE_SCHEMAS[name]
    if rows:
        tbl = pa.Table.from_pylist(rows, schema=schema)
    else:
        tbl = schema.empty_table()
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(tbl, path, compression="zstd", compression_level=3)


def _create_synthetic_workspace(ws: Path, *, epoch_subdir: bool = False) -> None:
    ws.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(ws / "registry.sqlite")
    conn.executescript(_REGISTRY_DDL)
    conn.execute(
        "INSERT INTO individuals VALUES ('ind1', 'Cannabis_sativa', 'popA', 2, NULL, 0)"
    )
    conn.execute(
        "INSERT INTO individuals VALUES ('ind_herb', 'Cannabis_sativa', 'popA', 2, NULL, 0)"
    )
    conn.execute(
        "INSERT INTO individuals VALUES ('ind_out', 'Humulus_lupulus', 'outgroup', 2, NULL, 1)"
    )
    conn.execute(
        "INSERT INTO samples VALUES ('s1', 'ind1', 0.0, 0.0, 'leaf', 'V001')"
    )
    conn.execute(
        "INSERT INTO samples VALUES ('s_herb', 'ind_herb', 40.0, 5.0, 'herbarium', 'H001')"
    )
    conn.execute(
        "INSERT INTO libraries VALUES ('lib1', 's1', 'modern_wgs', '/tmp/s1.fq.gz', 'paired', 15.0, 0.002, 0.01, 0.0, 0)"
    )
    conn.execute(
        "INSERT INTO graph_versions VALUES ('gv1', 31, '00aa', '2026-01-01T00:00:00Z', 'init')"
    )
    conn.execute(
        "INSERT INTO catalog_releases VALUES ('rel1', 'gv1', '{\"discovery\":[\"ind1\"]}', '11bb')"
    )
    conn.execute(
        "INSERT INTO epochs VALUES ('ep_0', NULL, 'rel1', 'aa', 'bb', 'COMPLETED')"
    )
    conn.execute(
        "INSERT INTO epochs VALUES ('ep_1', 'ep_0', 'rel1', 'cc', 'dd', 'COMMITTED')"
    )
    conn.execute(
        "INSERT INTO epochs VALUES ('ep_2_wip', 'ep_1', 'rel1', 'ee', 'ff', 'PENDING')"
    )

    data_dir = ws / "epochs" / "ep_1" if epoch_subdir else ws
    data_dir.mkdir(parents=True, exist_ok=True)

    conn.execute(
        "INSERT INTO dag_artifacts VALUES ('art_trees_1', 'trees', 'cc', 'ep_1', 'ancestry.trees')"
    )
    conn.commit()
    conn.close()

    # Build tskit TreeSequence: h0 present [0, 100) and isolated (Z=0) on [100, 200);
    # h1 and h_herb present on [0, 200).
    tables = tskit.TableCollection(sequence_length=200.0)
    tables.time_units = "generations"
    n0 = tables.nodes.add_row(
        flags=tskit.NODE_IS_SAMPLE, time=0.0, metadata=b'{"haplotype_id":"h0"}'
    )
    n1 = tables.nodes.add_row(
        flags=tskit.NODE_IS_SAMPLE, time=0.0, metadata=b'{"haplotype_id":"h1"}'
    )
    n_herb = tables.nodes.add_row(
        flags=tskit.NODE_IS_SAMPLE, time=40.0, metadata=b'{"haplotype_id":"h_herb"}'
    )
    n_anc = tables.nodes.add_row(flags=0, time=80.0)
    n_root = tables.nodes.add_row(flags=0, time=150.0)
    tables.edges.add_row(0.0, 100.0, n_anc, n0)
    tables.edges.add_row(0.0, 200.0, n_anc, n1)
    tables.edges.add_row(0.0, 200.0, n_root, n_anc)
    tables.edges.add_row(0.0, 200.0, n_root, n_herb)
    tables.sort()
    tables.tree_sequence().dump(data_dir / "ancestry.trees")

    # Populate all 19 ZSTD Parquet tables matching parquet_io.rs schemas
    rows_by_table: dict[str, list[dict]] = {
        "segments": [
            {
                "stable_uid": "uid_seg_0",
                "segment_label": "SEG_0",
                "tskit_left": 0.0,
                "tskit_right": 100.0,
                "segment_class": "colinear",
                "knot_class": None,
                "repeat_risk": 0.01,
                "consensus_order": 0,
                "group_id": "chr1",
                "asm_coord_primary": "chr1:0-100",
            },
            {
                "stable_uid": "uid_seg_1",
                "segment_label": "SEG_1",
                "tskit_left": 100.0,
                "tskit_right": 200.0,
                "segment_class": "insertion",
                "knot_class": None,
                "repeat_risk": 0.05,
                "consensus_order": 1,
                "group_id": "chr1",
                "asm_coord_primary": "chr1:100-200",
            },
        ],
        "segment_states": [
            {
                "haplotype_id": "h0",
                "individual_id": "ind1",
                "stable_uid": "uid_seg_0",
                "copy_number": 1,
                "z_present": 1,
                "orientation": 1,
                "copy_index": 0,
                "contig": "chr1",
                "order_rank": 0,
                "post_prob": 0.99,
            },
            {
                "haplotype_id": "h0",
                "individual_id": "ind1",
                "stable_uid": "uid_seg_1",
                "copy_number": 0,
                "z_present": 0,
                "orientation": 0,
                "copy_index": 0,
                "contig": "chr1",
                "order_rank": 1,
                "post_prob": 0.98,
            },
        ],
        "adjacencies": [
            {
                "adj_id": "adj_1",
                "seg_a": "uid_seg_0",
                "ext_a": "tail",
                "seg_b": "uid_seg_1",
                "ext_b": "head",
                "adjacency_class": "TIGHT",
                "dark_span_len_bp": 0,
                "dominant_knot_class": None,
                "bp_cluster_id": "bp_1",
                "karyotype_class": "colinear",
                "post_support": 0.97,
                "is_derived_polarized": True,
            }
        ],
        "rearrangements": [
            {
                "event_id": "ev_1",
                "event_type": "inversion",
                "bp_cluster_id": "bp_1",
                "tskit_left": 10.0,
                "tskit_right": 90.0,
                "branch_child_node": 3,
                "branch_parent_node": 4,
                "t_map_gen": 110.0,
                "t_ci_low": 80.0,
                "t_ci_high": 140.0,
                "herbarium_min_age_bound": 40.0,
                "post_support": 0.95,
                "is_derived_polarized": True,
                "notes": "inv",
            }
        ],
        "segment_ancestry": [
            {
                "stable_uid": "uid_seg_0",
                "parent_node": 4,
                "child_node": 3,
                "transition_type": "coalescence",
                "time_gen": 80.0,
            }
        ],
        "markers": [
            {
                "marker_id": "m1",
                "stable_uid": "uid_seg_0",
                "tskit_pos": 25.0,
                "ref_chrom": "chr1",
                "ref_pos": 25,
                "ancestral_allele": "A",
                "ancestral_prob_json": "[0.95, 0.05]",
                "polarization_source": "outgroup_multi_ctmc_ebsfs",
                "damage_confounded": False,
                "is_structural_junction": False,
            }
        ],
        "alleles": [
            {
                "allele_id": "a0",
                "marker_id": "m1",
                "allele_idx": 0,
                "sequence": "A",
                "is_reference": True,
            }
        ],
        "signatures": [
            {
                "signature_id": "sig_1",
                "marker_id": "m1",
                "allele_idx": 0,
                "kmer_len": 31,
                "kmer_seq": "A" * 31,
                "block_index": 0,
                "info_score": 0.9,
                "is_core_anchor": True,
            }
        ],
        "marker_loci": [
            {
                "marker_id": "m1",
                "graph_version_id": "gv1",
                "stable_uid": "uid_seg_0",
                "local_offset_bp": 25,
                "num_alleles": 2,
            }
        ],
        "knots": [
            {
                "knot_id": "k1",
                "stable_uid": "uid_knot_1",
                "knot_class": "LTR_TE",
                "entry_unitig": "u1",
                "exit_unitig": "u2",
                "cyclomatic_density": 0.25,
                "max_self_multiplicity": 2,
                "normalized_depth": 1.8,
                "unitig_mass_bp": 1200,
            }
        ],
        "genotypes_gl": [
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "dosage": 0,
                "log_likelihood": -0.1,
            },
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "dosage": 1,
                "log_likelihood": -2.3,
            },
        ],
        "posteriors_flat": [
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "prior_family": "flat",
                "dosage": 0,
                "gp": 0.7,
                "excl_prior": 0.5,
                "dosage_ds": 0.3,
                "gq": 15.0,
                "hap1_allele": 0,
                "hap2_allele": 0,
                "phase_prob": 0.9,
                "phase_set_id": "ps1",
            },
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "prior_family": "flat",
                "dosage": 1,
                "gp": 0.3,
                "excl_prior": 0.5,
                "dosage_ds": 0.3,
                "gq": 15.0,
                "hap1_allele": 0,
                "hap2_allele": 1,
                "phase_prob": 0.9,
                "phase_set_id": "ps1",
            },
        ],
        "posteriors_pop": [
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "prior_family": "pop",
                "dosage": 0,
                "gp": 0.8,
                "excl_prior": 0.6,
                "dosage_ds": 0.2,
                "gq": 20.0,
                "hap1_allele": 0,
                "hap2_allele": 0,
                "phase_prob": 0.92,
                "phase_set_id": "ps1",
            },
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "prior_family": "pop",
                "dosage": 1,
                "gp": 0.2,
                "excl_prior": 0.4,
                "dosage_ds": 0.2,
                "gq": 20.0,
                "hap1_allele": 0,
                "hap2_allele": 1,
                "phase_prob": 0.92,
                "phase_set_id": "ps1",
            },
        ],
        "posteriors_arrg_ls": [
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "prior_family": "arrg_ls",
                "dosage": 0,
                "gp": 0.9,
                "excl_prior": 0.7,
                "dosage_ds": 0.1,
                "gq": 30.0,
                "hap1_allele": 0,
                "hap2_allele": 0,
                "phase_prob": 0.98,
                "phase_set_id": "ps1",
            },
            {
                "stable_uid": "uid_seg_0",
                "marker_id": "m1",
                "individual_id": "ind1",
                "prior_family": "arrg_ls",
                "dosage": 1,
                "gp": 0.1,
                "excl_prior": 0.3,
                "dosage_ds": 0.1,
                "gq": 30.0,
                "hap1_allele": 0,
                "hap2_allele": 1,
                "phase_prob": 0.98,
                "phase_set_id": "ps1",
            },
        ],
        "color_phase_overlay": [
            {
                "stable_uid": "uid_seg_0",
                "allele_id": "a0",
                "individual_id": "ind1",
                "hap_slot": 0,
                "posterior_prob": 0.99,
                "phase_block_id": "ps1",
                "source": "long_read",
            }
        ],
        "reliability_gates": [
            {
                "individual_id": "ind1",
                "stable_uid": None,
                "delta_gate": 2.4,
                "alpha_weight": 0.95,
                "loo_ll_arrg": -5.0,
                "loo_ll_null": -7.4,
                "flagged_anomaly": False,
            }
        ],
        "rate_map": [
            {
                "interval_id": "int_0",
                "left": 0.0,
                "right": 100.0,
                "interval_kind": "segment",
                "r0_cm_mb": 1.5,
                "r0_sd": 0.1,
                "delta_m0": 0.01,
                "kappa_het": 0.2,
                "eta_scale": 1.0,
                "identifiability_r0_scale": "ANCHORED",
                "identifiability_kappa": "ANCHORED",
            }
        ],
        "segment_lineage": [
            {
                "child_uid": "uid_seg_1",
                "parent_uid": "uid_seg_0",
                "epoch_from": "ep_0",
                "epoch_to": "ep_1",
                "operation": "append",
            }
        ],
        "marker_lineage": [],
    }
    for tbl_name, filename in PARQUET_TABLE_FILES.items():
        _write_zstd_table(data_dir / filename, tbl_name, rows_by_table[tbl_name])


def _make_executable(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


class TestArrgBundle(unittest.TestCase):
    def test_open_epoch_resolves_latest_committed_lazy_and_eager(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp) / "ws"
            _create_synthetic_workspace(ws, epoch_subdir=True)

            bundle = open_epoch(ws)
            self.assertIsInstance(bundle, ArrgBundle)
            # Should skip ep_2_wip (PENDING) and pick ep_1 (COMMITTED)
            self.assertEqual(bundle.epoch_id, "ep_1")
            self.assertEqual(bundle.trees.num_samples, 3)
            self.assertEqual(bundle.trees.sequence_length, 200.0)
            # Lazy: nothing cached yet
            self.assertEqual(len(bundle._tables), 0)

            for tbl_name in PARQUET_TABLE_FILES:
                self.assertTrue(bundle.has_table(tbl_name), f"missing {tbl_name}")
                tbl = getattr(bundle, tbl_name)
                self.assertIsInstance(tbl, pa.Table)
                self.assertEqual(tbl.schema.names, TABLE_SCHEMAS[tbl_name].names)
                df = bundle.to_pandas(tbl_name)
                self.assertEqual(len(df), tbl.num_rows)

            self.assertEqual(len(bundle.segments), 2)
            self.assertEqual(len(bundle.posteriors_arrg_ls), 2)
            self.assertEqual(len(bundle.marker_lineage), 0)

            summary = bundle.summary()
            self.assertEqual(summary["epoch_id"], "ep_1")
            self.assertEqual(summary["cohort"]["n_individuals"], 3)
            self.assertEqual(summary["cohort"]["n_outgroups"], 1)
            self.assertEqual(summary["epochs"]["n_epochs"], 3)
            self.assertEqual(summary["trees"]["num_samples"], 3)
            self.assertIn("ancestry.trees", summary["flat_files"]["trees"])
            self.assertIn("segments", summary["flat_files"])

            report = bundle.validate()
            self.assertTrue(report.is_valid, f"violations: {report.violations}")
            self.assertTrue(report.sqlite_checked)
            self.assertTrue(report.trees_checked)
            self.assertEqual(report.z0_checks_passed, 1)
            self.assertEqual(report.posterior_simplices_checked, 3)

            # Eager mode loads all tables immediately
            eager_bundle = open_epoch(ws, epoch_id="ep_1", eager=True)
            self.assertEqual(len(eager_bundle._tables), len(PARQUET_TABLE_FILES))

    def test_validate_catches_z0_and_herbarium_violations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp) / "ws"
            _create_synthetic_workspace(ws, epoch_subdir=False)

            # 1. Z=0 isolated-sample violation: mark h1 absent on uid_seg_1 where h1 has an edge
            _write_zstd_table(
                ws / "segment_states.parquet",
                "segment_states",
                [
                    {
                        "haplotype_id": "h1",
                        "individual_id": "ind1",
                        "stable_uid": "uid_seg_1",
                        "copy_number": 0,
                        "z_present": 0,
                        "orientation": 0,
                        "copy_index": 0,
                        "contig": "chr1",
                        "order_rank": 1,
                        "post_prob": 1.0,
                    }
                ],
            )
            bundle = open_epoch(ws)
            rep = bundle.validate()
            self.assertFalse(rep.is_valid)
            self.assertTrue(
                any("Z=0 isolated-sample violation" in v for v in rep.violations),
                rep.violations,
            )

            # 2. Herbarium tip bound violation
            _write_zstd_table(
                ws / "rearrangements.parquet",
                "rearrangements",
                [
                    {
                        "event_id": "ev_bad",
                        "event_type": "inversion",
                        "bp_cluster_id": "bp_1",
                        "tskit_left": 10.0,
                        "tskit_right": 90.0,
                        "branch_child_node": 3,
                        "branch_parent_node": 4,
                        "t_map_gen": 25.0,
                        "t_ci_low": 10.0,
                        "t_ci_high": 35.0,
                        "herbarium_min_age_bound": 40.0,
                        "post_support": 0.9,
                        "is_derived_polarized": None,
                        "notes": "",
                    }
                ],
            )
            bundle2 = open_epoch(ws)
            rep2 = bundle2.validate()
            self.assertFalse(rep2.is_valid)
            self.assertTrue(
                any("herbarium tip bound violation" in v for v in rep2.violations),
                rep2.violations,
            )


class TestAdapters(unittest.TestCase):
    @staticmethod
    def _sample_block_input() -> dict:
        # 6 active Z=1 carrier haplotypes (including one heterochronous herbarium tip at 50 gen)
        # spanning [1000.0, 2000.0) with 6 polarized biallelic markers.
        positions = [1100.0, 1250.0, 1400.0, 1550.0, 1700.0, 1850.0]
        # Haplotypes x sites (allele 0 or 1; ancestral allele = 0)
        genos = [
            [0, 0, 0, 0, 0, 0],
            [0, 0, 1, 0, 0, 0],
            [0, 1, 1, 0, 1, 0],
            [1, 1, 0, 1, 1, 0],
            [1, 1, 0, 1, 0, 1],
            [1, 0, 0, 1, 0, 1],
        ]
        # Provide mix of log-likelihoods and probabilities as accepted by BlockTreeInput
        hap_probs = []
        for h_idx, row in enumerate(genos):
            site_vecs = []
            for a in row:
                if h_idx % 2 == 0:
                    site_vecs.append([0.99, 0.01] if a == 0 else [0.01, 0.99])
                else:
                    site_vecs.append([-0.01, -4.6] if a == 0 else [-4.6, -0.01])
            hap_probs.append(site_vecs)

        return {
            "block_uid": "uid_seg_test",
            "interval": {"left": 1000.0, "right": 2000.0},
            "active_haplotypes": ["h0", "h1", "h2", "h3", "h_herb", "h5"],
            "sample_ages_gen": [0.0, 0.0, 0.0, 0.0, 50.0, 0.0],
            "karyotype_classes": [0, 0, 0, 1, 1, 1],
            "marker_positions": positions,
            "ancestral_probs": [[0.98, 0.02] for _ in positions],
            "haplotype_allele_probs": hap_probs,
            "recombination_increments": [1e-5] * (len(positions) - 1),
            "omega_class_rates": [],
            "mcmc_samples": 10,
            "seed": 42,
        }

    def test_tsinfer_tsdate_adapter_and_cli(self) -> None:
        block_in = self._sample_block_input()
        adapter = TsinferTsdateAdapter(
            BlockTreeAdapterConfig(mutation_rate=1e-4, recombination_rate=1e-6)
        )
        out = adapter.infer_block_tree(block_in)

        self.assertEqual(out["block_uid"], "uid_seg_test")
        n_haps = len(block_in["active_haplotypes"])
        self.assertEqual(out["node_is_sample"][:n_haps], [True] * n_haps)
        self.assertEqual(out["node_times"][:n_haps], block_in["sample_ages_gen"])
        self.assertGreater(len(out["node_times"]), n_haps)
        self.assertGreater(len(out["edges"]), 0)
        self.assertGreater(len(out["class_exposures"]), 0)

        for e in out["edges"]:
            self.assertGreaterEqual(e["left"], 1000.0)
            self.assertLessEqual(e["right"], 2000.0)
            self.assertLess(e["left"], e["right"])
            self.assertGreater(
                out["node_times"][e["parent_local"]],
                out["node_times"][e["child_local"]],
            )

        # Verify output edges & nodes assemble a valid tskit.TreeSequence
        tables = tskit.TableCollection(sequence_length=2000.0)
        for t, is_s in zip(out["node_times"], out["node_is_sample"]):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE if is_s else 0, time=t)
        for e in out["edges"]:
            tables.edges.add_row(e["left"], e["right"], e["parent_local"], e["child_local"])
        tables.sort()
        ts = tables.tree_sequence()
        self.assertEqual(ts.num_samples, n_haps)

        # Also test run_adapter_cli end-to-end JSON I/O
        with tempfile.TemporaryDirectory() as tmp:
            in_p = Path(tmp) / "block_in.json"
            out_p = Path(tmp) / "block_out.json"
            in_p.write_text(json.dumps(block_in), encoding="utf-8")
            rc = run_adapter_cli(
                ["--engine", "tsinfer", "--input", str(in_p), "--output", str(out_p)]
            )
            self.assertEqual(rc, 0)
            cli_out = json.loads(out_p.read_text(encoding="utf-8"))
            self.assertEqual(cli_out["block_uid"], "uid_seg_test")
            self.assertGreater(len(cli_out["edges"]), 0)

            # Verify `python -m arrg_py.adapters` module entrypoint
            sub_out_p = Path(tmp) / "block_sub_out.json"
            env = os.environ.copy()
            env["PYTHONPATH"] = str(PYTHON_DIR)
            proc = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "arrg_py.adapters",
                    "--engine",
                    "tsinfer",
                    "--input",
                    str(in_p),
                    "--output",
                    str(sub_out_p),
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            sub_out = json.loads(sub_out_p.read_text(encoding="utf-8"))
            self.assertEqual(sub_out["block_uid"], "uid_seg_test")
            self.assertEqual(sub_out["node_is_sample"][:n_haps], [True] * n_haps)

    def test_tsinfer_edge_cases_single_and_zero_haps(self) -> None:
        adapter = TsinferTsdateAdapter()
        base = self._sample_block_input()
        zero = dict(
            base,
            active_haplotypes=[],
            sample_ages_gen=[],
            karyotype_classes=[],
            haplotype_allele_probs=[],
        )
        out0 = adapter.infer_block_tree(zero)
        self.assertEqual(out0["node_times"], [])
        self.assertEqual(out0["edges"], [])

        one = dict(
            base,
            active_haplotypes=["h0"],
            sample_ages_gen=[12.5],
            karyotype_classes=[0],
            haplotype_allele_probs=[base["haplotype_allele_probs"][0]],
        )
        out1 = adapter.infer_block_tree(one)
        self.assertEqual(out1["node_times"], [12.5])
        self.assertEqual(out1["node_is_sample"], [True])
        self.assertEqual(out1["edges"], [])

    def test_singer_adapter_missing_binary_and_mock_execution(self) -> None:
        block_in = self._sample_block_input()
        with tempfile.TemporaryDirectory() as tmp:
            empty_dir = Path(tmp) / "empty_bin"
            empty_dir.mkdir()
            old_env = os.environ.pop("SINGER_BIN", None)
            try:
                adapter = SingerSubprocessAdapter(
                    search_dirs=[empty_dir], fallback_to_tsinfer=False
                )
                self.assertFalse(adapter.available())
                with self.assertRaises(SingerUnavailableError):
                    adapter.infer_block_tree(block_in)

                fallback_adapter = SingerSubprocessAdapter(
                    search_dirs=[empty_dir], fallback_to_tsinfer=True
                )
                fb_out = fallback_adapter.infer_block_tree(block_in)
                self.assertEqual(fb_out["block_uid"], "uid_seg_test")
                self.assertGreater(len(fb_out["edges"]), 0)
            finally:
                if old_env is not None:
                    os.environ["SINGER_BIN"] = old_env

            # Mock singer_master script emitting SINGER _nodes_0.txt / _branches_0.txt
            mock_bin = _make_executable(
                Path(tmp) / "bin" / "singer_master",
                f"""#!{sys.executable}
import sys
args = sys.argv[1:]
out_prefix = args[args.index("-output") + 1]
with open(f"{{out_prefix}}_nodes_0.txt", "w") as f:
    for t in [0.0, 0.0, 0.0, 0.0, 50.0, 0.0, 120.0, 240.0]:
        f.write(f"{{t}}\\n")
with open(f"{{out_prefix}}_branches_0.txt", "w") as f:
    for c in [0, 1, 2]:
        f.write(f"0.0 1000.0 6 {{c}}\\n")
    for c in [3, 4, 5, 6]:
        f.write(f"0.0 1000.0 7 {{c}}\\n")
""",
            )
            singer_adapter = SingerSubprocessAdapter(binary_path=mock_bin)
            self.assertTrue(singer_adapter.available())
            s_out = singer_adapter.infer_block_tree(block_in)
            self.assertEqual(s_out["node_is_sample"][:6], [True] * 6)
            self.assertEqual(s_out["node_times"][4], 50.0)
            self.assertEqual(len(s_out["edges"]), 7)
            for e in s_out["edges"]:
                self.assertGreaterEqual(e["left"], 1000.0)
                self.assertLessEqual(e["right"], 2000.0)


class TestArrgCli(unittest.TestCase):
    def test_binary_discovery_release_debug_env_and_methods(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "repo"
            debug_bin = _make_executable(
                root / "target" / "debug" / "arrg",
                f"#!{sys.executable}\nimport json, sys\nprint(json.dumps(sys.argv[1:]))\n",
            )
            old_env = os.environ.pop("ARRG_BIN", None)
            try:
                found_debug = ArrgCli.find_binary(search_root=root / "python" / "arrg_py")
                self.assertEqual(found_debug, debug_bin.resolve())

                release_bin = _make_executable(
                    root / "target" / "release" / "arrg",
                    f"#!{sys.executable}\nimport json, sys\nprint(json.dumps(sys.argv[1:]))\n",
                )
                found_release = ArrgCli.find_binary(search_root=root)
                self.assertEqual(found_release, release_bin.resolve())

                cli = ArrgCli(binary_path=release_bin)
                self.assertEqual(cli.init("/ws").json(), ["init", "--workspace", "/ws"])
                self.assertEqual(
                    cli.register("/ws", manifest="/m.tsv").json(),
                    ["register", "--workspace", "/ws", "--manifest", "/m.tsv"],
                )
                self.assertEqual(
                    cli.build_catalog("/ws", k=31, threads=4).json(),
                    ["build-catalog", "--workspace", "/ws", "--k", "31", "--threads", "4"],
                )
                self.assertEqual(
                    cli.ingest("/ws", library_id="lib1", reads=["/r1.fq"]).json(),
                    ["ingest", "--workspace", "/ws", "--library-id", "lib1", "--reads", "/r1.fq"],
                )
                self.assertEqual(
                    cli.polarize("/ws", outgroups=["/og.fa"]).json(),
                    ["polarize", "--workspace", "/ws", "--model", "hky85", "--outgroup", "/og.fa"],
                )
                self.assertEqual(
                    cli.epoch("/ws", engine="tsinfer", seed=7).json(),
                    ["epoch", "--workspace", "/ws", "--engine", "tsinfer", "--seed", "7"],
                )
                self.assertEqual(
                    cli.liftover("/ws", source_epoch="ep0", target_epoch="ep1").json(),
                    ["liftover", "--workspace", "/ws", "--from-epoch", "ep0", "--to-epoch", "ep1"],
                )
                self.assertEqual(
                    cli.design("/ws", budget=24).json(),
                    ["design", "--workspace", "/ws", "--budget", "24"],
                )
                self.assertEqual(
                    cli.export_vcf("/ws", "/out.vcf.gz").json(),
                    ["export", "vcf", "--workspace", "/ws", "--output", "/out.vcf.gz", "--prior-family", "arrg_ls"],
                )
                self.assertEqual(
                    cli.export_gfa("/ws", "/out.gfa", version=2).json(),
                    ["export", "gfa", "--workspace", "/ws", "--output", "/out.gfa", "--version", "2"],
                )
                self.assertEqual(
                    cli.export_gwas("/ws", "/gwas/pref").json(),
                    ["export", "gwas", "--workspace", "/ws", "--output-prefix", "/gwas/pref", "--prior-family", "arrg_ls"],
                )
                self.assertEqual(
                    cli.validate("/ws").json(),
                    ["validate", "--workspace", "/ws", "--strict"],
                )
                self.assertEqual(
                    cli.status("/ws", json_output=True).json(),
                    ["status", "--workspace", "/ws", "--json"],
                )
            finally:
                if old_env is not None:
                    os.environ["ARRG_BIN"] = old_env

            fail_bin = _make_executable(
                root / "fail_arrg",
                f"#!{sys.executable}\nimport sys\nsys.stderr.write('boom\\n')\nsys.exit(2)\n",
            )
            fail_cli = ArrgCli(binary_path=fail_bin)
            with self.assertRaises(ArrgCliError) as ctx:
                fail_cli.validate("/ws")
            self.assertEqual(ctx.exception.returncode, 2)
            self.assertIn("boom", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
