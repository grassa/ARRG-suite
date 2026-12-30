"""Comprehensive tests for sim_bench simulator, assays, metrics, and protocol."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
import tskit

# Ensure `python/` is importable when running unittest discover directly
_PYTHON_ROOT = Path(__file__).resolve().parents[2]
if str(_PYTHON_ROOT) not in sys.path:
    sys.path.insert(0, str(_PYTHON_ROOT))

from sim_bench import (  # noqa: E402
    AssayConfig,
    CI_LENGTH_BP,
    FLAGSHIP_LENGTH_BP,
    ProtocolConfig,
    SimulationConfig,
    adjacency_f1_score,
    bootstrap_ci,
    brier_score,
    evaluate_r5_panel_mismatch,
    evaluate_r6_r7_map_identifiability,
    evaluate_r8_herbarium_age_bounds,
    generate_assays,
    kappa_at_position,
    nll_calibration,
    paired_delta_ci,
    phase_switch_error_rate,
    run_protocol,
    segment_order_orientation_accuracy,
    simulate_cohort,
    tree_interval_distance,
    z_f1_score,
)


class TestSimulator(unittest.TestCase):
    def test_ci_simulation_and_ground_truth_outputs(self) -> None:
        cfg = SimulationConfig.ci(seed=42, n_outgroups=3)
        truth = simulate_cohort(cfg)

        self.assertEqual(truth.tree_sequence.sequence_length, CI_LENGTH_BP)
        self.assertEqual(len(truth.segments), 8)
        self.assertEqual(
            [s.segment_label for s in truth.segments],
            ["SEG_1", "SEG_2", "SEG_3", "SEG_4", "SEG_5", "SEG_6", "SEG_7", "SEG_ins"],
        )

        # Verify Z=0 isolated vs Z=1 connected in ground_truth.trees on SEG_ins
        ins_mid = 0.5 * (truth.segments[7].tskit_left + truth.segments[7].tskit_right)
        ins_tree = truth.tree_sequence.at(ins_mid)
        z1_nodes = [
            truth.haplotype_node_map[hid]
            for hid, km in truth.karyotype_map.items()
            if not km["is_outgroup"] and km["ins"] == 1
        ]
        z0_nodes = [
            truth.haplotype_node_map[hid]
            for hid, km in truth.karyotype_map.items()
            if km["ins"] == 0
        ]
        self.assertGreater(len(z1_nodes), 0)
        self.assertGreater(len(z0_nodes), 0)
        for u in z1_nodes:
            self.assertNotEqual(ins_tree.parent(u), tskit.NULL)
        for u in z0_nodes:
            self.assertEqual(ins_tree.parent(u), tskit.NULL)

        # Verify dated herbarium specimen H7* at a_u = 180 gen
        herb_row = truth.samples_df[truth.samples_df["sample_id"] == "H7*"]
        self.assertEqual(len(herb_row), 1)
        self.assertAlmostEqual(float(herb_row["collection_age_gen"].iloc[0]), 180.0)
        h7_ind = str(herb_row["individual_id"].iloc[0])
        h7_node = truth.haplotype_node_map[f"{h7_ind}#H1"]
        self.assertAlmostEqual(truth.tree_sequence.node(h7_node).time, 180.0)

        # Verify DARK_SPAN repeat knots in adjacencies and rate_map
        dark_adjs = truth.adjacencies_df[truth.adjacencies_df["adjacency_class"] == "DARK_SPAN"]
        self.assertGreaterEqual(len(dark_adjs), 3)
        self.assertTrue((dark_adjs["dark_span_len_bp"] > 0).all())
        self.assertTrue(set(dark_adjs["dominant_knot_class"].dropna()) >= {"LTR_TE", "centromere_sat"})

        # Verify kappa suppression profile
        inv_left = float(truth.segments[1].tskit_left)
        inv_right = float(truth.segments[2].tskit_right)
        trx_bp = float(truth.segments[5].tskit_left)
        ins_left = float(truth.segments[7].tskit_left)
        k_bp = kappa_at_position(inv_left, inv_left, inv_right, trx_bp, ins_left, cfg)
        k_mid = kappa_at_position(0.5 * (inv_left + inv_right), inv_left, inv_right, trx_bp, ins_left, cfg)
        k_ins = kappa_at_position(ins_left + 10.0, inv_left, inv_right, trx_bp, ins_left, cfg)
        self.assertAlmostEqual(k_bp, cfg.kappa_min, places=4)
        self.assertGreater(k_mid, k_bp)
        self.assertEqual(k_ins, 0.0)

        # Verify pedigree trio + F2 cross + outgroup missing tracts and het sites
        self.assertIn("IND_TRIO_C", set(truth.pedigree_df["offspring_id"]))
        self.assertGreater(len(truth.f2_crossovers), 0)
        self.assertEqual(len(truth.outgroup_sequences), 3)
        for oname, oseq in truth.outgroup_sequences.items():
            self.assertIn("N", oseq, f"Missing tracts expected in {oname}")
            self.assertTrue(any(c in "RYSWKM" for c in oseq), f"Het IUPAC codes expected in {oname}")

        # Verify HKY85 GC-biased base composition (pi_AT=0.32, pi_GC=0.18 -> GC ~ 36%)
        gc_frac = sum(1 for c in truth.ancestral_sequence if c in ("G", "C")) / len(truth.ancestral_sequence)
        self.assertGreater(gc_frac, 0.33)
        self.assertLess(gc_frac, 0.39)

        # Verify all 7 ground-truth files write and reload cleanly
        with tempfile.TemporaryDirectory() as tmp:
            paths = truth.write(tmp)
            expected_files = {
                "ground_truth.trees",
                "segments.parquet",
                "segment_states.parquet",
                "adjacencies.parquet",
                "rearrangements.parquet",
                "rate_map.parquet",
                "true_ancestral.tsv",
            }
            self.assertEqual(set(paths.keys()), expected_files)
            for fname, fpath in paths.items():
                self.assertTrue(fpath.exists(), f"Missing {fname}")
            ts_loaded = tskit.load(paths["ground_truth.trees"])
            self.assertEqual(ts_loaded.sequence_length, CI_LENGTH_BP)
            anc_df = pd.read_csv(paths["true_ancestral.tsv"], sep="\t")
            self.assertIn("ancestral_allele", anc_df.columns)
            self.assertGreater(len(anc_df), 0)

    def test_flagship_scale_and_outgroup_count(self) -> None:
        cfg = SimulationConfig.flagship(seed=7, n_outgroups=1, n_modern=6, n_f2_offspring=4)
        truth = simulate_cohort(cfg)
        self.assertEqual(truth.tree_sequence.sequence_length, FLAGSHIP_LENGTH_BP)
        self.assertEqual(len(truth.outgroup_sequences), 1)
        self.assertEqual(truth.segments[1].tskit_left, 150_000)
        self.assertEqual(truth.segments[2].tskit_right, 480_000)
        self.assertEqual(truth.segments[5].tskit_left, 760_000)
        self.assertEqual(truth.segments[7].tskit_left, 1_000_000)

    def test_stress_regimes_recurrent_ins_and_ils(self) -> None:
        cfg = SimulationConfig.ci(seed=21, recurrent_ins=True, ils_ancestral_poly=True, n_outgroups=2)
        truth = simulate_cohort(cfg)
        self.assertEqual(truth.tree_sequence.sequence_length, CI_LENGTH_BP)
        self.assertEqual(len(truth.outgroup_sequences), 2)


class TestAssays(unittest.TestCase):
    def test_generate_all_tiers_and_metadata(self) -> None:
        truth = simulate_cohort(SimulationConfig.ci(seed=11, n_outgroups=2))
        with tempfile.TemporaryDirectory() as tmp:
            bundle = generate_assays(truth, Path(tmp), AssayConfig(seed=12, tier2_depth=4.0, tier3_depth=4.0))

            # Metadata TSVs
            for tsv in (bundle.individuals_tsv, bundle.samples_tsv, bundle.libraries_tsv, bundle.pedigree_tsv):
                self.assertTrue(tsv.exists())
                df = pd.read_csv(tsv, sep="\t")
                self.assertGreater(len(df), 0)

            # Tier 1 PanSN FASTA + repeats.fasta
            t1_text = bundle.tier1_fasta.read_text(encoding="utf-8")
            self.assertIn("#H1#chr1", t1_text)
            self.assertIn("#H2#chr1", t1_text)
            rep_text = bundle.repeats_fasta.read_text(encoding="utf-8")
            self.assertIn("LTR_TE", rep_text)
            self.assertIn("centromere_sat", rep_text)

            # Tier 2 WGS FASTQs + HAIRS TSV
            self.assertGreater(len(bundle.tier2_fastqs), 0)
            r1_path, r2_path = next(iter(bundle.tier2_fastqs.values()))
            r1_lines = r1_path.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(r1_lines) % 4, 0)
            self.assertTrue(r1_lines[0].startswith("@"))
            self.assertTrue(r2_path.exists())
            hairs_df = pd.read_csv(bundle.tier2_hairs_tsv, sep="\t")
            self.assertIn("long_read", set(hairs_df["assay_type"]))
            self.assertIn("hic", set(hairs_df["assay_type"]))

            # Tier 3 herbarium FASTQs with 5' C->T, 3' G->A & plastid bycatch
            self.assertIn("IND_HERB_00", bundle.tier3_fastqs)
            h_r1, _ = bundle.tier3_fastqs["IND_HERB_00"]
            h_text = h_r1.read_text(encoding="utf-8")
            self.assertIn("cpDNA_bycatch", h_text)
            dmg = bundle.tier3_damage_stats["IND_HERB_00"]
            self.assertGreater(dmg["n_5p_c_to_t"], 0)
            self.assertGreater(dmg["n_3p_g_to_a"], 0)
            self.assertGreater(dmg["n_plastid_bycatch_pairs"], 0)

            # Tier 4 targeted capture
            self.assertGreater(len(bundle.tier4_fastqs), 0)

            # Tier 5 single-ref VCF + callable BED omits SEG_ins & masks breakpoints
            bed_intervals = [
                tuple(map(int, line.split("\t")[1:3]))
                for line in bundle.tier5_callable_bed.read_text(encoding="utf-8").splitlines()
            ]
            ins_left = truth.segments[7].tskit_left
            inv_left = truth.segments[1].tskit_left
            self.assertTrue(all(b <= ins_left for _, b in bed_intervals))
            self.assertFalse(any(a <= inv_left < b for a, b in bed_intervals))

            vcf_lines = [
                l for l in bundle.tier5_vcf.read_text(encoding="utf-8").splitlines() if not l.startswith("#")
            ]
            for line in vcf_lines:
                pos1 = int(line.split("\t")[1]) - 1
                self.assertLess(pos1, ins_left)
                self.assertNotIn("SEG=SEG_ins", line)

            # Outgroups & F2 genetic map
            self.assertEqual(len(bundle.outgroup_fastas), 2)
            for fa in bundle.outgroup_fastas.values():
                self.assertTrue(fa.exists())
            f2_df = pd.read_csv(bundle.f2_genetic_map_tsv, sep="\t")
            self.assertIn("r_cm_mb_est", f2_df.columns)
            self.assertGreater(len(f2_df), 0)


class TestMetricsAndProtocol(unittest.TestCase):
    def test_metrics_correctness(self) -> None:
        truth = simulate_cohort(SimulationConfig.ci(seed=19))
        # Tree interval distance = 0 for identical tree sequence (even with multi-root SEG_ins!)
        d_same = tree_interval_distance(truth.tree_sequence, truth.tree_sequence, lam=0.5)
        self.assertAlmostEqual(d_same["kc_distance"], 0.0, places=8)
        self.assertAlmostEqual(d_same["active_leaf_mismatch"], 0.0, places=8)

        # Adjacency F1 invariant to reversed endpoints
        adj_a = truth.adjacencies_df.copy()
        adj_b = truth.adjacencies_df.copy()
        adj_b[["seg_a", "ext_a", "seg_b", "ext_b"]] = adj_b[["seg_b", "ext_b", "seg_a", "ext_a"]]
        self.assertAlmostEqual(adjacency_f1_score(adj_a, adj_b)["f1"], 1.0)
        self.assertAlmostEqual(z_f1_score(truth.segment_states_df, truth.segment_states_df)["f1"], 1.0)
        self.assertAlmostEqual(
            segment_order_orientation_accuracy(truth.segment_states_df, truth.segment_states_df)["joint_acc"], 1.0
        )

        # Proper scoring rules
        y = np.array([0, 1, 2, 1])
        p_good = np.array([[0.9, 0.08, 0.02], [0.05, 0.9, 0.05], [0.02, 0.08, 0.9], [0.1, 0.8, 0.1]])
        p_bad = np.array([[0.33, 0.33, 0.34]] * 4)
        self.assertLess(brier_score(y, p_good), brier_score(y, p_bad))
        self.assertLess(nll_calibration(y, p_good), nll_calibration(y, p_bad))

        # Switch error rate: global flip has 0 switch errors, single internal flip has 1 switch
        h1_t = np.array([0, 1, 0, 1, 0])
        h2_t = np.array([1, 0, 1, 0, 1])
        self.assertAlmostEqual(phase_switch_error_rate(h1_t, h2_t, h2_t, h1_t)["switch_error_rate"], 0.0)
        h1_sw = np.array([0, 1, 1, 0, 1])
        h2_sw = np.array([1, 0, 0, 1, 0])
        res_sw = phase_switch_error_rate(h1_t, h2_t, h1_sw, h2_sw)
        self.assertAlmostEqual(res_sw["n_switches"], 1.0)
        self.assertAlmostEqual(res_sw["switch_error_rate"], 0.25)

        # Bootstrap & paired delta CIs
        b = bootstrap_ci([1.0, 1.1, 0.9, 1.05], n_boot=200, seed=1)
        self.assertLessEqual(b.ci_low, b.mean)
        self.assertGreaterEqual(b.ci_high, b.mean)
        pd_est = paired_delta_ci([1.01, 0.99, 1.00], [1.00, 1.00, 1.00], tolerance=0.05, n_boot=200, seed=1)
        self.assertTrue(pd_est.equivalent)

    def test_full_protocol_run_ci(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p_cfg = ProtocolConfig(
                seeds=(42, 43),
                scale="ci",
                n_batches_stage_d=2,
                stage_e_depths=(0.5, 1.5),
                n_boot=200,
                write_assays=True,
                work_dir=Path(tmp),
            )
            res = run_protocol(p_cfg)
            report_path = res.write_report(Path(tmp) / "protocol_report.json")
            self.assertTrue(report_path.exists())

            data = json.loads(report_path.read_text(encoding="utf-8"))
            summary = data["summary"]

            # Stages A-C
            self.assertGreater(
                summary["stages_a_c"]["stage_c_adj_f1"]["mean"],
                summary["stages_a_c"]["stage_b_adj_f1"]["mean"],
            )
            # Stage D equivalence
            self.assertTrue(summary["stage_d"]["delta_z_f1"]["equivalent"])
            self.assertLess(summary["stage_d"]["runtime_ratio_ci"]["mean"], 1.0)
            # Stage E calibration & phasing
            self.assertLess(
                summary["stage_e"]["by_depth"]["0.5x"]["arrg_loo_nll"]["mean"],
                summary["stage_e"]["by_depth"]["0.5x"]["flat_nll"]["mean"],
            )
            self.assertLess(
                summary["stage_e"]["phasing_with_hairs_het_ser"]["mean"],
                summary["stage_e"]["phasing_no_linkage_het_ser"]["mean"],
            )
            # R5 gate fallback protects calibration
            self.assertGreater(summary["r5"]["mismatched_fallback_rate"]["mean"], 0.7)
            self.assertLess(
                summary["r5"]["mismatched_nll_gated"]["mean"],
                summary["r5"]["mismatched_nll_ungated"]["mean"],
            )
            # R6 vs R7 identifiability
            self.assertGreater(
                summary["r7_joint_r0_pearson"]["mean"] if "r7_joint_r0_pearson" in summary else summary["r6_r7"]["r7_joint_r0_pearson"]["mean"],
                0.7,
            )
            self.assertGreater(summary["r6_r7"]["r7_joint_kappa_pearson"]["mean"], 0.85)
            # R8 herbarium bounds narrow CI & satisfy minimum age
            self.assertLess(
                summary["r8"]["herbarium_anchored_ci_width"]["mean"],
                summary["r8"]["unanchored_ci_width"]["mean"],
            )
            self.assertAlmostEqual(summary["r8"]["herbarium_min_age_bound_satisfied"]["mean"], 1.0)


if __name__ == "__main__":
    unittest.main()
