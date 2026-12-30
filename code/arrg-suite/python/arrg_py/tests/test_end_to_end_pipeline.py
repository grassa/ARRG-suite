"""End-to-end integration test driving compiled `target/release/arrg` on `sim_bench`."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
import tempfile
import unittest

import pandas as pd

from arrg_py import ArrgCli, open_epoch
from sim_bench import AssayConfig, SimulationConfig, generate_assays, simulate_cohort


class EndToEndPipelineTest(unittest.TestCase):
    def test_release_cli_multi_tier_batch_epoch_polarize_and_exports(self) -> None:
        suite_root = Path(__file__).resolve().parents[3]
        release_bin = suite_root / "target" / "release" / "arrg"
        if not release_bin.exists():
            self.skipTest(f"release binary not found at {release_bin}")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            sim_dir = tmp_path / "sim_data"
            ws = tmp_path / "cohort.arrg"

            # 1. Synthesize multi-tier cohort + 3 GC-biased HKY85 outgroups via sim_bench
            sim_cfg = SimulationConfig(
                scale_name="ci_e2e",
                total_length_bp=21_000,
                seed=42,
                n_modern=4,
                herbarium_ages=(180.0,),
                n_outgroups=3,
                n_f2_offspring=2,
            )
            truth = simulate_cohort(sim_cfg)
            assay_cfg = AssayConfig(
                seed=101,
                tier2_depth=4.0,
                tier3_depth=4.0,
                tier4_depth=6.0,
                n_tier1_modern=2,
                hairs_long_reads_per_ind=10,
                hairs_hic_pairs_per_ind=8,
            )
            bundle = generate_assays(truth, sim_dir, assay_cfg)

            # Split libraries.tsv into Batch 1 (T1 + T2 + T3 herbarium) & Batch 2 (T4 + T5 VCF)
            libs_df = pd.read_csv(bundle.libraries_tsv, sep="\t")
            batch1_mask = libs_df["assay_tier"].isin(
                ["haplotype_assembly", "modern_wgs", "historic_wgs"]
            )
            batch1_libs = sim_dir / "libraries_batch1.tsv"
            batch2_libs = sim_dir / "libraries_batch2.tsv"
            libs_df[batch1_mask].to_csv(batch1_libs, sep="\t", index=False)
            libs_df[~batch1_mask].to_csv(batch2_libs, sep="\t", index=False)
            self.assertGreater(len(libs_df[batch1_mask]), 0)
            self.assertGreater(len(libs_df[~batch1_mask]), 0)

            cli = ArrgCli(binary_path=release_bin, timeout=180.0)

            # 2. init + register Batch 1
            cli.init(ws)
            cli.register(
                ws,
                extra_args=[
                    "--individuals",
                    str(bundle.individuals_tsv),
                    "--samples",
                    str(bundle.samples_tsv),
                    "--libraries",
                    str(batch1_libs),
                    "--pedigree",
                    str(bundle.pedigree_tsv),
                ],
            )

            # 3. Initial epoch (E1): discovery + cross-fitted coordinate-ascent EM
            ep1_res = cli.epoch(
                ws,
                extra_args=[
                    "--k",
                    "19",
                    "--mcmc-samples",
                    "4",
                    "--genetic-map",
                    str(bundle.f2_genetic_map_tsv),
                    "--threads",
                    "2",
                ],
            )
            ep1_json = ep1_res.json()
            self.assertTrue(ep1_json["validation_passed"], ep1_json)
            self.assertGreaterEqual(len(ep1_json["fast_lane_libraries"]), 1)

            # 4. Multi-outgroup (3 outgroups) HKY85 + EM Empirical Bayes SFS polarization
            pol_res = cli.polarize(
                ws,
                outgroups=list(bundle.outgroup_fastas.values()),
                model="hky85",
                extra_args=["--threads", "2"],
            )
            pol_json = pol_res.json()
            self.assertEqual(pol_json["outgroups"], 3)
            self.assertGreater(pol_json["sites_polarized"], 0)
            self.assertEqual(len(pol_json["branch_lengths"]), 5)

            # 5. Incremental Batch 2 (Tier 4 + Tier 5 external VCF + callable BED)
            cli.register(ws, extra_args=["--libraries", str(batch2_libs)])
            ep2_res = cli.epoch(
                ws,
                extra_args=[
                    "--k",
                    "19",
                    "--mcmc-samples",
                    "4",
                    "--callable-bed",
                    str(bundle.tier5_callable_bed),
                    "--threads",
                    "2",
                ],
            )
            ep2_json = ep2_res.json()
            self.assertTrue(ep2_json["validation_passed"], ep2_json)
            self.assertIn("LIB_T5_EXTERNAL", ep2_json["fast_lane_libraries"])
            self.assertNotIn("LIB_T5_EXTERNAL", ep2_json["slow_lane_libraries"])

            # 6. Liftover, EIG Design, Exports (VCF, GFA, GWAS), Validate, Status
            in_bed = sim_dir / "query.bed"
            in_bed.write_text("chr1\t100\t1200\tfeat_a\t500\t+\n", encoding="utf-8")
            lifted_bed = sim_dir / "lifted.bed"
            cli.liftover(
                ws,
                input_path=in_bed,
                output_path=lifted_bed,
                extra_args=["--from-asm", "axis", "--to-asm", "chr1", "--format", "bed"],
            )
            self.assertTrue(lifted_bed.exists())

            design_json = sim_dir / "design.json"
            cli.design(ws, budget=250, output_path=design_json)
            self.assertTrue(design_json.exists())
            self.assertIn("recommendations", json.loads(design_json.read_text()))

            vcf_out = sim_dir / "cohort.vcf.gz"
            gfa_out = sim_dir / "synteny.gfa"
            gwas_prefix = sim_dir / "gwas_out"
            cli.export_vcf(ws, vcf_out)
            cli.export_gfa(ws, gfa_out)
            cli.export_gwas(ws, gwas_prefix)

            val_json = cli.validate(ws, strict=True).json()
            self.assertTrue(val_json["valid"], val_json)

            status_json = cli.status(ws, json_output=True).json()
            self.assertIsNotNone(status_json["latest_epoch"])

            # 7. Inspect workspace via Python SDK `arrg_py.open_epoch`
            opened = open_epoch(ws)
            ts = opened.trees
            self.assertGreaterEqual(ts.num_trees, 1)
            self.assertTrue(
                any(abs(float(t) - 180.0) < 1e-6 for t in ts.tables.nodes.time),
                "Dated herbarium sample age (180.0 gen) missing from tskit nodes",
            )

            markers_df = opened.markers.to_pandas()
            self.assertGreater(len(markers_df), 0)
            self.assertTrue(markers_df["ancestral_allele"].notna().any())
            self.assertTrue(markers_df["ancestral_prob_json"].notna().any())

            self.assertGreater(len(opened.segments), 0)
            self.assertGreater(len(opened.genotypes_gl), 0)
            self.assertGreater(len(opened.posteriors_arrg_ls), 0)
            self.assertGreater(len(opened.reliability_gates), 0)
            self.assertGreater(len(opened.rate_map), 0)

            # Verify automatic flat files & bulk exports
            expected_files = [
                ws / "crosswalk.paf.gz",
                ws / "consensus.fa.gz",
                ws / "consensus.agp",
                ws / "consensus_segments.bed",
                ws / "rate_map.hapmap.tsv",
                ws / "rate_map.bedgraph",
                ws / "rearrangements.bedpe",
                ws / "summary" / "karyotypes.tsv",
                ws / "summary" / "qc_gates.tsv",
                ws / "epoch_manifest.json",
                vcf_out,
                gfa_out,
                Path(f"{gwas_prefix}.pvar"),
                Path(f"{gwas_prefix}.psam"),
            ]
            for fpath in expected_files:
                self.assertTrue(fpath.exists(), f"Missing output file: {fpath}")
                self.assertGreater(fpath.stat().st_size, 0, f"Empty output file: {fpath}")

            with gzip.open(vcf_out, "rt", encoding="utf-8") as vfh:
                vcf_text = vfh.read()
                self.assertIn("##fileformat=VCF", vcf_text)


if __name__ == "__main__":
    unittest.main()
