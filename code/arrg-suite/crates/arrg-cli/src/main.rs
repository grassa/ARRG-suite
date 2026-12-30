mod commands;
mod common;

use anyhow::Result;
use clap::{Parser, Subcommand};

#[derive(Debug, Parser)]
#[command(
    name = "arrg",
    version,
    about = "arrg-suite: Coupled inference of sequence ancestry and genome architecture"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Debug, Subcommand)]
enum Commands {
    /// Initialize an ARRG workspace directory and SQLite registry.
    Init(commands::init::InitArgs),
    /// Zero-temp-disk SRA/ENA streaming fetch, trimming, chimera split, and Kraken2 screening.
    Prep(commands::prep::PrepArgs),
    /// Register individuals, samples, libraries, and pedigree/relatedness records.
    Register(commands::register::RegisterArgs),
    /// Build cDBG, contract knots, segment colinear blocks, and compile MPHF catalog.
    BuildCatalog(commands::catalog::BuildCatalogArgs),
    /// Stream reads against frozen MPHF catalog or ingest Tier 5 VCF/gVCF+BED evidence.
    Ingest(commands::ingest::IngestArgs),
    /// Run 1..M multi-outgroup HKY85 + EM Empirical Bayes SFS & structural polarization.
    Polarize(commands::polarize::PolarizeArgs),
    /// Run structure-aware Li-Stephens copying, family-LOO gate, and dual-decomposition phasing.
    Ls(commands::ls::LsArgs),
    /// Infer local block genealogies and stitch sorted tskit .trees file.
    Tree(commands::tree::TreeArgs),
    /// Reconcile PAV/CNV states, extremity adjacencies, and branch-placed rearrangements.
    Reconcile(commands::reconcile::ReconcileArgs),
    /// Fit 5-source structure-conditioned recombination rate map and identifiability matrix.
    Rmap(commands::rmap::RmapArgs),
    /// Execute dependency-driven fast/slow-lane epoch update and cross-fitted coordinate ascent.
    Epoch(commands::epoch::EpochArgs),
    /// Project BED/GFF3/bedGraph intervals across assemblies or the homology axis via PAF crosswalk.
    Liftover(commands::liftover::LiftoverArgs),
    /// Rank sequencing actions, controlled crosses, herbarium vouchers, or CELF assay panels by EIG/USD.
    Design(commands::design::DesignArgs),
    /// Export cohort genotypes, macro-synteny GFA, or PLINK2/GWAS matrices.
    Export(commands::export::ExportArgs),
    /// Deterministically validate workspace schema, probabilities, data-only GLs, and tskit trees.
    Validate(commands::validate::ValidateArgs),
    /// Display cohort, epoch, and content-addressed artifact digest summary.
    Status(commands::status::StatusArgs),
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Init(args) => commands::init::run(args),
        Commands::Prep(args) => commands::prep::run(args),
        Commands::Register(args) => commands::register::run(args),
        Commands::BuildCatalog(args) => commands::catalog::run(args),
        Commands::Ingest(args) => commands::ingest::run(args),
        Commands::Polarize(args) => commands::polarize::run(args),
        Commands::Ls(args) => commands::ls::run(args),
        Commands::Tree(args) => commands::tree::run(args),
        Commands::Reconcile(args) => commands::reconcile::run(args),
        Commands::Rmap(args) => commands::rmap::run(args),
        Commands::Epoch(args) => commands::epoch::run(args),
        Commands::Liftover(args) => commands::liftover::run(args),
        Commands::Design(args) => commands::design::run(args),
        Commands::Export(args) => commands::export::run(args),
        Commands::Validate(args) => commands::validate::run(args),
        Commands::Status(args) => commands::status::run(args),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;
    use std::fs;
    use tempfile::tempdir;

    #[test]
    fn test_cli_parses_all_subcommands() {
        Cli::command().debug_assert();
        let cli = Cli::try_parse_from(["arrg", "init", "--workspace", "/tmp/ws", "--force"]).unwrap();
        assert!(matches!(cli.command, Commands::Init(_)));
    }

    #[test]
    fn test_cli_end_to_end_init_register_epoch_liftover_design_export_validate() {
        let dir = tempdir().unwrap();
        let ws = dir.path().join("ws");
        let data = dir.path().join("data");
        fs::create_dir_all(&data).unwrap();

        // 1. init
        commands::init::run(commands::init::InitArgs {
            workspace: Some(ws.clone()),
            positional_workspace: None,
            force: false,
        })
        .unwrap();

        // Write synthetic Tier 1 assembly & Tier 2 WGS FASTAs
        let ref_seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let mut alt_seq = ref_seq.as_bytes().to_vec();
        alt_seq[20] = b'T';
        alt_seq[45] = b'A';
        let alt_str = String::from_utf8(alt_seq).unwrap();

        let p_ind1 = data.join("ind1.fa");
        let p_ind2 = data.join("ind2.fa");
        let p_ind3 = data.join("ind3.fa");
        let p_og1 = data.join("og1.fa");
        fs::write(&p_ind1, format!(">ind1#H1#chr1\n{ref_seq}\n>ind1#H2#chr1\n{alt_str}\n")).unwrap();
        fs::write(&p_ind2, format!(">ind2#H1#chr1\n{ref_seq}\n>ind2#H2#chr1\n{ref_seq}\n")).unwrap();
        fs::write(&p_ind3, format!(">r1\n{alt_str}\n>r2\n{alt_str}\n")).unwrap();
        fs::write(&p_og1, format!(">og1\n{ref_seq}\n")).unwrap();

        let inds_tsv = data.join("individuals.tsv");
        fs::write(
            &inds_tsv,
            "individual_id\ttaxon\tpopulation\tploidy\tsex_or_mating_type\tis_outgroup\n\
             ind1\tPlant\tpopA\t2\t\tfalse\n\
             ind2\tPlant\tpopA\t2\t\tfalse\n\
             ind3\tPlant\tpopA\t2\t\tfalse\n\
             og1\tOut\tout\t1\t\ttrue\n",
        )
        .unwrap();

        let samples_tsv = data.join("samples.tsv");
        fs::write(
            &samples_tsv,
            "sample_id\tindividual_id\tcollection_age_gen\tage_sd_gen\ttissue\tvoucher_id\n\
             s1\tind1\t0.0\t0.0\tleaf\tv1\n\
             s2\tind2\t0.0\t0.0\tleaf\tv2\n\
             s3\tind3\t120.0\t5.0\therb\tv3\n\
             s_og1\tog1\t0.0\t0.0\tleaf\tv_og\n",
        )
        .unwrap();

        let libs_tsv = data.join("libraries.tsv");
        fs::write(
            &libs_tsv,
            format!(
                "library_id\tsample_id\tassay_tier\tdata_path\tprep_type\tmu_depth\terror_rate\toverdispersion_phi\tcontam_rate\tis_tier5_external\n\
                 lib1\ts1\thaplotype_assembly\t{}\thifi\t30.0\t0.001\t0.01\t0.0\tfalse\n\
                 lib2\ts2\thaplotype_assembly\t{}\thifi\t30.0\t0.001\t0.01\t0.0\tfalse\n\
                 lib3\ts3\thistoric_wgs\t{}\taDNA\t6.0\t0.01\t0.05\t0.01\tfalse\n\
                 lib_og1\ts_og1\thaplotype_assembly\t{}\tref\t30.0\t0.001\t0.01\t0.0\tfalse\n",
                p_ind1.display(),
                p_ind2.display(),
                p_ind3.display(),
                p_og1.display()
            ),
        )
        .unwrap();

        let ped_tsv = data.join("pedigree.tsv");
        fs::write(
            &ped_tsv,
            "offspring_id\tparent_id\trole\tselfing_generations\tprior_confidence\tsource\n\
             ind3\tind1\tmaternal\t0\t0.99\trecorded\n",
        )
        .unwrap();

        // 2. register
        commands::register::run(commands::register::RegisterArgs {
            workspace: ws.clone(),
            individuals: Some(inds_tsv),
            samples: Some(samples_tsv),
            libraries: Some(libs_tsv),
            pedigree: Some(ped_tsv),
            relatedness: None,
            manifest: None,
        })
        .unwrap();

        // 3. epoch (initial discovery + EM + flat-file export)
        commands::epoch::run(commands::epoch::EpochArgs {
            workspace: ws.clone(),
            epoch_id: None,
            engine: "native".into(),
            mcmc_samples: 4,
            seed: 42,
            clean_rebuild: false,
            k: 15,
            genetic_map: None,
            callable_bed: None,
            threads: Some(2),
            chrom: "chr1".into(),
        })
        .unwrap();

        // 4. validate & status
        commands::validate::run(commands::validate::ValidateArgs {
            workspace: ws.clone(),
            strict: true,
        })
        .unwrap();
        commands::status::run(commands::status::StatusArgs {
            workspace: ws.clone(),
            json: true,
        })
        .unwrap();

        // 5. liftover (BED)
        let in_bed = data.join("features.bed");
        fs::write(&in_bed, "chr1\t5\t25\tfeat1\t100\t+\n").unwrap();
        let out_bed = data.join("lifted.bed");
        commands::liftover::run(commands::liftover::LiftoverArgs {
            workspace: ws.clone(),
            from_epoch: None,
            to_epoch: None,
            from_asm: Some("axis".into()),
            to_asm: Some("chr1".into()),
            format: Some("bed".into()),
            input: Some(in_bed),
            output: Some(out_bed.clone()),
            min_mapq: 0,
            primary_only: false,
        })
        .unwrap();
        assert!(out_bed.exists());

        // 6. design
        let out_design = data.join("design.json");
        commands::design::run(commands::design::DesignArgs {
            command: None,
            workspace: Some(ws.clone()),
            mode: "sequencing".into(),
            budget: Some(200.0),
            output: Some(out_design.clone()),
            input: None,
            max_signatures: 4,
        })
        .unwrap();
        assert!(out_design.exists());

        // 7. exports (vcf, gfa, gwas)
        let out_vcf = data.join("cohort.vcf.gz");
        let out_gfa = data.join("synteny.gfa");
        let out_gwas = data.join("gwas_prefix");
        commands::export::run(commands::export::ExportArgs {
            command: commands::export::ExportSubcommand::Vcf(commands::export::ExportVcfArgs {
                workspace: ws.clone(),
                output: out_vcf.clone(),
                prior_family: "arrg_ls".into(),
            }),
        })
        .unwrap();
        commands::export::run(commands::export::ExportArgs {
            command: commands::export::ExportSubcommand::Gfa(commands::export::ExportGfaArgs {
                workspace: ws.clone(),
                output: out_gfa.clone(),
                version: 1,
            }),
        })
        .unwrap();
        commands::export::run(commands::export::ExportArgs {
            command: commands::export::ExportSubcommand::Gwas(commands::export::ExportGwasArgs {
                workspace: ws.clone(),
                output_prefix: out_gwas.clone(),
                prior_family: "arrg_ls".into(),
            }),
        })
        .unwrap();

        assert!(out_vcf.exists());
        assert!(out_gfa.exists());
        assert!(data.join("gwas_prefix.pvar").exists());
        assert!(data.join("gwas_prefix.psam").exists());
    }

    #[test]
    fn test_cli_prep_streaming_zstd_and_real_k2_viral_ingest() {
        use std::io::Cursor;
        let k2_dir = std::path::PathBuf::from("/Users/cg/cannabaceae/ARRG/code/arrg-suite/test_data/k2_viral");
        let phix_fa = std::path::PathBuf::from("/Users/cg/cannabaceae/ARRG/code/arrg-suite/test_data/phix174.fa");
        if !k2_dir.join("hash.k2d").exists() || !phix_fa.exists() {
            return;
        }

        let dir = tempdir().unwrap();
        let ws = dir.path().join("ws");
        let data = dir.path().join("data");
        fs::create_dir_all(&data).unwrap();

        commands::init::run(commands::init::InitArgs {
            workspace: Some(ws.clone()),
            positional_workspace: None,
            force: false,
        })
        .unwrap();

        // Synthetic 160-bp nuclear reference & alt + 120-bp plastid sidecar
        let ref_seq = "ACGTACGTCTAGCATCGATCGATCGATCGTACGATCGGACTACGATGCATGCTAGCTAGCTACGATCGATCGTAGCTAGCTAGCATGCATGCTACGATCGTAGCTACGTACGATCGATCGTAGCTAGCATCGATCGTAGCTAGCTAGCATGCATCG";
        let mut alt_bytes = ref_seq.as_bytes().to_vec();
        alt_bytes[40] = b'A';
        alt_bytes[95] = b'G';
        let alt_seq = String::from_utf8(alt_bytes).unwrap();
        let cp_seq = "TTGCAATTGCAATTGCCGGTTACCGGTTAGGCCTTAAGGCCTTATGCGCTATGCGCTACGTACGTACGTACGTACGTTTAGCTAGCTAGCTAGCATGCATGCATGCGATCGA";

        let p_ind1 = data.join("ind1.fa");
        let p_ind2 = data.join("ind2.fa");
        let p_cp = data.join("plastid.fa");
        fs::write(&p_ind1, format!(">ind1#H1\n{ref_seq}\n>ind1#H2\n{alt_seq}\n")).unwrap();
        fs::write(&p_ind2, format!(">ind2#H1\n{ref_seq}\n>ind2#H2\n{ref_seq}\n")).unwrap();
        fs::write(&p_cp, format!(">cp1\n{cp_seq}\n")).unwrap();

        let phix_seq: String = fs::read_to_string(&phix_fa)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('>'))
            .map(|l| l.trim())
            .collect();
        let phix_read = &phix_seq[100..250];

        // Mixed endogenous + PhiX174 FASTQ compressed with Zstd
        let mut fq_plain = String::new();
        for i in 0..8 {
            fq_plain.push_str(&format!("@nuc_{i}\n{alt_seq}\n+\n{}\n", "I".repeat(alt_seq.len())));
        }
        for i in 0..4 {
            fq_plain.push_str(&format!("@vir_{i}\n{phix_read}\n+\n{}\n", "I".repeat(phix_read.len())));
        }
        let fq_zst = data.join("mixed.fq.zst");
        let zst_bytes = zstd::stream::encode_all(Cursor::new(fq_plain.as_bytes()), 3).unwrap();
        fs::write(&fq_zst, zst_bytes).unwrap();

        let inds_tsv = data.join("inds.tsv");
        fs::write(
            &inds_tsv,
            "individual_id\ttaxon\tpopulation\tploidy\tis_outgroup\nind1\tCannabis\tpopA\t2\tfalse\nind2\tCannabis\tpopA\t2\tfalse\nind3\tCannabis\tpopA\t2\tfalse\n",
        ).unwrap();
        let samps_tsv = data.join("samps.tsv");
        fs::write(
            &samps_tsv,
            "sample_id\tindividual_id\tcollection_age_gen\tage_sd_gen\nS1\tind1\t0\t0\nS2\tind2\t0\t0\nS3\tind3\t0\t0\n",
        ).unwrap();
        let libs_tsv = data.join("libs.tsv");
        fs::write(
            &libs_tsv,
            format!(
                "library_id\tsample_id\tassay_tier\tdata_path\tprep_type\nL1\tS1\tT1_hap_asm\t{}\tasm\nL2\tS2\tT1_hap_asm\t{}\tasm\nL3\tS3\tT2_wgs\t{}\twgs\n",
                p_ind1.display(),
                p_ind2.display(),
                fq_zst.display()
            ),
        ).unwrap();

        commands::register::run(commands::register::RegisterArgs {
            workspace: ws.clone(),
            individuals: Some(inds_tsv),
            samples: Some(samps_tsv),
            libraries: Some(libs_tsv),
            pedigree: None,
            relatedness: None,
            manifest: None,
        })
        .unwrap();

        commands::catalog::run(commands::catalog::BuildCatalogArgs {
            workspace: ws.clone(),
            k: 21,
            repeat_fasta: None,
            gff3: None,
            organellar_fasta: vec![p_cp],
            contaminant_fasta: vec![],
            threads: Some(2),
            use_ggcat: false,
            chrom: "chr1".into(),
        })
        .unwrap();

        let vir_part = data.join("viruses.fq.zst");
        let kreport = data.join("L3.kreport.tsv");
        let qc_json = data.join("L3.qc.json");
        commands::ingest::run(commands::ingest::IngestArgs {
            workspace: ws.clone(),
            library_id: Some("L3".into()),
            reads: vec![],
            vcf: None,
            bed: None,
            callable_bed: None,
            threads: Some(2),
            sra: None,
            trim: true,
            preset: arrg_prep::PresetKind::WgsModern,
            adapters: None,
            screen_fasta: None,
            kraken_db: Some(k2_dir),
            mode: arrg_prep::FilterMode::Decontaminate,
            target_taxid: Some(33090),
            exclude_taxids: None,
            confidence: 0.05,
            min_hit_groups: 2,
            out_endogenous: None,
            partition: vec![format!("viruses=10239={}", vir_part.display())],
            kreport: Some(kreport.clone()),
            qc_json: Some(qc_json.clone()),
            http_workers: 2,
        })
        .unwrap();

        assert!(vir_part.exists() && vir_part.metadata().unwrap().len() > 0);
        assert!(kreport.exists());
        assert!(qc_json.exists());
        let rep = fs::read_to_string(&kreport).unwrap();
        assert!(rep.contains("Viruses") && rep.contains("phiX174"), "unexpected kreport:\n{rep}");
        let qc: serde_json::Value = serde_json::from_str(&fs::read_to_string(&qc_json).unwrap()).unwrap();
        let contam = qc["contam_rate"].as_f64().unwrap();
        assert!((contam - 4.0 / 12.0).abs() < 1e-4, "expected contam_rate ~0.333, got {contam}");
        let db = common::open_registry(&ws).unwrap();
        let l3 = db.list_libraries().unwrap().into_iter().find(|l| l.library_id.as_str() == "L3").unwrap();
        assert!(l3.contam_rate > 0.30, "expected propagated contam_rate > 0.30, got {}", l3.contam_rate);
    }
}
