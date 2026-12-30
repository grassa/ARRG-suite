//! `arrg-cbc`: Core-Backbone & Colinear Block Segmentation for ARRG.
//!
//! - [`knots`]: Snarl/ultrabubble boundary finder, 3-parameter repeat-singularity detector,
//!   tangled subgraph contraction with k-mer soft-tagging, and 2-stage `--repeat-fasta`
//!   classifier (`knots.parquet`).
//! - [`qc`]: SFS-preserving graph QC (tip clipping, chaotic braid pruning, within-library
//!   Poisson/Beta-Binomial bubble LRT, upper-tail collapsed-paralog quarantine, and
//!   `discovery_cohort_mask`).
//! - [`segmenter`]: Partitioning into invariant runs, typed bubbles, and knots with optional
//!   GFF3 gene-body + flank boundaries, 6-term $Q(\beta)$ scoring, exact 1D DP, deterministic
//!   `StableUid`s, and half-open `[tskit_left, tskit_right)` coordinates (`segments.parquet`).
//! - [`paf`]: Many-to-many 12-column + SAM-tag (`id:f`, `tp:A:P/S`, `SA:Z`, `su:Z`)
//!   crosswalk PAF generator across Tier 1 assemblies.
//! - [`macro_synteny`]: Projection of Tier 1 walks into `TIGHT`/`DARK_SPAN` adjacencies
//!   (`adjacencies.parquet`) and Linear Consensus Path (LCP) solver with inline `SEG_ins`
//!   and `consensus.fa.gz` / `consensus.agp` / `consensus_segments.bed` export.

pub mod knots;
pub mod macro_synteny;
pub mod paf;
pub mod qc;
pub mod segmenter;

pub use knots::{
    banded_local_align, classify_knot_sequences, compute_singularity_metrics,
    detect_and_contract_knots, find_snarls, infer_knot_class_from_header, parse_repeat_fasta,
    parse_repeat_fasta_reader, trace_sequence_on_cdbg, ContractedGraphResult, ContractedKnot,
    HaploidUnitigWalk, KnotDetectorConfig, KnotPortal, RepeatAlignmentHit, RepeatLibraryEntry,
    SnarlBoundary, UnitigSingularityMetrics,
};
pub use macro_synteny::{
    export_consensus_outputs, project_tier1_walks_to_adjacencies, solve_linear_consensus_path,
    ConsensusContigInfo, MacroSyntenyConfig, MacroSyntenyResult, Tier1BlockStep, Tier1BlockWalk,
};
pub use paf::{
    build_crosswalk_paf, format_crosswalk_paf_line, write_crosswalk_paf_tagged_gz,
    CrosswalkPafConfig, Tier1AssemblyContig,
};
pub use qc::{
    build_discovery_cohort_mask, run_graph_qc, within_library_bubble_lrt, BubbleBranchLrtResult,
    BubbleReadBackedHapObs, DiscoveryCohortMask, GraphQcConfig, GraphQcResult, ParalogFlagReason,
    QuarantinedParalog, UnitigLibraryObservation,
};
pub use segmenter::{
    build_graph_atoms, classify_snarl_bubble, parse_gff3_genes, parse_gff3_genes_reader,
    score_candidate_block, segment_atoms, segment_cdbg, solve_1d_dp_partition, BlockQualityTerms,
    BubbleKind, BubbleSummary, Gff3GeneWindow, GraphAtom, GraphAtomKind, SegmentationResult,
    SegmentedBlock, SegmenterConfig,
};

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::{AssayTier, IndividualId, IndividualRecord, LibraryId, LibraryRecord, SampleId, SampleRecord};
    use arrg_kmer::build_cdbg_in_memory;
    use arrg_store::parquet_io::{knots_path, read_knots, read_segments, segments_path, write_knots, write_segments};
    use tempfile::tempdir;

    #[test]
    fn test_end_to_end_cbc_pipeline_with_parquet_and_exports() {
        let anchor_a = b"GCTAGCTAGCATCGATCGATCGATAGCATCG";
        let snp_1 = b"AAAATTTTCCCCGGGG";
        let snp_2 = b"AAAATTTTGCCCGGGG";
        let anchor_b = b"ACGTACGTACGTACGTACGTACGTACGTACGT";
        let tel_knot = b"TTTAGGGTTTAGGGTTTAGGGTTTAGGGTTTAGGG";
        let anchor_c = b"CATGCATGCATGCATGACTGATCGATCGTAG";

        let mut hap1 = Vec::new();
        hap1.extend_from_slice(anchor_a);
        hap1.extend_from_slice(snp_1);
        hap1.extend_from_slice(anchor_b);
        hap1.extend_from_slice(tel_knot);
        hap1.extend_from_slice(anchor_c);

        let mut hap2 = Vec::new();
        hap2.extend_from_slice(anchor_a);
        hap2.extend_from_slice(snp_2);
        hap2.extend_from_slice(anchor_b);
        hap2.extend_from_slice(tel_knot);
        hap2.extend_from_slice(anchor_c);

        let cdbg = build_cdbg_in_memory(
            11,
            &[(0, vec![hap1.clone()]), (1, vec![hap2.clone()])],
            vec!["ind1:H1".into(), "ind1:H2".into()],
        )
        .unwrap();

        let inds = vec![IndividualRecord {
            individual_id: IndividualId::new("ind1"),
            taxon: "Cannabis_sativa".into(),
            population: "pop1".into(),
            ploidy: 2,
            sex_or_mating_type: None,
            is_outgroup: false,
        }];
        let samples = vec![SampleRecord {
            sample_id: SampleId::new("s1"),
            individual_id: IndividualId::new("ind1"),
            collection_age_gen: 0.0,
            age_sd_gen: 0.0,
            tissue: None,
            voucher_id: None,
        }];
        let libs = vec![LibraryRecord {
            library_id: LibraryId::new("lib1"),
            sample_id: SampleId::new("s1"),
            assay_tier: AssayTier::T1HapAsm,
            data_path: "".into(),
            prep_type: "hifi_asm".into(),
            mu_depth: 30.0,
            error_rate: 0.0005,
            overdispersion_phi: 0.01,
            contam_rate: 0.0,
            is_tier5_external: false,
        }];

        // 1. QC
        let qc_res = run_graph_qc(&cdbg, &inds, &samples, &libs, &[], &[], &GraphQcConfig::default());
        assert_eq!(qc_res.discovery_cohort_mask.included_individuals.len(), 1);

        // 2. Knots
        let walks = vec![
            HaploidUnitigWalk {
                haplotype_id: "ind1:H1".into(),
                chrom_label: "chr1".into(),
                steps: trace_sequence_on_cdbg(&qc_res.cleaned_cdbg, &hap1),
            },
            HaploidUnitigWalk {
                haplotype_id: "ind1:H2".into(),
                chrom_label: "chr1".into(),
                steps: trace_sequence_on_cdbg(&qc_res.cleaned_cdbg, &hap2),
            },
        ];
        let mut depths = vec![30.0; qc_res.cleaned_cdbg.num_unitigs];
        for u in 0..qc_res.cleaned_cdbg.num_unitigs as u32 {
            if String::from_utf8_lossy(qc_res.cleaned_cdbg.unitig_seq(u)).contains("TTTAGGG") {
                depths[u as usize] = 150.0;
            }
        }
        let knot_res = detect_and_contract_knots(
            &qc_res.cleaned_cdbg,
            &walks,
            Some(&depths),
            30.0,
            &[],
            &KnotDetectorConfig::default(),
        );
        assert!(!knot_res.knot_records.is_empty());

        // 3. Segmenter
        let seg_res = segment_cdbg(
            &qc_res.cleaned_cdbg,
            &walks,
            Some(&knot_res),
            Some(&qc_res),
            &[],
            &SegmenterConfig::default(),
        );
        assert!(seg_res.segments.len() >= 2);

        // 4. PAF Crosswalk
        let paf = build_crosswalk_paf(
            &seg_res.blocks,
            &[
                Tier1AssemblyContig {
                    haplotype_id: "ind1:H1".into(),
                    contig_name: "chr1".into(),
                    sequence: hap1,
                },
                Tier1AssemblyContig {
                    haplotype_id: "ind1:H2".into(),
                    contig_name: "chr1".into(),
                    sequence: hap2,
                },
            ],
            &CrosswalkPafConfig::default(),
        );
        assert!(!paf.is_empty());

        // 5. Macro-synteny + LCP
        let tier1_block_walks: Vec<Tier1BlockWalk> = ["ind1:H1", "ind1:H2"]
            .iter()
            .map(|hap_id| Tier1BlockWalk {
                haplotype_id: (*hap_id).into(),
                individual_id: IndividualId::new("ind1"),
                contig: "chr1".into(),
                steps: seg_res
                    .blocks
                    .iter()
                    .map(|b| Tier1BlockStep {
                        stable_uid: b.record.stable_uid.clone(),
                        orientation: 1,
                        len_bp: (b.record.tskit_right - b.record.tskit_left).round() as u64,
                        is_knot: b.record.segment_class == arrg_core::SegmentClass::Knot,
                        knot_class: b.record.knot_class,
                    })
                    .collect(),
            })
            .collect();
        let macro_res = solve_linear_consensus_path(
            &seg_res.blocks,
            &tier1_block_walks,
            &MacroSyntenyConfig::default(),
        );

        let dir = tempdir().unwrap();
        write_knots(knots_path(dir.path()), &knot_res.knot_records).unwrap();
        write_segments(segments_path(dir.path()), &macro_res.ordered_segments).unwrap();
        export_consensus_outputs(dir.path(), &macro_res).unwrap();
        write_crosswalk_paf_tagged_gz(dir.path().join("crosswalk.paf.gz"), &paf).unwrap();

        assert_eq!(read_knots(knots_path(dir.path())).unwrap().len(), knot_res.knot_records.len());
        assert_eq!(read_segments(segments_path(dir.path())).unwrap().len(), macro_res.ordered_segments.len());
    }
}
