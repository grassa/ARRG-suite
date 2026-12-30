use crate::common::{
    build_sample_ind_map, configure_threads, load_fastx_sequences, open_registry,
    CatalogMetadataCache,
};
use anyhow::{ensure, Result};
use arrg_cbc::{
    build_crosswalk_paf, detect_and_contract_knots, export_consensus_outputs, parse_gff3_genes,
    parse_repeat_fasta, run_graph_qc, segment_cdbg, solve_linear_consensus_path,
    trace_sequence_on_cdbg, CrosswalkPafConfig, GraphQcConfig, HaploidUnitigWalk,
    KnotDetectorConfig, MacroSyntenyConfig, SegmenterConfig, Tier1AssemblyContig, Tier1BlockStep,
    Tier1BlockWalk,
};
use arrg_core::{
    AlleleId, AlleleRecord, AssayTier, CatalogReleaseRecord, ColorOntologyRecord, IndividualId,
    MarkerId, MarkerLocusRecord, MarkerRecord, PolarizationSource, SegmentClass, SegmentRecord,
    Sha256Digest, SignatureRecord,
};
use arrg_graphmark::{
    compile_catalog_mphf, discover_loci_with_lazy_escalation, extract_allele_kmers,
    is_damage_confounded_alleles, select_signatures_celf, AnchorConfig, CandidateSignature,
    CelfConfig, DiscoveredLocus, FlankingAnchor, KnotQuarantine, SidecarSequence,
};
use arrg_kmer::{
    build_cdbg_in_memory, build_cdbg_via_ggcat, canonical_u64, decode_kmer_u64, encode_kmer_u64,
    GgcatConfig, KmerIterU64, OrganellarCompartment, Orientation, SharedKmerPolicy,
};
use arrg_store::{
    adjacencies_path, alleles_path, knots_path, marker_loci_path, markers_path, segments_path,
    signatures_path, write_adjacencies, write_alleles, write_crosswalk_paf_gz, write_knots,
    write_marker_loci, write_markers, write_segments, write_signatures, GraphVersionRecord,
};
use clap::Args;
use serde::Serialize;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::PathBuf;

#[derive(Debug, Args)]
pub struct BuildCatalogArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Primary cDBG / MPHF k-mer size (<= 31 for canonical u64 MPHF).
    #[arg(long, default_value_t = 31)]
    pub k: u8,

    /// Optional repeat library FASTA for 2-stage knot classification.
    #[arg(long)]
    pub repeat_fasta: Option<PathBuf>,

    /// Optional GFF3 gene annotations for boundary-aware segmentation.
    #[arg(long)]
    pub gff3: Option<PathBuf>,

    /// Optional organellar (plastid/mitochondrial) reference FASTA(s) tagged `IS_ORGANELLAR`.
    #[arg(long)]
    pub organellar_fasta: Vec<PathBuf>,

    /// Optional contaminant reference FASTA(s) tagged `IS_CONTAMINANT`.
    #[arg(long)]
    pub contaminant_fasta: Vec<PathBuf>,

    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,

    /// Invoke external ggcat binary instead of pure-Rust in-memory cDBG builder.
    #[arg(long)]
    pub use_ggcat: bool,

    /// Default chromosome label.
    #[arg(long, default_value = "chr1")]
    pub chrom: String,
}

#[derive(Debug, Serialize)]
struct BuildCatalogSummary {
    workspace: String,
    k: u8,
    graph_version_id: String,
    catalog_release_id: String,
    knots: usize,
    segments: usize,
    markers: usize,
    alleles: usize,
    signatures: usize,
    crosswalk_records: usize,
    mphf_keys: usize,
}

pub fn run(args: BuildCatalogArgs) -> Result<()> {
    configure_threads(args.threads);
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let individuals = db.list_individuals()?;
    let samples = db.list_samples()?;
    let libraries = db.list_libraries()?;
    let sample_to_ind = build_sample_ind_map(&samples, &individuals)?;

    let mut disc_libs: Vec<_> = libraries
        .iter()
        .filter(|l| {
            l.assay_tier == AssayTier::T1HapAsm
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
                l.assay_tier.allows_cdbg_discovery()
                    && sample_to_ind
                        .get(&l.sample_id)
                        .map(|i| !i.is_outgroup)
                        .unwrap_or(false)
            })
            .collect();
    }
    ensure!(
        !disc_libs.is_empty(),
        "no Tier 1/2 non-outgroup discovery libraries found in RegistryDb"
    );

    let mut color_seqs: Vec<(u32, Vec<Vec<u8>>)> = Vec::new();
    let mut color_names: Vec<String> = Vec::new();
    let mut primary_haps: Vec<(String, IndividualId, Vec<u8>)> = Vec::new();

    for lib in &disc_libs {
        let ind = sample_to_ind[&lib.sample_id];
        let p = PathBuf::from(&lib.data_path);
        ensure!(
            !lib.data_path.is_empty() && p.exists(),
            "library '{}' data_path '{}' does not exist",
            lib.library_id,
            lib.data_path
        );
        let seqs = load_fastx_sequences(&p)?;
        ensure!(!seqs.is_empty(), "library '{}' yielded 0 sequences", lib.library_id);
        for (s_idx, s) in seqs.into_iter().enumerate() {
            let cid = color_seqs.len() as u32;
            let hap_slot = (s_idx % ind.ploidy.max(1) as usize) + 1;
            let hname = format!("{}:H{}", ind.individual_id, hap_slot);
            if primary_haps.len() < 16 {
                primary_haps.push((format!("{}_{}", ind.individual_id, s_idx), ind.individual_id.clone(), s.clone()));
            }
            color_seqs.push((cid, vec![s]));
            color_names.push(hname);
            db.upsert_color_ontology(&ColorOntologyRecord {
                physical_color_id: cid,
                individual_id: ind.individual_id.clone(),
                hap_or_ps_tag: format!("H{}", hap_slot),
                population: ind.population.clone(),
                taxon: ind.taxon.clone(),
            })?;
        }
    }

    let cdbg = if args.use_ggcat {
        let gg_inputs: Vec<(String, PathBuf)> = disc_libs
            .iter()
            .map(|l| {
                (
                    sample_to_ind[&l.sample_id].individual_id.as_str().to_string(),
                    PathBuf::from(&l.data_path),
                )
            })
            .collect();
        let mut gg_cfg = GgcatConfig::new(args.k as usize);
        gg_cfg.threads = args.threads.unwrap_or(4);
        let out_fa = ws.join("graphs").join("ggcat_cdbg.fa");
        if let Some(parent) = out_fa.parent() {
            fs::create_dir_all(parent)?;
        }
        build_cdbg_via_ggcat(&gg_cfg, &gg_inputs, &out_fa)?
    } else {
        build_cdbg_in_memory(args.k as usize, &color_seqs, color_names)?
    };

    let qc_res = run_graph_qc(
        &cdbg,
        &individuals,
        &samples,
        &libraries,
        &[],
        &[],
        &GraphQcConfig::default(),
    );
    let cleaned = &qc_res.cleaned_cdbg;

    let repeat_entries = match args.repeat_fasta {
        Some(ref rp) => parse_repeat_fasta(rp)?,
        None => Vec::new(),
    };
    let gff3_windows = match args.gff3 {
        Some(ref gp) => parse_gff3_genes(gp, 5_000)?,
        None => Vec::new(),
    };

    let walks: Vec<HaploidUnitigWalk> = primary_haps
        .iter()
        .map(|(hname, _, seq)| HaploidUnitigWalk {
            haplotype_id: hname.clone(),
            chrom_label: args.chrom.clone(),
            steps: trace_sequence_on_cdbg(cleaned, seq),
        })
        .collect();

    let knot_res = detect_and_contract_knots(
        cleaned,
        &walks,
        None,
        30.0,
        &repeat_entries,
        &KnotDetectorConfig::default(),
    );
    let seg_res = segment_cdbg(
        cleaned,
        &walks,
        Some(&knot_res),
        Some(&qc_res),
        &gff3_windows,
        &SegmenterConfig::default(),
    );

    let asm_contigs: Vec<Tier1AssemblyContig> = primary_haps
        .iter()
        .enumerate()
        .map(|(i, (hname, _, seq))| Tier1AssemblyContig {
            haplotype_id: hname.clone(),
            contig_name: if i == 0 {
                args.chrom.clone()
            } else {
                format!("{}_hap{}", args.chrom, i)
            },
            sequence: seq.clone(),
        })
        .collect();
    let crosswalk_paf = build_crosswalk_paf(&seg_res.blocks, &asm_contigs, &CrosswalkPafConfig::default());

    let tier1_walks: Vec<Tier1BlockWalk> = primary_haps
        .iter()
        .map(|(hname, ind_id, _)| Tier1BlockWalk {
            haplotype_id: hname.clone(),
            individual_id: ind_id.clone(),
            contig: args.chrom.clone(),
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
        seg_res.blocks.iter().map(|b| b.record.clone()).collect()
    } else {
        macro_res.ordered_segments.clone()
    };
    segments.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));

    let quarantine = KnotQuarantine::from_kmers_u128(knot_res.soft_tagged_kmers.iter().copied());
    let anchor_cfg = AnchorConfig {
        min_unitig_len: (args.k as usize).max(9),
        min_anchor_kmers: 1,
        k2_escalation: None,
        ..Default::default()
    };
    let discovered = discover_loci_with_lazy_escalation(cleaned, &quarantine, &anchor_cfg, None)?;
    let (markers, alleles, signatures, mut marker_loci, core_anchors, marker_to_locus_id) =
        materialize_catalog_records(args.k, &segments, &discovered, &primary_haps, &args.chrom)?;

    let junction_ids: HashSet<MarkerId> = markers
        .iter()
        .filter(|m| m.is_structural_junction)
        .map(|m| m.marker_id.clone())
        .collect();
    let mut sidecars: Vec<SidecarSequence> = Vec::new();
    for (o_idx, op) in args.organellar_fasta.iter().enumerate() {
        for (s_idx, seq) in load_fastx_sequences(op)?.into_iter().enumerate() {
            sidecars.push(SidecarSequence {
                compartment: OrganellarCompartment::Plastid,
                haplotype_name: format!("organellar_{o_idx}_{s_idx}"),
                allele_idx: 0,
                sequence: seq,
            });
        }
    }
    for (c_idx, cp) in args.contaminant_fasta.iter().enumerate() {
        for (s_idx, seq) in load_fastx_sequences(cp)?.into_iter().enumerate() {
            sidecars.push(SidecarSequence {
                compartment: OrganellarCompartment::Contaminant,
                haplotype_name: format!("contam_{c_idx}_{s_idx}"),
                allele_idx: 0,
                sequence: seq,
            });
        }
    }

    let (dict, org_reg) = compile_catalog_mphf(
        args.k,
        &signatures,
        &core_anchors,
        &junction_ids,
        &marker_to_locus_id,
        &sidecars,
        SharedKmerPolicy::TagShared,
    )?;

    let mphf_path = ws.join("catalog.mphf");
    dict.save_to_file(&mphf_path)?;
    let mphf_sha256 = Sha256Digest::from_bytes(&fs::read(&mphf_path)?);
    let cdbg_sha256 = Sha256Digest::from_bytes(&cleaned.seq_data);

    let gv_id = format!("gv_{:04}", db.list_graph_versions()?.len() + 1);
    let rel_id = format!("rel_{:04}", db.list_graph_versions()?.len() + 1);
    db.upsert_graph_version(&GraphVersionRecord {
        graph_version_id: gv_id.clone(),
        kmer_k: args.k as u16,
        cdbg_sha256,
        created_at: "2026-12-15T00:00:00Z".into(),
        notes: "build-catalog cDBG".into(),
    })?;
    let disc_mask_json = serde_json::to_string(&qc_res.discovery_cohort_mask)?;
    db.upsert_catalog_release(&CatalogReleaseRecord {
        release_id: rel_id.clone(),
        graph_version_id: gv_id.clone(),
        discovery_cohort_mask_json: disc_mask_json,
        mphf_sha256,
    })?;

    for ml in &mut marker_loci {
        ml.graph_version_id = gv_id.clone();
    }

    write_knots(knots_path(ws), &knot_res.knot_records)?;
    write_segments(segments_path(ws), &segments)?;
    write_adjacencies(adjacencies_path(ws), &macro_res.adjacencies)?;
    write_markers(markers_path(ws), &markers)?;
    write_alleles(alleles_path(ws), &alleles)?;
    write_signatures(signatures_path(ws), &signatures)?;
    write_marker_loci(marker_loci_path(ws), &marker_loci)?;
    write_crosswalk_paf_gz(ws.join("crosswalk.paf.gz"), &crosswalk_paf)?;
    export_consensus_outputs(ws, &macro_res)?;

    let contig_sequences: Vec<(String, String)> = if macro_res.consensus_contigs.is_empty() {
        vec![(
            args.chrom.clone(),
            String::from_utf8_lossy(&primary_haps[0].2).into_owned(),
        )]
    } else {
        macro_res
            .consensus_contigs
            .iter()
            .map(|c| (c.name.clone(), c.sequence.clone()))
            .collect()
    };

    let cat_meta = CatalogMetadataCache {
        kmer_k: args.k,
        graph_version_id: gv_id.clone(),
        catalog_release_id: rel_id.clone(),
        marker_to_locus_id,
        contig_sequences,
        crosswalk_paf: crosswalk_paf.clone(),
        organellar_registry: org_reg,
    };
    fs::write(
        ws.join("catalog_meta.json"),
        serde_json::to_string_pretty(&cat_meta)?,
    )?;

    let summary = BuildCatalogSummary {
        workspace: ws.display().to_string(),
        k: args.k,
        graph_version_id: gv_id,
        catalog_release_id: rel_id,
        knots: knot_res.knot_records.len(),
        segments: segments.len(),
        markers: markers.len(),
        alleles: alleles.len(),
        signatures: signatures.len(),
        crosswalk_records: crosswalk_paf.len(),
        mphf_keys: dict.len(),
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}

fn materialize_catalog_records(
    k: u8,
    segments: &[SegmentRecord],
    discovered: &[DiscoveredLocus],
    primary_haps: &[(String, IndividualId, Vec<u8>)],
    default_chrom: &str,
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

    for (loc_idx, dl) in discovered.iter().enumerate() {
        let seg = &segments[loc_idx % segments.len()];
        let block_idx = (loc_idx % segments.len()) as u16;
        let span = (seg.tskit_right - seg.tskit_left).max(1.0);
        for (m_idx, dm) in dl.markers.iter().enumerate() {
            let mut m = dm.clone();
            m.stable_uid = seg.stable_uid.clone();
            m.tskit_pos =
                seg.tskit_left + ((m_idx as f64 + 0.5) / (dl.markers.len() as f64 + 1.0)) * span;
            m.ref_chrom = default_chrom.to_string();
            let lid = next_locus_id;
            next_locus_id += 1;
            marker_to_locus_id.insert(m.marker_id.clone(), lid);

            let loc_alleles: Vec<&AlleleRecord> = dl
                .alleles
                .iter()
                .filter(|a| a.marker_id == m.marker_id)
                .collect();
            marker_loci.push(MarkerLocusRecord {
                marker_id: m.marker_id.clone(),
                graph_version_id: "gv_0001".to_string(),
                stable_uid: seg.stable_uid.clone(),
                local_offset_bp: (m.tskit_pos - seg.tskit_left).round().max(0.0) as u64,
                num_alleles: loc_alleles.len().max(2) as u16,
            });
            markers.push(m);

            let mut cands = Vec::new();
            for a in &loc_alleles {
                alleles.push((*a).clone());
                for (b_idx, kmer_seq) in extract_allele_kmers(a, &[], &[], k as usize)
                    .into_iter()
                    .enumerate()
                {
                    cands.push(CandidateSignature {
                        signature_id: format!("sig_{}_{}_{}", a.marker_id, a.allele_idx, b_idx),
                        marker_id: a.marker_id.clone(),
                        allele_idx: a.allele_idx,
                        kmer_len: k,
                        kmer_seq,
                        block_index: block_idx,
                        pos_bp: b_idx as u64,
                        uniqueness: 0.9,
                        detectability: 0.9,
                        discrimination: 0.9,
                        info_score: 1.0,
                        is_core_anchor: false,
                    });
                }
            }
            if !cands.is_empty() {
                let sel = select_signatures_celf(&cands, &CelfConfig::default())?;
                signatures.extend(sel.selected_signatures);
            }
        }
    }

    // Supplement with pairwise sequence SNPs across discovery haplotypes if needed
    if markers.len() < 4 && primary_haps.len() >= 2 {
        let min_len = primary_haps.iter().map(|h| h.2.len()).min().unwrap_or(0);
        let ref_seq = &primary_haps[0].2;
        let step = (min_len / 24).max(k as usize);
        let mut seen_pos = BTreeSet::new();
        for pos in ((k as usize / 2)..min_len.saturating_sub(k as usize)).step_by(step.max(1)) {
            if !seen_pos.insert(pos) {
                continue;
            }
            let b0 = ref_seq[pos].to_ascii_uppercase();
            let mut alt_base = None;
            for (_, _, seq) in &primary_haps[1..] {
                let bi = seq[pos].to_ascii_uppercase();
                if bi != b0 && matches!(bi, b'A' | b'C' | b'G' | b'T') {
                    alt_base = Some(bi);
                    break;
                }
            }
            let Some(b1) = alt_base else { continue };
            let loc_idx = next_locus_id as usize;
            next_locus_id += 1;
            let seg = segments
                .iter()
                .find(|s| (pos as f64) >= s.tskit_left && (pos as f64) < s.tskit_right)
                .unwrap_or(&segments[loc_idx % segments.len()]);
            let block_idx = (loc_idx % segments.len()) as u16;
            let mid = MarkerId::new(format!("m_site_{:04}", loc_idx));
            let a0_s = (b0 as char).to_string();
            let a1_s = (b1 as char).to_string();
            marker_to_locus_id.insert(mid.clone(), loc_idx as u32);
            markers.push(MarkerRecord {
                marker_id: mid.clone(),
                stable_uid: seg.stable_uid.clone(),
                tskit_pos: pos as f64 + 0.5,
                ref_chrom: default_chrom.to_string(),
                ref_pos: (pos + 1) as u64,
                ancestral_allele: None,
                ancestral_prob_json: None,
                polarization_source: PolarizationSource::InferredNoOutgroup,
                damage_confounded: is_damage_confounded_alleles(&a0_s, &a1_s),
                is_structural_junction: false,
            });
            alleles.push(AlleleRecord {
                allele_id: AlleleId::new(format!("{}_a0", mid)),
                marker_id: mid.clone(),
                allele_idx: 0,
                sequence: a0_s,
                is_reference: true,
            });
            alleles.push(AlleleRecord {
                allele_id: AlleleId::new(format!("{}_a1", mid)),
                marker_id: mid.clone(),
                allele_idx: 1,
                sequence: a1_s,
                is_reference: false,
            });
            marker_loci.push(MarkerLocusRecord {
                marker_id: mid.clone(),
                graph_version_id: "gv_0001".to_string(),
                stable_uid: seg.stable_uid.clone(),
                local_offset_bp: pos as u64,
                num_alleles: 2,
            });
            let half = (k as usize) / 2;
            let start = pos.saturating_sub(half);
            let end = (start + k as usize).min(ref_seq.len());
            if end - start == k as usize {
                let w0 = ref_seq[start..end].to_vec();
                let mut w1 = w0.clone();
                w1[pos - start] = b1;
                for (a_idx, w) in [(0u16, w0.as_slice()), (1u16, w1.as_slice())] {
                    if let Some(km) = encode_kmer_u64(w) {
                        let kstr =
                            String::from_utf8_lossy(&decode_kmer_u64(canonical_u64(km, k as usize), k as usize))
                                .into_owned();
                        signatures.push(SignatureRecord {
                            signature_id: format!("sig_{}_a{}", mid, a_idx),
                            marker_id: mid.clone(),
                            allele_idx: a_idx,
                            kmer_len: k,
                            kmer_seq: kstr,
                            block_index: block_idx,
                            info_score: 1.0,
                            is_core_anchor: false,
                        });
                    }
                }
            }
        }
    }

    for (h_idx, (_, _, h_seq)) in primary_haps.iter().enumerate() {
        if h_seq.len() >= k as usize {
            let core_kmers_u64: Vec<u64> =
                KmerIterU64::new(h_seq, k as usize).map(|h| h.canonical).collect();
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

    Ok((
        markers,
        alleles,
        signatures,
        marker_loci,
        core_anchors,
        marker_to_locus_id,
    ))
}
