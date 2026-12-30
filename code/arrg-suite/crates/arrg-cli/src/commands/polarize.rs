use crate::common::{
    build_sample_ind_map, configure_threads, open_registry, read_opt_parquet, CatalogMetadataCache,
};
use anyhow::{bail, ensure, Result};
use arrg_core::{AlleleRecord, IndividualId, MarkerId};
use arrg_polarize::{
    chain_syntenic_alignments, integrate_gl_allele_counts, polarize_karyotype_adjacencies,
    polarize_segment_presence_absence, read_fasta_map, read_paf_file, run_minimap2_alignment,
    run_polarization_pipeline, score_outgroup_at_marker, AlleleScoringConfig, CbcSegmentInterval,
    ChainingConfig, DiscoveryCohortMask, InferenceConfig, KaryotypePolarizeInput, Minimap2Config,
    OutgroupAlleleCall, OutgroupSyntenicOrder, OutgroupTree, PolarizeSiteInput,
    SegmentPolarizeInput, StructuralPolarizeConfig, SubstModel,
};
use arrg_store::{
    adjacencies_path, alleles_path, genotypes_gl_path, markers_path, read_adjacencies,
    read_alleles, read_genotypes_gl, read_markers, read_rearrangements, read_segment_states,
    read_segments, rearrangements_path, segment_states_path, segments_path, write_adjacencies,
    write_markers, write_rearrangements,
};
use clap::Args;
use flate2::read::MultiGzDecoder;
use serde::Serialize;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

#[derive(Debug, Args)]
pub struct PolarizeArgs {
    /// Workspace directory.
    #[arg(long)]
    pub workspace: PathBuf,

    /// Outgroup FASTA path (repeatable, e.g. --outgroup o1.fa --outgroup o2.fa).
    #[arg(long)]
    pub outgroup: Vec<PathBuf>,

    /// Comma-separated outgroup FASTA paths (optional alternative to repeatable --outgroup).
    #[arg(long)]
    pub outgroups: Option<String>,

    /// Precomputed PAF alignment(s) corresponding to outgroups (optional).
    #[arg(long)]
    pub paf: Vec<PathBuf>,

    /// Outgroup phylogeny: 'ladder' (default) or a Newick string / Newick file path.
    #[arg(long, default_value = "ladder")]
    pub tree: String,

    /// Substitution model: 'hky85' (default), 'k80', or 'jc69'.
    #[arg(long, default_value = "hky85")]
    pub model: String,

    /// Number of worker threads.
    #[arg(long)]
    pub threads: Option<usize>,
}

#[derive(Debug, Serialize)]
struct PolarizeSummary {
    workspace: String,
    outgroups: usize,
    model: String,
    sites_polarized: usize,
    branch_lengths: Vec<f64>,
    kappa_ts_tv: f64,
    segments_polarized: usize,
    karyotype_clusters_polarized: usize,
}

fn load_consensus_fasta(
    ws: &Path,
    cat_meta: &Option<CatalogMetadataCache>,
) -> Result<(PathBuf, HashMap<String, Vec<u8>>, bool)> {
    let plain = ws.join("consensus.fa");
    if plain.exists() {
        let map = read_fasta_map(&plain)?;
        return Ok((plain, map, false));
    }
    let gz = ws.join("consensus.fa.gz");
    if gz.exists() {
        let f = fs::File::open(&gz)?;
        let mut dec = MultiGzDecoder::new(f);
        let mut text = String::new();
        dec.read_to_string(&mut text)?;
        let tmp = ws.join(".tmp_consensus.fa");
        fs::write(&tmp, &text)?;
        let map = arrg_polarize::parse_fasta_str(&text);
        return Ok((tmp, map, true));
    }
    if let Some(meta) = cat_meta {
        if !meta.contig_sequences.is_empty() {
            let mut text = String::new();
            for (name, seq) in &meta.contig_sequences {
                text.push('>');
                text.push_str(name);
                text.push('\n');
                text.push_str(seq);
                text.push('\n');
            }
            let tmp = ws.join(".tmp_consensus.fa");
            fs::write(&tmp, &text)?;
            let map = arrg_polarize::parse_fasta_str(&text);
            return Ok((tmp, map, true));
        }
    }
    bail!("no consensus.fa, consensus.fa.gz, or contig cache found in workspace")
}

fn empirical_freqs(consensus_seqs: &HashMap<String, Vec<u8>>) -> [f64; 4] {
    let mut counts = [1.0_f64; 4];
    for seq in consensus_seqs.values() {
        for &b in seq {
            match b.to_ascii_uppercase() {
                b'A' => counts[0] += 1.0,
                b'C' => counts[1] += 1.0,
                b'G' => counts[2] += 1.0,
                b'T' => counts[3] += 1.0,
                _ => {}
            }
        }
    }
    let sum: f64 = counts.iter().sum();
    [
        counts[0] / sum,
        counts[1] / sum,
        counts[2] / sum,
        counts[3] / sum,
    ]
}

pub fn run(args: PolarizeArgs) -> Result<()> {
    configure_threads(args.threads);
    let ws = &args.workspace;
    let db = open_registry(ws)?;
    let individuals = db.list_individuals()?;
    let samples = db.list_samples()?;
    let libraries = db.list_libraries()?;
    let sample_to_ind = build_sample_ind_map(&samples, &individuals)?;

    let cat_meta: Option<CatalogMetadataCache> = if ws.join("catalog_meta.json").exists() {
        Some(serde_json::from_str(&fs::read_to_string(
            ws.join("catalog_meta.json"),
        )?)?)
    } else {
        None
    };

    let mut og_paths: Vec<PathBuf> = args.outgroup.clone();
    if let Some(ref csv) = args.outgroups {
        for part in csv.split(',') {
            let trimmed = part.trim();
            if !trimmed.is_empty() {
                og_paths.push(PathBuf::from(trimmed));
            }
        }
    }
    if og_paths.is_empty() {
        for lib in &libraries {
            if let Some(ind) = sample_to_ind.get(&lib.sample_id) {
                if ind.is_outgroup && !lib.data_path.is_empty() {
                    let p = PathBuf::from(&lib.data_path);
                    if p.exists() && !og_paths.contains(&p) {
                        og_paths.push(p);
                    }
                }
            }
        }
    }
    ensure!(
        !og_paths.is_empty(),
        "no outgroup FASTAs provided via --outgroup/--outgroups or registered as outgroup libraries"
    );

    let segments = read_opt_parquet(segments_path(ws), read_segments)?;
    let mut markers = read_opt_parquet(markers_path(ws), read_markers)?;
    let alleles = read_opt_parquet(alleles_path(ws), read_alleles)?;
    let gls = read_opt_parquet(genotypes_gl_path(ws), read_genotypes_gl)?;
    let mut adjacencies = read_opt_parquet(adjacencies_path(ws), read_adjacencies)?;
    let mut rearrangements = read_opt_parquet(rearrangements_path(ws), read_rearrangements)?;
    let segment_states = read_opt_parquet(segment_states_path(ws), read_segment_states)?;

    let (cons_fa_path, cons_seqs, remove_tmp_cons) = load_consensus_fasta(ws, &cat_meta)?;
    let cbc_intervals = CbcSegmentInterval::from_segment_records(&segments);
    let freqs = empirical_freqs(&cons_seqs);

    let model = match args.model.trim().to_ascii_lowercase().as_str() {
        "jc69" => SubstModel::Jc69,
        "k80" => SubstModel::K80,
        "hky85" => SubstModel::hky85(freqs)?,
        other => bail!("unknown substitution model '{}' (expected hky85, k80, or jc69)", other),
    };

    let mut og_names = Vec::with_capacity(og_paths.len());
    let mut og_chains = Vec::with_capacity(og_paths.len());
    let mut og_seq_maps = Vec::with_capacity(og_paths.len());
    let mut og_orders = Vec::with_capacity(og_paths.len());

    let mm2_cfg = Minimap2Config {
        threads: args.threads.unwrap_or(4),
        ..Default::default()
    };
    let chain_cfg = ChainingConfig::default();

    for (idx, og_path) in og_paths.iter().enumerate() {
        ensure!(
            og_path.exists(),
            "outgroup FASTA '{}' does not exist",
            og_path.display()
        );
        let name = og_path
            .file_stem()
            .and_then(|s| s.to_str())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("O{}", idx + 1));
        let paf = if let Some(p) = args.paf.get(idx) {
            read_paf_file(p)?
        } else if mm2_cfg.minimap2_bin.exists() {
            run_minimap2_alignment(&cons_fa_path, og_path, &mm2_cfg)?
        } else {
            Vec::new()
        };
        let chains = chain_syntenic_alignments(&paf, &cbc_intervals, &chain_cfg);
        let seqs = read_fasta_map(og_path)?;
        let order = OutgroupSyntenicOrder::from_syntenic_chains(&name, &chains, &cbc_intervals);
        og_names.push(name);
        og_chains.push(chains);
        og_seq_maps.push(seqs);
        og_orders.push(order);
    }

    if remove_tmp_cons {
        let _ = fs::remove_file(&cons_fa_path);
    }

    let og_tree = if args.tree.eq_ignore_ascii_case("ladder") {
        OutgroupTree::ladderized("focal", og_names.clone())?
    } else {
        let nwk = if Path::new(&args.tree).exists() {
            fs::read_to_string(&args.tree)?
        } else {
            args.tree.clone()
        };
        OutgroupTree::from_newick(&nwk, "focal", None)?
    };

    let mut disc_inds: Vec<(IndividualId, u8)> = individuals
        .iter()
        .filter(|i| !i.is_outgroup)
        .map(|i| (i.individual_id.clone(), i.ploidy.max(1)))
        .collect();
    if let Some(ref meta) = cat_meta {
        if let Ok(Some(rel)) = db.get_catalog_release(&meta.catalog_release_id) {
            if let Ok(parsed_inds) =
                serde_json::from_str::<Vec<String>>(&rel.discovery_cohort_mask_json)
            {
                let set: HashSet<String> = parsed_inds.into_iter().collect();
                let filtered: Vec<(IndividualId, u8)> = disc_inds
                    .iter()
                    .filter(|(id, _)| set.contains(id.as_str()))
                    .cloned()
                    .collect();
                if !filtered.is_empty() {
                    disc_inds = filtered;
                }
            }
        }
    }
    let cohort_mask = DiscoveryCohortMask::from_ids(disc_inds.clone());
    let default_n_chr = disc_inds.iter().map(|(_, p)| *p as usize).sum::<usize>().max(2);

    let mut alleles_by_m: HashMap<&MarkerId, Vec<AlleleRecord>> = HashMap::new();
    for a in &alleles {
        alleles_by_m.entry(&a.marker_id).or_default().push(a.clone());
    }
    for v in alleles_by_m.values_mut() {
        v.sort_by_key(|a| a.allele_idx);
    }

    let scoring_cfg = AlleleScoringConfig::default();
    let mut site_inputs: Vec<PolarizeSiteInput> = Vec::new();

    for m in &markers {
        let Some(m_alleles) = alleles_by_m.get(&m.marker_id) else {
            continue;
        };
        if m_alleles.len() < 2 {
            continue;
        }
        let mut calls: Vec<OutgroupAlleleCall> = Vec::with_capacity(og_names.len());
        for i in 0..og_names.len() {
            let mut call = score_outgroup_at_marker(
                &og_names[i],
                m,
                m_alleles,
                &og_chains[i],
                &cons_seqs,
                Some(&og_seq_maps[i]),
                &scoring_cfg,
            )?;
            if call.is_missing {
                let pos0 = m.ref_pos.saturating_sub(1) as usize;
                let og_base = og_seq_maps[i]
                    .get(&m.ref_chrom)
                    .or_else(|| og_seq_maps[i].values().next())
                    .and_then(|s| s.get(pos0))
                    .map(|&b| (b as char).to_ascii_uppercase());
                if let Some(ch) = og_base {
                    if ch != 'N' && m_alleles.iter().all(|a| a.sequence.len() == 1) {
                        let mask = arrg_polarize::iupac_to_dna_mask(ch);
                        if mask != 0 {
                            let mut amask = 0u64;
                            let mut tip = vec![0.0; m_alleles.len()];
                            for (a_i, a) in m_alleles.iter().enumerate() {
                                let base = a.sequence.chars().next().unwrap_or('N').to_ascii_uppercase();
                                let bm = arrg_polarize::iupac_to_dna_mask(base);
                                if (bm & mask) != 0 {
                                    amask |= 1u64 << a_i;
                                    tip[a_i] = 1.0;
                                }
                            }
                            if amask != 0 {
                                call.allele_mask = amask;
                                call.dna_mask = Some(mask);
                                call.tip_likelihood = tip;
                                call.is_missing = false;
                                call.is_ambiguous = amask.count_ones() > 1;
                            }
                        }
                    }
                }
            }
            calls.push(call);
        }

        let mut gl_summary = integrate_gl_allele_counts(&m.marker_id, &gls, &cohort_mask)?;
        if gl_summary.total_chromosomes >= 2 {
            if let Ok(site) =
                PolarizeSiteInput::from_gl_and_calls(m, m_alleles, &gl_summary, &calls, true)
            {
                site_inputs.push(site);
                continue;
            }
        }
        // Fallback when GLs haven't been ingested yet
        gl_summary.total_chromosomes = default_n_chr;
        gl_summary.expected_alt_count = 1.0_f64.min((default_n_chr - 1) as f64);
        gl_summary.expected_ref_count = default_n_chr as f64 - gl_summary.expected_alt_count;
        if let Ok(site) =
            PolarizeSiteInput::from_gl_and_calls(m, m_alleles, &gl_summary, &calls, true)
        {
            site_inputs.push(site);
        }
    }

    let mut branch_lengths = vec![0.08; og_tree.num_branches()];
    let mut kappa = 2.0;
    let sites_polarized = site_inputs.len();
    if !site_inputs.is_empty() {
        let (fitted, _sfs, results) =
            run_polarization_pipeline(&og_tree, &model, &site_inputs, &InferenceConfig::default())?;
        branch_lengths = fitted.branch_lengths;
        kappa = fitted.kappa;
        let by_mid: HashMap<MarkerId, _> =
            results.into_iter().map(|r| (r.marker_id.clone(), r)).collect();
        for m in &mut markers {
            if let Some(res) = by_mid.get(&m.marker_id) {
                m.ancestral_allele = Some(res.ancestral_allele.clone());
                m.ancestral_prob_json = Some(res.ancestral_prob_json.clone());
                m.polarization_source = res.polarization_source;
            }
        }
    }

    let mut present_by_uid: HashMap<arrg_core::StableUid, (usize, usize)> = HashMap::new();
    for st in &segment_states {
        let e = present_by_uid.entry(st.stable_uid.clone()).or_insert((0, 0));
        e.1 += 1;
        if st.z_present > 0 {
            e.0 += 1;
        }
    }
    let seg_pol_inputs: Vec<SegmentPolarizeInput> = segments
        .iter()
        .map(|s| {
            let (pres, tot) = present_by_uid.get(&s.stable_uid).copied().unwrap_or((1, 1));
            SegmentPolarizeInput {
                stable_uid: s.stable_uid.clone(),
                focal_present_count: pres,
                focal_total_count: tot.max(1),
                left_anchor_uid: None,
                right_anchor_uid: None,
                spatial_arg_inherited_p_present: None,
            }
        })
        .collect();
    let sp_cfg = StructuralPolarizeConfig::default();
    let seg_pol_res = polarize_segment_presence_absence(
        &og_tree,
        &branch_lengths,
        &og_orders,
        &seg_pol_inputs,
        &sp_cfg,
    );

    let mut cluster_map: HashMap<
        String,
        (Vec<arrg_core::AdjacencyRecord>, Vec<arrg_core::AdjacencyRecord>),
    > = HashMap::new();
    for adj in &adjacencies {
        let entry = cluster_map.entry(adj.bp_cluster_id.clone()).or_default();
        if adj.karyotype_class.eq_ignore_ascii_case("inv") {
            entry.1.push(adj.clone());
        } else {
            entry.0.push(adj.clone());
        }
    }
    let karyo_inputs: Vec<KaryotypePolarizeInput> = cluster_map
        .into_iter()
        .map(|(cid, (std_adjs, inv_adjs))| KaryotypePolarizeInput {
            bp_cluster_id: cid,
            std_adjacencies: std_adjs,
            inv_adjacencies: inv_adjs,
            focal_std_count: 1,
            focal_inv_count: 1,
            spatial_arg_inherited_p_std: None,
        })
        .collect();
    let karyo_res = polarize_karyotype_adjacencies(
        &og_tree,
        &branch_lengths,
        &og_orders,
        &karyo_inputs,
        &sp_cfg,
    );
    for kr in &karyo_res {
        kr.apply_to_adjacencies(&mut adjacencies);
        kr.apply_to_rearrangements(&mut rearrangements);
    }

    write_markers(markers_path(ws), &markers)?;
    write_adjacencies(adjacencies_path(ws), &adjacencies)?;
    if !rearrangements.is_empty() {
        write_rearrangements(rearrangements_path(ws), &rearrangements)?;
    }

    let summary = PolarizeSummary {
        workspace: ws.display().to_string(),
        outgroups: og_names.len(),
        model: args.model,
        sites_polarized,
        branch_lengths,
        kappa_ts_tv: kappa,
        segments_polarized: seg_pol_res.len(),
        karyotype_clusters_polarized: karyo_res.len(),
    };
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}
