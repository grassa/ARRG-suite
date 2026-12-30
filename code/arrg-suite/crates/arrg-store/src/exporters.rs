use anyhow::{ensure, Result};
use arrg_core::{
    AdjacencyRecord, AlleleRecord, CrosswalkPafRecord, Extremity, GenotypeGlRecord,
    GenotypePosteriorRecord, IndividualId, MarkerId, MarkerRecord, RateMapRecord,
    RearrangementRecord, RearrangementType, ReliabilityGateRecord, SegmentRecord,
    SegmentStateRecord,
};
use flate2::write::GzEncoder;
use flate2::Compression as FlateCompression;
use noodles::bgzf;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

#[derive(Debug, Clone)]
pub struct ConsensusContig {
    pub name: String,
    pub sequence: String,
}

/// Writes gzipped PAF crosswalk records (`*.paf.gz`).
pub fn write_crosswalk_paf_gz(path: impl AsRef<Path>, records: &[CrosswalkPafRecord]) -> Result<()> {
    let path = path.as_ref();
    ensure_parent(path)?;
    let file = File::create(path)?;
    let enc = GzEncoder::new(BufWriter::new(file), FlateCompression::default());
    let mut w = BufWriter::new(enc);
    for r in records {
        write!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\ttp:A:{}\tid:f:{:.6}",
            r.qname,
            r.qlen,
            r.qstart,
            r.qend,
            r.strand,
            r.tname,
            r.tlen,
            r.tstart,
            r.tend,
            r.nmatch,
            r.alen,
            r.mapq,
            r.alignment_role,
            r.identity
        )?;
        if let Some(ref sa) = r.sa_tag {
            write!(w, "\tSA:Z:{}", sa)?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    let enc = w.into_inner().map_err(|e| e.into_error())?;
    enc.finish()?;
    Ok(())
}

/// Writes `consensus.fa.gz` (BGZF), `consensus.fa.gz.fai`, `consensus.agp` (AGP v2.1),
/// and `consensus_segments.bed` inside `out_dir`.
pub fn write_consensus_fasta_and_agp(
    out_dir: impl AsRef<Path>,
    contigs: &[ConsensusContig],
    segments: &[SegmentRecord],
) -> Result<()> {
    let out_dir = out_dir.as_ref();
    fs::create_dir_all(out_dir)?;

    // 1. BGZF FASTA + FAI
    let fa_gz_path = out_dir.join("consensus.fa.gz");
    let fai_path = out_dir.join("consensus.fa.gz.fai");
    let mut bgzf_w = bgzf::Writer::new(File::create(&fa_gz_path)?);
    let mut fai_w = BufWriter::new(File::create(&fai_path)?);

    let line_bases: usize = 60;
    let mut byte_offset: u64 = 0;

    for contig in contigs {
        let header = format!(">{}\n", contig.name);
        bgzf_w.write_all(header.as_bytes())?;
        byte_offset += header.len() as u64;

        let seq_bytes = contig.sequence.as_bytes();
        let seq_len = seq_bytes.len() as u64;
        let line_width = if seq_len >= line_bases as u64 {
            line_bases + 1
        } else {
            (seq_len as usize) + 1
        };

        writeln!(
            fai_w,
            "{}\t{}\t{}\t{}\t{}",
            contig.name, seq_len, byte_offset, line_bases, line_width
        )?;

        for chunk in seq_bytes.chunks(line_bases) {
            bgzf_w.write_all(chunk)?;
            bgzf_w.write_all(b"\n")?;
            byte_offset += (chunk.len() + 1) as u64;
        }
        if seq_bytes.is_empty() {
            bgzf_w.write_all(b"\n")?;
            byte_offset += 1;
        }
    }
    bgzf_w.finish()?;
    fai_w.flush()?;

    // 2. AGP v2.1 (`consensus.agp`) + BED (`consensus_segments.bed`)
    let agp_path = out_dir.join("consensus.agp");
    let bed_path = out_dir.join("consensus_segments.bed");
    let mut agp_w = BufWriter::new(File::create(&agp_path)?);
    let mut bed_w = BufWriter::new(File::create(&bed_path)?);

    writeln!(agp_w, "##agp-version 2.1")?;

    let mut by_group: BTreeMap<String, Vec<&SegmentRecord>> = BTreeMap::new();
    for seg in segments {
        let g = seg
            .group_id
            .clone()
            .unwrap_or_else(|| "unplaced".to_string());
        by_group.entry(g).or_default().push(seg);
    }

    for (group, mut segs) in by_group {
        segs.sort_by(|a, b| {
            a.consensus_order
                .unwrap_or(u32::MAX)
                .cmp(&b.consensus_order.unwrap_or(u32::MAX))
                .then_with(|| a.tskit_left.total_cmp(&b.tskit_left))
        });

        let mut obj_pos: u64 = 1;
        let mut bed_pos: u64 = 0;
        for (idx, seg) in segs.iter().enumerate() {
            let len_bp = ((seg.tskit_right - seg.tskit_left).round() as u64).max(1);
            let obj_beg = obj_pos;
            let obj_end = obj_beg + len_bp - 1;
            let part_num = idx + 1;
            let comp_type = match seg.segment_class {
                arrg_core::SegmentClass::Knot => "N",
                _ => "W",
            };
            if comp_type == "N" {
                writeln!(
                    agp_w,
                    "{}\t{}\t{}\t{}\tN\t{}\trepeat\tno\tna",
                    group, obj_beg, obj_end, part_num, len_bp
                )?;
            } else {
                writeln!(
                    agp_w,
                    "{}\t{}\t{}\t{}\tW\t{}\t1\t{}\t+",
                    group, obj_beg, obj_end, part_num, seg.stable_uid, len_bp
                )?;
            }
            writeln!(
                bed_w,
                "{}\t{}\t{}\t{}\t0\t+",
                group,
                bed_pos,
                bed_pos + len_bp,
                seg.stable_uid
            )?;
            obj_pos = obj_end + 1;
            bed_pos += len_bp;
        }
    }
    agp_w.flush()?;
    bed_w.flush()?;
    Ok(())
}

/// Writes `rate_map.hapmap.tsv` and `rate_map.bedgraph` inside `out_dir`.
pub fn write_rate_map_flat(
    out_dir: impl AsRef<Path>,
    chrom: &str,
    records: &[RateMapRecord],
) -> Result<()> {
    let out_dir = out_dir.as_ref();
    fs::create_dir_all(out_dir)?;

    let mut sorted: Vec<&RateMapRecord> = records.iter().collect();
    sorted.sort_by(|a, b| a.left.total_cmp(&b.left));

    let hapmap_path = out_dir.join("rate_map.hapmap.tsv");
    let bedgraph_path = out_dir.join("rate_map.bedgraph");
    let mut hm_w = BufWriter::new(File::create(hapmap_path)?);
    let mut bg_w = BufWriter::new(File::create(bedgraph_path)?);

    writeln!(
        hm_w,
        "Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\tIntervalKind\tIdentifiability"
    )?;
    writeln!(bg_w, "track type=bedGraph name=\"arrg_rate_map\"")?;

    let mut cumulative_cm = 0.0_f64;
    for r in sorted {
        let start_bp = r.left.round() as u64;
        let end_bp = r.right.round() as u64;
        writeln!(
            hm_w,
            "{}\t{}\t{:.6}\t{:.6}\t{}\t{}",
            chrom,
            start_bp,
            r.r0_cm_mb,
            cumulative_cm,
            r.interval_kind,
            r.identifiability_r0_scale.as_str()
        )?;
        cumulative_cm += r.r0_cm_mb * ((r.right - r.left).max(0.0)) / 1_000_000.0;
        writeln!(bg_w, "{}\t{}\t{}\t{:.6}", chrom, start_bp, end_bp, r.r0_cm_mb)?;
    }
    hm_w.flush()?;
    bg_w.flush()?;
    Ok(())
}

/// Writes rearrangements as BEDPE (`rearrangements.bedpe`).
pub fn write_rearrangements_bedpe(
    path: impl AsRef<Path>,
    chrom: &str,
    records: &[RearrangementRecord],
) -> Result<()> {
    let path = path.as_ref();
    ensure_parent(path)?;
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\tevent_type\tt_map_gen\tt_ci_low\tt_ci_high\therbarium_min_age_bound\tpost_support"
    )?;
    for r in records {
        let left = r.tskit_left.round() as u64;
        let right = (r.tskit_right.round() as u64).max(left + 1);
        let (s1, s2) = match r.event_type {
            RearrangementType::Inversion => ("+", "-"),
            _ => ("+", "+"),
        };
        let score = (r.post_support * 1000.0).round() as u64;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.6}",
            chrom,
            left,
            left + 1,
            chrom,
            right.saturating_sub(1),
            right,
            r.event_id,
            score,
            s1,
            s2,
            r.event_type.as_str(),
            r.t_map_gen,
            r.t_ci_low,
            r.t_ci_high,
            r.herbarium_min_age_bound,
            r.post_support
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Writes `karyotypes.tsv` and `qc_gates.tsv` inside `out_dir`.
pub fn write_summary_tsvs(
    out_dir: impl AsRef<Path>,
    states: &[SegmentStateRecord],
    gates: &[ReliabilityGateRecord],
) -> Result<()> {
    let out_dir = out_dir.as_ref();
    fs::create_dir_all(out_dir)?;

    let mut karyo_w = BufWriter::new(File::create(out_dir.join("karyotypes.tsv"))?);
    writeln!(
        karyo_w,
        "individual_id\thaplotype_id\tstable_uid\tcopy_number\tz_present\torientation\tcopy_index\tcontig\torder_rank\tpost_prob"
    )?;
    for s in states {
        writeln!(
            karyo_w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}",
            s.individual_id,
            s.haplotype_id,
            s.stable_uid,
            s.copy_number,
            s.z_present,
            s.orientation,
            s.copy_index,
            s.contig,
            s.order_rank,
            s.post_prob
        )?;
    }
    karyo_w.flush()?;

    let mut gates_w = BufWriter::new(File::create(out_dir.join("qc_gates.tsv"))?);
    writeln!(
        gates_w,
        "individual_id\tstable_uid\tdelta_gate\talpha_weight\tloo_ll_arrg\tloo_ll_null\tflagged_anomaly"
    )?;
    for g in gates {
        let uid = g
            .stable_uid
            .as_ref()
            .map(|u| u.as_str())
            .unwrap_or("GLOBAL");
        writeln!(
            gates_w,
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}",
            g.individual_id,
            uid,
            g.delta_gate,
            g.alpha_weight,
            g.loo_ll_arrg,
            g.loo_ll_null,
            g.flagged_anomaly
        )?;
    }
    gates_w.flush()?;
    Ok(())
}

fn phase_set_to_int(ps: &str) -> i32 {
    if let Ok(v) = ps.parse::<i32>() {
        return v.max(1);
    }
    let digits: String = ps.chars().filter(|c| c.is_ascii_digit()).collect();
    if !digits.is_empty() {
        if let Ok(v) = digits.parse::<i32>() {
            return v.max(1);
        }
    }
    let digest = Sha256::digest(ps.as_bytes());
    let raw = u32::from_le_bytes([digest[0], digest[1], digest[2], digest[3]]);
    ((raw & 0x7fff_ffff).max(1)) as i32
}

/// Bulk BGZF VCF v4.3 exporter with `GL`, `GP`, `DS`, `GT`, `PS`, `INFO/AA`,
/// and structural variants (`<INV>`, `<INS>`, `<DEL>`, `<DUP>`, `<BND>`).
pub fn export_vcf_gz(
    path: impl AsRef<Path>,
    markers: &[MarkerRecord],
    alleles: &[AlleleRecord],
    gls: &[GenotypeGlRecord],
    posteriors: &[GenotypePosteriorRecord],
    rearrangements: &[RearrangementRecord],
    individuals: &[IndividualId],
) -> Result<()> {
    let path = path.as_ref();
    ensure_parent(path)?;

    let mut contigs: BTreeSet<String> = BTreeSet::new();
    for m in markers {
        contigs.insert(m.ref_chrom.clone());
    }
    if contigs.is_empty() || !rearrangements.is_empty() {
        if !contigs.contains("chr1") && contigs.is_empty() {
            contigs.insert("chr1".to_string());
        }
    }
    let default_sv_chrom = contigs
        .iter()
        .next()
        .cloned()
        .unwrap_or_else(|| "chr1".to_string());

    // Index alleles by marker_id
    let mut alleles_by_marker: HashMap<&MarkerId, Vec<&AlleleRecord>> = HashMap::new();
    for a in alleles {
        alleles_by_marker.entry(&a.marker_id).or_default().push(a);
    }
    for v in alleles_by_marker.values_mut() {
        v.sort_by_key(|a| a.allele_idx);
    }

    // Index GLs by (marker_id, individual_id) -> BTreeMap<dosage, ln_gl>
    let mut gl_map: HashMap<(&MarkerId, &IndividualId), BTreeMap<u8, f64>> = HashMap::new();
    for g in gls {
        gl_map
            .entry((&g.marker_id, &g.individual_id))
            .or_default()
            .insert(g.dosage, g.log_likelihood);
    }

    // Index Posteriors by (marker_id, individual_id) -> Vec<&GenotypePosteriorRecord>
    let mut post_map: HashMap<(&MarkerId, &IndividualId), Vec<&GenotypePosteriorRecord>> =
        HashMap::new();
    for p in posteriors {
        post_map
            .entry((&p.marker_id, &p.individual_id))
            .or_default()
            .push(p);
    }
    for v in post_map.values_mut() {
        v.sort_by_key(|p| p.dosage);
    }

    let mut writer = bgzf::Writer::new(File::create(path)?);
    writeln!(writer, "##fileformat=VCFv4.3")?;
    writeln!(writer, "##source=arrg-store")?;
    for c in &contigs {
        writeln!(writer, "##contig=<ID={}>", c)?;
    }
    writeln!(writer, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(
        writer,
        "##INFO=<ID=AA,Number=1,Type=String,Description=\"Ancestral allele\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=UID,Number=1,Type=String,Description=\"ARRG stable segment UID\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of structural variant\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"Length of structural variant\">"
    )?;
    writeln!(
        writer,
        "##ALT=<ID=INV,Description=\"Inversion\">"
    )?;
    writeln!(
        writer,
        "##ALT=<ID=INS,Description=\"Insertion\">"
    )?;
    writeln!(
        writer,
        "##ALT=<ID=DEL,Description=\"Deletion\">"
    )?;
    writeln!(
        writer,
        "##ALT=<ID=DUP,Description=\"Duplication\">"
    )?;
    writeln!(
        writer,
        "##ALT=<ID=BND,Description=\"Breakend\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"Genotype likelihoods (log10)\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype posterior probabilities\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Expected alternate allele dosage\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Conditional genotype quality\">"
    )?;
    writeln!(
        writer,
        "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">"
    )?;

    write!(writer, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")?;
    for ind in individuals {
        write!(writer, "\t{}", ind)?;
    }
    writeln!(writer)?;

    let mut sorted_markers: Vec<&MarkerRecord> = markers.iter().collect();
    sorted_markers.sort_by(|a, b| {
        a.ref_chrom
            .cmp(&b.ref_chrom)
            .then_with(|| a.ref_pos.cmp(&b.ref_pos))
            .then_with(|| a.marker_id.cmp(&b.marker_id))
    });

    let ln10 = std::f64::consts::LN_10;

    for m in sorted_markers {
        let (ref_base, alt_bases) = if let Some(al) = alleles_by_marker.get(&m.marker_id) {
            let ref_seq = al
                .iter()
                .find(|a| a.is_reference)
                .or_else(|| al.first())
                .map(|a| a.sequence.clone())
                .unwrap_or_else(|| "N".to_string());
            let alts: Vec<String> = al
                .iter()
                .filter(|a| !a.is_reference && a.sequence != ref_seq)
                .map(|a| a.sequence.clone())
                .collect();
            let alt_str = if alts.is_empty() {
                ".".to_string()
            } else {
                alts.join(",")
            };
            (ref_seq, alt_str)
        } else {
            ("N".to_string(), ".".to_string())
        };

        let mut info_parts = vec![format!("UID={}", m.stable_uid)];
        if let Some(ref aa) = m.ancestral_allele {
            info_parts.push(format!("AA={}", aa));
        }
        let info = info_parts.join(";");
        let pos = m.ref_pos.max(1);

        write!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t.\tPASS\t{}\tGT:GL:GP:DS:GQ:PS",
            m.ref_chrom, pos, m.marker_id, ref_base, alt_bases, info
        )?;

        for ind in individuals {
            let gl_str = if let Some(dos_map) = gl_map.get(&(&m.marker_id, ind)) {
                let vals: Vec<String> = (0u8..=2)
                    .map(|d| {
                        let ln_v = dos_map.get(&d).copied().unwrap_or(0.0);
                        format!("{:.4}", ln_v / ln10)
                    })
                    .collect();
                vals.join(",")
            } else {
                ".".to_string()
            };

            let (gt_str, gp_str, ds_str, gq_str, ps_str) =
                if let Some(posts) = post_map.get(&(&m.marker_id, ind)) {
                    let gp_vals: Vec<String> = (0u8..=2)
                        .map(|d| {
                            let p = posts
                                .iter()
                                .find(|r| r.dosage == d)
                                .map(|r| r.gp)
                                .unwrap_or(0.0);
                            format!("{:.4}", p)
                        })
                        .collect();
                    let best = posts
                        .iter()
                        .max_by(|a, b| a.gp.total_cmp(&b.gp))
                        .copied()
                        .unwrap();
                    let gt = match (best.hap1_allele, best.hap2_allele, best.phase_set_id.as_ref())
                    {
                        (Some(h1), Some(h2), Some(_)) if best.phase_prob >= 0.5 => {
                            format!("{}|{}", h1, h2)
                        }
                        (Some(h1), Some(h2), _) => format!("{}/{}", h1, h2),
                        _ => match best.dosage {
                            0 => "0/0".to_string(),
                            1 => "0/1".to_string(),
                            _ => "1/1".to_string(),
                        },
                    };
                    let ps = best
                        .phase_set_id
                        .as_deref()
                        .map(|s| phase_set_to_int(s).to_string())
                        .unwrap_or_else(|| ".".to_string());
                    (
                        gt,
                        gp_vals.join(","),
                        format!("{:.4}", best.dosage_ds),
                        format!("{}", best.gq.round() as i64),
                        ps,
                    )
                } else {
                    (
                        "./.".to_string(),
                        ".".to_string(),
                        ".".to_string(),
                        ".".to_string(),
                        ".".to_string(),
                    )
                };

            write!(
                writer,
                "\t{}:{}:{}:{}:{}:{}",
                gt_str, gl_str, gp_str, ds_str, gq_str, ps_str
            )?;
        }
        writeln!(writer)?;
    }

    // Structural variants from rearrangements
    for sv in rearrangements {
        let pos = (sv.tskit_left.round() as u64).max(1);
        let end = (sv.tskit_right.round() as u64).max(pos + 1);
        let svlen = (end - pos) as i64;
        let (svtype, alt, signed_len) = match sv.event_type {
            RearrangementType::Inversion => ("INV", "<INV>", svlen),
            RearrangementType::Insertion => ("INS", "<INS>", svlen),
            RearrangementType::Deletion => ("DEL", "<DEL>", -svlen),
            RearrangementType::Duplication => ("DUP", "<DUP>", svlen),
            RearrangementType::Translocation | RearrangementType::GeneConversion => {
                ("BND", "<BND>", svlen)
            }
        };
        let qual = (sv.post_support * 100.0).round() as u64;
        write!(
            writer,
            "{}\t{}\t{}\tN\t{}\t{}\tPASS\tSVTYPE={};END={};SVLEN={}\tGT",
            default_sv_chrom, pos, sv.event_id, alt, qual, svtype, end, signed_len
        )?;
        for _ in individuals {
            write!(writer, "\t./.")?;
        }
        writeln!(writer)?;
    }

    writer.finish()?;
    Ok(())
}

/// Bulk GFA v1.1 macro-synteny exporter (`H`, `S`, `L`, `P` records).
pub fn export_gfa(
    path: impl AsRef<Path>,
    segments: &[SegmentRecord],
    adjacencies: &[AdjacencyRecord],
    segment_states: &[SegmentStateRecord],
) -> Result<()> {
    let path = path.as_ref();
    ensure_parent(path)?;
    let mut w = BufWriter::new(File::create(path)?);

    writeln!(w, "H\tVN:Z:1.1")?;

    let mut segs: Vec<&SegmentRecord> = segments.iter().collect();
    segs.sort_by(|a, b| a.tskit_left.total_cmp(&b.tskit_left));
    for s in segs {
        let len_bp = ((s.tskit_right - s.tskit_left).round() as u64).max(1);
        writeln!(
            w,
            "S\t{}\t*\tLN:i:{}\tCL:Z:{}\tLB:Z:{}",
            s.stable_uid,
            len_bp,
            s.segment_class.as_str(),
            s.segment_label
        )?;
    }

    for adj in adjacencies {
        let from_orient = match adj.ext_a {
            Extremity::Tail => '+',
            Extremity::Head => '-',
        };
        let to_orient = match adj.ext_b {
            Extremity::Head => '+',
            Extremity::Tail => '-',
        };
        writeln!(
            w,
            "L\t{}\t{}\t{}\t{}\t0M\tAC:Z:{}\tDS:i:{}\tPS:f:{:.4}",
            adj.seg_a,
            from_orient,
            adj.seg_b,
            to_orient,
            adj.adjacency_class.as_str(),
            adj.dark_span_len_bp,
            adj.post_support
        )?;
    }

    // Paths per haplotype from present SegmentStateRecords
    let mut paths_by_hap: BTreeMap<&str, Vec<&SegmentStateRecord>> = BTreeMap::new();
    for st in segment_states {
        if st.z_present > 0 {
            paths_by_hap
                .entry(st.haplotype_id.as_str())
                .or_default()
                .push(st);
        }
    }
    for (hap_id, mut entries) in paths_by_hap {
        entries.sort_by_key(|e| (e.order_rank, e.copy_index));
        let seg_list: Vec<String> = entries
            .iter()
            .map(|e| {
                let sign = if e.orientation < 0 { '-' } else { '+' };
                format!("{}{}", e.stable_uid, sign)
            })
            .collect();
        let overlaps: Vec<&str> = vec!["0M"; seg_list.len().saturating_sub(1)];
        writeln!(
            w,
            "P\t{}\t{}\t{}",
            hap_id,
            seg_list.join(","),
            if overlaps.is_empty() {
                "*".to_string()
            } else {
                overlaps.join(",")
            }
        )?;
    }

    w.flush()?;
    Ok(())
}

/// Bulk PLINK2 / GWAS exporter writing `<prefix>.pvar`, `<prefix>.psam`,
/// `<prefix>.dosage.tsv`, `<prefix>.grm.id`, `<prefix>.grm.bin`, and `<prefix>.grm.N.bin`.
pub fn export_plink2_gwas(
    out_prefix: impl AsRef<Path>,
    markers: &[MarkerRecord],
    alleles: &[AlleleRecord],
    posteriors: &[GenotypePosteriorRecord],
    individuals: &[IndividualId],
) -> Result<()> {
    let prefix = out_prefix.as_ref();
    ensure_parent(prefix)?;
    let base = prefix.to_string_lossy();

    let pvar_path = format!("{}.pvar", base);
    let psam_path = format!("{}.psam", base);
    let dosage_path = format!("{}.dosage.tsv", base);
    let grm_id_path = format!("{}.grm.id", base);
    let grm_bin_path = format!("{}.grm.bin", base);
    let grm_n_path = format!("{}.grm.N.bin", base);

    let mut alleles_by_marker: HashMap<&MarkerId, Vec<&AlleleRecord>> = HashMap::new();
    for a in alleles {
        alleles_by_marker.entry(&a.marker_id).or_default().push(a);
    }

    let mut sorted_markers: Vec<&MarkerRecord> = markers.iter().collect();
    sorted_markers.sort_by(|a, b| {
        a.ref_chrom
            .cmp(&b.ref_chrom)
            .then_with(|| a.ref_pos.cmp(&b.ref_pos))
            .then_with(|| a.marker_id.cmp(&b.marker_id))
    });

    // .pvar
    {
        let mut w = BufWriter::new(File::create(&pvar_path)?);
        writeln!(w, "#CHROM\tPOS\tID\tREF\tALT")?;
        for m in &sorted_markers {
            let (r, a) = if let Some(al) = alleles_by_marker.get(&m.marker_id) {
                let ref_s = al
                    .iter()
                    .find(|x| x.is_reference)
                    .or_else(|| al.first())
                    .map(|x| x.sequence.clone())
                    .unwrap_or_else(|| "N".into());
                let alts: Vec<String> = al
                    .iter()
                    .filter(|x| !x.is_reference && x.sequence != ref_s)
                    .map(|x| x.sequence.clone())
                    .collect();
                (
                    ref_s,
                    if alts.is_empty() {
                        ".".into()
                    } else {
                        alts.join(",")
                    },
                )
            } else {
                ("N".into(), ".".into())
            };
            writeln!(w, "{}\t{}\t{}\t{}\t{}", m.ref_chrom, m.ref_pos.max(1), m.marker_id, r, a)?;
        }
        w.flush()?;
    }

    // .psam + .grm.id
    {
        let mut psam = BufWriter::new(File::create(&psam_path)?);
        let mut grm_id = BufWriter::new(File::create(&grm_id_path)?);
        writeln!(psam, "#FID\tIID\tSEX")?;
        for ind in individuals {
            writeln!(psam, "0\t{}\tNA", ind)?;
            writeln!(grm_id, "0\t{}", ind)?;
        }
        psam.flush()?;
        grm_id.flush()?;
    }

    // Build dosage matrix (markers x individuals)
    let mut ds_map: HashMap<(&MarkerId, &IndividualId), f64> = HashMap::new();
    for p in posteriors {
        ensure!(
            p.dosage_ds.is_finite(),
            "non-finite dosage_ds for {} / {}",
            p.marker_id,
            p.individual_id
        );
        ds_map.insert((&p.marker_id, &p.individual_id), p.dosage_ds);
    }

    let n_ind = individuals.len();
    let mut matrix: Vec<Vec<Option<f64>>> = Vec::with_capacity(sorted_markers.len());
    {
        let mut dw = BufWriter::new(File::create(&dosage_path)?);
        write!(dw, "MARKER_ID\tSTABLE_UID")?;
        for ind in individuals {
            write!(dw, "\t{}", ind)?;
        }
        writeln!(dw)?;
        for m in &sorted_markers {
            write!(dw, "{}\t{}", m.marker_id, m.stable_uid)?;
            let mut row = Vec::with_capacity(n_ind);
            for ind in individuals {
                let val = ds_map.get(&(&m.marker_id, ind)).copied();
                row.push(val);
                match val {
                    Some(v) => write!(dw, "\t{:.6}", v)?,
                    None => write!(dw, "\tNA")?,
                }
            }
            writeln!(dw)?;
            matrix.push(row);
        }
        dw.flush()?;
    }

    // Compute VanRaden / GCTA-style lower-triangular GRM (f32)
    let total_pairs = n_ind * (n_ind + 1) / 2;
    let mut grm_sum = vec![0.0_f64; total_pairs];
    let mut grm_n = vec![0.0_f32; total_pairs];

    for row in &matrix {
        let obs: Vec<f64> = row.iter().flatten().copied().collect();
        if obs.is_empty() {
            continue;
        }
        let mean = obs.iter().sum::<f64>() / (obs.len() as f64);
        let p = (mean / 2.0).clamp(1e-4, 1.0 - 1e-4);
        let denom = 2.0 * p * (1.0 - p);

        let mut idx = 0usize;
        for i in 0..n_ind {
            for j in 0..=i {
                if let (Some(xi), Some(xj)) = (row[i], row[j]) {
                    grm_sum[idx] += ((xi - mean) * (xj - mean)) / denom;
                    grm_n[idx] += 1.0;
                }
                idx += 1;
            }
        }
    }

    let mut bin_w = BufWriter::new(File::create(&grm_bin_path)?);
    let mut n_w = BufWriter::new(File::create(&grm_n_path)?);
    for idx in 0..total_pairs {
        let val = if grm_n[idx] > 0.0 {
            (grm_sum[idx] / (grm_n[idx] as f64)) as f32
        } else {
            0.0_f32
        };
        bin_w.write_all(&val.to_le_bytes())?;
        n_w.write_all(&grm_n[idx].to_le_bytes())?;
    }
    bin_w.flush()?;
    n_w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrg_core::{
        AdjacencyClass, AlleleId, PolarizationSource, PriorFamily, SegmentClass, StableUid,
    };
    use flate2::read::GzDecoder;
    use noodles::vcf;
    use std::io::Read;
    use tempfile::tempdir;

    #[test]
    fn test_flat_writers_and_bulk_exporters() {
        let dir = tempdir().unwrap();

        // 1. Crosswalk PAF.gz
        let paf_path = dir.path().join("crosswalk.paf.gz");
        write_crosswalk_paf_gz(
            &paf_path,
            &[CrosswalkPafRecord {
                qname: StableUid::new("uid_seg_1"),
                qlen: 100,
                qstart: 0,
                qend: 100,
                strand: '+',
                tname: "chr1".into(),
                tlen: 1000,
                tstart: 10,
                tend: 110,
                nmatch: 99,
                alen: 100,
                mapq: 60,
                identity: 0.99,
                alignment_role: 'P',
                sa_tag: None,
            }],
        )
        .unwrap();
        let mut paf_txt = String::new();
        GzDecoder::new(File::open(&paf_path).unwrap())
            .read_to_string(&mut paf_txt)
            .unwrap();
        assert!(paf_txt.contains("uid_seg_1\t100\t0\t100\t+"));

        // 2. Consensus FASTA + FAI + AGP + BED
        let segs = vec![
            SegmentRecord {
                stable_uid: StableUid::new("uid_seg_1"),
                segment_label: "s1".into(),
                tskit_left: 0.0,
                tskit_right: 80.0,
                segment_class: SegmentClass::Colinear,
                knot_class: None,
                repeat_risk: 0.0,
                consensus_order: Some(0),
                group_id: Some("chr1".into()),
                asm_coord_primary: "chr1:0-80".into(),
            },
            SegmentRecord {
                stable_uid: StableUid::new("uid_knot_1"),
                segment_label: "k1".into(),
                tskit_left: 80.0,
                tskit_right: 100.0,
                segment_class: SegmentClass::Knot,
                knot_class: None,
                repeat_risk: 0.9,
                consensus_order: Some(1),
                group_id: Some("chr1".into()),
                asm_coord_primary: "chr1:80-100".into(),
            },
        ];
        write_consensus_fasta_and_agp(
            dir.path(),
            &[ConsensusContig {
                name: "chr1".into(),
                sequence: "ACGT".repeat(25),
            }],
            &segs,
        )
        .unwrap();
        assert!(dir.path().join("consensus.fa.gz").exists());
        assert!(dir.path().join("consensus.fa.gz.fai").exists());
        let agp = fs::read_to_string(dir.path().join("consensus.agp")).unwrap();
        assert!(agp.starts_with("##agp-version 2.1"));
        assert!(dir.path().join("consensus_segments.bed").exists());

        // 3. Rate map flat + rearrangements bedpe + summary TSVs
        write_rate_map_flat(
            dir.path(),
            "chr1",
            &[RateMapRecord {
                interval_id: "r1".into(),
                left: 0.0,
                right: 1000.0,
                interval_kind: "segment".into(),
                r0_cm_mb: 2.0,
                r0_sd: 0.1,
                delta_m0: 0.0,
                kappa_het: 1.0,
                eta_scale: 1.0,
                identifiability_r0_scale: arrg_core::IdentifiabilityStatus::Anchored,
                identifiability_kappa: arrg_core::IdentifiabilityStatus::Anchored,
            }],
        )
        .unwrap();
        assert!(dir.path().join("rate_map.hapmap.tsv").exists());
        assert!(dir.path().join("rate_map.bedgraph").exists());

        let rearrs = vec![RearrangementRecord {
            event_id: "inv1".into(),
            event_type: RearrangementType::Inversion,
            bp_cluster_id: "bp1".into(),
            tskit_left: 20.0,
            tskit_right: 80.0,
            branch_child_node: 0,
            branch_parent_node: 2,
            t_map_gen: 100.0,
            t_ci_low: 80.0,
            t_ci_high: 120.0,
            herbarium_min_age_bound: 50.0,
            post_support: 0.95,
            is_derived_polarized: Some(true),
            notes: "".into(),
        }];
        write_rearrangements_bedpe(dir.path().join("rearrangements.bedpe"), "chr1", &rearrs)
            .unwrap();

        let states = vec![SegmentStateRecord {
            haplotype_id: "ind1_h0".into(),
            individual_id: IndividualId::new("ind1"),
            stable_uid: StableUid::new("uid_seg_1"),
            copy_number: 1,
            z_present: 1,
            orientation: 1,
            copy_index: 0,
            contig: "chr1".into(),
            order_rank: 0,
            post_prob: 0.99,
        }];
        write_summary_tsvs(
            dir.path(),
            &states,
            &[ReliabilityGateRecord {
                individual_id: IndividualId::new("ind1"),
                stable_uid: None,
                delta_gate: 3.1,
                alpha_weight: 0.85,
                loo_ll_arrg: -10.0,
                loo_ll_null: -13.1,
                flagged_anomaly: false,
            }],
        )
        .unwrap();
        assert!(dir.path().join("karyotypes.tsv").exists());
        assert!(dir.path().join("qc_gates.tsv").exists());

        // 4. Bulk VCF.gz (BGZF + VCF v4.3 parsed back via noodles-vcf!)
        let markers = vec![MarkerRecord {
            marker_id: MarkerId::new("m1"),
            stable_uid: StableUid::new("uid_seg_1"),
            tskit_pos: 15.0,
            ref_chrom: "chr1".into(),
            ref_pos: 15,
            ancestral_allele: Some("A".into()),
            ancestral_prob_json: Some("[0.95,0.05]".into()),
            polarization_source: PolarizationSource::OutgroupMultiCtmcEbSfs,
            damage_confounded: false,
            is_structural_junction: false,
        }];
        let alleles = vec![
            AlleleRecord {
                allele_id: AlleleId::new("a0"),
                marker_id: MarkerId::new("m1"),
                allele_idx: 0,
                sequence: "A".into(),
                is_reference: true,
            },
            AlleleRecord {
                allele_id: AlleleId::new("a1"),
                marker_id: MarkerId::new("m1"),
                allele_idx: 1,
                sequence: "G".into(),
                is_reference: false,
            },
        ];
        let inds = vec![IndividualId::new("ind1"), IndividualId::new("ind2")];
        let gls = vec![
            GenotypeGlRecord {
                stable_uid: StableUid::new("uid_seg_1"),
                marker_id: MarkerId::new("m1"),
                individual_id: IndividualId::new("ind1"),
                dosage: 0,
                log_likelihood: -0.1,
            },
            GenotypeGlRecord {
                stable_uid: StableUid::new("uid_seg_1"),
                marker_id: MarkerId::new("m1"),
                individual_id: IndividualId::new("ind1"),
                dosage: 1,
                log_likelihood: -2.0,
            },
        ];
        let posts = vec![
            GenotypePosteriorRecord {
                stable_uid: StableUid::new("uid_seg_1"),
                marker_id: MarkerId::new("m1"),
                individual_id: IndividualId::new("ind1"),
                prior_family: PriorFamily::ArrgLs,
                dosage: 0,
                gp: 0.9,
                excl_prior: 0.8,
                dosage_ds: 0.1,
                gq: 30.0,
                hap1_allele: Some(0),
                hap2_allele: Some(0),
                phase_prob: 0.99,
                phase_set_id: Some("ps1".into()),
            },
            GenotypePosteriorRecord {
                stable_uid: StableUid::new("uid_seg_1"),
                marker_id: MarkerId::new("m1"),
                individual_id: IndividualId::new("ind2"),
                prior_family: PriorFamily::ArrgLs,
                dosage: 1,
                gp: 0.95,
                excl_prior: 0.5,
                dosage_ds: 1.0,
                gq: 35.0,
                hap1_allele: Some(0),
                hap2_allele: Some(1),
                phase_prob: 0.98,
                phase_set_id: Some("ps1".into()),
            },
        ];

        let vcf_path = dir.path().join("calls.vcf.gz");
        export_vcf_gz(&vcf_path, &markers, &alleles, &gls, &posts, &rearrs, &inds).unwrap();

        let bgzf_r = bgzf::Reader::new(File::open(&vcf_path).unwrap());
        let mut vcf_r = vcf::io::Reader::new(bgzf_r);
        let header = vcf_r.read_header().unwrap();
        let mut rec_count = 0usize;
        for rec in vcf_r.records() {
            let _rec = rec.unwrap();
            let _ = &header;
            rec_count += 1;
        }
        assert_eq!(rec_count, 2); // 1 SNP + 1 INV SV

        // 5. GFA v1.1
        let gfa_path = dir.path().join("macro.gfa");
        export_gfa(
            &gfa_path,
            &segs,
            &[AdjacencyRecord {
                adj_id: "adj1".into(),
                seg_a: StableUid::new("uid_seg_1"),
                ext_a: Extremity::Tail,
                seg_b: StableUid::new("uid_knot_1"),
                ext_b: Extremity::Head,
                adjacency_class: AdjacencyClass::DarkSpan,
                dark_span_len_bp: 20,
                dominant_knot_class: None,
                bp_cluster_id: "bp1".into(),
                karyotype_class: "colinear".into(),
                post_support: 0.99,
                is_derived_polarized: None,
            }],
            &states,
        )
        .unwrap();
        let gfa = fs::read_to_string(&gfa_path).unwrap();
        assert!(gfa.contains("H\tVN:Z:1.1"));
        assert!(gfa.contains("L\tuid_seg_1\t+\tuid_knot_1\t+\t0M"));
        assert!(gfa.contains("P\tind1_h0\tuid_seg_1+"));

        // 6. PLINK2 / GWAS
        let plink_prefix = dir.path().join("gwas/cohort");
        export_plink2_gwas(&plink_prefix, &markers, &alleles, &posts, &inds).unwrap();
        assert!(dir.path().join("gwas/cohort.pvar").exists());
        assert!(dir.path().join("gwas/cohort.psam").exists());
        assert!(dir.path().join("gwas/cohort.dosage.tsv").exists());
        let grm_bytes = fs::read(dir.path().join("gwas/cohort.grm.bin")).unwrap();
        // 2 individuals -> 2*3/2 = 3 f32 entries = 12 bytes
        assert_eq!(grm_bytes.len(), 12);
    }
}
