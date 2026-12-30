//! Bounded multi-threaded streaming pipeline fusing Fetch -> Trim -> Kraken2 Partition
//! -> dual sinks (zero-disk `CatalogStreamScanner` and/or compressed `.fq.zst` outputs).

use crate::fetch::{spawn_read_producer, InputSpec, ReadItem, ReadRecord};
use crate::kraken::{KrakenDb, PartitionPolicy, PartitionRouter, RouteDecision, TaxStats};
use crate::metadata::{resolve_preset, PresetKind, ResolvedPreset, SraRunMetadata};
use crate::trim::{ReadTrimmer, TrimConfig, TrimStats};
use anyhow::{Context, Result};
use arrg_core::LibraryId;
use arrg_kmer::{
    CatalogStreamScanner, FrozenCatalogDict, OrganellarRegistry, StreamCatalogSummary, StreamConfig,
};
use crossbeam_channel::bounded;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Full configuration for [`run_prep_pipeline`].
#[derive(Debug, Clone)]
pub struct PrepConfig {
    pub input: InputSpec,
    pub preset: PresetKind,
    pub trim_override: Option<TrimConfig>,
    pub enable_trim: bool,
    pub kraken_db: Option<PathBuf>,
    pub kraken_preload: bool,
    pub partition_policy: PartitionPolicy,
    pub out_endogenous: Option<PathBuf>,
    pub out_endogenous_r2: Option<PathBuf>,
    pub partition_outputs: HashMap<String, PathBuf>,
    pub kreport_path: Option<PathBuf>,
    pub qc_json_path: Option<PathBuf>,
    pub library_id: String,
    pub batch_size: usize,
    pub channel_depth: usize,
    pub threads: Option<usize>,
    pub min_base_q_arrg: u8,
}

impl Default for PrepConfig {
    fn default() -> Self {
        Self {
            input: InputSpec::Local {
                r1: PathBuf::from("-"),
                r2: None,
                interleaved: false,
            },
            preset: PresetKind::Auto,
            trim_override: None,
            enable_trim: true,
            kraken_db: None,
            kraken_preload: false,
            partition_policy: PartitionPolicy::default(),
            out_endogenous: None,
            out_endogenous_r2: None,
            partition_outputs: HashMap::new(),
            kreport_path: None,
            qc_json_path: None,
            library_id: "lib_0".to_string(),
            batch_size: 2048,
            channel_depth: 16,
            threads: None,
            min_base_q_arrg: 0,
        }
    }
}

/// Summary JSON emitted by [`run_prep_pipeline`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrepSummary {
    pub metadata: Option<SraRunMetadata>,
    pub resolved_preset: ResolvedPreset,
    pub trim_stats: TrimStats,
    pub tax_enabled: bool,
    pub tax_total_items: u64,
    pub tax_classified_items: u64,
    pub tax_endogenous_items: u64,
    pub tax_contaminant_items: u64,
    pub contam_rate: f64,
    pub partition_counts: HashMap<String, u64>,
    pub elapsed_secs: f64,
    pub items_per_sec: f64,
}

/// Execute the streaming pipeline with optional zero-disk direct handoff into `CatalogStreamScanner`.
pub fn run_prep_pipeline(
    config: &PrepConfig,
    direct_argg: Option<(&FrozenCatalogDict, StreamConfig, Option<&OrganellarRegistry>)>,
) -> Result<(PrepSummary, Option<StreamCatalogSummary>)> {
    let start = Instant::now();

    if let Some(t) = config.threads {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(t).build_global();
    }

    let (tx, rx) = bounded::<Result<Vec<ReadItem>>>(config.channel_depth.max(2));
    let (meta, producer_handle) =
        spawn_read_producer(config.input.clone(), config.batch_size.max(64), tx);

    let mut resolved = resolve_preset(meta.as_ref(), config.preset);
    if let Some(ref ov) = config.trim_override {
        resolved.trim = ov.clone();
        resolved.preset = ov.preset;
    }

    let trimmer = if config.enable_trim {
        Some(ReadTrimmer::new(resolved.trim.clone())?)
    } else {
        None
    };

    let kraken_db = match config.kraken_db {
        Some(ref dir) => Some(KrakenDb::open(dir, config.kraken_preload)?),
        None => None,
    };
    let router = kraken_db
        .as_ref()
        .map(|db| PartitionRouter::build(db, &config.partition_policy));

    let mut endo_w1: Option<Box<dyn Write>> = match config.out_endogenous {
        Some(ref p) => Some(open_fastq_writer(p)?),
        None => None,
    };
    let mut endo_w2: Option<Box<dyn Write>> = match config.out_endogenous_r2 {
        Some(ref p) => Some(open_fastq_writer(p)?),
        None => None,
    };
    let mut part_writers: HashMap<String, Box<dyn Write>> = HashMap::new();
    for (name, path) in &config.partition_outputs {
        part_writers.insert(name.clone(), open_fastq_writer(path)?);
    }

    let mut total_trim = TrimStats::default();
    let mut total_tax = TaxStats::new(kraken_db.as_ref().map(|d| d.taxo.node_count()).unwrap_or(0));
    let mut total_scanner = match direct_argg {
        Some((dict, ref sc_cfg, _)) => Some(CatalogStreamScanner::new(dict, sc_cfg.clone())?),
        None => None,
    };

    let write_endo = endo_w1.is_some();
    let write_parts = !part_writers.is_empty();
    let part_names: std::collections::HashSet<String> = part_writers.keys().cloned().collect();
    let min_q = config.min_base_q_arrg;

    for batch_res in rx {
        let batch = batch_res?;
        let chunk_size = (batch.len() / rayon::current_num_threads().max(1)).max(64);
        let chunks: Vec<&[ReadItem]> = batch.chunks(chunk_size).collect();

        let partial: Vec<Result<ChunkOutput>> = chunks
            .into_par_iter()
            .map(|slice| {
                let mut t_stats = TrimStats::default();
                let mut tax_stats = TaxStats::new(
                    kraken_db.as_ref().map(|d| d.taxo.node_count()).unwrap_or(0),
                );
                let mut local_scan = match direct_argg {
                    Some((dict, ref sc_cfg, _)) => {
                        Some(CatalogStreamScanner::new(dict, sc_cfg.clone())?)
                    }
                    None => None,
                };
                let mut endo_out = if write_endo {
                    Vec::with_capacity(slice.len())
                } else {
                    Vec::new()
                };
                let mut part_out: Vec<(String, ReadItem)> = Vec::new();

                for item in slice {
                    let clean_items = if let Some(ref tr) = trimmer {
                        tr.process_item(item.clone(), &mut t_stats)
                    } else {
                        t_stats.input_items += 1;
                        t_stats.output_items += 1;
                        match item {
                            ReadItem::Single(r) => {
                                t_stats.input_bases += r.seq.len() as u64;
                                t_stats.output_bases += r.seq.len() as u64;
                            }
                            ReadItem::Paired(a, b) => {
                                let bsum = (a.seq.len() + b.seq.len()) as u64;
                                t_stats.input_bases += bsum;
                                t_stats.output_bases += bsum;
                            }
                        }
                        vec![item.clone()]
                    };

                    for c_item in clean_items {
                        let decision = if let (Some(ref db), Some(ref rtr)) = (&kraken_db, &router) {
                            let cls = db.classify_item(
                                &c_item,
                                config.partition_policy.confidence,
                                config.partition_policy.min_hit_groups,
                            );
                            let dec = rtr.route(db, &cls);
                            tax_stats.record(&cls, &dec);
                            dec
                        } else {
                            RouteDecision::Endogenous
                        };

                        match decision {
                            RouteDecision::Endogenous => {
                                if let Some(ref mut sc) = local_scan {
                                    match &c_item {
                                        ReadItem::Single(r) => {
                                            sc.process_read_with_qual(&r.seq, &r.qual, min_q);
                                        }
                                        ReadItem::Paired(r1, r2) => {
                                            sc.process_read_with_qual(&r1.seq, &r1.qual, min_q);
                                            sc.process_read_with_qual(&r2.seq, &r2.qual, min_q);
                                        }
                                    }
                                }
                                if write_endo {
                                    endo_out.push(c_item);
                                }
                            }
                            RouteDecision::Partition(name) => {
                                if write_parts && part_names.contains(name.as_str()) {
                                    part_out.push((name, c_item));
                                }
                            }
                            RouteDecision::DiscardContaminant => {}
                        }
                    }
                }

                Ok(ChunkOutput {
                    trim: t_stats,
                    tax: tax_stats,
                    scanner: local_scan,
                    endo_out,
                    part_out,
                })
            })
            .collect();

        for ch_res in partial {
            let ch = ch_res?;
            total_trim.merge(&ch.trim);
            total_tax.merge(&ch.tax);
            if let (Some(ref mut dst), Some(src)) = (&mut total_scanner, ch.scanner) {
                dst.merge(src);
            }
            if let Some(ref mut w1) = endo_w1 {
                for item in ch.endo_out {
                    match item {
                        ReadItem::Single(r) => write_fastq_rec(w1, &r)?,
                        ReadItem::Paired(r1, r2) => {
                            write_fastq_rec(w1, &r1)?;
                            if let Some(ref mut w2) = endo_w2 {
                                write_fastq_rec(w2, &r2)?;
                            } else {
                                write_fastq_rec(w1, &r2)?;
                            }
                        }
                    }
                }
            }
            for (name, item) in ch.part_out {
                if let Some(w) = part_writers.get_mut(&name) {
                    match item {
                        ReadItem::Single(r) => write_fastq_rec(w, &r)?,
                        ReadItem::Paired(r1, r2) => {
                            write_fastq_rec(w, &r1)?;
                            write_fastq_rec(w, &r2)?;
                        }
                    }
                }
            }
        }
    }

    // Join producer thread and surface any I/O error
    match producer_handle.join() {
        Ok(Ok(())) => {}
        Ok(Err(e)) => return Err(e),
        Err(_) => anyhow::bail!("read producer thread panicked"),
    }

    if let Some(mut w) = endo_w1 {
        w.flush()?;
    }
    if let Some(mut w) = endo_w2 {
        w.flush()?;
    }
    for (_, mut w) in part_writers {
        w.flush()?;
    }

    if let (Some(ref kpath), Some(ref db)) = (&config.kreport_path, &kraken_db) {
        if let Some(parent) = kpath.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let mut f = BufWriter::new(File::create(kpath)?);
        db.taxo
            .write_kreport(&total_tax.direct_counts, total_tax.total_items, &mut f)?;
        f.flush()?;
    }

    let elapsed = start.elapsed().as_secs_f64().max(1e-6);
    let contam_rate = if total_tax.total_items > 0 {
        total_tax.contaminant_items as f64 / total_tax.total_items as f64
    } else {
        0.0
    };

    let summary = PrepSummary {
        metadata: meta,
        resolved_preset: resolved,
        items_per_sec: total_trim.input_items as f64 / elapsed,
        trim_stats: total_trim,
        tax_enabled: kraken_db.is_some(),
        tax_total_items: total_tax.total_items,
        tax_classified_items: total_tax.classified_items,
        tax_endogenous_items: total_tax.endogenous_items,
        tax_contaminant_items: total_tax.contaminant_items,
        contam_rate,
        partition_counts: total_tax.partition_counts,
        elapsed_secs: elapsed,
    };

    if let Some(ref qpath) = config.qc_json_path {
        if let Some(parent) = qpath.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        std::fs::write(qpath, serde_json::to_string_pretty(&summary)?)?;
    }

    let arrg_summary = match (total_scanner, direct_argg) {
        (Some(sc), Some((_, _, org_reg))) => {
            Some(sc.finish(LibraryId::new(config.library_id.clone()), org_reg))
        }
        _ => None,
    };

    Ok((summary, arrg_summary))
}

struct ChunkOutput<'a> {
    trim: TrimStats,
    tax: TaxStats,
    scanner: Option<CatalogStreamScanner<'a>>,
    endo_out: Vec<ReadItem>,
    part_out: Vec<(String, ReadItem)>,
}

fn open_fastq_writer(path: &Path) -> Result<Box<dyn Write>> {
    if path == Path::new("-") {
        return Ok(Box::new(BufWriter::with_capacity(128 * 1024, std::io::stdout())));
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let file = File::create(path)
        .with_context(|| format!("failed to create output '{}'", path.display()))?;
    let name = path
        .file_name()
        .and_then(|n| n.to_str())
        .map(|s| s.to_ascii_lowercase())
        .unwrap_or_default();
    if name.ends_with(".zst") || name.ends_with(".zstd") {
        let enc = zstd::stream::write::Encoder::new(BufWriter::with_capacity(128 * 1024, file), 3)?
            .auto_finish();
        Ok(Box::new(enc))
    } else if name.ends_with(".gz") || name.ends_with(".bgz") {
        let enc = GzEncoder::new(BufWriter::with_capacity(128 * 1024, file), Compression::fast());
        Ok(Box::new(enc))
    } else {
        Ok(Box::new(BufWriter::with_capacity(128 * 1024, file)))
    }
}

#[inline]
fn write_fastq_rec(w: &mut Box<dyn Write>, r: &ReadRecord) -> Result<()> {
    w.write_all(b"@")?;
    w.write_all(&r.id)?;
    w.write_all(b"\n")?;
    w.write_all(&r.seq)?;
    w.write_all(b"\n+\n")?;
    if r.qual.len() == r.seq.len() {
        w.write_all(&r.qual)?;
    } else {
        w.write_all(&vec![b'I'; r.seq.len()])?;
    }
    w.write_all(b"\n")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kraken::{write_synthetic_k2db, PartitionRule};
    use arrg_kmer::{KmerIterU64, SlotPayload, IS_CORE_ANCHOR};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn random_dna(rng: &mut ChaCha8Rng, len: usize) -> Vec<u8> {
        const B: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| B[rng.random_range(0..4)]).collect()
    }

    #[test]
    fn test_pipeline_zero_disk_to_scanner_and_zst_partition() {
        let mut rng = ChaCha8Rng::seed_from_u64(606);
        let endo = random_dna(&mut rng, 120);
        let viral = random_dna(&mut rng, 120);

        let dir = tempfile::tempdir().unwrap();
        let db_dir = dir.path().join("k2");
        write_synthetic_k2db(&db_dir, 25, 21, &[(viral.clone(), 2)]).unwrap();

        let fq_in = dir.path().join("in.fq");
        let mut f = File::create(&fq_in).unwrap();
        for i in 0..10 {
            writeln!(f, "@e{i}\n{}\n+\n{}", std::str::from_utf8(&endo).unwrap(), "I".repeat(120)).unwrap();
        }
        for i in 0..5 {
            writeln!(f, "@v{i}\n{}\n+\n{}", std::str::from_utf8(&viral).unwrap(), "I".repeat(120)).unwrap();
        }
        drop(f);

        let mut map = HashMap::new();
        for h in KmerIterU64::new(&endo, 19) {
            map.insert(h.canonical, SlotPayload::new(0, 0, 0, IS_CORE_ANCHOR));
        }
        let entries: Vec<(u64, SlotPayload)> = map.into_iter().collect();
        let dict = FrozenCatalogDict::build(19, &entries).unwrap();

        let endo_out = dir.path().join("endo.fq.zst");
        let vir_out = dir.path().join("vir.fq.zst");
        let kreport = dir.path().join("run.kreport.tsv");
        let qc = dir.path().join("run.qc.json");

        let mut part_outputs = HashMap::new();
        part_outputs.insert("viruses".to_string(), vir_out.clone());
        let policy = PartitionPolicy {
            rules: vec![PartitionRule {
                name: "viruses".to_string(),
                external_taxids: vec![10239],
            }],
            ..Default::default()
        };

        let cfg = PrepConfig {
            input: InputSpec::Local {
                r1: fq_in,
                r2: None,
                interleaved: false,
            },
            preset: PresetKind::WgsModern,
            kraken_db: Some(db_dir),
            partition_policy: policy,
            out_endogenous: Some(endo_out.clone()),
            partition_outputs: part_outputs,
            kreport_path: Some(kreport.clone()),
            qc_json_path: Some(qc.clone()),
            library_id: "lib_test".to_string(),
            ..Default::default()
        };

        let (summary, arrg_sum) = run_prep_pipeline(&cfg, Some((&dict, StreamConfig::default(), None))).unwrap();
        let arrg_sum = arrg_sum.unwrap();

        assert_eq!(summary.tax_total_items, 15);
        assert_eq!(summary.tax_endogenous_items, 10);
        assert_eq!(summary.tax_contaminant_items, 5);
        assert!((summary.contam_rate - 1.0 / 3.0).abs() < 1e-6);
        assert_eq!(arrg_sum.total_reads, 10);
        assert!(endo_out.exists() && endo_out.metadata().unwrap().len() > 0);
        assert!(vir_out.exists() && vir_out.metadata().unwrap().len() > 0);
        assert!(kreport.exists());
        assert!(qc.exists());
    }
}
