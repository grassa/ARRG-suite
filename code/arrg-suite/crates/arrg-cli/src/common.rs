use anyhow::{bail, Context, Result};
use arrg_core::{
    CrosswalkPafRecord, GenotypeGlRecord, IndividualId, IndividualRecord, MarkerId,
    PriorFamily, RateMapRecord, SampleId, SampleRecord, SegmentRecord,
};
use arrg_kmer::{FastxReader, OrganellarRegistry};
use arrg_rmap::ExternalGeneticBin;
use arrg_store::RegistryDb;
use arrg_tree::{BlockTreeResult, CohortHaplotypeSpec};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

/// Cached catalog metadata stored alongside `catalog.mphf` (compatible with `arrg-epoch`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CatalogMetadataCache {
    pub kmer_k: u8,
    pub graph_version_id: String,
    pub catalog_release_id: String,
    pub marker_to_locus_id: HashMap<MarkerId, u32>,
    pub contig_sequences: Vec<(String, String)>,
    pub crosswalk_paf: Vec<CrosswalkPafRecord>,
    pub organellar_registry: Option<OrganellarRegistry>,
}

/// Cached per-block trees stored in `<workspace>/block_trees_cache.json`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct BlockTreesCache {
    pub trees: BTreeMap<arrg_core::StableUid, BlockTreeResult>,
}

pub fn find_or_default_registry(ws: &Path) -> PathBuf {
    for name in ["registry.sqlite", "registry.db", "arrg_registry.sqlite"] {
        let p = ws.join(name);
        if p.exists() {
            return p;
        }
    }
    ws.join("registry.sqlite")
}

pub fn open_registry(ws: &Path) -> Result<RegistryDb> {
    let p = find_or_default_registry(ws);
    RegistryDb::open(&p).with_context(|| format!("failed to open RegistryDb at {}", p.display()))
}

pub fn load_fastx_sequences(path: &Path) -> Result<Vec<Vec<u8>>> {
    if !path.exists() {
        bail!("sequence file '{}' does not exist", path.display());
    }
    let mut reader = FastxReader::open(path)?;
    let mut seqs = Vec::new();
    let mut seq = Vec::new();
    let mut qual = Vec::new();
    while reader.next_read(&mut seq, &mut qual)? {
        if !seq.is_empty() {
            seqs.push(seq.clone());
        }
    }
    Ok(seqs)
}

pub fn parse_prior_family(s: &str) -> Result<PriorFamily> {
    match s.trim().to_ascii_lowercase().as_str() {
        "arrg_ls" | "arrgls" | "ls" => Ok(PriorFamily::ArrgLs),
        "pop" | "population" => Ok(PriorFamily::Population),
        "flat" => Ok(PriorFamily::Flat),
        other => bail!("unknown prior family '{}' (expected arrg_ls, pop, or flat)", other),
    }
}

pub fn build_sample_ind_map<'a>(
    samples: &[SampleRecord],
    individuals: &'a [IndividualRecord],
) -> Result<HashMap<SampleId, &'a IndividualRecord>> {
    let by_ind: HashMap<&IndividualId, &IndividualRecord> = individuals
        .iter()
        .map(|i| (&i.individual_id, i))
        .collect();
    let mut out = HashMap::with_capacity(samples.len());
    for s in samples {
        let ind = *by_ind.get(&s.individual_id).ok_or_else(|| {
            anyhow::anyhow!(
                "sample '{}' references unknown individual '{}'",
                s.sample_id,
                s.individual_id
            )
        })?;
        out.insert(s.sample_id.clone(), ind);
    }
    Ok(out)
}

pub fn build_cohort_haplotype_specs(
    individuals: &[&IndividualRecord],
    samples: &[SampleRecord],
) -> Vec<CohortHaplotypeSpec> {
    let mut age_by_ind: HashMap<&IndividualId, f64> = HashMap::new();
    for s in samples {
        age_by_ind
            .entry(&s.individual_id)
            .and_modify(|a| {
                if s.collection_age_gen > *a {
                    *a = s.collection_age_gen;
                }
            })
            .or_insert(s.collection_age_gen);
    }
    let mut specs = Vec::new();
    for ind in individuals {
        let age = age_by_ind.get(&ind.individual_id).copied().unwrap_or(0.0);
        for h in 1..=ind.ploidy.max(1) {
            specs.push(CohortHaplotypeSpec {
                haplotype_id: format!("{}:H{}", ind.individual_id, h),
                individual_id: Some(ind.individual_id.as_str().to_string()),
                population: Some(ind.population.clone()),
                sample_age_gen: age,
                location: vec![0.0, 0.0],
            });
        }
    }
    specs
}

pub fn read_opt_parquet<T, F>(path: PathBuf, reader: F) -> Result<Vec<T>>
where
    F: FnOnce(PathBuf) -> Result<Vec<T>>,
{
    if path.exists() {
        reader(path)
    } else {
        Ok(Vec::new())
    }
}

pub fn default_rate_map_for_segments(segments: &[SegmentRecord]) -> Vec<RateMapRecord> {
    segments
        .iter()
        .map(|s| RateMapRecord {
            interval_id: format!("iv_{}", s.stable_uid),
            left: s.tskit_left,
            right: s.tskit_right,
            interval_kind: "segment".to_string(),
            r0_cm_mb: 1.0,
            r0_sd: 0.5,
            delta_m0: ((s.tskit_right - s.tskit_left).max(1.0)) * 1e-8,
            kappa_het: 1.0,
            eta_scale: 1.0,
            identifiability_r0_scale: arrg_core::IdentifiabilityStatus::PriorOnly,
            identifiability_kappa: arrg_core::IdentifiabilityStatus::PriorOnly,
        })
        .collect()
}

pub type BlockGlMap = HashMap<arrg_core::StableUid, HashMap<(MarkerId, IndividualId), Vec<f64>>>;

pub fn index_gls_by_block(gls: &[GenotypeGlRecord]) -> BlockGlMap {
    let mut grouped: HashMap<(arrg_core::StableUid, MarkerId, IndividualId), BTreeMap<u8, f64>> =
        HashMap::new();
    for g in gls {
        grouped
            .entry((
                g.stable_uid.clone(),
                g.marker_id.clone(),
                g.individual_id.clone(),
            ))
            .or_default()
            .insert(g.dosage, g.log_likelihood);
    }
    let mut out: BlockGlMap = HashMap::new();
    for ((uid, mid, iid), dos_map) in grouped {
        let max_d = dos_map.keys().copied().max().unwrap_or(2).max(2) as usize;
        let mut vec = vec![0.0_f64; max_d + 1];
        for (d, ll) in dos_map {
            vec[d as usize] = ll;
        }
        out.entry(uid).or_default().insert((mid, iid), vec);
    }
    out
}

pub fn normalize_simplex(raw: &[f64]) -> Vec<f64> {
    if raw.is_empty() {
        return Vec::new();
    }
    let clean: Vec<f64> = raw
        .iter()
        .map(|&v| if v.is_finite() && v > 0.0 { v } else { 0.0 })
        .collect();
    let s: f64 = clean.iter().sum();
    if s > 0.0 {
        clean.into_iter().map(|v| v / s).collect()
    } else {
        vec![1.0 / (raw.len() as f64); raw.len()]
    }
}

pub fn configure_threads(threads: Option<usize>) {
    if let Some(n) = threads {
        if n > 0 {
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build_global();
        }
    }
}

pub fn parse_genetic_map_tsv(path: &Path) -> Result<Vec<ExternalGeneticBin>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read genetic map TSV '{}'", path.display()))?;
    let mut lines = text.lines().filter(|l| {
        let t = l.trim();
        !t.is_empty() && !t.starts_with('#')
    });
    let Some(header_line) = lines.next() else {
        return Ok(Vec::new());
    };
    let headers: Vec<String> = header_line
        .split('\t')
        .map(|s| s.trim().to_ascii_lowercase())
        .collect();
    let col_idx = |names: &[&str]| -> Option<usize> {
        headers.iter().position(|h| names.contains(&h.as_str()))
    };

    let c_chrom = col_idx(&["chrom", "ref_chrom", "chromosome", "chr"]);
    let c_start = col_idx(&["start", "ref_start", "start_bp", "bin_start", "pos"]);
    let c_end = col_idx(&["end", "ref_end", "end_bp", "bin_end"]);
    let c_cm = col_idx(&["cm", "observed_cm", "map_cm", "delta_cm", "cm_est"]);
    let c_se = col_idx(&["se_cm", "se"]);
    let c_het = col_idx(&["is_heterokaryotypic", "heterokaryotypic", "het"]);
    let c_eta = col_idx(&["cross_eta", "eta"]);

    let mut out = Vec::new();
    for (row_idx, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        let get = |idx: Option<usize>| -> Option<&str> {
            idx.and_then(|i| cols.get(i)).map(|s| s.trim()).filter(|s| !s.is_empty())
        };
        let ref_chrom = get(c_chrom).unwrap_or("chr1").to_string();
        let ref_start: u64 = get(c_start)
            .ok_or_else(|| anyhow::anyhow!("genetic map row {} missing start column", row_idx + 1))?
            .parse()?;
        let ref_end: u64 = get(c_end)
            .map(|s| s.parse())
            .transpose()?
            .unwrap_or(ref_start + 1);
        let observed_cm: f64 = get(c_cm)
            .ok_or_else(|| anyhow::anyhow!("genetic map row {} missing cM column", row_idx + 1))?
            .parse()?;
        let se_cm: f64 = get(c_se).map(|s| s.parse()).transpose()?.unwrap_or(0.05);
        let is_heterokaryotypic = get(c_het)
            .map(|s| matches!(s.to_ascii_lowercase().as_str(), "1" | "true" | "yes"))
            .unwrap_or(false);
        let cross_eta: f64 = get(c_eta).map(|s| s.parse()).transpose()?.unwrap_or(1.0);
        if ref_end > ref_start {
            out.push(ExternalGeneticBin {
                ref_chrom,
                ref_start,
                ref_end,
                observed_cm,
                se_cm,
                is_heterokaryotypic,
                inversion_cluster_idx: if is_heterokaryotypic { Some(0) } else { None },
                cross_eta,
                eta_is_confounded: false,
            });
        }
    }
    Ok(out)
}
