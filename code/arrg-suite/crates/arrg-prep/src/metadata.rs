//! Remote SRA/ENA metadata retrieval and automatic front-end preset resolution.

use crate::fetch::ReadRecord;
use crate::trim::TrimConfig;
use anyhow::{bail, Context, Result};
use clap::ValueEnum;
use serde::{Deserialize, Serialize};
use std::time::Duration;

/// Direct download location returned by NCBI SDL v2 (`locate.ncbi.nlm.nih.gov`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct SdlLocation {
    pub service: String,
    pub link: String,
    pub file_type: String,
    pub name: String,
    pub size: Option<u64>,
}

/// Unified run metadata fetched from ENA Portal API and/or NCBI SDL v2.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SraRunMetadata {
    pub run_accession: String,
    pub experiment_accession: String,
    pub sample_accession: String,
    pub study_accession: String,
    pub scientific_name: String,
    pub tax_id: Option<u64>,
    pub instrument_platform: String,
    pub instrument_model: String,
    pub library_layout: String,
    pub library_strategy: String,
    pub library_source: String,
    pub library_selection: String,
    pub sample_title: String,
    pub description: String,
    pub collection_date: String,
    pub read_count: Option<u64>,
    pub base_count: Option<u64>,
    pub fastq_urls: Vec<String>,
    pub fastq_md5s: Vec<String>,
    pub fastq_bytes: Vec<u64>,
    pub submitted_urls: Vec<String>,
    pub sdl_urls: Vec<SdlLocation>,
}

impl SraRunMetadata {
    pub fn is_paired(&self) -> bool {
        self.library_layout.eq_ignore_ascii_case("PAIRED") || self.fastq_urls.len() >= 2
    }

    pub fn is_two_color_illumina(&self) -> bool {
        let model = self.instrument_model.to_ascii_lowercase();
        model.contains("novaseq")
            || model.contains("nextseq")
            || model.contains("miniseq")
            || model.contains("iseq")
    }
}

/// Supported front-end trimming & QC presets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum PresetKind {
    Auto,
    WgsModern,
    CaptureTarget,
    AncientHerbarium,
    PacbioHifi,
    OntLongread,
}

impl Default for PresetKind {
    fn default() -> Self {
        Self::Auto
    }
}

/// Fully resolved preset configuration with rationale string for QC logging.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResolvedPreset {
    pub preset: PresetKind,
    pub trim: TrimConfig,
    pub two_color_polyg: bool,
    pub rationale: String,
}

/// Fetch run metadata from ENA Portal API (primary) and NCBI SDL v2 (fallback/supplement).
pub fn fetch_run_metadata(accession: &str) -> Result<SraRunMetadata> {
    let acc = accession.trim();
    if acc.is_empty() {
        bail!("SRA/ENA accession must not be empty");
    }

    let agent = ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(15))
        .timeout_read(Duration::from_secs(30))
        .user_agent("arrg-prep/0.1")
        .build();

    let ena_fields = [
        "run_accession",
        "experiment_accession",
        "sample_accession",
        "study_accession",
        "scientific_name",
        "tax_id",
        "instrument_platform",
        "instrument_model",
        "library_layout",
        "library_strategy",
        "library_source",
        "library_selection",
        "sample_title",
        "description",
        "collection_date",
        "read_count",
        "base_count",
        "fastq_ftp",
        "fastq_md5",
        "fastq_bytes",
        "submitted_ftp",
    ]
    .join(",");

    let ena_url = format!(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields={ena_fields}&format=json"
    );

    let mut meta_opt: Option<SraRunMetadata> = None;
    let mut ena_err: Option<String> = None;

    match agent.get(&ena_url).call() {
        Ok(resp) => match resp.into_string() {
            Ok(body) => match parse_ena_json(&body) {
                Ok(m) => meta_opt = Some(m),
                Err(e) => ena_err = Some(format!("ENA parse error: {e}")),
            },
            Err(e) => ena_err = Some(format!("ENA body read error: {e}")),
        },
        Err(e) => ena_err = Some(format!("ENA request error: {e}")),
    }

    let needs_sdl = meta_opt
        .as_ref()
        .map(|m| m.fastq_urls.is_empty())
        .unwrap_or(true);

    if needs_sdl {
        let sdl_url = format!("https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={acc}");
        match agent.get(&sdl_url).call() {
            Ok(resp) => {
                if let Ok(body) = resp.into_string() {
                    if let Ok(sdl_locs) = parse_sdl_json(&body) {
                        if let Some(ref mut meta) = meta_opt {
                            meta.sdl_urls = sdl_locs;
                        } else {
                            meta_opt = Some(SraRunMetadata {
                                run_accession: acc.to_string(),
                                sdl_urls: sdl_locs,
                                ..Default::default()
                            });
                        }
                    }
                }
            }
            Err(e) => {
                if meta_opt.is_none() {
                    let prev = ena_err.unwrap_or_else(|| "no ENA data".to_string());
                    bail!("failed to fetch metadata for '{acc}' ({prev}; SDL error: {e})");
                }
            }
        }
    }

    meta_opt.with_context(|| {
        format!(
            "no metadata returned for accession '{acc}' ({})",
            ena_err.unwrap_or_else(|| "empty response".to_string())
        )
    })
}

fn json_str(v: &serde_json::Value, key: &str) -> String {
    v.get(key)
        .and_then(|x| {
            x.as_str()
                .map(|s| s.trim().to_string())
                .or_else(|| x.as_u64().map(|n| n.to_string()))
        })
        .unwrap_or_default()
}

fn json_u64(v: &serde_json::Value, key: &str) -> Option<u64> {
    v.get(key).and_then(|x| {
        x.as_u64()
            .or_else(|| x.as_str().and_then(|s| s.trim().parse::<u64>().ok()))
    })
}

fn split_semicolon(s: &str) -> Vec<String> {
    s.split(';')
        .map(str::trim)
        .filter(|t| !t.is_empty())
        .map(str::to_string)
        .collect()
}

fn normalize_ena_ftp_url(raw: &str) -> String {
    let trimmed = raw.trim();
    if trimmed.starts_with("https://") || trimmed.starts_with("http://") {
        trimmed.to_string()
    } else if let Some(rest) = trimmed.strip_prefix("ftp://") {
        format!("https://{rest}")
    } else {
        format!("https://{trimmed}")
    }
}

/// Pure parser for ENA Portal API `filereport?format=json` response body.
pub fn parse_ena_json(body: &str) -> Result<SraRunMetadata> {
    let parsed: serde_json::Value =
        serde_json::from_str(body).context("invalid ENA Portal API JSON")?;
    let arr = parsed
        .as_array()
        .context("ENA Portal API JSON expected an array")?;
    let row = arr
        .first()
        .context("ENA Portal API returned 0 matching runs")?;

    let fastq_urls = split_semicolon(&json_str(row, "fastq_ftp"))
        .into_iter()
        .map(|u| normalize_ena_ftp_url(&u))
        .collect();
    let submitted_urls = split_semicolon(&json_str(row, "submitted_ftp"))
        .into_iter()
        .map(|u| normalize_ena_ftp_url(&u))
        .collect();
    let fastq_md5s = split_semicolon(&json_str(row, "fastq_md5"));
    let fastq_bytes = split_semicolon(&json_str(row, "fastq_bytes"))
        .into_iter()
        .filter_map(|s| s.parse::<u64>().ok())
        .collect();

    Ok(SraRunMetadata {
        run_accession: json_str(row, "run_accession"),
        experiment_accession: json_str(row, "experiment_accession"),
        sample_accession: json_str(row, "sample_accession"),
        study_accession: json_str(row, "study_accession"),
        scientific_name: json_str(row, "scientific_name"),
        tax_id: json_u64(row, "tax_id"),
        instrument_platform: json_str(row, "instrument_platform"),
        instrument_model: json_str(row, "instrument_model"),
        library_layout: json_str(row, "library_layout"),
        library_strategy: json_str(row, "library_strategy"),
        library_source: json_str(row, "library_source"),
        library_selection: json_str(row, "library_selection"),
        sample_title: json_str(row, "sample_title"),
        description: json_str(row, "description"),
        collection_date: json_str(row, "collection_date"),
        read_count: json_u64(row, "read_count"),
        base_count: json_u64(row, "base_count"),
        fastq_urls,
        fastq_md5s,
        fastq_bytes,
        submitted_urls,
        sdl_urls: Vec::new(),
    })
}

/// Pure parser for NCBI SDL v2 JSON (`locate.ncbi.nlm.nih.gov/sdl/2/retrieve`).
pub fn parse_sdl_json(body: &str) -> Result<Vec<SdlLocation>> {
    let parsed: serde_json::Value =
        serde_json::from_str(body).context("invalid NCBI SDL v2 JSON")?;
    let mut locs = Vec::new();
    let Some(results) = parsed.get("result").and_then(|r| r.as_array()) else {
        return Ok(locs);
    };
    for res in results {
        let Some(files) = res.get("files").and_then(|f| f.as_array()) else {
            continue;
        };
        for f in files {
            let file_type = json_str(f, "type");
            let name = json_str(f, "name");
            let size = json_u64(f, "size");
            let Some(locations) = f.get("locations").and_then(|l| l.as_array()) else {
                continue;
            };
            for loc in locations {
                let link = json_str(loc, "link");
                if link.is_empty() {
                    continue;
                }
                let service = json_str(loc, "service");
                locs.push(SdlLocation {
                    service,
                    link,
                    file_type: file_type.clone(),
                    name: name.clone(),
                    size,
                });
            }
        }
    }
    Ok(locs)
}

fn parse_earliest_year(collection_date: &str) -> Option<i32> {
    let bytes = collection_date.as_bytes();
    let mut i = 0usize;
    while i + 4 <= bytes.len() {
        let slice = &bytes[i..i + 4];
        if slice.iter().all(|b| b.is_ascii_digit()) {
            let prev_digit = i > 0 && bytes[i - 1].is_ascii_digit();
            let next_digit = i + 4 < bytes.len() && bytes[i + 4].is_ascii_digit();
            if !prev_digit && !next_digit {
                if let Ok(year) = std::str::from_utf8(slice).unwrap_or("").parse::<i32>() {
                    if (1500..=2100).contains(&year) {
                        return Some(year);
                    }
                }
            }
        }
        i += 1;
    }
    None
}

/// Resolve the front-end [`TrimConfig`] from explicit preset choice and optional SRA/ENA metadata.
pub fn resolve_preset(meta: Option<&SraRunMetadata>, requested: PresetKind) -> ResolvedPreset {
    if requested != PresetKind::Auto {
        let mut trim = TrimConfig::for_preset(requested);
        let two_color = meta.map(|m| m.is_two_color_illumina()).unwrap_or(false);
        if two_color && matches!(requested, PresetKind::WgsModern | PresetKind::CaptureTarget | PresetKind::AncientHerbarium) {
            trim.trim_poly_g = true;
        }
        return ResolvedPreset {
            preset: requested,
            trim,
            two_color_polyg: two_color,
            rationale: format!("explicit preset {:?}{}", requested, if two_color { " + 2-color poly-G" } else { "" }),
        };
    }

    let Some(m) = meta else {
        return ResolvedPreset {
            preset: PresetKind::WgsModern,
            trim: TrimConfig::for_preset(PresetKind::WgsModern),
            two_color_polyg: false,
            rationale: "no metadata available; defaulting to WgsModern".to_string(),
        };
    };

    let plat = m.instrument_platform.to_ascii_uppercase();
    let model = m.instrument_model.to_ascii_lowercase();
    let strategy = m.library_strategy.to_ascii_lowercase();
    let selection = m.library_selection.to_ascii_lowercase();
    let text = format!(
        "{} {} {}",
        m.sample_title.to_ascii_lowercase(),
        m.description.to_ascii_lowercase(),
        selection
    );
    let two_color = m.is_two_color_illumina();

    let (chosen, reason) = if plat == "PACBIO_SMRT"
        || model.contains("sequel")
        || model.contains("revio")
        || model.contains("pacbio")
        || model.contains("rs ii")
    {
        (
            PresetKind::PacbioHifi,
            format!("platform={} model='{}'", m.instrument_platform, m.instrument_model),
        )
    } else if plat == "OXFORD_NANOPORE"
        || model.contains("minion")
        || model.contains("gridion")
        || model.contains("promethion")
        || model.contains("flongle")
    {
        (
            PresetKind::OntLongread,
            format!("platform={} model='{}'", m.instrument_platform, m.instrument_model),
        )
    } else if [
        "ancient",
        "adna",
        "herbarium",
        "museum",
        "historic",
        "holotype",
        "isotype",
        "archival",
    ]
    .iter()
    .any(|kw| text.contains(kw))
        || parse_earliest_year(&m.collection_date).map_or(false, |y| y < 1990)
    {
        let cue = if parse_earliest_year(&m.collection_date).map_or(false, |y| y < 1990) {
            format!("collection_date='{}' (<1990)", m.collection_date)
        } else {
            "ancient/herbarium cue in sample metadata".to_string()
        };
        (PresetKind::AncientHerbarium, cue)
    } else if [
        "wxs",
        "targeted-capture",
        "rad-seq",
        "amplicon",
        "hyb_capture",
    ]
    .contains(&strategy.as_str())
        || selection.contains("hybrid selection")
        || selection.contains("restriction digest")
    {
        (
            PresetKind::CaptureTarget,
            format!("library_strategy='{}' selection='{}'", m.library_strategy, m.library_selection),
        )
    } else {
        (
            PresetKind::WgsModern,
            format!("platform={} model='{}' strategy='{}'", m.instrument_platform, m.instrument_model, m.library_strategy),
        )
    };

    let mut trim = TrimConfig::for_preset(chosen);
    if two_color
        && matches!(
            chosen,
            PresetKind::WgsModern | PresetKind::CaptureTarget | PresetKind::AncientHerbarium
        )
    {
        trim.trim_poly_g = true;
    }

    ResolvedPreset {
        preset: chosen,
        trim,
        two_color_polyg: two_color,
        rationale: if two_color {
            format!("{reason}; enabled 2-color poly-G trimming")
        } else {
            reason
        },
    }
}

/// Infer a preset from a sample of local reads when no SRA/ENA metadata is available.
pub fn infer_preset_from_reads(sample: &[ReadRecord]) -> PresetKind {
    if sample.is_empty() {
        return PresetKind::WgsModern;
    }
    let mut lens: Vec<usize> = sample.iter().map(|r| r.seq.len()).collect();
    lens.sort_unstable();
    let median_len = lens[lens.len() / 2];

    if median_len < 1500 {
        return PresetKind::WgsModern;
    }

    let mut q_sum = 0u64;
    let mut q_cnt = 0u64;
    for r in sample {
        for &q in &r.qual {
            q_sum += q.saturating_sub(33) as u64;
            q_cnt += 1;
        }
    }
    let mean_q = if q_cnt > 0 {
        q_sum as f64 / q_cnt as f64
    } else {
        25.0
    };

    if mean_q >= 20.0 {
        PresetKind::PacbioHifi
    } else {
        PresetKind::OntLongread
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_ena_json_and_all_five_presets() {
        let sample_json = r#"[{
            "run_accession": "SRR1234567",
            "experiment_accession": "SRX123",
            "sample_accession": "SRS123",
            "study_accession": "SRP123",
            "scientific_name": "Cannabis sativa",
            "tax_id": "3483",
            "instrument_platform": "ILLUMINA",
            "instrument_model": "Illumina NovaSeq 6000",
            "library_layout": "PAIRED",
            "library_strategy": "WGS",
            "library_source": "GENOMIC",
            "library_selection": "RANDOM",
            "sample_title": "Modern cultivar leaf",
            "description": "Illumina WGS",
            "collection_date": "2023-06",
            "read_count": "10000000",
            "base_count": "3000000000",
            "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR1234567_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR1234567_2.fastq.gz",
            "fastq_md5": "aaa;bbb",
            "fastq_bytes": "100;200",
            "submitted_ftp": ""
        }]"#;
        let meta = parse_ena_json(sample_json).unwrap();
        assert_eq!(meta.run_accession, "SRR1234567");
        assert_eq!(meta.tax_id, Some(3483));
        assert_eq!(meta.fastq_urls.len(), 2);
        assert!(meta.fastq_urls[0].starts_with("https://ftp.sra.ebi.ac.uk/"));
        assert!(meta.is_paired());
        assert!(meta.is_two_color_illumina());

        let r_wgs = resolve_preset(Some(&meta), PresetKind::Auto);
        assert_eq!(r_wgs.preset, PresetKind::WgsModern);
        assert!(r_wgs.two_color_polyg);
        assert!(r_wgs.trim.trim_poly_g);

        let mut m_hifi = meta.clone();
        m_hifi.instrument_platform = "PACBIO_SMRT".into();
        m_hifi.instrument_model = "Sequel II".into();
        assert_eq!(resolve_preset(Some(&m_hifi), PresetKind::Auto).preset, PresetKind::PacbioHifi);

        let mut m_ont = meta.clone();
        m_ont.instrument_platform = "OXFORD_NANOPORE".into();
        m_ont.instrument_model = "PromethION".into();
        assert_eq!(resolve_preset(Some(&m_ont), PresetKind::Auto).preset, PresetKind::OntLongread);

        let mut m_anc = meta.clone();
        m_anc.sample_title = "1912 Herbarium voucher leaf".into();
        m_anc.collection_date = "1912".into();
        let r_anc = resolve_preset(Some(&m_anc), PresetKind::Auto);
        assert_eq!(r_anc.preset, PresetKind::AncientHerbarium);
        assert!(r_anc.trim.merge_pe_overlaps);
        assert!(!r_anc.trim.qtrim_5p && !r_anc.trim.qtrim_3p);

        let mut m_cap = meta.clone();
        m_cap.library_strategy = "WXS".into();
        assert_eq!(resolve_preset(Some(&m_cap), PresetKind::Auto).preset, PresetKind::CaptureTarget);
    }

    #[test]
    fn test_parse_sdl_json() {
        let sdl = r#"{
            "result": [{
                "bundle": "SRR999999",
                "files": [{
                    "type": "fastq",
                    "name": "SRR999999.fastq.gz",
                    "size": 12345,
                    "locations": [{
                        "service": "s3",
                        "link": "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR999999/SRR999999"
                    }]
                }]
            }]
        }"#;
        let locs = parse_sdl_json(sdl).unwrap();
        assert_eq!(locs.len(), 1);
        assert_eq!(locs[0].service, "s3");
        assert_eq!(locs[0].size, Some(12345));
    }

    #[test]
    fn test_infer_preset_from_reads() {
        let short = vec![ReadRecord {
            id: b"r1".to_vec(),
            seq: vec![b'A'; 150],
            qual: vec![b'I'; 150],
        }];
        assert_eq!(infer_preset_from_reads(&short), PresetKind::WgsModern);

        let hifi = vec![ReadRecord {
            id: b"r1".to_vec(),
            seq: vec![b'A'; 8000],
            qual: vec![b'I'; 8000],
        }];
        assert_eq!(infer_preset_from_reads(&hifi), PresetKind::PacbioHifi);

        let ont = vec![ReadRecord {
            id: b"r1".to_vec(),
            seq: vec![b'A'; 8000],
            qual: vec![b'0'; 8000], // Q=15
        }];
        assert_eq!(infer_preset_from_reads(&ont), PresetKind::OntLongread);
    }
}
