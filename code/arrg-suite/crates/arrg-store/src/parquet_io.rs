use anyhow::{bail, Context, Result};
use arrg_core::{
    AdjacencyClass, AdjacencyRecord, AlleleId, AlleleRecord, ColorPhaseOverlayRecord, EpochId,
    Extremity, GenotypeGlRecord, GenotypePosteriorRecord, IdentifiabilityStatus, IndividualId,
    KnotClass, KnotId, KnotRecord, LibraryEvidenceRecord, LibraryId, LineageRecord, MarkerId,
    MarkerLocusRecord, MarkerRecord, PolarizationSource, PriorFamily, RateMapRecord,
    RearrangementRecord, RearrangementType, ReliabilityGateRecord, SegmentAncestryRecord,
    SegmentClass, SegmentRecord, SegmentStateRecord, SignatureRecord, StableUid,
};
use arrow::array::{
    Array, ArrayRef, BooleanArray, Float64Array, Int32Array, Int8Array, StringArray, UInt16Array,
    UInt32Array, UInt64Array, UInt8Array,
};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn zstd_writer_props() -> Result<WriterProperties> {
    let level = ZstdLevel::try_new(3)?;
    Ok(WriterProperties::builder()
        .set_compression(Compression::ZSTD(level))
        .build())
}

pub fn write_batches_parquet(
    path: impl AsRef<Path>,
    schema: Arc<Schema>,
    batches: &[RecordBatch],
) -> Result<()> {
    let path = path.as_ref();
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent)?;
        }
    }
    let file = File::create(path)
        .with_context(|| format!("failed to create parquet file {}", path.display()))?;
    let props = zstd_writer_props()?;
    let mut writer = ArrowWriter::try_new(file, schema, Some(props))?;
    for batch in batches {
        writer.write(batch)?;
    }
    writer.close()?;
    Ok(())
}

pub fn read_batches_parquet(path: impl AsRef<Path>) -> Result<(Arc<Schema>, Vec<RecordBatch>)> {
    let path = path.as_ref();
    let file = File::open(path)
        .with_context(|| format!("failed to open parquet file {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let schema = builder.schema().clone();
    let reader = builder.build()?;
    let mut batches = Vec::new();
    for batch in reader {
        batches.push(batch?);
    }
    Ok((schema, batches))
}

fn col_as<'a, T: 'static>(batch: &'a RecordBatch, name: &str) -> Result<&'a T> {
    let idx = batch
        .schema()
        .index_of(name)
        .with_context(|| format!("missing column '{}'", name))?;
    batch
        .column(idx)
        .as_any()
        .downcast_ref::<T>()
        .with_context(|| format!("column '{}' has unexpected Arrow type", name))
}

fn req_str(arr: &StringArray, i: usize) -> String {
    arr.value(i).to_string()
}

fn opt_str(arr: &StringArray, i: usize) -> Option<String> {
    if arr.is_null(i) {
        None
    } else {
        Some(arr.value(i).to_string())
    }
}

fn opt_u32(arr: &UInt32Array, i: usize) -> Option<u32> {
    if arr.is_null(i) {
        None
    } else {
        Some(arr.value(i))
    }
}

fn opt_u16(arr: &UInt16Array, i: usize) -> Option<u16> {
    if arr.is_null(i) {
        None
    } else {
        Some(arr.value(i))
    }
}

fn opt_bool(arr: &BooleanArray, i: usize) -> Option<bool> {
    if arr.is_null(i) {
        None
    } else {
        Some(arr.value(i))
    }
}

fn parse_prior_family(s: &str) -> Result<PriorFamily> {
    match s {
        "flat" => Ok(PriorFamily::Flat),
        "pop" | "population" => Ok(PriorFamily::Population),
        "arrg_ls" => Ok(PriorFamily::ArrgLs),
        other => bail!("unknown PriorFamily '{}'", other),
    }
}

fn parse_identifiability(s: &str) -> Result<IdentifiabilityStatus> {
    match s {
        "ANCHORED" => Ok(IdentifiabilityStatus::Anchored),
        "CONFOUNDED_NE" => Ok(IdentifiabilityStatus::ConfoundedNe),
        "CONFOUNDED_ADM_TIME" => Ok(IdentifiabilityStatus::ConfoundedAdmTime),
        "PRIOR_ONLY" => Ok(IdentifiabilityStatus::PriorOnly),
        other => bail!("unknown IdentifiabilityStatus '{}'", other),
    }
}

pub trait ParquetRecord: Sized {
    fn arrow_schema() -> Arc<Schema>;
    fn to_record_batch(records: &[Self]) -> Result<RecordBatch>;
    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>>;
}

pub fn write_records<T: ParquetRecord>(path: impl AsRef<Path>, records: &[T]) -> Result<()> {
    let schema = T::arrow_schema();
    let batch = T::to_record_batch(records)?;
    write_batches_parquet(path, schema, &[batch])
}

pub fn read_records<T: ParquetRecord>(path: impl AsRef<Path>) -> Result<Vec<T>> {
    let (_schema, batches) = read_batches_parquet(path)?;
    let mut out = Vec::new();
    for b in &batches {
        out.extend(T::from_record_batch(b)?);
    }
    Ok(out)
}

// --- Workspace path helpers ---
pub fn markers_path(dir: &Path) -> PathBuf {
    dir.join("markers.parquet")
}
pub fn alleles_path(dir: &Path) -> PathBuf {
    dir.join("alleles.parquet")
}
pub fn signatures_path(dir: &Path) -> PathBuf {
    dir.join("signatures.parquet")
}
pub fn marker_loci_path(dir: &Path) -> PathBuf {
    dir.join("marker_loci.parquet")
}
pub fn knots_path(dir: &Path) -> PathBuf {
    dir.join("knots.parquet")
}
pub fn color_phase_overlay_path(dir: &Path) -> PathBuf {
    dir.join("color_phase_overlay.parquet")
}
pub fn segments_path(dir: &Path) -> PathBuf {
    dir.join("segments.parquet")
}
pub fn segment_states_path(dir: &Path) -> PathBuf {
    dir.join("segment_states.parquet")
}
pub fn adjacencies_path(dir: &Path) -> PathBuf {
    dir.join("adjacencies.parquet")
}
pub fn rearrangements_path(dir: &Path) -> PathBuf {
    dir.join("rearrangements.parquet")
}
pub fn segment_ancestry_path(dir: &Path) -> PathBuf {
    dir.join("segment_ancestry.parquet")
}
pub fn genotype_evidence_path(dir: &Path, lib_id: &LibraryId) -> PathBuf {
    dir.join("genotype_evidence")
        .join(format!("{}.parquet", lib_id.as_str()))
}
pub fn genotypes_gl_path(dir: &Path) -> PathBuf {
    dir.join("genotypes_gl.parquet")
}
pub fn posteriors_path(dir: &Path, family: PriorFamily) -> PathBuf {
    dir.join(format!("posteriors_{}.parquet", family.as_str()))
}
pub fn reliability_gates_path(dir: &Path) -> PathBuf {
    dir.join("reliability_gates.parquet")
}
pub fn rate_map_path(dir: &Path) -> PathBuf {
    dir.join("rate_map.parquet")
}
pub fn segment_lineage_path(dir: &Path) -> PathBuf {
    dir.join("segment_lineage.parquet")
}
pub fn marker_lineage_path(dir: &Path) -> PathBuf {
    dir.join("marker_lineage.parquet")
}

// --- Typed read/write helpers for all 18 files ---
pub fn write_markers(path: impl AsRef<Path>, records: &[MarkerRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_markers(path: impl AsRef<Path>) -> Result<Vec<MarkerRecord>> {
    read_records(path)
}

pub fn write_alleles(path: impl AsRef<Path>, records: &[AlleleRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_alleles(path: impl AsRef<Path>) -> Result<Vec<AlleleRecord>> {
    read_records(path)
}

pub fn write_signatures(path: impl AsRef<Path>, records: &[SignatureRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_signatures(path: impl AsRef<Path>) -> Result<Vec<SignatureRecord>> {
    read_records(path)
}

pub fn write_marker_loci(path: impl AsRef<Path>, records: &[MarkerLocusRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_marker_loci(path: impl AsRef<Path>) -> Result<Vec<MarkerLocusRecord>> {
    read_records(path)
}

pub fn write_knots(path: impl AsRef<Path>, records: &[KnotRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_knots(path: impl AsRef<Path>) -> Result<Vec<KnotRecord>> {
    read_records(path)
}

pub fn write_color_phase_overlay(
    path: impl AsRef<Path>,
    records: &[ColorPhaseOverlayRecord],
) -> Result<()> {
    write_records(path, records)
}
pub fn read_color_phase_overlay(path: impl AsRef<Path>) -> Result<Vec<ColorPhaseOverlayRecord>> {
    read_records(path)
}

pub fn write_segments(path: impl AsRef<Path>, records: &[SegmentRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_segments(path: impl AsRef<Path>) -> Result<Vec<SegmentRecord>> {
    read_records(path)
}

pub fn write_segment_states(path: impl AsRef<Path>, records: &[SegmentStateRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_segment_states(path: impl AsRef<Path>) -> Result<Vec<SegmentStateRecord>> {
    read_records(path)
}

pub fn write_adjacencies(path: impl AsRef<Path>, records: &[AdjacencyRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_adjacencies(path: impl AsRef<Path>) -> Result<Vec<AdjacencyRecord>> {
    read_records(path)
}

pub fn write_rearrangements(path: impl AsRef<Path>, records: &[RearrangementRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_rearrangements(path: impl AsRef<Path>) -> Result<Vec<RearrangementRecord>> {
    read_records(path)
}

pub fn write_segment_ancestry(
    path: impl AsRef<Path>,
    records: &[SegmentAncestryRecord],
) -> Result<()> {
    write_records(path, records)
}
pub fn read_segment_ancestry(path: impl AsRef<Path>) -> Result<Vec<SegmentAncestryRecord>> {
    read_records(path)
}

pub fn write_library_evidence(
    path: impl AsRef<Path>,
    records: &[LibraryEvidenceRecord],
) -> Result<()> {
    write_records(path, records)
}
pub fn read_library_evidence(path: impl AsRef<Path>) -> Result<Vec<LibraryEvidenceRecord>> {
    read_records(path)
}

pub fn write_genotypes_gl(path: impl AsRef<Path>, records: &[GenotypeGlRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_genotypes_gl(path: impl AsRef<Path>) -> Result<Vec<GenotypeGlRecord>> {
    read_records(path)
}

pub fn write_posteriors(path: impl AsRef<Path>, records: &[GenotypePosteriorRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_posteriors(path: impl AsRef<Path>) -> Result<Vec<GenotypePosteriorRecord>> {
    read_records(path)
}

pub fn write_reliability_gates(
    path: impl AsRef<Path>,
    records: &[ReliabilityGateRecord],
) -> Result<()> {
    write_records(path, records)
}
pub fn read_reliability_gates(path: impl AsRef<Path>) -> Result<Vec<ReliabilityGateRecord>> {
    read_records(path)
}

pub fn write_rate_map(path: impl AsRef<Path>, records: &[RateMapRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_rate_map(path: impl AsRef<Path>) -> Result<Vec<RateMapRecord>> {
    read_records(path)
}

pub fn write_lineage(path: impl AsRef<Path>, records: &[LineageRecord]) -> Result<()> {
    write_records(path, records)
}
pub fn read_lineage(path: impl AsRef<Path>) -> Result<Vec<LineageRecord>> {
    read_records(path)
}

// =========================================================================
// ParquetRecord implementations
// =========================================================================

impl ParquetRecord for MarkerRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("tskit_pos", DataType::Float64, false),
            Field::new("ref_chrom", DataType::Utf8, false),
            Field::new("ref_pos", DataType::UInt64, false),
            Field::new("ancestral_allele", DataType::Utf8, true),
            Field::new("ancestral_prob_json", DataType::Utf8, true),
            Field::new("polarization_source", DataType::Utf8, false),
            Field::new("damage_confounded", DataType::Boolean, false),
            Field::new("is_structural_junction", DataType::Boolean, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.tskit_pos).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.ref_chrom.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt64Array::from(
                records.iter().map(|r| r.ref_pos).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.ancestral_allele.as_deref())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.ancestral_prob_json.as_deref())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.polarization_source.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records.iter().map(|r| r.damage_confounded).collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records
                    .iter()
                    .map(|r| r.is_structural_junction)
                    .collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let tskit_pos = col_as::<Float64Array>(batch, "tskit_pos")?;
        let ref_chrom = col_as::<StringArray>(batch, "ref_chrom")?;
        let ref_pos = col_as::<UInt64Array>(batch, "ref_pos")?;
        let ancestral_allele = col_as::<StringArray>(batch, "ancestral_allele")?;
        let ancestral_prob_json = col_as::<StringArray>(batch, "ancestral_prob_json")?;
        let polarization_source = col_as::<StringArray>(batch, "polarization_source")?;
        let damage_confounded = col_as::<BooleanArray>(batch, "damage_confounded")?;
        let is_structural_junction = col_as::<BooleanArray>(batch, "is_structural_junction")?;

        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                marker_id: MarkerId::new(req_str(marker_id, i)),
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                tskit_pos: tskit_pos.value(i),
                ref_chrom: req_str(ref_chrom, i),
                ref_pos: ref_pos.value(i),
                ancestral_allele: opt_str(ancestral_allele, i),
                ancestral_prob_json: opt_str(ancestral_prob_json, i),
                polarization_source: PolarizationSource::from_str_lossy(&req_str(
                    polarization_source,
                    i,
                )),
                damage_confounded: damage_confounded.value(i),
                is_structural_junction: is_structural_junction.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for AlleleRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("allele_id", DataType::Utf8, false),
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("allele_idx", DataType::UInt16, false),
            Field::new("sequence", DataType::Utf8, false),
            Field::new("is_reference", DataType::Boolean, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.allele_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.allele_idx).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.sequence.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records.iter().map(|r| r.is_reference).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let allele_id = col_as::<StringArray>(batch, "allele_id")?;
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let allele_idx = col_as::<UInt16Array>(batch, "allele_idx")?;
        let sequence = col_as::<StringArray>(batch, "sequence")?;
        let is_reference = col_as::<BooleanArray>(batch, "is_reference")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                allele_id: AlleleId::new(req_str(allele_id, i)),
                marker_id: MarkerId::new(req_str(marker_id, i)),
                allele_idx: allele_idx.value(i),
                sequence: req_str(sequence, i),
                is_reference: is_reference.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for SignatureRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("signature_id", DataType::Utf8, false),
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("allele_idx", DataType::UInt16, false),
            Field::new("kmer_len", DataType::UInt8, false),
            Field::new("kmer_seq", DataType::Utf8, false),
            Field::new("block_index", DataType::UInt16, false),
            Field::new("info_score", DataType::Float64, false),
            Field::new("is_core_anchor", DataType::Boolean, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.signature_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.allele_idx).collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                records.iter().map(|r| r.kmer_len).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.kmer_seq.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.block_index).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.info_score).collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records.iter().map(|r| r.is_core_anchor).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let signature_id = col_as::<StringArray>(batch, "signature_id")?;
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let allele_idx = col_as::<UInt16Array>(batch, "allele_idx")?;
        let kmer_len = col_as::<UInt8Array>(batch, "kmer_len")?;
        let kmer_seq = col_as::<StringArray>(batch, "kmer_seq")?;
        let block_index = col_as::<UInt16Array>(batch, "block_index")?;
        let info_score = col_as::<Float64Array>(batch, "info_score")?;
        let is_core_anchor = col_as::<BooleanArray>(batch, "is_core_anchor")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                signature_id: req_str(signature_id, i),
                marker_id: MarkerId::new(req_str(marker_id, i)),
                allele_idx: allele_idx.value(i),
                kmer_len: kmer_len.value(i),
                kmer_seq: req_str(kmer_seq, i),
                block_index: block_index.value(i),
                info_score: info_score.value(i),
                is_core_anchor: is_core_anchor.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for MarkerLocusRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("graph_version_id", DataType::Utf8, false),
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("local_offset_bp", DataType::UInt64, false),
            Field::new("num_alleles", DataType::UInt16, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.graph_version_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt64Array::from(
                records.iter().map(|r| r.local_offset_bp).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.num_alleles).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let graph_version_id = col_as::<StringArray>(batch, "graph_version_id")?;
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let local_offset_bp = col_as::<UInt64Array>(batch, "local_offset_bp")?;
        let num_alleles = col_as::<UInt16Array>(batch, "num_alleles")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                marker_id: MarkerId::new(req_str(marker_id, i)),
                graph_version_id: req_str(graph_version_id, i),
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                local_offset_bp: local_offset_bp.value(i),
                num_alleles: num_alleles.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for KnotRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("knot_id", DataType::Utf8, false),
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("knot_class", DataType::Utf8, false),
            Field::new("entry_unitig", DataType::Utf8, false),
            Field::new("exit_unitig", DataType::Utf8, false),
            Field::new("cyclomatic_density", DataType::Float64, false),
            Field::new("max_self_multiplicity", DataType::UInt32, false),
            Field::new("normalized_depth", DataType::Float64, false),
            Field::new("unitig_mass_bp", DataType::UInt64, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.knot_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.knot_class.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.entry_unitig.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.exit_unitig.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records
                    .iter()
                    .map(|r| r.cyclomatic_density)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(UInt32Array::from(
                records
                    .iter()
                    .map(|r| r.max_self_multiplicity)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records
                    .iter()
                    .map(|r| r.normalized_depth)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(UInt64Array::from(
                records.iter().map(|r| r.unitig_mass_bp).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let knot_id = col_as::<StringArray>(batch, "knot_id")?;
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let knot_class = col_as::<StringArray>(batch, "knot_class")?;
        let entry_unitig = col_as::<StringArray>(batch, "entry_unitig")?;
        let exit_unitig = col_as::<StringArray>(batch, "exit_unitig")?;
        let cyclomatic_density = col_as::<Float64Array>(batch, "cyclomatic_density")?;
        let max_self_multiplicity = col_as::<UInt32Array>(batch, "max_self_multiplicity")?;
        let normalized_depth = col_as::<Float64Array>(batch, "normalized_depth")?;
        let unitig_mass_bp = col_as::<UInt64Array>(batch, "unitig_mass_bp")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                knot_id: KnotId::new(req_str(knot_id, i)),
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                knot_class: KnotClass::from_str_lossy(&req_str(knot_class, i)),
                entry_unitig: req_str(entry_unitig, i),
                exit_unitig: req_str(exit_unitig, i),
                cyclomatic_density: cyclomatic_density.value(i),
                max_self_multiplicity: max_self_multiplicity.value(i),
                normalized_depth: normalized_depth.value(i),
                unitig_mass_bp: unitig_mass_bp.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for ColorPhaseOverlayRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("allele_id", DataType::Utf8, false),
            Field::new("individual_id", DataType::Utf8, false),
            Field::new("hap_slot", DataType::UInt8, false),
            Field::new("posterior_prob", DataType::Float64, false),
            Field::new("phase_block_id", DataType::Utf8, false),
            Field::new("source", DataType::Utf8, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.allele_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.individual_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                records.iter().map(|r| r.hap_slot).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.posterior_prob).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.phase_block_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.source.as_str()).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let allele_id = col_as::<StringArray>(batch, "allele_id")?;
        let individual_id = col_as::<StringArray>(batch, "individual_id")?;
        let hap_slot = col_as::<UInt8Array>(batch, "hap_slot")?;
        let posterior_prob = col_as::<Float64Array>(batch, "posterior_prob")?;
        let phase_block_id = col_as::<StringArray>(batch, "phase_block_id")?;
        let source = col_as::<StringArray>(batch, "source")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                allele_id: AlleleId::new(req_str(allele_id, i)),
                individual_id: IndividualId::new(req_str(individual_id, i)),
                hap_slot: hap_slot.value(i),
                posterior_prob: posterior_prob.value(i),
                phase_block_id: req_str(phase_block_id, i),
                source: req_str(source, i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for SegmentRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("segment_label", DataType::Utf8, false),
            Field::new("tskit_left", DataType::Float64, false),
            Field::new("tskit_right", DataType::Float64, false),
            Field::new("segment_class", DataType::Utf8, false),
            Field::new("knot_class", DataType::Utf8, true),
            Field::new("repeat_risk", DataType::Float64, false),
            Field::new("consensus_order", DataType::UInt32, true),
            Field::new("group_id", DataType::Utf8, true),
            Field::new("asm_coord_primary", DataType::Utf8, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.segment_label.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.tskit_left).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.tskit_right).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.segment_class.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.knot_class.map(|k| k.as_str()))
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.repeat_risk).collect::<Vec<_>>(),
            )),
            Arc::new(UInt32Array::from(
                records.iter().map(|r| r.consensus_order).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.group_id.as_deref()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.asm_coord_primary.as_str())
                    .collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let segment_label = col_as::<StringArray>(batch, "segment_label")?;
        let tskit_left = col_as::<Float64Array>(batch, "tskit_left")?;
        let tskit_right = col_as::<Float64Array>(batch, "tskit_right")?;
        let segment_class = col_as::<StringArray>(batch, "segment_class")?;
        let knot_class = col_as::<StringArray>(batch, "knot_class")?;
        let repeat_risk = col_as::<Float64Array>(batch, "repeat_risk")?;
        let consensus_order = col_as::<UInt32Array>(batch, "consensus_order")?;
        let group_id = col_as::<StringArray>(batch, "group_id")?;
        let asm_coord_primary = col_as::<StringArray>(batch, "asm_coord_primary")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                segment_label: req_str(segment_label, i),
                tskit_left: tskit_left.value(i),
                tskit_right: tskit_right.value(i),
                segment_class: SegmentClass::from_str_lossy(&req_str(segment_class, i)),
                knot_class: opt_str(knot_class, i).map(|s| KnotClass::from_str_lossy(&s)),
                repeat_risk: repeat_risk.value(i),
                consensus_order: opt_u32(consensus_order, i),
                group_id: opt_str(group_id, i),
                asm_coord_primary: req_str(asm_coord_primary, i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for SegmentStateRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("haplotype_id", DataType::Utf8, false),
            Field::new("individual_id", DataType::Utf8, false),
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("copy_number", DataType::UInt16, false),
            Field::new("z_present", DataType::UInt8, false),
            Field::new("orientation", DataType::Int8, false),
            Field::new("copy_index", DataType::UInt16, false),
            Field::new("contig", DataType::Utf8, false),
            Field::new("order_rank", DataType::Int32, false),
            Field::new("post_prob", DataType::Float64, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.haplotype_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.individual_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.copy_number).collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                records.iter().map(|r| r.z_present).collect::<Vec<_>>(),
            )),
            Arc::new(Int8Array::from(
                records.iter().map(|r| r.orientation).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.copy_index).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.contig.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(Int32Array::from(
                records.iter().map(|r| r.order_rank).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.post_prob).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let haplotype_id = col_as::<StringArray>(batch, "haplotype_id")?;
        let individual_id = col_as::<StringArray>(batch, "individual_id")?;
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let copy_number = col_as::<UInt16Array>(batch, "copy_number")?;
        let z_present = col_as::<UInt8Array>(batch, "z_present")?;
        let orientation = col_as::<Int8Array>(batch, "orientation")?;
        let copy_index = col_as::<UInt16Array>(batch, "copy_index")?;
        let contig = col_as::<StringArray>(batch, "contig")?;
        let order_rank = col_as::<Int32Array>(batch, "order_rank")?;
        let post_prob = col_as::<Float64Array>(batch, "post_prob")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                haplotype_id: req_str(haplotype_id, i),
                individual_id: IndividualId::new(req_str(individual_id, i)),
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                copy_number: copy_number.value(i),
                z_present: z_present.value(i),
                orientation: orientation.value(i),
                copy_index: copy_index.value(i),
                contig: req_str(contig, i),
                order_rank: order_rank.value(i),
                post_prob: post_prob.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for AdjacencyRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("adj_id", DataType::Utf8, false),
            Field::new("seg_a", DataType::Utf8, false),
            Field::new("ext_a", DataType::Utf8, false),
            Field::new("seg_b", DataType::Utf8, false),
            Field::new("ext_b", DataType::Utf8, false),
            Field::new("adjacency_class", DataType::Utf8, false),
            Field::new("dark_span_len_bp", DataType::UInt64, false),
            Field::new("dominant_knot_class", DataType::Utf8, true),
            Field::new("bp_cluster_id", DataType::Utf8, false),
            Field::new("karyotype_class", DataType::Utf8, false),
            Field::new("post_support", DataType::Float64, false),
            Field::new("is_derived_polarized", DataType::Boolean, true),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.adj_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.seg_a.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.ext_a.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.seg_b.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.ext_b.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.adjacency_class.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(UInt64Array::from(
                records
                    .iter()
                    .map(|r| r.dark_span_len_bp)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.dominant_knot_class.map(|k| k.as_str()))
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.bp_cluster_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.karyotype_class.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.post_support).collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records
                    .iter()
                    .map(|r| r.is_derived_polarized)
                    .collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let adj_id = col_as::<StringArray>(batch, "adj_id")?;
        let seg_a = col_as::<StringArray>(batch, "seg_a")?;
        let ext_a = col_as::<StringArray>(batch, "ext_a")?;
        let seg_b = col_as::<StringArray>(batch, "seg_b")?;
        let ext_b = col_as::<StringArray>(batch, "ext_b")?;
        let adjacency_class = col_as::<StringArray>(batch, "adjacency_class")?;
        let dark_span_len_bp = col_as::<UInt64Array>(batch, "dark_span_len_bp")?;
        let dominant_knot_class = col_as::<StringArray>(batch, "dominant_knot_class")?;
        let bp_cluster_id = col_as::<StringArray>(batch, "bp_cluster_id")?;
        let karyotype_class = col_as::<StringArray>(batch, "karyotype_class")?;
        let post_support = col_as::<Float64Array>(batch, "post_support")?;
        let is_derived_polarized = col_as::<BooleanArray>(batch, "is_derived_polarized")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                adj_id: req_str(adj_id, i),
                seg_a: StableUid::new(req_str(seg_a, i)),
                ext_a: Extremity::from_str_lossy(&req_str(ext_a, i)),
                seg_b: StableUid::new(req_str(seg_b, i)),
                ext_b: Extremity::from_str_lossy(&req_str(ext_b, i)),
                adjacency_class: AdjacencyClass::from_str_lossy(&req_str(adjacency_class, i)),
                dark_span_len_bp: dark_span_len_bp.value(i),
                dominant_knot_class: opt_str(dominant_knot_class, i)
                    .map(|s| KnotClass::from_str_lossy(&s)),
                bp_cluster_id: req_str(bp_cluster_id, i),
                karyotype_class: req_str(karyotype_class, i),
                post_support: post_support.value(i),
                is_derived_polarized: opt_bool(is_derived_polarized, i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for RearrangementRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("event_id", DataType::Utf8, false),
            Field::new("event_type", DataType::Utf8, false),
            Field::new("bp_cluster_id", DataType::Utf8, false),
            Field::new("tskit_left", DataType::Float64, false),
            Field::new("tskit_right", DataType::Float64, false),
            Field::new("branch_child_node", DataType::Int32, false),
            Field::new("branch_parent_node", DataType::Int32, false),
            Field::new("t_map_gen", DataType::Float64, false),
            Field::new("t_ci_low", DataType::Float64, false),
            Field::new("t_ci_high", DataType::Float64, false),
            Field::new("herbarium_min_age_bound", DataType::Float64, false),
            Field::new("post_support", DataType::Float64, false),
            Field::new("is_derived_polarized", DataType::Boolean, true),
            Field::new("notes", DataType::Utf8, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.event_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.event_type.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.bp_cluster_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.tskit_left).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.tskit_right).collect::<Vec<_>>(),
            )),
            Arc::new(Int32Array::from(
                records
                    .iter()
                    .map(|r| r.branch_child_node)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Int32Array::from(
                records
                    .iter()
                    .map(|r| r.branch_parent_node)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.t_map_gen).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.t_ci_low).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.t_ci_high).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records
                    .iter()
                    .map(|r| r.herbarium_min_age_bound)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.post_support).collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records
                    .iter()
                    .map(|r| r.is_derived_polarized)
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.notes.as_str()).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let event_id = col_as::<StringArray>(batch, "event_id")?;
        let event_type = col_as::<StringArray>(batch, "event_type")?;
        let bp_cluster_id = col_as::<StringArray>(batch, "bp_cluster_id")?;
        let tskit_left = col_as::<Float64Array>(batch, "tskit_left")?;
        let tskit_right = col_as::<Float64Array>(batch, "tskit_right")?;
        let branch_child_node = col_as::<Int32Array>(batch, "branch_child_node")?;
        let branch_parent_node = col_as::<Int32Array>(batch, "branch_parent_node")?;
        let t_map_gen = col_as::<Float64Array>(batch, "t_map_gen")?;
        let t_ci_low = col_as::<Float64Array>(batch, "t_ci_low")?;
        let t_ci_high = col_as::<Float64Array>(batch, "t_ci_high")?;
        let herbarium_min_age_bound = col_as::<Float64Array>(batch, "herbarium_min_age_bound")?;
        let post_support = col_as::<Float64Array>(batch, "post_support")?;
        let is_derived_polarized = col_as::<BooleanArray>(batch, "is_derived_polarized")?;
        let notes = col_as::<StringArray>(batch, "notes")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                event_id: req_str(event_id, i),
                event_type: RearrangementType::from_str_lossy(&req_str(event_type, i)),
                bp_cluster_id: req_str(bp_cluster_id, i),
                tskit_left: tskit_left.value(i),
                tskit_right: tskit_right.value(i),
                branch_child_node: branch_child_node.value(i),
                branch_parent_node: branch_parent_node.value(i),
                t_map_gen: t_map_gen.value(i),
                t_ci_low: t_ci_low.value(i),
                t_ci_high: t_ci_high.value(i),
                herbarium_min_age_bound: herbarium_min_age_bound.value(i),
                post_support: post_support.value(i),
                is_derived_polarized: opt_bool(is_derived_polarized, i),
                notes: req_str(notes, i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for SegmentAncestryRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("parent_node", DataType::Int32, false),
            Field::new("child_node", DataType::Int32, false),
            Field::new("transition_type", DataType::Utf8, false),
            Field::new("time_gen", DataType::Float64, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(Int32Array::from(
                records.iter().map(|r| r.parent_node).collect::<Vec<_>>(),
            )),
            Arc::new(Int32Array::from(
                records.iter().map(|r| r.child_node).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.transition_type.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.time_gen).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let parent_node = col_as::<Int32Array>(batch, "parent_node")?;
        let child_node = col_as::<Int32Array>(batch, "child_node")?;
        let transition_type = col_as::<StringArray>(batch, "transition_type")?;
        let time_gen = col_as::<Float64Array>(batch, "time_gen")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                parent_node: parent_node.value(i),
                child_node: child_node.value(i),
                transition_type: req_str(transition_type, i),
                time_gen: time_gen.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for LibraryEvidenceRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("library_id", DataType::Utf8, false),
            Field::new("individual_id", DataType::Utf8, false),
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("dosage", DataType::UInt8, false),
            Field::new("log_likelihood", DataType::Float64, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.library_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.individual_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                records.iter().map(|r| r.dosage).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.log_likelihood).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let library_id = col_as::<StringArray>(batch, "library_id")?;
        let individual_id = col_as::<StringArray>(batch, "individual_id")?;
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let dosage = col_as::<UInt8Array>(batch, "dosage")?;
        let log_likelihood = col_as::<Float64Array>(batch, "log_likelihood")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                library_id: LibraryId::new(req_str(library_id, i)),
                individual_id: IndividualId::new(req_str(individual_id, i)),
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                marker_id: MarkerId::new(req_str(marker_id, i)),
                dosage: dosage.value(i),
                log_likelihood: log_likelihood.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for GenotypeGlRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("individual_id", DataType::Utf8, false),
            Field::new("dosage", DataType::UInt8, false),
            Field::new("log_likelihood", DataType::Float64, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.individual_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                records.iter().map(|r| r.dosage).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.log_likelihood).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let individual_id = col_as::<StringArray>(batch, "individual_id")?;
        let dosage = col_as::<UInt8Array>(batch, "dosage")?;
        let log_likelihood = col_as::<Float64Array>(batch, "log_likelihood")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                marker_id: MarkerId::new(req_str(marker_id, i)),
                individual_id: IndividualId::new(req_str(individual_id, i)),
                dosage: dosage.value(i),
                log_likelihood: log_likelihood.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for GenotypePosteriorRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("stable_uid", DataType::Utf8, false),
            Field::new("marker_id", DataType::Utf8, false),
            Field::new("individual_id", DataType::Utf8, false),
            Field::new("prior_family", DataType::Utf8, false),
            Field::new("dosage", DataType::UInt8, false),
            Field::new("gp", DataType::Float64, false),
            Field::new("excl_prior", DataType::Float64, false),
            Field::new("dosage_ds", DataType::Float64, false),
            Field::new("gq", DataType::Float64, false),
            Field::new("hap1_allele", DataType::UInt16, true),
            Field::new("hap2_allele", DataType::UInt16, true),
            Field::new("phase_prob", DataType::Float64, false),
            Field::new("phase_set_id", DataType::Utf8, true),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.stable_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.marker_id.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.individual_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.prior_family.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                records.iter().map(|r| r.dosage).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.gp).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.excl_prior).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.dosage_ds).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.gq).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.hap1_allele).collect::<Vec<_>>(),
            )),
            Arc::new(UInt16Array::from(
                records.iter().map(|r| r.hap2_allele).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.phase_prob).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.phase_set_id.as_deref())
                    .collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let marker_id = col_as::<StringArray>(batch, "marker_id")?;
        let individual_id = col_as::<StringArray>(batch, "individual_id")?;
        let prior_family = col_as::<StringArray>(batch, "prior_family")?;
        let dosage = col_as::<UInt8Array>(batch, "dosage")?;
        let gp = col_as::<Float64Array>(batch, "gp")?;
        let excl_prior = col_as::<Float64Array>(batch, "excl_prior")?;
        let dosage_ds = col_as::<Float64Array>(batch, "dosage_ds")?;
        let gq = col_as::<Float64Array>(batch, "gq")?;
        let hap1_allele = col_as::<UInt16Array>(batch, "hap1_allele")?;
        let hap2_allele = col_as::<UInt16Array>(batch, "hap2_allele")?;
        let phase_prob = col_as::<Float64Array>(batch, "phase_prob")?;
        let phase_set_id = col_as::<StringArray>(batch, "phase_set_id")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                stable_uid: StableUid::new(req_str(stable_uid, i)),
                marker_id: MarkerId::new(req_str(marker_id, i)),
                individual_id: IndividualId::new(req_str(individual_id, i)),
                prior_family: parse_prior_family(&req_str(prior_family, i))?,
                dosage: dosage.value(i),
                gp: gp.value(i),
                excl_prior: excl_prior.value(i),
                dosage_ds: dosage_ds.value(i),
                gq: gq.value(i),
                hap1_allele: opt_u16(hap1_allele, i),
                hap2_allele: opt_u16(hap2_allele, i),
                phase_prob: phase_prob.value(i),
                phase_set_id: opt_str(phase_set_id, i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for ReliabilityGateRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("individual_id", DataType::Utf8, false),
            Field::new("stable_uid", DataType::Utf8, true),
            Field::new("delta_gate", DataType::Float64, false),
            Field::new("alpha_weight", DataType::Float64, false),
            Field::new("loo_ll_arrg", DataType::Float64, false),
            Field::new("loo_ll_null", DataType::Float64, false),
            Field::new("flagged_anomaly", DataType::Boolean, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.individual_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.stable_uid.as_ref().map(|u| u.as_str()))
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.delta_gate).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.alpha_weight).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.loo_ll_arrg).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.loo_ll_null).collect::<Vec<_>>(),
            )),
            Arc::new(BooleanArray::from(
                records
                    .iter()
                    .map(|r| r.flagged_anomaly)
                    .collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let individual_id = col_as::<StringArray>(batch, "individual_id")?;
        let stable_uid = col_as::<StringArray>(batch, "stable_uid")?;
        let delta_gate = col_as::<Float64Array>(batch, "delta_gate")?;
        let alpha_weight = col_as::<Float64Array>(batch, "alpha_weight")?;
        let loo_ll_arrg = col_as::<Float64Array>(batch, "loo_ll_arrg")?;
        let loo_ll_null = col_as::<Float64Array>(batch, "loo_ll_null")?;
        let flagged_anomaly = col_as::<BooleanArray>(batch, "flagged_anomaly")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                individual_id: IndividualId::new(req_str(individual_id, i)),
                stable_uid: opt_str(stable_uid, i).map(StableUid::new),
                delta_gate: delta_gate.value(i),
                alpha_weight: alpha_weight.value(i),
                loo_ll_arrg: loo_ll_arrg.value(i),
                loo_ll_null: loo_ll_null.value(i),
                flagged_anomaly: flagged_anomaly.value(i),
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for RateMapRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("interval_id", DataType::Utf8, false),
            Field::new("left", DataType::Float64, false),
            Field::new("right", DataType::Float64, false),
            Field::new("interval_kind", DataType::Utf8, false),
            Field::new("r0_cm_mb", DataType::Float64, false),
            Field::new("r0_sd", DataType::Float64, false),
            Field::new("delta_m0", DataType::Float64, false),
            Field::new("kappa_het", DataType::Float64, false),
            Field::new("eta_scale", DataType::Float64, false),
            Field::new("identifiability_r0_scale", DataType::Utf8, false),
            Field::new("identifiability_kappa", DataType::Utf8, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.interval_id.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.left).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.right).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.interval_kind.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.r0_cm_mb).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.r0_sd).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.delta_m0).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.kappa_het).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                records.iter().map(|r| r.eta_scale).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.identifiability_r0_scale.as_str())
                    .collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records
                    .iter()
                    .map(|r| r.identifiability_kappa.as_str())
                    .collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let interval_id = col_as::<StringArray>(batch, "interval_id")?;
        let left = col_as::<Float64Array>(batch, "left")?;
        let right = col_as::<Float64Array>(batch, "right")?;
        let interval_kind = col_as::<StringArray>(batch, "interval_kind")?;
        let r0_cm_mb = col_as::<Float64Array>(batch, "r0_cm_mb")?;
        let r0_sd = col_as::<Float64Array>(batch, "r0_sd")?;
        let delta_m0 = col_as::<Float64Array>(batch, "delta_m0")?;
        let kappa_het = col_as::<Float64Array>(batch, "kappa_het")?;
        let eta_scale = col_as::<Float64Array>(batch, "eta_scale")?;
        let id_r0 = col_as::<StringArray>(batch, "identifiability_r0_scale")?;
        let id_kappa = col_as::<StringArray>(batch, "identifiability_kappa")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                interval_id: req_str(interval_id, i),
                left: left.value(i),
                right: right.value(i),
                interval_kind: req_str(interval_kind, i),
                r0_cm_mb: r0_cm_mb.value(i),
                r0_sd: r0_sd.value(i),
                delta_m0: delta_m0.value(i),
                kappa_het: kappa_het.value(i),
                eta_scale: eta_scale.value(i),
                identifiability_r0_scale: parse_identifiability(&req_str(id_r0, i))?,
                identifiability_kappa: parse_identifiability(&req_str(id_kappa, i))?,
            });
        }
        Ok(out)
    }
}

impl ParquetRecord for LineageRecord {
    fn arrow_schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("child_uid", DataType::Utf8, false),
            Field::new("parent_uid", DataType::Utf8, false),
            Field::new("epoch_from", DataType::Utf8, false),
            Field::new("epoch_to", DataType::Utf8, false),
            Field::new("operation", DataType::Utf8, false),
        ]))
    }

    fn to_record_batch(records: &[Self]) -> Result<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from(
                records.iter().map(|r| r.child_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.parent_uid.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.epoch_from.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.epoch_to.as_str()).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                records.iter().map(|r| r.operation.as_str()).collect::<Vec<_>>(),
            )),
        ];
        Ok(RecordBatch::try_new(Self::arrow_schema(), cols)?)
    }

    fn from_record_batch(batch: &RecordBatch) -> Result<Vec<Self>> {
        let child_uid = col_as::<StringArray>(batch, "child_uid")?;
        let parent_uid = col_as::<StringArray>(batch, "parent_uid")?;
        let epoch_from = col_as::<StringArray>(batch, "epoch_from")?;
        let epoch_to = col_as::<StringArray>(batch, "epoch_to")?;
        let operation = col_as::<StringArray>(batch, "operation")?;
        let mut out = Vec::with_capacity(batch.num_rows());
        for i in 0..batch.num_rows() {
            out.push(Self {
                child_uid: req_str(child_uid, i),
                parent_uid: req_str(parent_uid, i),
                epoch_from: EpochId::new(req_str(epoch_from, i)),
                epoch_to: EpochId::new(req_str(epoch_to, i)),
                operation: req_str(operation, i),
            });
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use parquet::file::reader::{FileReader, SerializedFileReader};
    use tempfile::tempdir;

    #[test]
    fn test_parquet_roundtrip_all_schemas_with_zstd3() {
        let dir = tempdir().unwrap();

        let markers = vec![MarkerRecord {
            marker_id: MarkerId::new("m1"),
            stable_uid: StableUid::new("uid_seg_001"),
            tskit_pos: 12.5,
            ref_chrom: "chr1".into(),
            ref_pos: 100,
            ancestral_allele: Some("A".into()),
            ancestral_prob_json: Some("[0.95,0.05]".into()),
            polarization_source: PolarizationSource::OutgroupMultiCtmcEbSfs,
            damage_confounded: false,
            is_structural_junction: false,
        }];
        let mp = markers_path(dir.path());
        write_markers(&mp, &markers).unwrap();
        assert_eq!(read_markers(&mp).unwrap().len(), 1);

        // Verify ZSTD compression codec in Parquet metadata
        let file = File::open(&mp).unwrap();
        let reader = SerializedFileReader::new(file).unwrap();
        let col_meta = reader.metadata().row_group(0).column(0);
        assert!(matches!(col_meta.compression(), Compression::ZSTD(_)));

        // Roundtrip remaining schemas
        write_alleles(
            alleles_path(dir.path()),
            &[AlleleRecord {
                allele_id: AlleleId::new("a0"),
                marker_id: MarkerId::new("m1"),
                allele_idx: 0,
                sequence: "A".into(),
                is_reference: true,
            }],
        )
        .unwrap();
        assert_eq!(read_alleles(alleles_path(dir.path())).unwrap().len(), 1);

        write_signatures(
            signatures_path(dir.path()),
            &[SignatureRecord {
                signature_id: "sig1".into(),
                marker_id: MarkerId::new("m1"),
                allele_idx: 0,
                kmer_len: 31,
                kmer_seq: "ACGT".into(),
                block_index: 0,
                info_score: 0.9,
                is_core_anchor: true,
            }],
        )
        .unwrap();
        assert_eq!(
            read_signatures(signatures_path(dir.path())).unwrap().len(),
            1
        );

        write_marker_loci(
            marker_loci_path(dir.path()),
            &[MarkerLocusRecord {
                marker_id: MarkerId::new("m1"),
                graph_version_id: "gv1".into(),
                stable_uid: StableUid::new("uid_seg_001"),
                local_offset_bp: 12,
                num_alleles: 2,
            }],
        )
        .unwrap();
        assert_eq!(
            read_marker_loci(marker_loci_path(dir.path())).unwrap().len(),
            1
        );

        write_knots(
            knots_path(dir.path()),
            &[KnotRecord {
                knot_id: KnotId::new("k1"),
                stable_uid: StableUid::new("uid_knot_001"),
                knot_class: KnotClass::LtrTe,
                entry_unitig: "u1".into(),
                exit_unitig: "u2".into(),
                cyclomatic_density: 0.4,
                max_self_multiplicity: 3,
                normalized_depth: 2.1,
                unitig_mass_bp: 5000,
            }],
        )
        .unwrap();
        assert_eq!(read_knots(knots_path(dir.path())).unwrap().len(), 1);

        write_color_phase_overlay(
            color_phase_overlay_path(dir.path()),
            &[ColorPhaseOverlayRecord {
                stable_uid: StableUid::new("uid_seg_001"),
                allele_id: AlleleId::new("a0"),
                individual_id: IndividualId::new("ind1"),
                hap_slot: 0,
                posterior_prob: 0.99,
                phase_block_id: "ps1".into(),
                source: "long_read".into(),
            }],
        )
        .unwrap();
        assert_eq!(
            read_color_phase_overlay(color_phase_overlay_path(dir.path()))
                .unwrap()
                .len(),
            1
        );

        write_segments(
            segments_path(dir.path()),
            &[SegmentRecord {
                stable_uid: StableUid::new("uid_seg_001"),
                segment_label: "seg1".into(),
                tskit_left: 0.0,
                tskit_right: 100.0,
                segment_class: SegmentClass::Colinear,
                knot_class: None,
                repeat_risk: 0.01,
                consensus_order: Some(0),
                group_id: Some("chr1".into()),
                asm_coord_primary: "chr1:0-100".into(),
            }],
        )
        .unwrap();
        assert_eq!(read_segments(segments_path(dir.path())).unwrap().len(), 1);

        write_segment_states(
            segment_states_path(dir.path()),
            &[SegmentStateRecord {
                haplotype_id: "h0".into(),
                individual_id: IndividualId::new("ind1"),
                stable_uid: StableUid::new("uid_seg_001"),
                copy_number: 1,
                z_present: 1,
                orientation: 1,
                copy_index: 0,
                contig: "chr1".into(),
                order_rank: 0,
                post_prob: 1.0,
            }],
        )
        .unwrap();
        assert_eq!(
            read_segment_states(segment_states_path(dir.path()))
                .unwrap()
                .len(),
            1
        );

        write_adjacencies(
            adjacencies_path(dir.path()),
            &[AdjacencyRecord {
                adj_id: "adj1".into(),
                seg_a: StableUid::new("uid_seg_001"),
                ext_a: Extremity::Tail,
                seg_b: StableUid::new("uid_seg_002"),
                ext_b: Extremity::Head,
                adjacency_class: AdjacencyClass::Tight,
                dark_span_len_bp: 0,
                dominant_knot_class: None,
                bp_cluster_id: "bp1".into(),
                karyotype_class: "colinear".into(),
                post_support: 0.98,
                is_derived_polarized: Some(false),
            }],
        )
        .unwrap();
        assert_eq!(
            read_adjacencies(adjacencies_path(dir.path()))
                .unwrap()
                .len(),
            1
        );

        write_rearrangements(
            rearrangements_path(dir.path()),
            &[RearrangementRecord {
                event_id: "ev1".into(),
                event_type: RearrangementType::Inversion,
                bp_cluster_id: "bp1".into(),
                tskit_left: 10.0,
                tskit_right: 90.0,
                branch_child_node: 1,
                branch_parent_node: 3,
                t_map_gen: 120.0,
                t_ci_low: 80.0,
                t_ci_high: 160.0,
                herbarium_min_age_bound: 50.0,
                post_support: 0.92,
                is_derived_polarized: Some(true),
                notes: "inv".into(),
            }],
        )
        .unwrap();
        assert_eq!(
            read_rearrangements(rearrangements_path(dir.path()))
                .unwrap()
                .len(),
            1
        );

        write_segment_ancestry(
            segment_ancestry_path(dir.path()),
            &[SegmentAncestryRecord {
                stable_uid: StableUid::new("uid_seg_001"),
                parent_node: 3,
                child_node: 1,
                transition_type: "coalescence".into(),
                time_gen: 100.0,
            }],
        )
        .unwrap();
        assert_eq!(
            read_segment_ancestry(segment_ancestry_path(dir.path()))
                .unwrap()
                .len(),
            1
        );

        write_posteriors(
            posteriors_path(dir.path(), PriorFamily::ArrgLs),
            &[GenotypePosteriorRecord {
                stable_uid: StableUid::new("uid_seg_001"),
                marker_id: MarkerId::new("m1"),
                individual_id: IndividualId::new("ind1"),
                prior_family: PriorFamily::ArrgLs,
                dosage: 0,
                gp: 1.0,
                excl_prior: 0.5,
                dosage_ds: 0.0,
                gq: 40.0,
                hap1_allele: Some(0),
                hap2_allele: Some(0),
                phase_prob: 0.99,
                phase_set_id: Some("ps1".into()),
            }],
        )
        .unwrap();
        assert_eq!(
            read_posteriors(posteriors_path(dir.path(), PriorFamily::ArrgLs))
                .unwrap()
                .len(),
            1
        );

        write_reliability_gates(
            reliability_gates_path(dir.path()),
            &[ReliabilityGateRecord {
                individual_id: IndividualId::new("ind1"),
                stable_uid: None,
                delta_gate: 2.5,
                alpha_weight: 0.9,
                loo_ll_arrg: -10.0,
                loo_ll_null: -12.5,
                flagged_anomaly: false,
            }],
        )
        .unwrap();
        assert_eq!(
            read_reliability_gates(reliability_gates_path(dir.path()))
                .unwrap()
                .len(),
            1
        );

        write_rate_map(
            rate_map_path(dir.path()),
            &[RateMapRecord {
                interval_id: "int1".into(),
                left: 0.0,
                right: 100.0,
                interval_kind: "segment".into(),
                r0_cm_mb: 1.5,
                r0_sd: 0.2,
                delta_m0: 0.0,
                kappa_het: 1.0,
                eta_scale: 1.0,
                identifiability_r0_scale: IdentifiabilityStatus::Anchored,
                identifiability_kappa: IdentifiabilityStatus::Anchored,
            }],
        )
        .unwrap();
        assert_eq!(read_rate_map(rate_map_path(dir.path())).unwrap().len(), 1);

        write_lineage(
            segment_lineage_path(dir.path()),
            &[LineageRecord {
                child_uid: "uid_seg_002".into(),
                parent_uid: "uid_seg_001".into(),
                epoch_from: EpochId::new("ep0"),
                epoch_to: EpochId::new("ep1"),
                operation: "split".into(),
            }],
        )
        .unwrap();
        assert_eq!(
            read_lineage(segment_lineage_path(dir.path())).unwrap().len(),
            1
        );

        // Empty batch roundtrip
        let empty_path = marker_lineage_path(dir.path());
        write_lineage(&empty_path, &[]).unwrap();
        assert!(read_lineage(&empty_path).unwrap().is_empty());
    }
}
