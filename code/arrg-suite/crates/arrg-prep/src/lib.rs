//! Zero-temp-disk SRA/ENA streaming front end for `arrg-suite`.

pub mod cli;
pub mod fetch;
pub mod kraken;
pub mod metadata;
pub mod pipeline;
pub mod trim;

pub use fetch::{open_fastx_stream, spawn_read_producer, InputSpec, ReadItem, ReadRecord, StreamSource};
pub use kraken::{
    FilterMode, KrakenDb, KrakenHashTable, KrakenOptions, KrakenTaxonomy, PartitionPolicy,
    PartitionRouter, PartitionRule, RouteDecision, TaxClassification, TaxStats,
};
pub use metadata::{
    fetch_run_metadata, infer_preset_from_reads, parse_ena_json, parse_sdl_json, resolve_preset,
    PresetKind, ResolvedPreset, SdlLocation, SraRunMetadata,
};
pub use pipeline::{run_prep_pipeline, PrepConfig, PrepSummary};
pub use trim::{ChimeraPolicy, ReadTrimmer, TrimConfig, TrimStats};
