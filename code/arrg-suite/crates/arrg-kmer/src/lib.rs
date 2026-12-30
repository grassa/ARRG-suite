//! K-mer primitives, static PTRHash-inspired MPHF catalog dictionary,
//! organellar/contaminant scrubbing, streaming FASTA/FASTQ calibration & Tier 3
//! damage estimation, and compact bidirected colored de Bruijn graphs.

pub mod cdbg;
pub mod damage;
pub mod kmer;
pub mod mphf;
pub mod organellar;
pub mod stream;

pub use cdbg::{
    build_cdbg_in_memory, build_cdbg_via_ggcat, parse_gfa, parse_ggcat_fasta, BidirectedCdbg,
    BidirectedLink, ColorBitset, ColorOntologyIndex, ColorSetEntry, GgcatConfig, Orientation,
};
pub use damage::{DamageAccumulator, DamageEstimate};
pub use kmer::{
    canonical_u128, canonical_u64, canonicalize_monomer, decode_base, decode_kmer_u128,
    decode_kmer_u64, detect_monomer_periodicity, encode_base, encode_kmer_u128, encode_kmer_u64,
    extract_minimizers, nthash_kmer, revcomp_seq, revcomp_u128, revcomp_u64,
    sketch_repeats_spaced17, KmerHitU128, KmerHitU64, KmerIterU128, KmerIterU64, MinimizerHit,
    NtHashHit, NtHashIter, RepeatSketch, TandemPeriodicityReport,
};
pub use mphf::{
    FrozenCatalogDict, SlotPayload, IS_CONTAMINANT, IS_CORE_ANCHOR, IS_JUNCTION, IS_ORGANELLAR,
};
pub use organellar::{
    summarize_organellar_counts, OrganellarCatalogBuilder, OrganellarCompartment,
    OrganellarCopySummary, OrganellarRegistry, OrganellarTarget, SharedKmerPolicy,
    TargetCopySummary,
};
pub use stream::{
    CatalogStreamScanner, FastxReader, LibraryNuisanceEstimate, StreamCatalogSummary, StreamConfig,
};
