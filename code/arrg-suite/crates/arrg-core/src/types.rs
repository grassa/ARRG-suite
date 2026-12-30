use crate::ids::StableUid;
use serde::{Deserialize, Serialize};
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HomologyInterval {
    pub left: f64,
    pub right: f64,
}

impl HomologyInterval {
    pub fn new(left: f64, right: f64) -> anyhow::Result<Self> {
        if !left.is_finite() || !right.is_finite() || left < 0.0 || left >= right {
            anyhow::bail!("invalid homology interval [{}, {})", left, right);
        }
        Ok(Self { left, right })
    }

    pub fn len(&self) -> f64 {
        self.right - self.left
    }

    pub fn midpoint(&self) -> f64 {
        0.5 * (self.left + self.right)
    }

    pub fn overlaps(&self, other: &Self) -> bool {
        self.left < other.right && other.left < self.right
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SegmentClass {
    Colinear,
    Insertion,
    Knot,
}

impl SegmentClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Colinear => "colinear",
            Self::Insertion => "insertion",
            Self::Knot => "knot",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        match s.to_ascii_lowercase().as_str() {
            "insertion" => Self::Insertion,
            "knot" => Self::Knot,
            _ => Self::Colinear,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum KnotClass {
    Telomere,
    CentromereSat,
    RDna,
    LtrTe,
    DnaTe,
    SegDup,
    Unclassified,
}

impl KnotClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Telomere => "telomere",
            Self::CentromereSat => "centromere_sat",
            Self::RDna => "rDNA",
            Self::LtrTe => "LTR_TE",
            Self::DnaTe => "DNA_TE",
            Self::SegDup => "segdup",
            Self::Unclassified => "unclassified",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        match s {
            "telomere" => Self::Telomere,
            "centromere_sat" => Self::CentromereSat,
            "rDNA" | "rdna" => Self::RDna,
            "LTR_TE" | "ltr_te" => Self::LtrTe,
            "DNA_TE" | "dna_te" => Self::DnaTe,
            "segdup" => Self::SegDup,
            _ => Self::Unclassified,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum AdjacencyClass {
    Tight,
    DarkSpan,
}

impl AdjacencyClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Tight => "TIGHT",
            Self::DarkSpan => "DARK_SPAN",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        if s.eq_ignore_ascii_case("DARK_SPAN") {
            Self::DarkSpan
        } else {
            Self::Tight
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Extremity {
    Head,
    Tail,
}

impl Extremity {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Head => "head",
            Self::Tail => "tail",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        if s.eq_ignore_ascii_case("tail") || s.eq_ignore_ascii_case("t") {
            Self::Tail
        } else {
            Self::Head
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct OrientedSegment {
    pub uid: StableUid,
    pub orientation: i8, // +1, -1, or 0
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AssayTier {
    T1HapAsm,
    T2ModernWgs,
    T3HistoricWgs,
    T4Targeted,
    T5RefVcf,
}

impl AssayTier {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::T1HapAsm => "haplotype_assembly",
            Self::T2ModernWgs => "modern_wgs",
            Self::T3HistoricWgs => "historic_wgs",
            Self::T4Targeted => "targeted",
            Self::T5RefVcf => "reference_vcf",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        match s.to_ascii_lowercase().as_str() {
            "haplotype_assembly" | "t1" | "tier1" => Self::T1HapAsm,
            "modern_wgs" | "t2" | "tier2" => Self::T2ModernWgs,
            "historic_wgs" | "t3" | "tier3" | "herbarium" => Self::T3HistoricWgs,
            "amplicon" | "radseq" | "probe_capture" | "targeted" | "t4" | "tier4" => {
                Self::T4Targeted
            }
            "reference_vcf" | "reference_gvcf" | "t5" | "tier5" => Self::T5RefVcf,
            _ => Self::T2ModernWgs,
        }
    }

    pub fn allows_cdbg_discovery(&self) -> bool {
        matches!(self, Self::T1HapAsm | Self::T2ModernWgs)
    }

    pub fn allows_slow_lane(&self) -> bool {
        !matches!(self, Self::T5RefVcf)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PedigreeRole {
    Maternal,
    Paternal,
    SelfParent,
    ClonalRamet,
    Unknown,
}

impl PedigreeRole {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Maternal => "maternal",
            Self::Paternal => "paternal",
            Self::SelfParent => "self_parent",
            Self::ClonalRamet => "clonal_ramet",
            Self::Unknown => "unknown",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        match s.to_ascii_lowercase().as_str() {
            "maternal" | "dam" | "mother" => Self::Maternal,
            "paternal" | "sire" | "father" => Self::Paternal,
            "self_parent" | "self" => Self::SelfParent,
            "clonal_ramet" | "clone" | "ramet" => Self::ClonalRamet,
            _ => Self::Unknown,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PriorFamily {
    Flat,
    Population,
    ArrgLs,
}

impl PriorFamily {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Flat => "flat",
            Self::Population => "pop",
            Self::ArrgLs => "arrg_ls",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PolarizationSource {
    OutgroupMultiCtmcEbSfs,
    OutgroupPartialMissing,
    SpatialArgInherited,
    InferredNoOutgroup,
}

impl PolarizationSource {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::OutgroupMultiCtmcEbSfs => "outgroup_multi_ctmc_ebsfs",
            Self::OutgroupPartialMissing => "outgroup_partial_missing",
            Self::SpatialArgInherited => "spatial_arg_inherited",
            Self::InferredNoOutgroup => "inferred_no_outgroup",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        match s {
            "outgroup_multi_ctmc_ebsfs" => Self::OutgroupMultiCtmcEbSfs,
            "outgroup_partial_missing" => Self::OutgroupPartialMissing,
            "spatial_arg_inherited" => Self::SpatialArgInherited,
            _ => Self::InferredNoOutgroup,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RearrangementType {
    Inversion,
    Insertion,
    Deletion,
    Translocation,
    Duplication,
    GeneConversion,
}

impl RearrangementType {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Inversion => "inversion",
            Self::Insertion => "insertion",
            Self::Deletion => "deletion",
            Self::Translocation => "translocation",
            Self::Duplication => "duplication",
            Self::GeneConversion => "gene_conversion",
        }
    }

    pub fn from_str_lossy(s: &str) -> Self {
        match s.to_ascii_lowercase().as_str() {
            "inversion" | "inv" => Self::Inversion,
            "insertion" | "ins" => Self::Insertion,
            "deletion" | "del" => Self::Deletion,
            "translocation" | "trx" | "bnd" => Self::Translocation,
            "duplication" | "dup" => Self::Duplication,
            _ => Self::GeneConversion,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum IdentifiabilityStatus {
    Anchored,
    ConfoundedNe,
    ConfoundedAdmTime,
    PriorOnly,
}

impl IdentifiabilityStatus {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Anchored => "ANCHORED",
            Self::ConfoundedNe => "CONFOUNDED_NE",
            Self::ConfoundedAdmTime => "CONFOUNDED_ADM_TIME",
            Self::PriorOnly => "PRIOR_ONLY",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum DagStatus {
    Cached,
    Dirty,
    Recomputed,
}

impl fmt::Display for DagStatus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Cached => f.write_str("CACHED"),
            Self::Dirty => f.write_str("DIRTY"),
            Self::Recomputed => f.write_str("RECOMPUTED"),
        }
    }
}
