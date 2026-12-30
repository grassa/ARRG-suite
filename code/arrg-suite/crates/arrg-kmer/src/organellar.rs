//! Organellar (plastid / mitochondrial) and contaminant k-mer tagging, catalog
//! merging into [`FrozenCatalogDict`], and copy-ratio / haplotype summaries.

use crate::kmer::KmerIterU64;
use crate::mphf::{FrozenCatalogDict, SlotPayload, IS_CONTAMINANT, IS_ORGANELLAR};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OrganellarCompartment {
    Plastid,
    Mitochondrial,
    Contaminant,
}

impl OrganellarCompartment {
    pub fn flag(self) -> u8 {
        match self {
            Self::Plastid | Self::Mitochondrial => IS_ORGANELLAR,
            Self::Contaminant => IS_CONTAMINANT,
        }
    }
}

/// Policy for k-mers shared between nuclear catalog and organellar/contaminant references (e.g. NUMTs/NUPTs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SharedKmerPolicy {
    /// Keep nuclear payload unchanged; only novel organellar/contaminant k-mers get tagged.
    PreferNuclear,
    /// Preserve nuclear `locus_id`/`block_idx` but OR the `IS_ORGANELLAR`/`IS_CONTAMINANT` flag.
    TagShared,
    /// Replace shared entry with organellar/contaminant target payload.
    OverrideWithOrganellar,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrganellarTarget {
    pub locus_id: u32,
    pub compartment: OrganellarCompartment,
    pub haplotype_name: String,
    pub distinct_kmers: usize,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct OrganellarRegistry {
    pub targets: BTreeMap<u32, OrganellarTarget>,
}

impl OrganellarRegistry {
    pub fn get(&self, locus_id: u32) -> Option<&OrganellarTarget> {
        self.targets.get(&locus_id)
    }
}

/// Accumulates tagged plastid, mitochondrial, and contaminant k-mers for merging into a `FrozenCatalogDict`.
pub struct OrganellarCatalogBuilder {
    kmer_len: u8,
    base_locus_id: u32,
    next_locus_id: u32,
    targets: BTreeMap<u32, OrganellarTarget>,
    name_to_locus: HashMap<(OrganellarCompartment, String), u32>,
    kmers: HashMap<u64, SlotPayload>,
    target_kmers: HashMap<u32, HashSet<u64>>,
}

impl OrganellarCatalogBuilder {
    /// Create a builder assigning `locus_id >= base_locus_id` to organellar/contaminant targets.
    pub fn new(kmer_len: u8, base_locus_id: u32) -> Self {
        assert!((1..=31).contains(&kmer_len), "kmer_len must be 1..=31");
        Self {
            kmer_len,
            base_locus_id,
            next_locus_id: base_locus_id,
            targets: BTreeMap::new(),
            name_to_locus: HashMap::new(),
            kmers: HashMap::new(),
            target_kmers: HashMap::new(),
        }
    }

    fn ensure_target(&mut self, compartment: OrganellarCompartment, haplotype_name: &str) -> u32 {
        let key = (compartment, haplotype_name.to_string());
        if let Some(&id) = self.name_to_locus.get(&key) {
            return id;
        }
        let id = self.next_locus_id.max(self.base_locus_id);
        self.next_locus_id = id + 1;
        self.name_to_locus.insert(key, id);
        self.targets.insert(
            id,
            OrganellarTarget {
                locus_id: id,
                compartment,
                haplotype_name: haplotype_name.to_string(),
                distinct_kmers: 0,
            },
        );
        id
    }

    /// Add all canonical k-mers from an organellar or contaminant reference sequence.
    pub fn add_sequence(
        &mut self,
        compartment: OrganellarCompartment,
        haplotype_name: &str,
        allele_idx: u8,
        seq: &[u8],
    ) -> u32 {
        let locus_id = self.ensure_target(compartment, haplotype_name);
        let flag = compartment.flag();
        let set = self.target_kmers.entry(locus_id).or_default();
        for hit in KmerIterU64::new(seq, self.kmer_len as usize) {
            set.insert(hit.canonical);
            self.kmers
                .entry(hit.canonical)
                .and_modify(|p| p.flags |= flag)
                .or_insert_with(|| SlotPayload::new(locus_id, allele_idx, 0, flag));
        }
        if let Some(t) = self.targets.get_mut(&locus_id) {
            t.distinct_kmers = set.len();
        }
        locus_id
    }

    /// Add explicit canonical `u64` k-mers for an organellar/contaminant target.
    pub fn add_kmers(
        &mut self,
        compartment: OrganellarCompartment,
        haplotype_name: &str,
        allele_idx: u8,
        kmers: &[u64],
    ) -> u32 {
        let locus_id = self.ensure_target(compartment, haplotype_name);
        let flag = compartment.flag();
        let set = self.target_kmers.entry(locus_id).or_default();
        for &kmer in kmers {
            set.insert(kmer);
            self.kmers
                .entry(kmer)
                .and_modify(|p| p.flags |= flag)
                .or_insert_with(|| SlotPayload::new(locus_id, allele_idx, 0, flag));
        }
        if let Some(t) = self.targets.get_mut(&locus_id) {
            t.distinct_kmers = set.len();
        }
        locus_id
    }

    /// Merge nuclear catalog entries and tagged organellar/contaminant k-mers into a single
    /// deduplicated [`FrozenCatalogDict`] plus its [`OrganellarRegistry`].
    pub fn merge_into_catalog(
        self,
        nuclear_entries: &[(u64, SlotPayload)],
        policy: SharedKmerPolicy,
    ) -> Result<(FrozenCatalogDict, OrganellarRegistry)> {
        let mut merged: HashMap<u64, SlotPayload> =
            HashMap::with_capacity(nuclear_entries.len() + self.kmers.len());
        for &(kmer, payload) in nuclear_entries {
            merged.insert(kmer, payload);
        }
        for (kmer, org_payload) in self.kmers {
            match merged.get_mut(&kmer) {
                Some(existing) => match policy {
                    SharedKmerPolicy::PreferNuclear => {}
                    SharedKmerPolicy::TagShared => {
                        existing.flags |= org_payload.flags & (IS_ORGANELLAR | IS_CONTAMINANT);
                    }
                    SharedKmerPolicy::OverrideWithOrganellar => {
                        *existing = org_payload;
                    }
                },
                None => {
                    merged.insert(kmer, org_payload);
                }
            }
        }
        let entries: Vec<(u64, SlotPayload)> = merged.into_iter().collect();
        let dict = FrozenCatalogDict::build(self.kmer_len, &entries)?;
        let registry = OrganellarRegistry {
            targets: self.targets,
        };
        Ok((dict, registry))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TargetCopySummary {
    pub locus_id: u32,
    pub compartment: OrganellarCompartment,
    pub haplotype_name: String,
    pub distinct_catalog_kmers: usize,
    pub total_kmer_hits: u64,
    pub mean_kmer_depth: f64,
    pub copy_ratio_to_nuclear: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrganellarCopySummary {
    pub nuclear_mu_depth: f64,
    pub dominant_plastid_haplotype: Option<String>,
    pub dominant_mito_haplotype: Option<String>,
    pub plastid_copy_ratio: f64,
    pub mito_copy_ratio: f64,
    pub contaminant_kmer_fraction: f64,
    pub scrubbed_read_fraction: f64,
    pub targets: Vec<TargetCopySummary>,
}

/// Compute organellar haplotype / copy-ratio summaries from streaming locus counts.
pub fn summarize_organellar_counts(
    registry: &OrganellarRegistry,
    locus_hit_counts: &HashMap<u32, u64>,
    nuclear_mu_depth: f64,
    total_reads: u64,
    scrubbed_reads: u64,
    total_streamed_kmers: u64,
    contaminant_kmer_hits: u64,
) -> OrganellarCopySummary {
    let mut targets_out = Vec::with_capacity(registry.targets.len());
    let mut best_plastid: Option<(f64, String)> = None;
    let mut best_mito: Option<(f64, String)> = None;

    for target in registry.targets.values() {
        let hits = locus_hit_counts.get(&target.locus_id).copied().unwrap_or(0);
        let denom = target.distinct_kmers.max(1) as f64;
        let mean_depth = hits as f64 / denom;
        let copy_ratio = if nuclear_mu_depth > 1e-9 {
            mean_depth / nuclear_mu_depth
        } else {
            0.0
        };
        match target.compartment {
            OrganellarCompartment::Plastid => {
                if hits > 0
                    && best_plastid
                        .as_ref()
                        .map_or(true, |(d, _)| mean_depth > *d)
                {
                    best_plastid = Some((mean_depth, target.haplotype_name.clone()));
                }
            }
            OrganellarCompartment::Mitochondrial => {
                if hits > 0 && best_mito.as_ref().map_or(true, |(d, _)| mean_depth > *d) {
                    best_mito = Some((mean_depth, target.haplotype_name.clone()));
                }
            }
            OrganellarCompartment::Contaminant => {}
        }
        targets_out.push(TargetCopySummary {
            locus_id: target.locus_id,
            compartment: target.compartment,
            haplotype_name: target.haplotype_name.clone(),
            distinct_catalog_kmers: target.distinct_kmers,
            total_kmer_hits: hits,
            mean_kmer_depth: mean_depth,
            copy_ratio_to_nuclear: copy_ratio,
        });
    }

    let plastid_copy_ratio = best_plastid
        .as_ref()
        .map(|(d, _)| {
            if nuclear_mu_depth > 1e-9 {
                *d / nuclear_mu_depth
            } else {
                0.0
            }
        })
        .unwrap_or(0.0);
    let mito_copy_ratio = best_mito
        .as_ref()
        .map(|(d, _)| {
            if nuclear_mu_depth > 1e-9 {
                *d / nuclear_mu_depth
            } else {
                0.0
            }
        })
        .unwrap_or(0.0);

    OrganellarCopySummary {
        nuclear_mu_depth,
        dominant_plastid_haplotype: best_plastid.map(|(_, h)| h),
        dominant_mito_haplotype: best_mito.map(|(_, h)| h),
        plastid_copy_ratio,
        mito_copy_ratio,
        contaminant_kmer_fraction: contaminant_kmer_hits as f64
            / total_streamed_kmers.max(1) as f64,
        scrubbed_read_fraction: scrubbed_reads as f64 / total_reads.max(1) as f64,
        targets: targets_out,
    }
}
