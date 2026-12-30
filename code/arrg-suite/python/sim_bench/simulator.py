"""Ground-truth ARRG cohort simulator using msprime and tskit.

Simulates coupled sequence genealogies and genome architecture across a
seven-segment chromosome (SEG_1..SEG_7) plus a polymorphic insertion (SEG_ins),
an inversion across SEG_2..SEG_3 with suppressed heterokaryotypic recombination,
a reciprocal translocation across SEG_6..SEG_7, interspersed repeat knots
(DARK_SPAN), heterochronous herbarium specimens, a nuclear trio and F2 cross,
and 1 to 3 diverged outgroup genomes evolved under GC-biased HKY85.
"""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import msprime
import numpy as np
import pandas as pd
import tskit

FLAGSHIP_LENGTH_BP = 1_050_000
CI_LENGTH_BP = 105_000

# Base segment boundaries in flagship 1.05 Mb coordinates:
# SEG_1 [0, 150k), SEG_2 [150k, 310k), SEG_3 [310k, 480k), SEG_4 [480k, 620k),
# SEG_5 [620k, 760k), SEG_6 [760k, 880k), SEG_7 [880k, 1000k), SEG_ins [1000k, 1050k)
_BASE_SEGMENTS = [
    ("SEG_1", 0, 150_000, "colinear", 1.60, 0.05),
    ("SEG_2", 150_000, 310_000, "colinear", 1.20, 0.08),
    ("SEG_3", 310_000, 480_000, "colinear", 1.10, 0.09),
    ("SEG_4", 480_000, 620_000, "colinear", 1.40, 0.05),
    ("SEG_5", 620_000, 760_000, "colinear", 1.50, 0.06),
    ("SEG_6", 760_000, 880_000, "colinear", 1.70, 0.07),
    ("SEG_7", 880_000, 1_000_000, "colinear", 1.90, 0.05),
    ("SEG_ins", 1_000_000, 1_050_000, "insertion", 1.30, 0.12),
]

BASES = np.array(["A", "C", "G", "T"])
COMPLEMENT = str.maketrans("ACGTNacgtnRYWSKMBDHVrywskmbdhv", "TGCANtgcanYRWSKMVHDB yrwskmvhdb".replace(" ", ""))


def stable_uid(prefix: str, material: str) -> str:
    """Derive a deterministic `uid_<prefix>_<12hex>` matching Rust StableUid."""
    digest = hashlib.sha256(material.encode("utf-8")).hexdigest()[:12]
    return f"uid_{prefix}_{digest}"


def revcomp(seq: str) -> str:
    """Reverse-complement a DNA/IUPAC sequence string."""
    return seq.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class SegmentSpec:
    """Definition of a homologous segment on the split-only homology axis."""

    stable_uid: str
    segment_label: str
    tskit_left: int
    tskit_right: int
    segment_class: str
    base_r0_cm_mb: float
    repeat_risk: float
    consensus_order: int


@dataclass(frozen=True)
class RepeatKnotSpec:
    """Interspersed repeat knot forming a DARK_SPAN macro-adjacency."""

    knot_id: str
    knot_class: str  # "LTR_TE" or "centromere_sat"
    left_seg: str
    right_seg: str
    length_bp: int
    sequence: str


@dataclass(frozen=True)
class SimulationConfig:
    """Configuration for the ARRG ground-truth simulator."""

    scale_name: str = "ci"
    total_length_bp: int = CI_LENGTH_BP
    seed: int = 42
    n_modern: int = 8
    herbarium_ages: tuple[float, ...] = (180.0,)
    herbarium_age_sd: float = 15.0
    n_outgroups: int = 3
    outgroup_split_times: tuple[float, ...] = (3000.0, 6000.0, 10000.0)
    outgroup_missing_frac: float = 0.08
    outgroup_het_rate: float = 0.015
    include_pedigree_trio: bool = True
    n_f2_offspring: int = 10
    ne: float = 1000.0
    mu_rate: float = 2.5e-6
    base_recomb_cm_mb: float = 1.5
    eta_scale: float = 1.0
    # Structural event ages (generations)
    t_inv: float = 420.0
    t_ins: float = 260.0
    t_trx: float = 610.0
    # Inversion suppression parameters
    kappa_min: float = 0.04
    kappa_max: float = 0.85
    ell_in_bp: float = 5_500.0
    ell_out_bp: float = 3_800.0
    # GC-biased HKY85 parameters: pi_AT=0.32 -> A=T=0.32; pi_GC=0.18 -> C=G=0.18
    hky_kappa: float = 3.2
    pi_at: float = 0.32
    pi_gc: float = 0.18
    # Stress regime toggles
    recurrent_ins: bool = False
    ils_ancestral_poly: bool = False
    rate_window_bp: int = 1_000
    plastid_length_bp: int = 8_000

    def __post_init__(self) -> None:
        if not (1 <= self.n_outgroups <= 3):
            raise ValueError(f"n_outgroups must be in 1..3, got {self.n_outgroups}")
        if self.total_length_bp <= 0 or self.total_length_bp % 105 != 0:
            raise ValueError("total_length_bp must be a positive multiple of 105")
        if len(self.outgroup_split_times) < self.n_outgroups:
            raise ValueError("outgroup_split_times must cover n_outgroups")
        if not math.isclose(2.0 * (self.pi_at + self.pi_gc), 1.0, rel_tol=1e-6):
            raise ValueError("2 * (pi_at + pi_gc) must equal 1.0")
        if self.n_modern < 4:
            raise ValueError("n_modern must be >= 4 to populate all structural classes")

    @classmethod
    def ci(cls, seed: int = 42, **overrides: Any) -> "SimulationConfig":
        """Fast 105 kb CI preset (scaled recombination rate preserves genetic map length)."""
        defaults = dict(
            scale_name="ci",
            total_length_bp=CI_LENGTH_BP,
            seed=seed,
            n_modern=8,
            ell_in_bp=5_500.0,
            ell_out_bp=3_800.0,
            mu_rate=2.5e-6,
            base_recomb_cm_mb=60.0,
            rate_window_bp=1_000,
            n_f2_offspring=30,
            plastid_length_bp=4_000,
        )
        defaults.update(overrides)
        return cls(**defaults)

    @classmethod
    def flagship(cls, seed: int = 42, **overrides: Any) -> "SimulationConfig":
        """Full 1.05 Mb flagship preset matching manuscript Figure 4."""
        defaults = dict(
            scale_name="flagship",
            total_length_bp=FLAGSHIP_LENGTH_BP,
            seed=seed,
            n_modern=12,
            ell_in_bp=55_000.0,
            ell_out_bp=38_000.0,
            mu_rate=1.0e-6,
            base_recomb_cm_mb=6.0,
            rate_window_bp=10_000,
            n_f2_offspring=30,
            plastid_length_bp=12_000,
        )
        defaults.update(overrides)
        return cls(**defaults)


@dataclass
class CohortGroundTruth:
    """Complete simulated cohort ground truth and output tables."""

    config: SimulationConfig
    tree_sequence: tskit.TreeSequence
    segments: list[SegmentSpec]
    repeat_knots: list[RepeatKnotSpec]
    ancestral_sequence: str
    plastid_sequence: str
    haplotype_sequences: dict[str, str]
    outgroup_sequences: dict[str, str]
    outgroup_missing_masks: dict[str, np.ndarray]
    outgroup_het_masks: dict[str, np.ndarray]
    individuals_df: pd.DataFrame
    samples_df: pd.DataFrame
    pedigree_df: pd.DataFrame
    segments_df: pd.DataFrame
    segment_states_df: pd.DataFrame
    adjacencies_df: pd.DataFrame
    rearrangements_df: pd.DataFrame
    rate_map_df: pd.DataFrame
    true_ancestral_df: pd.DataFrame
    f2_crossovers: pd.DataFrame
    haplotype_node_map: dict[str, int]
    karyotype_map: dict[str, dict[str, Any]]

    def write(self, out_dir: str | Path) -> dict[str, Path]:
        """Persist ground-truth tree sequence, Parquet tables, and true_ancestral.tsv."""
        out_path = Path(out_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        paths: dict[str, Path] = {}

        ts_path = out_path / "ground_truth.trees"
        self.tree_sequence.dump(ts_path)
        paths["ground_truth.trees"] = ts_path

        parquet_tables = {
            "segments.parquet": self.segments_df,
            "segment_states.parquet": self.segment_states_df,
            "adjacencies.parquet": self.adjacencies_df,
            "rearrangements.parquet": self.rearrangements_df,
            "rate_map.parquet": self.rate_map_df,
        }
        for name, df in parquet_tables.items():
            p = out_path / name
            df.to_parquet(p, index=False)
            paths[name] = p

        anc_path = out_path / "true_ancestral.tsv"
        self.true_ancestral_df.to_csv(anc_path, sep="\t", index=False)
        paths["true_ancestral.tsv"] = anc_path
        return paths


def _build_segments(config: SimulationConfig) -> list[SegmentSpec]:
    scale = config.total_length_bp / FLAGSHIP_LENGTH_BP
    specs: list[SegmentSpec] = []
    for idx, (label, left, right, seg_class, r0, r_risk) in enumerate(_BASE_SEGMENTS):
        s_left = int(round(left * scale))
        s_right = int(round(right * scale))
        uid = stable_uid("seg", f"{label}:{s_left}:{s_right}:{config.total_length_bp}")
        specs.append(
            SegmentSpec(
                stable_uid=uid,
                segment_label=label,
                tskit_left=s_left,
                tskit_right=s_right,
                segment_class=seg_class,
                base_r0_cm_mb=r0 * (config.base_recomb_cm_mb / 1.5),
                repeat_risk=r_risk,
                consensus_order=idx,
            )
        )
    return specs


def _build_repeat_knots(
    config: SimulationConfig, rng: np.random.Generator
) -> list[RepeatKnotSpec]:
    scale = config.total_length_bp / FLAGSHIP_LENGTH_BP
    eq = [config.pi_at, config.pi_gc, config.pi_gc, config.pi_at]
    knot_defs = [
        ("KNOT_LTR_12", "LTR_TE", "SEG_1", "SEG_2", max(240, int(round(3200 * scale)))),
        ("KNOT_CEN_34", "centromere_sat", "SEG_3", "SEG_4", max(320, int(round(4000 * scale)))),
        ("KNOT_LTR_56", "LTR_TE", "SEG_5", "SEG_6", max(240, int(round(2800 * scale)))),
    ]
    knots: list[RepeatKnotSpec] = []
    for knot_id, kclass, left_seg, right_seg, klen in knot_defs:
        if kclass == "centromere_sat":
            # Tandem satellite motif with slight divergence
            motif = "".join(rng.choice(BASES, size=16, p=eq))
            repeats = (motif * (klen // len(motif) + 1))[:klen]
            seq_arr = np.array(list(repeats))
            mut_mask = rng.random(klen) < 0.04
            seq_arr[mut_mask] = rng.choice(BASES, size=int(mut_mask.sum()), p=eq)
            seq = "".join(seq_arr)
        else:
            # LTR retrotransposon: identical 5' and 3' LTRs flanking internal TE body
            ltr_len = max(40, klen // 6)
            ltr = "".join(rng.choice(BASES, size=ltr_len, p=eq))
            body = "".join(rng.choice(BASES, size=klen - 2 * ltr_len, p=eq))
            seq = ltr + body + ltr
        knots.append(
            RepeatKnotSpec(
                knot_id=knot_id,
                knot_class=kclass,
                left_seg=left_seg,
                right_seg=right_seg,
                length_bp=len(seq),
                sequence=seq,
            )
        )
    return knots


def kappa_at_position(
    pos: float,
    inv_left: float,
    inv_right: float,
    trx_bp: float,
    ins_left: float,
    config: SimulationConfig,
) -> float:
    """Compute heterokaryotypic recombination suppression modifier kappa(x)."""
    if pos >= ins_left:
        return 0.0

    # Inversion suppression inside [inv_left, inv_right) and flanking decay
    if inv_left <= pos < inv_right:
        d_bp = min(pos - inv_left, inv_right - pos)
        kappa_inv = config.kappa_min + (config.kappa_max - config.kappa_min) * (
            1.0 - math.exp(-d_bp / max(1.0, config.ell_in_bp))
        )
    else:
        d_out = (inv_left - pos) if pos < inv_left else (pos - inv_right)
        kappa_inv = 1.0 - (1.0 - config.kappa_min) * math.exp(-d_out / max(1.0, config.ell_out_bp))

    # Translocation breakpoint dip centered at trx_bp
    d_trx = abs(pos - trx_bp)
    kappa_trx = 1.0 - 0.72 * math.exp(-d_trx / max(1.0, 0.75 * config.ell_out_bp))
    return float(max(0.0, min(1.0, min(kappa_inv, kappa_trx))))


def _baseline_r0_at_position(pos: float, segments: list[SegmentSpec]) -> float:
    """Return baseline homokaryotypic recombination rate r0(x) in cM/Mb."""
    for seg in segments:
        if seg.tskit_left <= pos < seg.tskit_right:
            frac = (pos - seg.tskit_left) / max(1, seg.tskit_right - seg.tskit_left)
            # Smooth local modulation within segment
            return seg.base_r0_cm_mb * (0.85 + 0.30 * math.sin(math.pi * frac))
    return segments[-1].base_r0_cm_mb


def _make_rate_map_table(
    segments: list[SegmentSpec],
    knots: list[RepeatKnotSpec],
    config: SimulationConfig,
) -> pd.DataFrame:
    """Generate ground-truth rate_map.parquet aligned to RateMapRecord schema."""
    inv_left = float(segments[1].tskit_left)
    inv_right = float(segments[2].tskit_right)
    trx_bp = float(segments[5].tskit_left)
    ins_left = float(segments[7].tskit_left)

    rows: list[dict[str, Any]] = []
    win = config.rate_window_bp
    for seg in segments:
        pos = seg.tskit_left
        w_idx = 0
        while pos < seg.tskit_right:
            right = min(seg.tskit_right, pos + win)
            mid = 0.5 * (pos + right)
            r0_cm_mb = _baseline_r0_at_position(mid, segments)
            kappa_het = kappa_at_position(mid, inv_left, inv_right, trx_bp, ins_left, config)
            delta_m0 = (r0_cm_mb * 1e-8) * (right - pos)
            rows.append(
                {
                    "interval_id": f"{seg.segment_label}_W{w_idx:03d}",
                    "left": float(pos),
                    "right": float(right),
                    "interval_kind": "segment",
                    "r0_cm_mb": float(r0_cm_mb),
                    "r0_sd": float(0.08 * r0_cm_mb),
                    "delta_m0": float(delta_m0),
                    "kappa_het": float(kappa_het),
                    "eta_scale": float(config.eta_scale),
                    "identifiability_r0_scale": "ANCHORED",
                    "identifiability_kappa": "ANCHORED",
                }
            )
            pos = right
            w_idx += 1

    # Add DARK_SPAN repeat knot adjacency intervals (zero recombination inside repeat knots)
    seg_by_label = {s.segment_label: s for s in segments}
    for knot in knots:
        bp = float(seg_by_label[knot.right_seg].tskit_left)
        rows.append(
            {
                "interval_id": f"DARK_{knot.knot_id}",
                "left": bp,
                "right": bp,
                "interval_kind": "DARK_SPAN",
                "r0_cm_mb": 0.0,
                "r0_sd": 0.0,
                "delta_m0": 0.0,
                "kappa_het": 0.0,
                "eta_scale": float(config.eta_scale),
                "identifiability_r0_scale": "PRIOR_ONLY",
                "identifiability_kappa": "PRIOR_ONLY",
            }
        )
    return pd.DataFrame(rows)


def _simulate_interval_ts(
    left: int,
    right: int,
    demography: msprime.Demography,
    sample_sets: list[msprime.SampleSet],
    recomb_rate: float | msprime.RateMap,
    seed: int,
) -> tskit.TreeSequence:
    return msprime.sim_ancestry(
        samples=sample_sets,
        demography=demography,
        sequence_length=right - left,
        recombination_rate=recomb_rate,
        discrete_genome=True,
        random_seed=seed,
    )


def _merge_interval_trees(
    base_sample_times: list[float],
    base_sample_pops: list[int],
    pop_names: list[str],
    interval_results: list[tuple[int, int, tskit.TreeSequence, list[int]]],
    total_length: int,
) -> tskit.TableCollection:
    """Merge independent msprime interval tree sequences onto shared base sample nodes."""
    tc = tskit.TableCollection(sequence_length=float(total_length))
    tc.populations.metadata_schema = tskit.MetadataSchema.permissive_json()
    pop_name_to_id = {pname: idx for idx, pname in enumerate(pop_names)}
    for pname in pop_names:
        tc.populations.add_row(metadata={"name": pname})

    # Create paired diploid individuals for base samples
    n_base_haps = len(base_sample_times)
    for ind_idx in range(n_base_haps // 2):
        tc.individuals.add_row()

    for h_idx in range(n_base_haps):
        tc.nodes.add_row(
            flags=tskit.NODE_IS_SAMPLE,
            time=float(base_sample_times[h_idx]),
            population=int(base_sample_pops[h_idx]),
            individual=h_idx // 2,
        )

    for left, _right, sub_ts, active_base_nodes in interval_results:
        sub_tables = sub_ts.tables
        node_remap: dict[int, int] = {}
        for sub_s_idx, base_node in enumerate(active_base_nodes):
            node_remap[sub_s_idx] = base_node

        sub_pop_remap: dict[int, int] = {}
        for p in sub_ts.populations():
            meta = p.metadata if isinstance(p.metadata, dict) else {}
            pname = meta.get("name", pop_names[0])
            sub_pop_remap[p.id] = pop_name_to_id.get(pname, 0)

        for sub_nid in range(sub_ts.num_nodes):
            if sub_nid in node_remap:
                continue
            row = sub_tables.nodes[sub_nid]
            pop_id = sub_pop_remap.get(int(row.population), 0)
            new_nid = tc.nodes.add_row(
                flags=0,
                time=float(row.time),
                population=pop_id,
                individual=tskit.NULL,
            )
            node_remap[sub_nid] = new_nid

        for edge in sub_tables.edges:
            tc.edges.add_row(
                left=float(left) + float(edge.left),
                right=float(left) + float(edge.right),
                parent=node_remap[int(edge.parent)],
                child=node_remap[int(edge.child)],
            )

    return tc


def _draw_meiotic_breakpoints(
    rng: np.random.Generator,
    segments: list[SegmentSpec],
    parent_inv_pair: tuple[int, int],
    parent_trx_pair: tuple[int, int],
    parent_ins_pair: tuple[int, int],
    config: SimulationConfig,
) -> tuple[list[float], list[int]]:
    """Simulate Mendelian meiosis crossovers under r0(x) * kappa(x) * eta."""
    inv_left = float(segments[1].tskit_left)
    inv_right = float(segments[2].tskit_right)
    trx_bp = float(segments[5].tskit_left)
    ins_left = float(segments[7].tskit_left)

    is_inv_het = parent_inv_pair[0] != parent_inv_pair[1]
    is_trx_het = parent_trx_pair[0] != parent_trx_pair[1]
    is_ins_het = parent_ins_pair[0] != parent_ins_pair[1]

    breakpoints: list[float] = [0.0]
    chosen_hap_idx: list[int] = [int(rng.integers(0, 2))]

    step = float(config.rate_window_bp)
    pos = 0.0
    while pos < config.total_length_bp:
        right = min(float(config.total_length_bp), pos + step)
        mid = 0.5 * (pos + right)
        r0 = _baseline_r0_at_position(mid, segments) * 1e-8 * config.eta_scale

        kappa = 1.0
        if mid >= ins_left and is_ins_het:
            kappa = 0.0
        elif inv_left <= mid < inv_right and is_inv_het:
            kappa = kappa_at_position(mid, inv_left, inv_right, trx_bp, ins_left, config)
        elif is_inv_het or is_trx_het:
            # flanking/breakpoint suppression near heterokaryotypic breakpoints
            k_full = kappa_at_position(mid, inv_left, inv_right, trx_bp, ins_left, config)
            if mid < inv_left or inv_right <= mid < ins_left:
                kappa = k_full if is_trx_het or (inv_left - 3 * config.ell_out_bp <= mid <= inv_right + 3 * config.ell_out_bp) else 1.0

        lam = r0 * kappa * (right - pos)
        if lam > 0.0:
            n_xo = int(rng.poisson(lam))
            if n_xo > 0:
                xo_locs = np.sort(rng.uniform(pos, right, size=n_xo))
                for x in xo_locs:
                    x_int = float(int(x))
                    if x_int > breakpoints[-1]:
                        breakpoints.append(x_int)
                        chosen_hap_idx.append(1 - chosen_hap_idx[-1])
        pos = right

    breakpoints.append(float(config.total_length_bp))
    return breakpoints, chosen_hap_idx


def simulate_cohort(config: SimulationConfig | None = None) -> CohortGroundTruth:
    """Simulate a complete multi-tier ARRG benchmark cohort."""
    if config is None:
        config = SimulationConfig.ci()

    rng = np.random.default_rng(config.seed)
    segments = _build_segments(config)
    knots = _build_repeat_knots(config, rng)

    inv_left, inv_right = segments[1].tskit_left, segments[2].tskit_right
    trx_left, trx_right = segments[5].tskit_left, segments[6].tskit_right
    ins_left, ins_right = segments[7].tskit_left, segments[7].tskit_right

    # 1. Define base individuals (those coalescing in msprime)
    # Populations: 0=ingroup_std, 1=ingroup_inv, 2=ingroup_trx, 3..5=OUT_1..OUT_3
    pop_names = ["ingroup_std", "ingroup_inv", "ingroup_trx"] + [
        f"OUT_{k + 1}" for k in range(config.n_outgroups)
    ]

    base_ind_specs: list[dict[str, Any]] = []

    # Modern focal individuals (assign diverse Std, Inv, Trx, SEG_ins genotypes)
    for i in range(config.n_modern):
        inv_pair = (0, 0)
        trx_pair = (0, 0)
        ins_pair = (1, 1) if i % 3 == 0 else ((1, 0) if i % 3 == 1 else (0, 0))
        if i % 4 == 1:
            inv_pair = (0, 1)  # heterokaryotype
        elif i % 4 == 2:
            inv_pair = (1, 1)  # inverted homokaryotype
        if i in (config.n_modern - 2, config.n_modern - 1):
            trx_pair = (0, 1) if i == config.n_modern - 2 else (1, 1)
            inv_pair = (0, 0)
        base_ind_specs.append(
            {
                "individual_id": f"IND_{i:02d}",
                "sample_id": f"SMP_{i:02d}",
                "taxon": "Focal_sp",
                "population": "ingroup",
                "time": 0.0,
                "age_sd": 0.0,
                "is_outgroup": False,
                "role": "modern",
                "inv": inv_pair,
                "trx": trx_pair,
                "ins": ins_pair,
                "tissue": "leaf",
            }
        )

    # Dated herbarium specimen(s), e.g., H7* at a_u = 180 gen carrying Inv
    for h_idx, age in enumerate(config.herbarium_ages):
        sample_label = "H7*" if h_idx == 0 else f"H_HERB_{h_idx}"
        base_ind_specs.append(
            {
                "individual_id": f"IND_HERB_{h_idx:02d}",
                "sample_id": sample_label,
                "taxon": "Focal_sp",
                "population": "ingroup",
                "time": float(age),
                "age_sd": float(config.herbarium_age_sd),
                "is_outgroup": False,
                "role": "herbarium",
                "inv": (1, 1) if h_idx == 0 else (0, 1),
                "trx": (0, 0),
                "ins": (1, 0) if h_idx == 0 else (0, 0),
                "tissue": "herbarium_leaf",
            }
        )

    # Pedigree nuclear trio parents (time=1.0)
    if config.include_pedigree_trio:
        base_ind_specs.append(
            {
                "individual_id": "IND_TRIO_M",
                "sample_id": "SMP_TRIO_M",
                "taxon": "Focal_sp",
                "population": "ingroup",
                "time": 1.0,
                "age_sd": 0.0,
                "is_outgroup": False,
                "role": "trio_parent",
                "inv": (0, 1),
                "trx": (0, 0),
                "ins": (1, 0),
                "tissue": "leaf",
            }
        )
        base_ind_specs.append(
            {
                "individual_id": "IND_TRIO_F",
                "sample_id": "SMP_TRIO_F",
                "taxon": "Focal_sp",
                "population": "ingroup",
                "time": 1.0,
                "age_sd": 0.0,
                "is_outgroup": False,
                "role": "trio_parent",
                "inv": (0, 0),
                "trx": (0, 0),
                "ins": (0, 1),
                "tissue": "leaf",
            }
        )

    # F2 cross founders P1 (Std/Std, Z=0/0) and P2 (Inv/Inv, Z=1/1) at time=2.0
    if config.n_f2_offspring > 0:
        base_ind_specs.append(
            {
                "individual_id": "IND_F2_P1",
                "sample_id": "SMP_F2_P1",
                "taxon": "Focal_sp",
                "population": "ingroup",
                "time": 2.0,
                "age_sd": 0.0,
                "is_outgroup": False,
                "role": "f2_founder",
                "inv": (0, 0),
                "trx": (0, 0),
                "ins": (0, 0),
                "tissue": "leaf",
            }
        )
        base_ind_specs.append(
            {
                "individual_id": "IND_F2_P2",
                "sample_id": "SMP_F2_P2",
                "taxon": "Focal_sp",
                "population": "ingroup",
                "time": 2.0,
                "age_sd": 0.0,
                "is_outgroup": False,
                "role": "f2_founder",
                "inv": (1, 1),
                "trx": (0, 0),
                "ins": (1, 1),
                "tissue": "leaf",
            }
        )

    # Outgroup individuals (1..3 along ladderized branches)
    for o_idx in range(config.n_outgroups):
        base_ind_specs.append(
            {
                "individual_id": f"OUT_{o_idx + 1}",
                "sample_id": f"SMP_OUT_{o_idx + 1}",
                "taxon": f"Outgroup_{o_idx + 1}",
                "population": f"OUT_{o_idx + 1}",
                "time": 0.0,
                "age_sd": 0.0,
                "is_outgroup": True,
                "role": "outgroup",
                "inv": (0, 0),
                "trx": (0, 0),
                "ins": (0, 0),
                "tissue": "leaf",
            }
        )

    base_sample_times: list[float] = []
    base_sample_pops: list[int] = []
    base_hap_records: list[dict[str, Any]] = []
    for ind_idx, spec in enumerate(base_ind_specs):
        for slot in (0, 1):
            base_sample_times.append(spec["time"])
            if spec["is_outgroup"]:
                o_num = int(spec["individual_id"].split("_")[1])
                pop_idx = 2 + o_num
            else:
                pop_idx = 1 if spec["inv"][slot] == 1 else (2 if spec["trx"][slot] == 1 else 0)
            base_sample_pops.append(pop_idx)
            base_hap_records.append(
                {
                    "haplotype_id": f"{spec['individual_id']}#H{slot + 1}",
                    "individual_id": spec["individual_id"],
                    "hap_slot": slot,
                    "node_id": 2 * ind_idx + slot,
                    "time": spec["time"],
                    "is_outgroup": spec["is_outgroup"],
                    "inv": spec["inv"][slot],
                    "trx": spec["trx"][slot],
                    "ins": spec["ins"][slot],
                }
            )

    n_base_haps = len(base_hap_records)
    all_base_nodes = list(range(n_base_haps))

    def _build_demography(mode: str) -> msprime.Demography:
        dem = msprime.Demography()
        dem.add_population(name="ANC_INGROUP", initial_size=config.ne)
        if mode == "inv":
            dem.add_population(name="ingroup_std", initial_size=config.ne)
            dem.add_population(name="ingroup_inv", initial_size=0.4 * config.ne)
            flux_rate = (config.kappa_min + 0.08) / max(1.0, config.ne)
            dem.set_symmetric_migration_rate(["ingroup_std", "ingroup_inv"], flux_rate)
            t_merge_inv = config.t_inv if not config.ils_ancestral_poly else config.t_inv * 2.2
            dem.add_population_split(time=t_merge_inv, derived=["ingroup_std", "ingroup_inv"], ancestral="ANC_INGROUP")
        elif mode == "trx":
            dem.add_population(name="ingroup_std", initial_size=config.ne)
            dem.add_population(name="ingroup_trx", initial_size=0.3 * config.ne)
            flux_trx = 0.02 / max(1.0, config.ne)
            dem.set_symmetric_migration_rate(["ingroup_std", "ingroup_trx"], flux_trx)
            t_merge_trx = config.t_trx if not config.ils_ancestral_poly else config.t_trx * 1.8
            dem.add_population_split(time=t_merge_trx, derived=["ingroup_std", "ingroup_trx"], ancestral="ANC_INGROUP")

        for o_idx in range(config.n_outgroups):
            dem.add_population(name=f"OUT_{o_idx + 1}", initial_size=0.5 * config.ne)
        for o_idx in range(config.n_outgroups):
            dem.add_population(name=f"ANC_OUT_{o_idx + 1}", initial_size=config.ne)

        # Ladderized species tree for 1..3 outgroups
        curr_anc = "ANC_INGROUP"
        for o_idx in range(config.n_outgroups):
            t_split = float(config.outgroup_split_times[o_idx])
            out_name = f"OUT_{o_idx + 1}"
            next_anc = f"ANC_OUT_{o_idx + 1}"
            dem.add_population_split(time=t_split, derived=[curr_anc, out_name], ancestral=next_anc)
            curr_anc = next_anc
        return dem

    def _sample_sets_for_mode(mode: str) -> tuple[list[msprime.SampleSet], list[int]]:
        if mode == "ins":
            carrier_nodes = [r["node_id"] for r in base_hap_records if not r["is_outgroup"] and r["ins"] == 1]
            ss = [
                msprime.SampleSet(1, population="ingroup_std", time=base_hap_records[nid]["time"], ploidy=1)
                for nid in carrier_nodes
            ]
            return ss, carrier_nodes
        t_merge_inv = config.t_inv if not config.ils_ancestral_poly else config.t_inv * 2.2
        t_merge_trx = config.t_trx if not config.ils_ancestral_poly else config.t_trx * 1.8
        ss = []
        for r in base_hap_records:
            if r["is_outgroup"]:
                pop_name = f"OUT_{int(r['individual_id'].split('_')[1])}"
            elif mode == "inv" and r["time"] < t_merge_inv:
                pop_name = "ingroup_inv" if r["inv"] == 1 else "ingroup_std"
            elif mode == "trx" and r["time"] < t_merge_trx:
                pop_name = "ingroup_trx" if r["trx"] == 1 else "ingroup_std"
            else:
                pop_name = "ANC_INGROUP"
            ss.append(msprime.SampleSet(1, population=pop_name, time=r["time"], ploidy=1))
        return ss, all_base_nodes

    base_r_per_bp = config.base_recomb_cm_mb * 1e-8 * config.eta_scale
    interval_specs = [
        (0, inv_left, "panmictic", base_r_per_bp),
        (inv_left, inv_right, "inv", base_r_per_bp * 0.5),
        (inv_right, trx_left, "panmictic", base_r_per_bp),
        (trx_left, ins_left, "trx", base_r_per_bp * 0.65),
    ]

    interval_results: list[tuple[int, int, tskit.TreeSequence, list[int]]] = []
    for idx, (left, right, mode, r_rate) in enumerate(interval_specs):
        dem = _build_demography(mode)
        ss, active_nodes = _sample_sets_for_mode(mode)
        sub_ts = _simulate_interval_ts(left, right, dem, ss, r_rate, config.seed + 101 + idx)
        interval_results.append((left, right, sub_ts, active_nodes))

    # Simulate SEG_ins over Z=1 carrier haplotypes ONLY (Z=0 haplotypes isolated!)
    ins_ss, ins_nodes = _sample_sets_for_mode("ins")
    if len(ins_nodes) >= 2:
        ins_dem = msprime.Demography()
        # Small effective size for insertion carriers so single-origin Dollo MRCA <= t_ins
        ins_ne = max(25.0, 0.12 * config.t_ins) if not config.recurrent_ins else config.ne
        ins_dem.add_population(name="ingroup_std", initial_size=ins_ne)
        if not config.recurrent_ins:
            # Bottleneck at t_ins guarantees single-origin MRCA bounded near t_ins
            ins_dem.add_population_parameters_change(time=0.85 * config.t_ins, population="ingroup_std", initial_size=5.0)
        sub_ins_ts = _simulate_interval_ts(
            ins_left, ins_right, ins_dem, ins_ss, base_r_per_bp * 0.8, config.seed + 777
        )
        interval_results.append((ins_left, ins_right, sub_ins_ts, ins_nodes))

    tc = _merge_interval_trees(
        base_sample_times=base_sample_times,
        base_sample_pops=base_sample_pops,
        pop_names=pop_names,
        interval_results=interval_results,
        total_length=config.total_length_bp,
    )

    # Track full individual & haplotype metadata including pedigree offspring
    ind_lookup = {s["individual_id"]: s for s in base_ind_specs}
    hap_lookup = {r["haplotype_id"]: dict(r) for r in base_hap_records}
    pedigree_rows: list[dict[str, Any]] = []
    f2_xo_rows: list[dict[str, Any]] = []

    def _add_meiotic_offspring(
        ind_id: str,
        sample_id: str,
        mat_id: str,
        pat_id: str,
        time: float,
        role: str,
        record_f2_xo: bool = False,
    ) -> None:
        mat_spec = ind_lookup[mat_id]
        pat_spec = ind_lookup[pat_id]
        mat_h_nodes = [hap_lookup[f"{mat_id}#H1"]["node_id"], hap_lookup[f"{mat_id}#H2"]["node_id"]]
        pat_h_nodes = [hap_lookup[f"{pat_id}#H1"]["node_id"], hap_lookup[f"{pat_id}#H2"]["node_id"]]

        new_ind_row = tc.individuals.add_row()
        offspring_inv = []
        offspring_trx = []
        offspring_ins = []

        for slot, (p_id, p_spec, p_nodes) in enumerate(
            [(mat_id, mat_spec, mat_h_nodes), (pat_id, pat_spec, pat_h_nodes)]
        ):
            child_node = tc.nodes.add_row(
                flags=tskit.NODE_IS_SAMPLE,
                time=float(time),
                population=0,
                individual=new_ind_row,
            )
            bps, h_choices = _draw_meiotic_breakpoints(
                rng, segments, p_spec["inv"], p_spec["trx"], p_spec["ins"], config
            )
            if record_f2_xo:
                for xo in bps[1:-1]:
                    f2_xo_rows.append(
                        {"offspring_id": ind_id, "gamete_slot": slot + 1, "xo_pos_bp": float(xo)}
                    )

            # Determine inherited structural state at midpoint of each block
            inv_inherited = p_spec["inv"][_slot_at_pos(0.5 * (inv_left + inv_right), bps, h_choices)]
            trx_inherited = p_spec["trx"][_slot_at_pos(0.5 * (trx_left + trx_right), bps, h_choices)]
            ins_inherited = p_spec["ins"][_slot_at_pos(0.5 * (ins_left + ins_right), bps, h_choices)]
            offspring_inv.append(inv_inherited)
            offspring_trx.append(trx_inherited)
            offspring_ins.append(ins_inherited)

            for b_idx in range(len(bps) - 1):
                a, b = bps[b_idx], bps[b_idx + 1]
                p_hap_idx = h_choices[b_idx]
                p_node = p_nodes[p_hap_idx]
                # If interval overlaps SEG_ins and inherited haplotype is Z=0, leave isolated on SEG_ins
                if b <= ins_left:
                    tc.edges.add_row(left=a, right=b, parent=p_node, child=child_node)
                elif a >= ins_left:
                    if p_spec["ins"][p_hap_idx] == 1:
                        tc.edges.add_row(left=a, right=b, parent=p_node, child=child_node)
                else:
                    tc.edges.add_row(left=a, right=float(ins_left), parent=p_node, child=child_node)
                    if p_spec["ins"][p_hap_idx] == 1:
                        tc.edges.add_row(left=float(ins_left), right=b, parent=p_node, child=child_node)

            hap_lookup[f"{ind_id}#H{slot + 1}"] = {
                "haplotype_id": f"{ind_id}#H{slot + 1}",
                "individual_id": ind_id,
                "hap_slot": slot,
                "node_id": int(child_node),
                "time": float(time),
                "is_outgroup": False,
                "inv": int(inv_inherited),
                "trx": int(trx_inherited),
                "ins": int(ins_inherited),
            }

        ind_rec = {
            "individual_id": ind_id,
            "sample_id": sample_id,
            "taxon": "Focal_sp",
            "population": "ingroup",
            "time": float(time),
            "age_sd": 0.0,
            "is_outgroup": False,
            "role": role,
            "inv": tuple(offspring_inv),
            "trx": tuple(offspring_trx),
            "ins": tuple(offspring_ins),
            "tissue": "leaf",
        }
        base_ind_specs.append(ind_rec)
        ind_lookup[ind_id] = ind_rec

        pedigree_rows.append(
            {
                "offspring_id": ind_id,
                "parent_id": mat_id,
                "role": "maternal",
                "selfing_generations": 0,
                "prior_confidence": 1.0,
                "source": "sim_bench_truth",
            }
        )
        pedigree_rows.append(
            {
                "offspring_id": ind_id,
                "parent_id": pat_id,
                "role": "paternal",
                "selfing_generations": 0,
                "prior_confidence": 1.0,
                "source": "sim_bench_truth",
            }
        )

    if config.include_pedigree_trio:
        _add_meiotic_offspring("IND_TRIO_C", "SMP_TRIO_C", "IND_TRIO_M", "IND_TRIO_F", 0.0, "trio_offspring")

    if config.n_f2_offspring > 0:
        _add_meiotic_offspring("IND_F2_F1_A", "SMP_F2_F1_A", "IND_F2_P1", "IND_F2_P2", 1.0, "f1_hybrid")
        _add_meiotic_offspring("IND_F2_F1_B", "SMP_F2_F1_B", "IND_F2_P1", "IND_F2_P2", 1.0, "f1_hybrid")
        for f2_idx in range(config.n_f2_offspring):
            _add_meiotic_offspring(
                f"IND_F2_{f2_idx:02d}",
                f"SMP_F2_{f2_idx:02d}",
                "IND_F2_F1_A",
                "IND_F2_F1_B",
                0.0,
                "f2_offspring",
                record_f2_xo=True,
            )

    tc.sort()
    ts_anc = tc.tree_sequence()

    # Evolve mutations under GC-biased HKY85 (kappa=3.2, pi_AT=0.32, pi_GC=0.18)
    hky_model = msprime.HKY(
        kappa=config.hky_kappa,
        equilibrium_frequencies=[config.pi_at, config.pi_gc, config.pi_gc, config.pi_at],
    )
    ts = msprime.sim_mutations(
        ts_anc,
        rate=config.mu_rate,
        model=hky_model,
        discrete_genome=True,
        random_seed=config.seed + 999,
    )

    # Reconstruct full DNA sequences for ancestral, plastid, all ingroup haplotypes, and outgroups
    eq_freqs = [config.pi_at, config.pi_gc, config.pi_gc, config.pi_at]
    anc_arr = rng.choice(BASES, size=config.total_length_bp, p=eq_freqs)
    plastid_seq = "".join(rng.choice(BASES, size=config.plastid_length_bp, p=eq_freqs))

    # Apply tskit ancestral states at variable sites
    site_rows: list[tuple[int, int, str, list[str], np.ndarray]] = []
    for site in ts.sites():
        pos = int(site.position)
        anc_arr[pos] = site.ancestral_state
    ancestral_sequence = "".join(anc_arr)

    all_hap_ids = list(hap_lookup.keys())
    node_to_sample_col = {nid: idx for idx, nid in enumerate(ts.samples())}
    hap_cols = np.array([node_to_sample_col[hap_lookup[hid]["node_id"]] for hid in all_hap_ids], dtype=int)

    anc_bytes = np.frombuffer(ancestral_sequence.encode("ascii"), dtype=np.uint8)
    hap_byte_mat = np.tile(anc_bytes, (len(all_hap_ids), 1))
    true_anc_rows: list[dict[str, Any]] = []

    ingroup_modern_cols = np.array(
        [
            node_to_sample_col[hap_lookup[hid]["node_id"]]
            for hid in all_hap_ids
            if not hap_lookup[hid]["is_outgroup"] and hap_lookup[hid]["time"] == 0.0
        ],
        dtype=int,
    )

    # Outgroup masks (missing tracts & heterozygous sites)
    outgroup_names = [f"OUT_{k + 1}" for k in range(config.n_outgroups)]
    outgroup_col_pairs = [
        (
            oname,
            f"{oname.lower()}_gt",
            node_to_sample_col[hap_lookup[f"{oname}#H1"]["node_id"]],
            node_to_sample_col[hap_lookup[f"{oname}#H2"]["node_id"]],
        )
        for oname in outgroup_names
    ]
    outgroup_missing_masks: dict[str, np.ndarray] = {}
    outgroup_het_masks: dict[str, np.ndarray] = {}
    for oname in outgroup_names:
        mask = np.zeros(ins_left, dtype=bool)
        n_tracts = max(2, int(round(config.outgroup_missing_frac * 20)))
        tract_len = max(50, int((config.outgroup_missing_frac * ins_left) / n_tracts))
        starts = rng.integers(0, max(1, ins_left - tract_len), size=n_tracts)
        for st in starts:
            mask[st : min(ins_left, st + tract_len)] = True
        outgroup_missing_masks[oname] = mask
        outgroup_het_masks[oname] = rng.random(ins_left) < config.outgroup_het_rate

    trans_alt = {"A": "G", "G": "A", "C": "T", "T": "C"}
    for v in ts.variants():
        pos = int(v.site.position)
        alleles = v.alleles
        genos = v.genotypes
        allele_bytes = np.array([ord(a[0]) if a is not None else ord("N") for a in alleles], dtype=np.uint8)

        g_haps = genos[hap_cols]
        valid_haps = g_haps >= 0
        if np.any(valid_haps):
            hap_byte_mat[valid_haps, pos] = allele_bytes[g_haps[valid_haps]]

        in_g = genos[ingroup_modern_cols]
        in_g = in_g[in_g >= 0]
        if len(in_g) == 0:
            continue

        anc_base = v.site.ancestral_state
        anc_idx = alleles.index(anc_base) if anc_base in alleles else 0
        non_anc = in_g[in_g != anc_idx]
        if len(non_anc) == 0 and config.n_outgroups == 0:
            continue

        seg = _segment_for_pos(pos, segments)
        derived_set = sorted({alleles[int(a)] for a in np.unique(non_anc)})
        daf = float(len(non_anc)) / float(len(in_g))
        c_t_g_a = {anc_base, *derived_set} in ({"C", "T"}, {"G", "A"})

        row_dict: dict[str, Any] = {
            "site_id": int(v.site.id),
            "stable_uid": seg.stable_uid,
            "segment_label": seg.segment_label,
            "tskit_pos": pos,
            "local_offset_bp": pos - seg.tskit_left,
            "ancestral_allele": anc_base,
            "derived_alleles": ",".join(derived_set) if derived_set else anc_base,
            "ingroup_daf": round(daf, 6),
            "is_c_to_t_or_g_to_a": bool(c_t_g_a),
        }
        for oname, col_key, c1, c2 in outgroup_col_pairs:
            if pos >= ins_left or outgroup_missing_masks[oname][pos]:
                row_dict[col_key] = "./."
            else:
                g1, g2 = int(genos[c1]), int(genos[c2])
                a1 = alleles[g1] if g1 >= 0 else anc_base
                a2 = alleles[g2] if g2 >= 0 else anc_base
                if outgroup_het_masks[oname][pos] and a1 == a2:
                    a2 = trans_alt[a1]
                row_dict[col_key] = f"{a1}/{a2}"
        true_anc_rows.append(row_dict)

    haplotype_sequences = {
        hid: hap_byte_mat[idx].tobytes().decode("ascii") for idx, hid in enumerate(all_hap_ids)
    }

    # Build diploid IUPAC outgroup consensus FASTAs (SEG_1..SEG_7) with missing tracts & het sites
    outgroup_sequences: dict[str, str] = {}
    iupac_pair = {
        ("A", "G"): "R", ("G", "A"): "R",
        ("C", "T"): "Y", ("T", "C"): "Y",
        ("G", "C"): "S", ("C", "G"): "S",
        ("A", "T"): "W", ("T", "A"): "W",
        ("G", "T"): "K", ("T", "G"): "K",
        ("A", "C"): "M", ("C", "A"): "M",
    }
    for oname in outgroup_names:
        s1 = list(haplotype_sequences[f"{oname}#H1"][:ins_left])
        s2 = list(haplotype_sequences[f"{oname}#H2"][:ins_left])
        miss = outgroup_missing_masks[oname]
        het = outgroup_het_masks[oname]
        trans = {"A": "G", "G": "A", "C": "T", "T": "C"}
        out_chars = []
        for p in range(ins_left):
            if miss[p]:
                out_chars.append("N")
            else:
                b1, b2 = s1[p], s2[p]
                if het[p] and b1 == b2:
                    b2 = trans[b1]
                out_chars.append(b1 if b1 == b2 else iupac_pair.get((b1, b2), "N"))
        outgroup_sequences[oname] = "".join(out_chars)

    # Assemble metadata & structural Parquet tables aligned to arrg-core/src/schema.rs
    individuals_df = pd.DataFrame(
        [
            {
                "individual_id": s["individual_id"],
                "taxon": s["taxon"],
                "population": s["population"],
                "ploidy": 2,
                "sex_or_mating_type": None,
                "is_outgroup": bool(s["is_outgroup"]),
                "role": s["role"],
                "karyotype_h1": _karyotype_str(s["inv"][0], s["trx"][0], s["ins"][0]),
                "karyotype_h2": _karyotype_str(s["inv"][1], s["trx"][1], s["ins"][1]),
            }
            for s in base_ind_specs
        ]
    )

    samples_df = pd.DataFrame(
        [
            {
                "sample_id": s["sample_id"],
                "individual_id": s["individual_id"],
                "collection_age_gen": float(s["time"]),
                "age_sd_gen": float(s["age_sd"]),
                "tissue": s["tissue"],
                "voucher_id": f"VCH_{s['sample_id'].replace('*', 'STAR')}",
            }
            for s in base_ind_specs
        ]
    )

    pedigree_df = pd.DataFrame(
        pedigree_rows,
        columns=["offspring_id", "parent_id", "role", "selfing_generations", "prior_confidence", "source"],
    )

    segments_df = pd.DataFrame(
        [
            {
                "stable_uid": seg.stable_uid,
                "segment_label": seg.segment_label,
                "tskit_left": float(seg.tskit_left),
                "tskit_right": float(seg.tskit_right),
                "segment_class": seg.segment_class,
                "knot_class": None,
                "repeat_risk": float(seg.repeat_risk),
                "consensus_order": int(seg.consensus_order),
                "group_id": None,
                "asm_coord_primary": f"chr1:{seg.tskit_left}-{seg.tskit_right}",
            }
            for seg in segments
        ]
    )

    segment_states_df = _build_segment_states_df(hap_lookup, segments)
    adjacencies_df = _build_adjacencies_df(segments, knots)
    rearrangements_df = _build_rearrangements_df(ts, segments, hap_lookup, config)
    rate_map_df = _make_rate_map_table(segments, knots, config)
    true_ancestral_df = pd.DataFrame(true_anc_rows)
    f2_crossovers_df = pd.DataFrame(f2_xo_rows, columns=["offspring_id", "gamete_slot", "xo_pos_bp"])

    haplotype_node_map = {hid: rec["node_id"] for hid, rec in hap_lookup.items()}
    karyotype_map = {
        hid: {
            "inv": rec["inv"],
            "trx": rec["trx"],
            "ins": rec["ins"],
            "karyotype": _karyotype_str(rec["inv"], rec["trx"], rec["ins"]),
            "time": rec["time"],
            "is_outgroup": rec["is_outgroup"],
        }
        for hid, rec in hap_lookup.items()
    }

    return CohortGroundTruth(
        config=config,
        tree_sequence=ts,
        segments=segments,
        repeat_knots=knots,
        ancestral_sequence=ancestral_sequence,
        plastid_sequence=plastid_seq,
        haplotype_sequences=haplotype_sequences,
        outgroup_sequences=outgroup_sequences,
        outgroup_missing_masks=outgroup_missing_masks,
        outgroup_het_masks=outgroup_het_masks,
        individuals_df=individuals_df,
        samples_df=samples_df,
        pedigree_df=pedigree_df,
        segments_df=segments_df,
        segment_states_df=segment_states_df,
        adjacencies_df=adjacencies_df,
        rearrangements_df=rearrangements_df,
        rate_map_df=rate_map_df,
        true_ancestral_df=true_ancestral_df,
        f2_crossovers=f2_crossovers_df,
        haplotype_node_map=haplotype_node_map,
        karyotype_map=karyotype_map,
    )


def _slot_at_pos(pos: float, bps: list[float], choices: list[int]) -> int:
    for idx in range(len(bps) - 1):
        if bps[idx] <= pos < bps[idx + 1]:
            return choices[idx]
    return choices[-1]


def _segment_for_pos(pos: int, segments: list[SegmentSpec]) -> SegmentSpec:
    for seg in segments:
        if seg.tskit_left <= pos < seg.tskit_right:
            return seg
    return segments[-1]


def _karyotype_str(inv: int, trx: int, ins: int) -> str:
    tags = []
    if inv:
        tags.append("Inv")
    if trx:
        tags.append("Trx")
    if ins:
        tags.append("Ins+")
    return "+".join(tags) if tags else "Std"


def _build_segment_states_df(
    hap_lookup: dict[str, dict[str, Any]], segments: list[SegmentSpec]
) -> pd.DataFrame:
    seg_by_label = {s.segment_label: s for s in segments}
    rows: list[dict[str, Any]] = []
    for hid, rec in hap_lookup.items():
        if rec["is_outgroup"]:
            # Outgroups carry SEG_1..SEG_7 in Std order and Z=0 for SEG_ins
            order = ["SEG_1", "SEG_2", "SEG_3", "SEG_4", "SEG_5", "SEG_6", "SEG_7"]
            for rank, label in enumerate(order):
                seg = seg_by_label[label]
                rows.append(
                    {
                        "haplotype_id": hid,
                        "individual_id": rec["individual_id"],
                        "stable_uid": seg.stable_uid,
                        "copy_number": 1,
                        "z_present": 1,
                        "orientation": 1,
                        "copy_index": 0,
                        "contig": "chr1",
                        "order_rank": rank,
                        "post_prob": 1.0,
                    }
                )
            seg_ins = seg_by_label["SEG_ins"]
            rows.append(
                {
                    "haplotype_id": hid,
                    "individual_id": rec["individual_id"],
                    "stable_uid": seg_ins.stable_uid,
                    "copy_number": 0,
                    "z_present": 0,
                    "orientation": 0,
                    "copy_index": 0,
                    "contig": "",
                    "order_rank": -1,
                    "post_prob": 1.0,
                }
            )
            continue

        chr1_order = ["SEG_1"]
        if rec["inv"] == 1:
            chr1_order.extend(["SEG_3", "SEG_2"])
        else:
            chr1_order.extend(["SEG_2", "SEG_3"])
        chr1_order.append("SEG_4")
        if rec["ins"] == 1:
            chr1_order.append("SEG_ins")
        chr1_order.append("SEG_5")

        if rec["trx"] == 1:
            chr2_order = ["SEG_6", "SEG_7"]
        else:
            chr1_order.extend(["SEG_6", "SEG_7"])
            chr2_order = []

        for rank, label in enumerate(chr1_order):
            seg = seg_by_label[label]
            orient = -1 if (rec["inv"] == 1 and label in ("SEG_2", "SEG_3")) else 1
            rows.append(
                {
                    "haplotype_id": hid,
                    "individual_id": rec["individual_id"],
                    "stable_uid": seg.stable_uid,
                    "copy_number": 1,
                    "z_present": 1,
                    "orientation": orient,
                    "copy_index": 0,
                    "contig": "chr1",
                    "order_rank": rank,
                    "post_prob": 1.0,
                }
            )
        for rank, label in enumerate(chr2_order):
            seg = seg_by_label[label]
            rows.append(
                {
                    "haplotype_id": hid,
                    "individual_id": rec["individual_id"],
                    "stable_uid": seg.stable_uid,
                    "copy_number": 1,
                    "z_present": 1,
                    "orientation": 1,
                    "copy_index": 0,
                    "contig": "chr2_trx",
                    "order_rank": rank,
                    "post_prob": 1.0,
                }
            )
        if rec["ins"] == 0:
            seg_ins = seg_by_label["SEG_ins"]
            rows.append(
                {
                    "haplotype_id": hid,
                    "individual_id": rec["individual_id"],
                    "stable_uid": seg_ins.stable_uid,
                    "copy_number": 0,
                    "z_present": 0,
                    "orientation": 0,
                    "copy_index": 0,
                    "contig": "",
                    "order_rank": -1,
                    "post_prob": 1.0,
                }
            )
    return pd.DataFrame(rows)


def _build_adjacencies_df(
    segments: list[SegmentSpec], knots: list[RepeatKnotSpec]
) -> pd.DataFrame:
    s = {seg.segment_label: seg.stable_uid for seg in segments}
    k_by_pair = {(k.left_seg, k.right_seg): k for k in knots}

    def _row(
        adj_id: str,
        la: str,
        ea: str,
        lb: str,
        eb: str,
        bp_cluster: str,
        karyotype: str,
        derived: bool,
        knot: RepeatKnotSpec | None = None,
    ) -> dict[str, Any]:
        return {
            "adj_id": adj_id,
            "seg_a": s[la],
            "ext_a": ea,
            "seg_b": s[lb],
            "ext_b": eb,
            "adjacency_class": "DARK_SPAN" if knot is not None else "TIGHT",
            "dark_span_len_bp": int(knot.length_bp) if knot is not None else 0,
            "dominant_knot_class": knot.knot_class if knot is not None else None,
            "bp_cluster_id": bp_cluster,
            "karyotype_class": karyotype,
            "post_support": 1.0,
            "is_derived_polarized": derived,
        }

    rows = [
        # Standard colinear backbone (with DARK_SPAN knots between SEG_1-2, SEG_3-4, SEG_5-6)
        _row("ADJ_STD_12", "SEG_1", "tail", "SEG_2", "head", "BC_1", "std", False, k_by_pair[("SEG_1", "SEG_2")]),
        _row("ADJ_STD_23", "SEG_2", "tail", "SEG_3", "head", "COLINEAR", "std", False),
        _row("ADJ_STD_34", "SEG_3", "tail", "SEG_4", "head", "BC_1", "std", False, k_by_pair[("SEG_3", "SEG_4")]),
        _row("ADJ_STD_45", "SEG_4", "tail", "SEG_5", "head", "BC_2", "std", False),
        _row("ADJ_STD_56", "SEG_5", "tail", "SEG_6", "head", "BC_3", "std", False, k_by_pair[("SEG_5", "SEG_6")]),
        _row("ADJ_STD_67", "SEG_6", "tail", "SEG_7", "head", "COLINEAR", "std", False),
        # Derived inversion breakpoints (t-t and h-h)
        _row("ADJ_INV_13", "SEG_1", "tail", "SEG_3", "tail", "BC_1", "inv", True, k_by_pair[("SEG_1", "SEG_2")]),
        _row("ADJ_INV_24", "SEG_2", "head", "SEG_4", "head", "BC_1", "inv", True, k_by_pair[("SEG_3", "SEG_4")]),
        # Derived insertion boundaries (SEG_4:t -> SEG_ins:h and SEG_ins:t -> SEG_5:h)
        _row("ADJ_INS_4I", "SEG_4", "tail", "SEG_ins", "head", "BC_2", "ins", True),
        _row("ADJ_INS_I5", "SEG_ins", "tail", "SEG_5", "head", "BC_2", "ins", True),
        # Derived translocation breakpoint (SEG_5:t detached onto chr2_trx)
        _row("ADJ_TRX_6H", "SEG_6", "head", "SEG_7", "tail", "BC_3", "trx", True, k_by_pair[("SEG_5", "SEG_6")]),
    ]
    return pd.DataFrame(rows)


def _find_clade_branch(
    ts: tskit.TreeSequence, pos: float, carrier_nodes: list[int]
) -> tuple[int, int]:
    """Find (child_node, parent_node) of the MRCA of carrier_nodes in tree at pos."""
    tree = ts.at(pos)
    active = [n for n in carrier_nodes if tree.parent(n) != tskit.NULL]
    if len(active) >= 2:
        mrca = tree.mrca(*active)
        if mrca != tskit.NULL:
            parent = tree.parent(mrca)
            return int(mrca), int(parent)
    if active:
        return int(active[0]), int(tree.parent(active[0]))
    return -1, -1


def _build_rearrangements_df(
    ts: tskit.TreeSequence,
    segments: list[SegmentSpec],
    hap_lookup: dict[str, dict[str, Any]],
    config: SimulationConfig,
) -> pd.DataFrame:
    inv_carriers = [r["node_id"] for r in hap_lookup.values() if not r["is_outgroup"] and r["inv"] == 1]
    ins_carriers = [r["node_id"] for r in hap_lookup.values() if not r["is_outgroup"] and r["ins"] == 1]
    trx_carriers = [r["node_id"] for r in hap_lookup.values() if not r["is_outgroup"] and r["trx"] == 1]

    inv_child, inv_parent = _find_clade_branch(ts, 0.5 * (segments[1].tskit_left + segments[2].tskit_right), inv_carriers)
    ins_child, ins_parent = _find_clade_branch(ts, 0.5 * (segments[7].tskit_left + segments[7].tskit_right), ins_carriers)
    trx_child, trx_parent = _find_clade_branch(ts, 0.5 * (segments[5].tskit_left + segments[6].tskit_right), trx_carriers)

    herb_inv_ages = [
        r["time"] for r in hap_lookup.values() if not r["is_outgroup"] and r["inv"] == 1 and r["time"] > 0
    ]
    herb_ins_ages = [
        r["time"] for r in hap_lookup.values() if not r["is_outgroup"] and r["ins"] == 1 and r["time"] > 0
    ]
    herb_trx_ages = [
        r["time"] for r in hap_lookup.values() if not r["is_outgroup"] and r["trx"] == 1 and r["time"] > 0
    ]

    rows = [
        {
            "event_id": "EVT_INV_1",
            "event_type": "inversion",
            "bp_cluster_id": "BC_1",
            "tskit_left": float(segments[1].tskit_left),
            "tskit_right": float(segments[2].tskit_right),
            "branch_child_node": inv_child,
            "branch_parent_node": inv_parent,
            "t_map_gen": float(config.t_inv),
            "t_ci_low": float(max(max(herb_inv_ages, default=0.0), 0.70 * config.t_inv)),
            "t_ci_high": float(1.33 * config.t_inv),
            "herbarium_min_age_bound": float(max(herb_inv_ages, default=0.0)),
            "post_support": 1.0,
            "is_derived_polarized": True,
            "notes": "SEG_2-SEG_3 paracentric inversion",
        },
        {
            "event_id": "EVT_INS_1",
            "event_type": "insertion",
            "bp_cluster_id": "BC_2",
            "tskit_left": float(segments[7].tskit_left),
            "tskit_right": float(segments[7].tskit_right),
            "branch_child_node": ins_child,
            "branch_parent_node": ins_parent,
            "t_map_gen": float(config.t_ins),
            "t_ci_low": float(max(max(herb_ins_ages, default=0.0), 0.75 * config.t_ins)),
            "t_ci_high": float(1.31 * config.t_ins),
            "herbarium_min_age_bound": float(max(herb_ins_ages, default=0.0)),
            "post_support": 1.0,
            "is_derived_polarized": True,
            "notes": "SEG_ins polymorphic Dollo insertion between SEG_4 and SEG_5",
        },
        {
            "event_id": "EVT_TRX_1",
            "event_type": "translocation",
            "bp_cluster_id": "BC_3",
            "tskit_left": float(segments[5].tskit_left),
            "tskit_right": float(segments[6].tskit_right),
            "branch_child_node": trx_child,
            "branch_parent_node": trx_parent,
            "t_map_gen": float(config.t_trx),
            "t_ci_low": float(max(max(herb_trx_ages, default=0.0), 0.70 * config.t_trx)),
            "t_ci_high": float(1.30 * config.t_trx),
            "herbarium_min_age_bound": float(max(herb_trx_ages, default=0.0)),
            "post_support": 1.0,
            "is_derived_polarized": True,
            "notes": "SEG_6-SEG_7 reciprocal translocation onto chr2_trx",
        },
    ]
    return pd.DataFrame(rows)
