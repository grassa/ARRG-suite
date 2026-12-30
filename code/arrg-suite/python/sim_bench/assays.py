"""Multi-tier sequencing assay synthesizer from simulated ARRG ground truth.

Generates:
- Cohort metadata TSVs (`individuals.tsv`, `samples.tsv`, `libraries.tsv`, `pedigree.tsv`)
- Tier 1 phased assemblies (PanSN `ind#H1#chr1` FASTA) + `repeats.fasta`
- Tier 2 modern paired-end WGS FASTQs + long-read/Hi-C linkage HAIRS TSV
- Tier 3 damaged historic/herbarium FASTQs (5' C->T, 3' G->A terminal deamination
  + organellar plastid bycatch reads)
- Tier 4 targeted capture FASTQs
- Tier 5 single-reference VCF + callable BED (omitting SEG_ins & masking inversion BPs)
- Outgroup FASTAs (`outgroup_1.fa`..`outgroup_3.fa`) & F2 external genetic map TSV
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .simulator import BASES, CohortGroundTruth, revcomp


@dataclass(frozen=True)
class AssayConfig:
    """Configuration for multi-tier sequencing artifact synthesis."""

    seed: int = 101
    read_length: int = 100
    tier2_depth: float = 8.0
    tier2_insert_mean: float = 320.0
    tier2_insert_sd: float = 45.0
    tier2_error_rate: float = 0.002
    tier3_depth: float = 5.0
    tier3_frag_mean: float = 75.0
    tier3_damage_max: float = 0.32
    tier3_damage_lambda: float = 0.28
    tier3_plastid_frac: float = 0.15
    tier3_error_rate: float = 0.004
    tier4_depth: float = 12.0
    tier4_error_rate: float = 0.002
    tier4_overdispersion_phi: float = 0.08
    hairs_long_reads_per_ind: int = 60
    hairs_hic_pairs_per_ind: int = 40
    tier5_bp_mask_pad_bp: int = 2_500
    f2_map_bins: int = 10
    n_tier1_modern: int = 4


@dataclass
class AssayBundle:
    """Paths and in-memory summaries of generated assay artifacts."""

    out_dir: Path
    individuals_tsv: Path
    samples_tsv: Path
    libraries_tsv: Path
    pedigree_tsv: Path
    tier1_fasta: Path
    repeats_fasta: Path
    tier2_fastqs: dict[str, tuple[Path, Path]]
    tier2_hairs_tsv: Path
    tier3_fastqs: dict[str, tuple[Path, Path]]
    tier4_fastqs: dict[str, tuple[Path, Path]]
    tier5_vcf: Path
    tier5_callable_bed: Path
    outgroup_fastas: dict[str, Path]
    f2_genetic_map_tsv: Path
    libraries_df: pd.DataFrame
    hairs_df: pd.DataFrame
    f2_map_df: pd.DataFrame
    tier3_damage_stats: dict[str, dict[str, float]] = field(default_factory=dict)


def _assemble_physical_contigs(
    truth: CohortGroundTruth, hap_id: str
) -> dict[str, str]:
    """Assemble physical contig(s) for a haplotype with inversions, SEG_ins, trx, and knots."""
    seq = truth.haplotype_sequences[hap_id]
    seg_by_label = {s.segment_label: s for s in truth.segments}
    knot_by_pair = {(k.left_seg, k.right_seg): k.sequence for k in truth.repeat_knots}
    kmeta = truth.karyotype_map[hap_id]

    def _seg_seq(label: str, orient: int = 1) -> str:
        s = seg_by_label[label]
        sub = seq[s.tskit_left : s.tskit_right]
        return revcomp(sub) if orient < 0 else sub

    chr1_parts: list[str] = [_seg_seq("SEG_1", 1)]
    chr1_parts.append(knot_by_pair[("SEG_1", "SEG_2")])
    if kmeta["inv"] == 1:
        chr1_parts.append(_seg_seq("SEG_3", -1))
        chr1_parts.append(_seg_seq("SEG_2", -1))
    else:
        chr1_parts.append(_seg_seq("SEG_2", 1))
        chr1_parts.append(_seg_seq("SEG_3", 1))
    chr1_parts.append(knot_by_pair[("SEG_3", "SEG_4")])
    chr1_parts.append(_seg_seq("SEG_4", 1))
    if kmeta["ins"] == 1:
        chr1_parts.append(_seg_seq("SEG_ins", 1))
    chr1_parts.append(_seg_seq("SEG_5", 1))

    contigs: dict[str, str] = {}
    if kmeta["trx"] == 1:
        contigs["chr1"] = "".join(chr1_parts)
        contigs["chr2_trx"] = "".join(
            [
                knot_by_pair[("SEG_5", "SEG_6")],
                _seg_seq("SEG_6", 1),
                _seg_seq("SEG_7", 1),
            ]
        )
    else:
        chr1_parts.append(knot_by_pair[("SEG_5", "SEG_6")])
        chr1_parts.append(_seg_seq("SEG_6", 1))
        chr1_parts.append(_seg_seq("SEG_7", 1))
        contigs["chr1"] = "".join(chr1_parts)
    return contigs


def _mutate_reads_vectorized(
    seq: str, err_rate: float, rng: np.random.Generator
) -> str:
    if err_rate <= 0.0:
        return seq
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8).copy()
    mask = rng.random(len(arr)) < err_rate
    if mask.any():
        choices = np.frombuffer(b"ACGT", dtype=np.uint8)
        n_mut = int(mask.sum())
        arr[mask] = choices[rng.integers(0, 4, size=n_mut)]
    return arr.tobytes().decode("ascii")


def _apply_ancient_damage(
    frag: str,
    damage_max: float,
    damage_lambda: float,
    rng: np.random.Generator,
) -> tuple[str, int, int]:
    """Apply 5' C->T and 3' G->A terminal deamination to a DNA fragment."""
    arr = list(frag)
    flen = len(arr)
    n_5p_ct = 0
    n_3p_ga = 0
    for d in range(min(12, flen)):
        p_dmg = damage_max * float(np.exp(-damage_lambda * d))
        if arr[d] == "C" and rng.random() < p_dmg:
            arr[d] = "T"
            n_5p_ct += 1
        pos_3p = flen - 1 - d
        if arr[pos_3p] == "G" and rng.random() < p_dmg:
            arr[pos_3p] = "A"
            n_3p_ga += 1
    return "".join(arr), n_5p_ct, n_3p_ga


def _write_paired_fastq(
    r1_path: Path,
    r2_path: Path,
    read_pairs: list[tuple[str, str, str]],
) -> None:
    r1_path.parent.mkdir(parents=True, exist_ok=True)
    with r1_path.open("w", encoding="utf-8") as f1, r2_path.open("w", encoding="utf-8") as f2:
        for qname, seq1, seq2 in read_pairs:
            q1 = "I" * len(seq1)
            q2 = "I" * len(seq2)
            f1.write(f"@{qname}/1\n{seq1}\n+\n{q1}\n")
            f2.write(f"@{qname}/2\n{seq2}\n+\n{q2}\n")


def _sample_pe_reads_from_contigs(
    contigs_list: list[dict[str, str]],
    target_depth: float,
    read_length: int,
    insert_mean: float,
    insert_sd: float,
    err_rate: float,
    prefix: str,
    rng: np.random.Generator,
) -> list[tuple[str, str, str]]:
    pool: list[tuple[str, str]] = []
    for cdict in contigs_list:
        for cname, cseq in cdict.items():
            if len(cseq) >= read_length + 10:
                pool.append((cname, cseq))
    total_bp = sum(len(s) for _, s in pool)
    n_pairs = max(10, int(round(target_depth * (total_bp / 2.0) / (2.0 * read_length))))
    weights = np.array([len(s) for _, s in pool], dtype=float)
    weights /= weights.sum()

    pairs: list[tuple[str, str, str]] = []
    for idx in range(n_pairs):
        c_idx = int(rng.choice(len(pool), p=weights))
        cname, cseq = pool[c_idx]
        clen = len(cseq)
        ins_len = int(np.clip(rng.normal(insert_mean, insert_sd), read_length, min(clen, int(insert_mean + 4 * insert_sd))))
        start = int(rng.integers(0, max(1, clen - ins_len + 1)))
        frag = cseq[start : start + ins_len]
        r1 = _mutate_reads_vectorized(frag[:read_length], err_rate, rng)
        r2 = _mutate_reads_vectorized(revcomp(frag[-read_length:]), err_rate, rng)
        pairs.append((f"{prefix}_{cname}_{idx}", r1, r2))
    return pairs


def _write_tier1_and_repeats(
    truth: CohortGroundTruth, out_dir: Path, cfg: AssayConfig
) -> tuple[Path, Path, list[str]]:
    tier1_path = out_dir / "tier1_assemblies.fasta"
    repeats_path = out_dir / "repeats.fasta"

    modern_inds = truth.individuals_df[truth.individuals_df["role"] == "modern"]["individual_id"].tolist()
    tier1_inds = modern_inds[: max(2, min(cfg.n_tier1_modern, len(modern_inds)))]

    with tier1_path.open("w", encoding="utf-8") as fh:
        for ind_id in tier1_inds:
            for slot in ("H1", "H2"):
                hid = f"{ind_id}#{slot}"
                contigs = _assemble_physical_contigs(truth, hid)
                for cname, cseq in contigs.items():
                    # PanSN naming: ind#H1#chr1
                    header = f"{ind_id}#{slot}#{cname}"
                    fh.write(f">{header}\n")
                    for i in range(0, len(cseq), 80):
                        fh.write(cseq[i : i + 80] + "\n")

    with repeats_path.open("w", encoding="utf-8") as fh:
        for knot in truth.repeat_knots:
            fh.write(f">{knot.knot_id} class={knot.knot_class} left={knot.left_seg} right={knot.right_seg}\n")
            for i in range(0, len(knot.sequence), 80):
                fh.write(knot.sequence[i : i + 80] + "\n")

    return tier1_path, repeats_path, tier1_inds


def _generate_hairs(
    truth: CohortGroundTruth,
    target_inds: list[str],
    cfg: AssayConfig,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Synthesize long-read and Hi-C HAIRS linkage molecules across variable sites."""
    ts = truth.tree_sequence
    sites = [(int(v.site.position), v.alleles, v.genotypes) for v in ts.variants()]
    sample_col = {nid: idx for idx, nid in enumerate(ts.samples())}

    rows: list[dict[str, Any]] = []
    if len(sites) < 2:
        return pd.DataFrame(
            columns=["read_id", "individual_id", "assay_type", "trans_prob", "span_bp", "site_alleles"]
        )

    positions = np.array([s[0] for s in sites], dtype=int)
    max_pos = truth.segments[6].tskit_right

    for ind_id in target_inds:
        n1 = truth.haplotype_node_map[f"{ind_id}#H1"]
        n2 = truth.haplotype_node_map[f"{ind_id}#H2"]
        c1, c2 = sample_col[n1], sample_col[n2]

        # Long reads spanning ~2-15% of chromosome
        lr_span = max(800, int(0.08 * truth.config.total_length_bp))
        for m_idx in range(cfg.hairs_long_reads_per_ind):
            hap_col = c1 if rng.random() < 0.5 else c2
            start = int(rng.integers(0, max(1, max_pos - lr_span)))
            end = start + lr_span
            idx_lo = int(np.searchsorted(positions, start, side="left"))
            idx_hi = int(np.searchsorted(positions, end, side="right"))
            if idx_hi - idx_lo < 2:
                continue
            obs = []
            for s_idx in range(idx_lo, idx_hi):
                pos, alleles, genos = sites[s_idx]
                g = int(genos[hap_col])
                if g < 0:
                    continue
                if rng.random() < cfg.tier2_error_rate:
                    g = 1 - g if len(alleles) > 1 else g
                obs.append(f"{pos}:{g}:35")
            if len(obs) >= 2:
                rows.append(
                    {
                        "read_id": f"{ind_id}_LR_{m_idx:04d}",
                        "individual_id": ind_id,
                        "assay_type": "long_read",
                        "trans_prob": 0.005,
                        "span_bp": end - start,
                        "site_alleles": ";".join(obs),
                    }
                )

        # Hi-C contacts spanning long distances with higher trans probability
        for h_idx in range(cfg.hairs_hic_pairs_per_ind):
            trans = rng.random() < 0.04
            col_a = c1 if rng.random() < 0.5 else c2
            col_b = (c2 if col_a == c1 else c1) if trans else col_a
            s_a = int(rng.integers(0, len(sites) - 1))
            s_b = int(rng.integers(s_a + 1, len(sites)))
            pa, _, ga = sites[s_a]
            pb, _, gb = sites[s_b]
            va, vb = int(ga[col_a]), int(gb[col_b])
            if va < 0 or vb < 0:
                continue
            rows.append(
                {
                    "read_id": f"{ind_id}_HIC_{h_idx:04d}",
                    "individual_id": ind_id,
                    "assay_type": "hic",
                    "trans_prob": 0.04,
                    "span_bp": abs(pb - pa),
                    "site_alleles": f"{pa}:{va}:30;{pb}:{vb}:30",
                }
            )

    return pd.DataFrame(rows)


def _write_tier5_ref_vcf_and_bed(
    truth: CohortGroundTruth,
    out_dir: Path,
    cfg: AssayConfig,
    rng: np.random.Generator,
) -> tuple[Path, Path]:
    """Emit Tier 5 single-ref VCF + callable BED omitting SEG_ins and masking BPs."""
    vcf_path = out_dir / "tier5_cohort.vcf"
    bed_path = out_dir / "tier5_callable.bed"

    inv_left = truth.segments[1].tskit_left
    inv_right = truth.segments[2].tskit_right
    trx_bp = truth.segments[5].tskit_left
    ins_left = truth.segments[7].tskit_left  # SEG_1..SEG_7 end; SEG_ins omitted!
    pad = min(cfg.tier5_bp_mask_pad_bp, max(200, (inv_right - inv_left) // 10))

    masked = sorted(
        [
            (max(0, inv_left - pad), min(ins_left, inv_left + pad)),
            (max(0, inv_right - pad), min(ins_left, inv_right + pad)),
            (max(0, trx_bp - pad), min(ins_left, trx_bp + pad)),
        ]
    )

    # Compute complement callable intervals on chr1 [0, ins_left)
    callable_intervals: list[tuple[int, int]] = []
    cur = 0
    for m_start, m_end in masked:
        if m_start > cur:
            callable_intervals.append((cur, m_start))
        cur = max(cur, m_end)
    if cur < ins_left:
        callable_intervals.append((cur, ins_left))

    with bed_path.open("w", encoding="utf-8") as bfh:
        for a, b in callable_intervals:
            bfh.write(f"chr1\t{a}\t{b}\n")

    modern_inds = truth.individuals_df[~truth.individuals_df["is_outgroup"]]["individual_id"].tolist()
    ts = truth.tree_sequence
    sample_col = {nid: idx for idx, nid in enumerate(ts.samples())}

    def _is_callable(pos: int) -> bool:
        return any(a <= pos < b for a, b in callable_intervals)

    with vcf_path.open("w", encoding="utf-8") as vfh:
        vfh.write("##fileformat=VCFv4.2\n")
        vfh.write(f"##contig=<ID=chr1,length={ins_left}>\n")
        vfh.write("##INFO=<ID=SEG,Number=1,Type=String,Description=\"Homologous segment\">\n")
        vfh.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        vfh.write("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n")
        vfh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(modern_inds) + "\n")

        for v in ts.variants():
            pos = int(v.site.position)
            # Explicitly omit SEG_ins and mask breakpoint neighborhoods
            if pos >= ins_left or not _is_callable(pos):
                continue
            alleles = v.alleles
            if len(alleles) < 2:
                continue
            ref = alleles[0]
            alts = ",".join(alleles[1:])
            gt_fields = []
            for ind_id in modern_inds:
                c1 = sample_col[truth.haplotype_node_map[f"{ind_id}#H1"]]
                c2 = sample_col[truth.haplotype_node_map[f"{ind_id}#H2"]]
                g1, g2 = int(v.genotypes[c1]), int(v.genotypes[c2])
                if g1 < 0 or g2 < 0:
                    gt_fields.append("./.:0")
                else:
                    dp = int(rng.poisson(cfg.tier2_depth))
                    gt_fields.append(f"{g1}/{g2}:{dp}")
            seg_lbl = next(
                (s.segment_label for s in truth.segments if s.tskit_left <= pos < s.tskit_right),
                "SEG_1",
            )
            vfh.write(f"chr1\t{pos + 1}\tvar_{v.site.id}\t{ref}\t{alts}\t60\tPASS\tSEG={seg_lbl}\tGT:DP\t" + "\t".join(gt_fields) + "\n")

    return vcf_path, bed_path


def _build_f2_genetic_map(truth: CohortGroundTruth, cfg: AssayConfig) -> pd.DataFrame:
    """Bin simulated F2 crossovers into an external genetic map TSV."""
    ins_left = truth.segments[7].tskit_left
    n_bins = max(4, cfg.f2_map_bins)
    edges = np.linspace(0, ins_left, n_bins + 1, dtype=int)
    n_meioses = max(1, 2 * truth.config.n_f2_offspring)

    xo_positions = truth.f2_crossovers["xo_pos_bp"].to_numpy(dtype=float) if len(truth.f2_crossovers) else np.array([], dtype=float)
    rows: list[dict[str, Any]] = []
    for b_idx in range(n_bins):
        a, b = int(edges[b_idx]), int(edges[b_idx + 1])
        cnt = int(np.sum((xo_positions >= a) & (xo_positions < b)))
        rf = cnt / n_meioses
        # Haldane map function (with small floor to avoid -inf)
        cm = -50.0 * np.log(max(1e-6, 1.0 - 2.0 * min(0.499, rf)))
        len_mb = max(1e-9, (b - a) / 1e6)
        rows.append(
            {
                "chrom": "chr1",
                "bin_start": a,
                "bin_end": b,
                "bin_mid": int(0.5 * (a + b)),
                "n_crossovers": cnt,
                "n_meioses": n_meioses,
                "rf_est": round(float(rf), 6),
                "cm_est": round(float(cm), 6),
                "r_cm_mb_est": round(float(cm / len_mb), 6),
            }
        )
    return pd.DataFrame(rows)


def generate_assays(
    truth: CohortGroundTruth,
    out_dir: str | Path,
    assay_config: AssayConfig | None = None,
) -> AssayBundle:
    """Synthesize all Tier 1-5 sequencing artifacts, metadata TSVs, outgroup FASTAs, and F2 map."""
    cfg = assay_config or AssayConfig()
    rng = np.random.default_rng(cfg.seed)
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # 1. Metadata TSVs (individuals, samples, pedigree)
    individuals_tsv = out_path / "individuals.tsv"
    samples_tsv = out_path / "samples.tsv"
    pedigree_tsv = out_path / "pedigree.tsv"
    truth.individuals_df.to_csv(individuals_tsv, sep="\t", index=False)
    truth.samples_df.to_csv(samples_tsv, sep="\t", index=False)
    truth.pedigree_df.to_csv(pedigree_tsv, sep="\t", index=False)

    # 2. Tier 1 phased assemblies + repeats.fasta
    tier1_fasta, repeats_fasta, tier1_inds = _write_tier1_and_repeats(truth, out_path, cfg)

    # 3. Tier 2 modern paired-end WGS FASTQs + HAIRS TSV
    lib_rows: list[dict[str, Any]] = []
    smp_by_ind = dict(zip(truth.samples_df["individual_id"], truth.samples_df["sample_id"]))
    for ind_id in tier1_inds:
        lib_rows.append(
            {
                "library_id": f"LIB_T1_{ind_id}",
                "sample_id": smp_by_ind[ind_id],
                "assay_tier": "haplotype_assembly",
                "data_path": str(tier1_fasta),
                "prep_type": "hifi_phased_asm",
                "mu_depth": 30.0,
                "error_rate": 0.0005,
                "overdispersion_phi": 0.01,
                "contam_rate": 0.0,
                "is_tier5_external": False,
            }
        )

    modern_inds = truth.individuals_df[truth.individuals_df["role"] == "modern"]["individual_id"].tolist()
    tier2_fastqs: dict[str, tuple[Path, Path]] = {}
    t2_dir = out_path / "tier2_wgs"
    for ind_id in modern_inds:
        c1 = _assemble_physical_contigs(truth, f"{ind_id}#H1")
        c2 = _assemble_physical_contigs(truth, f"{ind_id}#H2")
        pairs = _sample_pe_reads_from_contigs(
            [c1, c2],
            target_depth=cfg.tier2_depth,
            read_length=cfg.read_length,
            insert_mean=cfg.tier2_insert_mean,
            insert_sd=cfg.tier2_insert_sd,
            err_rate=cfg.tier2_error_rate,
            prefix=f"T2_{ind_id}",
            rng=rng,
        )
        r1 = t2_dir / f"{ind_id}_R1.fastq"
        r2 = t2_dir / f"{ind_id}_R2.fastq"
        _write_paired_fastq(r1, r2, pairs)
        tier2_fastqs[ind_id] = (r1, r2)
        lib_rows.append(
            {
                "library_id": f"LIB_T2_{ind_id}",
                "sample_id": smp_by_ind[ind_id],
                "assay_tier": "modern_wgs",
                "data_path": str(r1),
                "prep_type": "illumina_pe",
                "mu_depth": cfg.tier2_depth,
                "error_rate": cfg.tier2_error_rate,
                "overdispersion_phi": 0.03,
                "contam_rate": 0.0,
                "is_tier5_external": False,
            }
        )

    hairs_df = _generate_hairs(truth, modern_inds, cfg, rng)
    tier2_hairs_tsv = out_path / "tier2_hairs.tsv"
    hairs_df.to_csv(tier2_hairs_tsv, sep="\t", index=False)

    # 4. Tier 3 damaged herbarium FASTQs (5' C->T, 3' G->A + organellar plastid bycatch)
    herb_inds = truth.individuals_df[truth.individuals_df["role"] == "herbarium"]["individual_id"].tolist()
    tier3_fastqs: dict[str, tuple[Path, Path]] = {}
    tier3_damage_stats: dict[str, dict[str, float]] = {}
    t3_dir = out_path / "tier3_herbarium"
    for ind_id in herb_inds:
        c1 = _assemble_physical_contigs(truth, f"{ind_id}#H1")
        c2 = _assemble_physical_contigs(truth, f"{ind_id}#H2")
        pool = [(k, v) for cdict in (c1, c2) for k, v in cdict.items() if len(v) >= cfg.read_length]
        nuclear_bp = sum(len(v) for _, v in pool)
        n_total = max(20, int(round(cfg.tier3_depth * (nuclear_bp / 2.0) / cfg.read_length)))
        n_plastid = max(2, int(round(n_total * cfg.tier3_plastid_frac)))
        n_nuclear = max(10, n_total - n_plastid)

        weights = np.array([len(v) for _, v in pool], dtype=float)
        weights /= weights.sum()

        pairs_t3: list[tuple[str, str, str]] = []
        ct_5p_count = 0
        ga_3p_count = 0
        eff_rlen = min(cfg.read_length, max(45, int(cfg.tier3_frag_mean)))

        for idx in range(n_nuclear):
            cname, cseq = pool[int(rng.choice(len(pool), p=weights))]
            flen = int(np.clip(rng.normal(cfg.tier3_frag_mean, 12.0), eff_rlen, min(len(cseq), 140)))
            start = int(rng.integers(0, max(1, len(cseq) - flen + 1)))
            frag, c_ct, c_ga = _apply_ancient_damage(
                cseq[start : start + flen], cfg.tier3_damage_max, cfg.tier3_damage_lambda, rng
            )
            ct_5p_count += c_ct
            ga_3p_count += c_ga
            r1 = _mutate_reads_vectorized(frag[:eff_rlen], cfg.tier3_error_rate, rng)
            r2 = _mutate_reads_vectorized(revcomp(frag[-eff_rlen:]), cfg.tier3_error_rate, rng)
            pairs_t3.append((f"T3_{ind_id}_{cname}_{idx}", r1, r2))

        cp_seq = truth.plastid_sequence
        for idx in range(n_plastid):
            flen = int(np.clip(rng.normal(cfg.tier3_frag_mean, 12.0), eff_rlen, min(len(cp_seq), 140)))
            start = int(rng.integers(0, max(1, len(cp_seq) - flen + 1)))
            frag, c_ct, c_ga = _apply_ancient_damage(
                cp_seq[start : start + flen], cfg.tier3_damage_max, cfg.tier3_damage_lambda, rng
            )
            ct_5p_count += c_ct
            ga_3p_count += c_ga
            r1 = _mutate_reads_vectorized(frag[:eff_rlen], cfg.tier3_error_rate, rng)
            r2 = _mutate_reads_vectorized(revcomp(frag[-eff_rlen:]), cfg.tier3_error_rate, rng)
            pairs_t3.append((f"T3_{ind_id}_cpDNA_bycatch_{idx}", r1, r2))

        r1_p = t3_dir / f"{ind_id}_R1.fastq"
        r2_p = t3_dir / f"{ind_id}_R2.fastq"
        _write_paired_fastq(r1_p, r2_p, pairs_t3)
        tier3_fastqs[ind_id] = (r1_p, r2_p)
        tier3_damage_stats[ind_id] = {
            "n_nuclear_pairs": float(n_nuclear),
            "n_plastid_bycatch_pairs": float(n_plastid),
            "plastid_bycatch_frac": float(n_plastid / max(1, n_nuclear + n_plastid)),
            "n_5p_c_to_t": float(ct_5p_count),
            "n_3p_g_to_a": float(ga_3p_count),
        }
        lib_rows.append(
            {
                "library_id": f"LIB_T3_{ind_id}",
                "sample_id": smp_by_ind[ind_id],
                "assay_tier": "historic_wgs",
                "data_path": str(r1_p),
                "prep_type": "herbarium_ss_dna",
                "mu_depth": cfg.tier3_depth,
                "error_rate": cfg.tier3_error_rate,
                "overdispersion_phi": 0.12,
                "contam_rate": 0.02,
                "is_tier5_external": False,
            }
        )

    # 5. Tier 4 targeted capture FASTQs (focused on targeted probe baits)
    t4_dir = out_path / "tier4_capture"
    tier4_fastqs: dict[str, tuple[Path, Path]] = {}
    t4_targets = modern_inds[: max(2, min(4, len(modern_inds)))]
    bait_segs = {truth.segments[0].segment_label, truth.segments[2].segment_label, truth.segments[4].segment_label, truth.segments[7].segment_label}
    for ind_id in t4_targets:
        bait_contigs = []
        for slot in ("H1", "H2"):
            hid = f"{ind_id}#{slot}"
            seq = truth.haplotype_sequences[hid]
            kmeta = truth.karyotype_map[hid]
            bdict = {}
            for seg in truth.segments:
                if seg.segment_label in bait_segs:
                    if seg.segment_label == "SEG_ins" and kmeta["ins"] == 0:
                        continue
                    bdict[seg.segment_label] = seq[seg.tskit_left : seg.tskit_right]
            bait_contigs.append(bdict)
        pairs_t4 = _sample_pe_reads_from_contigs(
            bait_contigs,
            target_depth=cfg.tier4_depth,
            read_length=cfg.read_length,
            insert_mean=240.0,
            insert_sd=30.0,
            err_rate=cfg.tier4_error_rate,
            prefix=f"T4_{ind_id}",
            rng=rng,
        )
        r1_p = t4_dir / f"{ind_id}_R1.fastq"
        r2_p = t4_dir / f"{ind_id}_R2.fastq"
        _write_paired_fastq(r1_p, r2_p, pairs_t4)
        tier4_fastqs[ind_id] = (r1_p, r2_p)
        lib_rows.append(
            {
                "library_id": f"LIB_T4_{ind_id}",
                "sample_id": smp_by_ind[ind_id],
                "assay_tier": "targeted",
                "data_path": str(r1_p),
                "prep_type": "probe_capture",
                "mu_depth": cfg.tier4_depth,
                "error_rate": cfg.tier4_error_rate,
                "overdispersion_phi": cfg.tier4_overdispersion_phi,
                "contam_rate": 0.0,
                "is_tier5_external": False,
            }
        )

    # 6. Tier 5 single-reference VCF + callable BED
    tier5_vcf, tier5_callable_bed = _write_tier5_ref_vcf_and_bed(truth, out_path, cfg, rng)
    lib_rows.append(
        {
            "library_id": "LIB_T5_EXTERNAL",
            "sample_id": smp_by_ind[modern_inds[0]],
            "assay_tier": "reference_vcf",
            "data_path": str(tier5_vcf),
            "prep_type": "single_ref_vcf",
            "mu_depth": cfg.tier2_depth,
            "error_rate": cfg.tier2_error_rate,
            "overdispersion_phi": 0.05,
            "contam_rate": 0.0,
            "is_tier5_external": True,
        }
    )

    libraries_df = pd.DataFrame(lib_rows)
    libraries_tsv = out_path / "libraries.tsv"
    libraries_df.to_csv(libraries_tsv, sep="\t", index=False)

    # 7. Outgroup FASTAs (outgroup_1.fa .. outgroup_3.fa)
    outgroup_fastas: dict[str, Path] = {}
    for k_idx, (oname, oseq) in enumerate(sorted(truth.outgroup_sequences.items()), start=1):
        fa_path = out_path / f"outgroup_{k_idx}.fa"
        with fa_path.open("w", encoding="utf-8") as fh:
            fh.write(f">{oname} taxon=Outgroup_{k_idx} model=HKY85_kappa3.2\n")
            for i in range(0, len(oseq), 80):
                fh.write(oseq[i : i + 80] + "\n")
        outgroup_fastas[oname] = fa_path

    # 8. F2 external genetic map TSV
    f2_map_df = _build_f2_genetic_map(truth, cfg)
    f2_genetic_map_tsv = out_path / "f2_genetic_map.tsv"
    f2_map_df.to_csv(f2_genetic_map_tsv, sep="\t", index=False)

    return AssayBundle(
        out_dir=out_path,
        individuals_tsv=individuals_tsv,
        samples_tsv=samples_tsv,
        libraries_tsv=libraries_tsv,
        pedigree_tsv=pedigree_tsv,
        tier1_fasta=tier1_fasta,
        repeats_fasta=repeats_fasta,
        tier2_fastqs=tier2_fastqs,
        tier2_hairs_tsv=tier2_hairs_tsv,
        tier3_fastqs=tier3_fastqs,
        tier4_fastqs=tier4_fastqs,
        tier5_vcf=tier5_vcf,
        tier5_callable_bed=tier5_callable_bed,
        outgroup_fastas=outgroup_fastas,
        f2_genetic_map_tsv=f2_genetic_map_tsv,
        libraries_df=libraries_df,
        hairs_df=hairs_df,
        f2_map_df=f2_map_df,
        tier3_damage_stats=tier3_damage_stats,
    )
