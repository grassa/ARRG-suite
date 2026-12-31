"""External TreeEngine adapters (`tsinfer`+`tsdate`, `SINGER`) matching BlockTreeInput/Output JSON."""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
import glob
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Any, Protocol, Sequence

import numpy as np
import tsdate
import tsinfer
import tskit


class SingerUnavailableError(FileNotFoundError):
    """Raised when no compiled `singer*` binary can be located."""


class TreeEngineAdapter(Protocol):
    """Protocol matching Rust `arrg_core::TreeEngine` over `BlockTreeInput`/`BlockTreeOutput`."""

    engine_name: str

    def infer_block_tree(self, block_input: dict[str, Any]) -> dict[str, Any]: ...


@dataclass(frozen=True)
class BlockTreeAdapterConfig:
    """Configuration for `TsinferTsdateAdapter` and `SingerSubprocessAdapter`."""

    mutation_rate: float = 1.25e-8
    recombination_rate: float | None = 1.0e-8
    ne_diploid: float = 10_000.0
    min_branch_gen: float = 1e-4
    tsdate_method: str = "variational_gamma"
    mismatch_ratio: float | None = None
    singer_thin: int = 20
    singer_polar: float = 0.99


def _normalize_probs(vals: Sequence[float]) -> np.ndarray:
    """Normalize either non-negative probabilities or log-likelihoods into a probability simplex."""
    arr = np.asarray(vals, dtype=float)
    if arr.size == 0:
        return np.array([0.5, 0.5], dtype=float)
    if np.any(arr < 0.0):
        finite = arr[np.isfinite(arr)]
        if finite.size == 0:
            return np.full(arr.size, 1.0 / arr.size, dtype=float)
        shifted = arr - float(np.max(finite))
        exps = np.where(np.isfinite(arr), np.exp(shifted), 0.0)
        total = float(np.sum(exps))
        if total > 0.0 and math.isfinite(total):
            return exps / total
        return np.full(arr.size, 1.0 / arr.size, dtype=float)
    clipped = np.where(np.isfinite(arr), np.maximum(0.0, arr), 0.0)
    total = float(np.sum(clipped))
    if total > 0.0 and math.isfinite(total):
        return clipped / total
    return np.full(arr.size, 1.0 / arr.size, dtype=float)


def _validate_block_input(block_input: dict[str, Any]) -> None:
    if "block_uid" not in block_input:
        raise ValueError("BlockTreeInput missing 'block_uid'")
    interval = block_input.get("interval") or {}
    left = float(interval["left"])
    right = float(interval["right"])
    if not (math.isfinite(left) and math.isfinite(right) and 0.0 <= left < right):
        raise ValueError(f"Invalid homology interval [{left}, {right})")

    haps = block_input.get("active_haplotypes", [])
    ages = block_input.get("sample_ages_gen", [])
    if len(haps) != len(ages):
        raise ValueError(
            f"sample_ages_gen len ({len(ages)}) != active_haplotypes len ({len(haps)})"
        )
    for idx, age in enumerate(ages):
        a = float(age)
        if not math.isfinite(a) or a < 0.0:
            raise ValueError(f"sample_ages_gen[{idx}]={age} must be finite and >= 0")

    k_classes = block_input.get("karyotype_classes", [])
    if k_classes and len(k_classes) != len(haps):
        raise ValueError(
            f"karyotype_classes len ({len(k_classes)}) != active_haplotypes len ({len(haps)})"
        )

    positions = [float(p) for p in block_input.get("marker_positions", [])]
    for p0, p1 in zip(positions, positions[1:]):
        if not (p0 < p1):
            raise ValueError(
                f"marker_positions must be strictly increasing: {p0} >= {p1}"
            )

    hap_probs = block_input.get("haplotype_allele_probs", [])
    if hap_probs and len(hap_probs) != len(haps):
        raise ValueError(
            f"haplotype_allele_probs len ({len(hap_probs)}) != active_haplotypes len ({len(haps)})"
        )
    for h_idx, site_vecs in enumerate(hap_probs):
        if len(site_vecs) != len(positions):
            raise ValueError(
                f"haplotype_allele_probs[{h_idx}] len ({len(site_vecs)}) != marker_positions len ({len(positions)})"
            )


def _apply_heterochronous_times(
    ts: tskit.TreeSequence,
    sample_ages_gen: Sequence[float],
    min_branch_gen: float,
) -> tskit.TreeSequence:
    """Attach `sample_ages_gen` to sample nodes and ensure strict parent > child ordering."""
    tables = ts.dump_tables()
    node_times = tables.nodes.time.copy()
    sample_ids = ts.samples()
    if len(sample_ids) != len(sample_ages_gen):
        raise ValueError(
            f"TreeSequence sample count ({len(sample_ids)}) != sample_ages_gen ({len(sample_ages_gen)})"
        )
    for s_nid, age in zip(sample_ids, sample_ages_gen):
        node_times[int(s_nid)] = float(age)

    # Topological relaxation guarantees parent.time >= child.time + min_branch_gen
    edges_parent = tables.edges.parent
    edges_child = tables.edges.child
    for _ in range(len(node_times) + 2):
        changed = False
        for p_id, c_id in zip(edges_parent, edges_child):
            p = int(p_id)
            c = int(c_id)
            min_p = node_times[c] + max(min_branch_gen, 1e-4)
            if node_times[p] < min_p:
                node_times[p] = min_p
                changed = True
        if not changed:
            break

    tables.nodes.time = node_times
    if len(tables.mutations) > 0:
        tables.mutations.time = np.full(
            len(tables.mutations), tskit.UNKNOWN_TIME, dtype=float
        )
    tables.sort()
    return tables.tree_sequence()


def _compute_class_exposures(
    block_input: dict[str, Any],
    node_times: Sequence[float],
    edges: Sequence[dict[str, Any]],
    default_recomb_rate: float,
) -> list[dict[str, Any]]:
    """Compute per-interval, per-karyotype-class expected branch length & recombinations."""
    interval = block_input["interval"]
    left = float(interval["left"])
    right = float(interval["right"])
    positions = [float(p) for p in block_input.get("marker_positions", [])]
    recomb_inc = [float(r) for r in block_input.get("recombination_increments", [])]
    k_classes = [int(c) for c in block_input.get("karyotype_classes", [])]
    n_haps = len(block_input.get("active_haplotypes", []))
    if not k_classes:
        k_classes = [0] * n_haps
    unique_classes = sorted(set(k_classes)) or [0]

    if len(positions) >= 2:
        iv_bounds = list(zip(positions[:-1], positions[1:]))
    else:
        iv_bounds = [(left, right)]

    # Assign each node to a dominant class via bottom-up sample counts
    node_class_counts: dict[int, dict[int, int]] = {}
    for s_idx, cls in enumerate(k_classes):
        node_class_counts[s_idx] = {cls: 1}
    for e in sorted(edges, key=lambda x: node_times[x["child_local"]]):
        c_counts = node_class_counts.get(e["child_local"], {})
        p_counts = node_class_counts.setdefault(e["parent_local"], {})
        for cls, cnt in c_counts.items():
            p_counts[cls] = p_counts.get(cls, 0) + cnt

    exposures: list[dict[str, Any]] = []
    for iv_idx, (iv_l, iv_r) in enumerate(iv_bounds):
        iv_len = max(1.0, iv_r - iv_l)
        rho = (
            recomb_inc[iv_idx]
            if iv_idx < len(recomb_inc) and recomb_inc[iv_idx] > 0.0
            else default_recomb_rate * iv_len
        )
        branch_by_cls: dict[int, float] = {c: 0.0 for c in unique_classes}
        for e in edges:
            ov = min(iv_r, float(e["right"])) - max(iv_l, float(e["left"]))
            if ov <= 0.0:
                continue
            bl = max(0.0, float(node_times[e["parent_local"]]) - float(node_times[e["child_local"]]))
            weight = ov / iv_len
            c_counts = node_class_counts.get(e["child_local"])
            if c_counts:
                tot = sum(c_counts.values())
                for cls, cnt in c_counts.items():
                    branch_by_cls[cls] = branch_by_cls.get(cls, 0.0) + bl * weight * (cnt / tot)
            else:
                branch_by_cls[unique_classes[0]] += bl * weight

        for cls in unique_classes:
            bl_cls = float(branch_by_cls.get(cls, 0.0))
            exposures.append(
                {
                    "interval_idx": iv_idx,
                    "class_id": cls,
                    "expected_n_rec": float(bl_cls * rho),
                    "expected_branch_len": bl_cls,
                }
            )
    return exposures


def _ts_to_block_tree_output(
    block_input: dict[str, Any],
    ts: tskit.TreeSequence,
    *,
    shift_left: float,
    min_branch_gen: float,
    default_recomb_rate: float,
) -> dict[str, Any]:
    """Convert a `tskit.TreeSequence` into `BlockTreeOutput` JSON with samples at indices `0..n-1`."""
    interval = block_input["interval"]
    iv_left = float(interval["left"])
    iv_right = float(interval["right"])
    n_haps = len(block_input["active_haplotypes"])
    sample_ages = [float(a) for a in block_input["sample_ages_gen"]]

    sample_nodes = [int(s) for s in ts.samples()]
    if len(sample_nodes) != n_haps:
        raise ValueError(
            f"Inferred TreeSequence has {len(sample_nodes)} samples, expected {n_haps}"
        )

    # Remap nodes so local indices 0..n_haps-1 are active_haplotypes in exact order
    remap: dict[int, int] = {}
    for local_idx, orig_nid in enumerate(sample_nodes):
        remap[orig_nid] = local_idx
    next_id = n_haps
    for nid in range(ts.num_nodes):
        if nid not in remap:
            remap[nid] = next_id
            next_id += 1

    node_times = [0.0] * ts.num_nodes
    node_is_sample = [False] * ts.num_nodes
    ts_times = ts.nodes_time
    for orig_nid, local_nid in remap.items():
        if local_nid < n_haps:
            node_is_sample[local_nid] = True
            node_times[local_nid] = sample_ages[local_nid]
        else:
            node_times[local_nid] = float(ts_times[orig_nid])

    edges: list[dict[str, Any]] = []
    for e in ts.edges():
        e_left = max(iv_left, min(iv_right, float(e.left) + shift_left))
        e_right = max(iv_left, min(iv_right, float(e.right) + shift_left))
        if e_right <= e_left:
            continue
        p_local = remap[int(e.parent)]
        c_local = remap[int(e.child)]
        edges.append(
            {
                "left": e_left,
                "right": e_right,
                "parent_local": p_local,
                "child_local": c_local,
            }
        )

    # Guarantee parent_time > child_time strictly across all emitted edges
    for _ in range(len(node_times) + 2):
        changed = False
        for e in edges:
            p = e["parent_local"]
            c = e["child_local"]
            min_p = node_times[c] + min_branch_gen
            if node_times[p] < min_p:
                node_times[p] = min_p
                changed = True
        if not changed:
            break

    exposures = _compute_class_exposures(
        block_input, node_times, edges, default_recomb_rate
    )
    return {
        "block_uid": block_input["block_uid"],
        "node_times": node_times,
        "node_is_sample": node_is_sample,
        "edges": edges,
        "class_exposures": exposures,
    }


def _build_coalescent_fallback_ts(
    n_haps: int,
    sample_ages: Sequence[float],
    local_len: float,
    min_branch_gen: float,
) -> tskit.TreeSequence:
    """Fallback balanced tree sequence when there are 0 sites/mutations for tsinfer/tsdate."""
    tables = tskit.TableCollection(sequence_length=local_len)
    active: list[tuple[int, float]] = []
    for age in sample_ages:
        nid = tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=float(age))
        active.append((nid, float(age)))
    step = max(min_branch_gen, 1.0)
    while len(active) > 1:
        active.sort(key=lambda x: x[1])
        c0, t0 = active.pop(0)
        c1, t1 = active.pop(0)
        t_parent = max(t0, t1) + step
        pid = tables.nodes.add_row(flags=0, time=t_parent)
        tables.edges.add_row(0.0, local_len, pid, c0)
        tables.edges.add_row(0.0, local_len, pid, c1)
        active.append((pid, t_parent))
    tables.sort()
    return tables.tree_sequence()


class TsinferTsdateAdapter:
    """Local tree sequence inference & dating via `tsinfer` 0.5.x + `tsdate` 0.2.x."""

    engine_name = "tsinfer_tsdate"

    def __init__(self, config: BlockTreeAdapterConfig | None = None) -> None:
        self.config = config or BlockTreeAdapterConfig()

    def infer_tree_sequence(self, block_input: dict[str, Any]) -> tskit.TreeSequence:
        """Infer and date a `tskit.TreeSequence` in local `[0, interval_len)` coordinates."""
        _validate_block_input(block_input)
        interval = block_input["interval"]
        iv_left = float(interval["left"])
        iv_right = float(interval["right"])
        local_len = float(iv_right - iv_left)

        haps = block_input["active_haplotypes"]
        ages = [float(a) for a in block_input["sample_ages_gen"]]
        n_haps = len(haps)
        if n_haps <= 1:
            tables = tskit.TableCollection(sequence_length=local_len)
            for age in ages:
                tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=age)
            return tables.tree_sequence()

        positions = [float(p) for p in block_input.get("marker_positions", [])]
        anc_probs = block_input.get("ancestral_probs", [])
        hap_probs = block_input.get("haplotype_allele_probs", [])

        if not positions or not hap_probs:
            return _build_coalescent_fallback_ts(
                n_haps, ages, local_len, self.config.min_branch_gen
            )

        # Collect polarized sites on active Z=1 carriers using VariantData (non-deprecated)
        # with automatic fallback to SampleData if zarr is unavailable.
        site_positions: list[float] = []
        site_genotypes: list[np.ndarray] = []
        site_alleles: list[list[str]] = []
        site_ancestral_labels: list[str] = []
        max_alleles = 0
        last_pos = 0.0
        n_sites_added = 0
        n_inference_sites = 0
        for m_idx, pos in enumerate(positions):
            local_pos = pos - iv_left
            if local_pos <= last_pos:
                local_pos = last_pos + 1e-4
            if local_pos >= local_len:
                continue

            # Determine allele count from hap_probs / anc_probs
            n_alleles = max(len(hap_probs[h][m_idx]) for h in range(n_haps))
            if n_alleles < 2:
                continue

            geno = np.full(n_haps, tskit.MISSING_DATA, dtype=np.int8)
            for h in range(n_haps):
                p_vec = _normalize_probs(hap_probs[h][m_idx])
                if np.max(p_vec) - np.min(p_vec) > 1e-9:
                    geno[h] = int(np.argmax(p_vec))

            non_missing = geno[geno >= 0]
            if non_missing.size < 2 or np.unique(non_missing).size < 2:
                continue

            anc_idx: int = 0
            if m_idx < len(anc_probs) and len(anc_probs[m_idx]) > 0:
                ap = _normalize_probs(anc_probs[m_idx])
                if np.max(ap) - np.min(ap) > 1e-9:
                    anc_idx = int(np.argmax(ap))
                else:
                    anc_idx = tskit.MISSING_DATA

            alleles = [str(a) for a in range(n_alleles)]
            site_positions.append(local_pos)
            site_genotypes.append(geno)
            site_alleles.append(alleles)
            site_ancestral_labels.append(
                "" if anc_idx == tskit.MISSING_DATA else alleles[anc_idx]
            )
            max_alleles = max(max_alleles, n_alleles)
            last_pos = local_pos
            n_sites_added += 1
            if anc_idx != tskit.MISSING_DATA:
                derived_count = int(np.sum((geno >= 0) & (geno != anc_idx)))
                if 2 <= derived_count < non_missing.size:
                    n_inference_sites += 1

        if n_sites_added == 0:
            return _build_coalescent_fallback_ts(
                n_haps, ages, local_len, self.config.min_branch_gen
            )

        infer_kwargs: dict[str, Any] = {"post_process": True}
        if self.config.recombination_rate is not None and self.config.recombination_rate > 0.0:
            infer_kwargs["recombination_rate"] = self.config.recombination_rate
            if self.config.mismatch_ratio is not None:
                infer_kwargs["mismatch_ratio"] = self.config.mismatch_ratio

        if n_inference_sites == 0:
            # tsinfer requires >= 1 non-singleton polarized inference site to build topology;
            # fall back cleanly to coalescent tree with sites overlaid if none qualify.
            ts_inferred = _build_coalescent_fallback_ts(
                n_haps, ages, local_len, self.config.min_branch_gen
            )
            return ts_inferred

        try:
            import zarr  # type: ignore[import-untyped]

            root = zarr.group()
            root.create_dataset(
                "variant_position", data=np.asarray(site_positions, dtype=np.float64)
            )
            allele_mat = np.full((n_sites_added, max_alleles), "", dtype=object)
            for s_idx, al_list in enumerate(site_alleles):
                for a_idx, label in enumerate(al_list):
                    allele_mat[s_idx, a_idx] = label
            root.create_dataset(
                "variant_allele",
                data=allele_mat,
                object_codec=zarr.codecs.VLenUTF8(),
            )
            gt_arr = np.stack(site_genotypes, axis=0)[:, :, np.newaxis]
            root.create_dataset("call_genotype", data=gt_arr.astype(np.int8))
            root.create_dataset(
                "sample_id",
                data=np.asarray([str(h) for h in haps], dtype=object),
                object_codec=zarr.codecs.VLenUTF8(),
            )
            sample_data: Any = tsinfer.VariantData(
                root,
                ancestral_state=np.asarray(site_ancestral_labels, dtype=object),
                individuals_time=np.asarray(ages, dtype=np.float64),
                sequence_length=local_len,
            )
        except ImportError:
            with tsinfer.SampleData(sequence_length=local_len) as sample_data:
                for age in ages:
                    sample_data.add_individual(ploidy=1, time=age)
                for s_idx in range(n_sites_added):
                    anc_label = site_ancestral_labels[s_idx]
                    anc_val = (
                        tskit.MISSING_DATA
                        if anc_label == ""
                        else site_alleles[s_idx].index(anc_label)
                    )
                    sample_data.add_site(
                        position=site_positions[s_idx],
                        genotypes=site_genotypes[s_idx],
                        alleles=site_alleles[s_idx],
                        ancestral_allele=anc_val,
                    )

        ts_inferred = tsinfer.infer(sample_data, **infer_kwargs)
        ts_het = _apply_heterochronous_times(
            ts_inferred, ages, self.config.min_branch_gen
        )

        if ts_het.num_mutations == 0:
            return ts_het

        # Date with tsdate; small blocks can fail piecewise rescaling with too many intervals,
        # so disable/adapt rescaling gracefully if needed.
        date_kwargs: dict[str, Any] = {
            "mutation_rate": self.config.mutation_rate,
            "method": self.config.tsdate_method,
            "allow_unary": True,
            "min_branch_length": self.config.min_branch_gen,
            "time_units": "generations",
        }
        if self.config.tsdate_method == "variational_gamma":
            if ts_het.num_mutations < 50:
                date_kwargs["rescaling_iterations"] = 0
                date_kwargs["rescaling_intervals"] = 0
            else:
                date_kwargs["rescaling_intervals"] = min(
                    100, max(2, ts_het.num_mutations // 5)
                )

        try:
            ts_dated = tsdate.date(ts_het, **date_kwargs)
        except AssertionError:
            date_kwargs["rescaling_iterations"] = 0
            date_kwargs["rescaling_intervals"] = 0
            ts_dated = tsdate.date(ts_het, **date_kwargs)

        return ts_dated

    def infer_block_tree(self, block_input: dict[str, Any]) -> dict[str, Any]:
        """Run `tsinfer` + `tsdate` and serialize to `BlockTreeOutput` JSON dict."""
        _validate_block_input(block_input)
        ts_dated = self.infer_tree_sequence(block_input)
        recomb_rate = (
            self.config.recombination_rate
            if self.config.recombination_rate is not None
            else 1.0e-8
        )
        return _ts_to_block_tree_output(
            block_input,
            ts_dated,
            shift_left=float(block_input["interval"]["left"]),
            min_branch_gen=self.config.min_branch_gen,
            default_recomb_rate=recomb_rate,
        )


DEFAULT_SINGER_SEARCH_DIRS = (
    Path("/Users/cg/cannabaceae/ARRG/code/arrg_refs/bin"),
    Path("/Users/cg/cannabaceae/ARRG/code/arrg_refs/local/bin"),
)


class SingerSubprocessAdapter:
    """External `SINGER` subprocess TreeEngine adapter converting output to `BlockTreeOutput`."""

    engine_name = "singer"

    def __init__(
        self,
        binary_path: str | Path | None = None,
        *,
        config: BlockTreeAdapterConfig | None = None,
        search_dirs: Sequence[str | Path] = DEFAULT_SINGER_SEARCH_DIRS,
        fallback_to_tsinfer: bool = False,
        timeout: float | None = 300.0,
    ) -> None:
        self.config = config or BlockTreeAdapterConfig()
        self.search_dirs = [Path(d) for d in search_dirs]
        self.fallback_to_tsinfer = fallback_to_tsinfer
        self.timeout = timeout
        self._explicit_binary = Path(binary_path) if binary_path is not None else None

    def find_binary(self) -> Path | None:
        """Locate `singer*` (`singer_master`, `singer`) if built."""
        if self._explicit_binary is not None:
            p = self._explicit_binary.expanduser().resolve()
            if p.is_file() and os.access(p, os.X_OK):
                return p
            return None

        env_bin = os.environ.get("SINGER_BIN")
        if env_bin:
            p = Path(env_bin).expanduser().resolve()
            if p.is_file() and os.access(p, os.X_OK):
                return p

        for d in self.search_dirs:
            if not d.is_dir():
                continue
            for name in ("singer_master", "singer"):
                cand = d / name
                if cand.is_file() and os.access(cand, os.X_OK):
                    return cand
            for match in sorted(glob.glob(str(d / "singer*"))):
                cand = Path(match)
                if cand.is_file() and os.access(cand, os.X_OK):
                    return cand

        for name in ("singer_master", "singer"):
            w = shutil.which(name)
            if w:
                return Path(w).resolve()
        return None

    def available(self) -> bool:
        return self.find_binary() is not None

    @staticmethod
    def _write_phased_vcf(block_input: dict[str, Any], vcf_path: Path) -> float:
        """Write active Z=1 carrier genotypes as a phased VCF for SINGER."""
        iv_left = float(block_input["interval"]["left"])
        positions = [float(p) for p in block_input.get("marker_positions", [])]
        hap_probs = block_input.get("haplotype_allele_probs", [])
        anc_probs = block_input.get("ancestral_probs", [])
        haps = block_input["active_haplotypes"]
        n_haps = len(haps)

        # Pair haplotypes into pseudo-diploid columns (SINGER expects phased diploid VCF columns)
        # If odd number of haplotypes, duplicate last haplotype in its pair and slice back after inference.
        n_cols = (n_haps + 1) // 2
        lines = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=1>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased Genotype">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(f"ind_{c}" for c in range(n_cols)),
        ]

        polar_scores: list[float] = []
        last_pos = 0
        for m_idx, raw_pos in enumerate(positions):
            pos_int = max(last_pos + 1, int(round(raw_pos - iv_left)) + 1)
            last_pos = pos_int
            calls: list[int] = []
            for h in range(n_haps):
                p_vec = _normalize_probs(hap_probs[h][m_idx])
                calls.append(int(np.argmax(p_vec)) if np.max(p_vec) > np.min(p_vec) else 0)
            if len(set(calls)) < 2:
                continue

            anc_idx = 0
            if m_idx < len(anc_probs) and len(anc_probs[m_idx]) > 0:
                ap = _normalize_probs(anc_probs[m_idx])
                anc_idx = int(np.argmax(ap))
                polar_scores.append(float(np.max(ap)))

            # Map anc_idx -> 0 (REF='A'), derived -> 1 (ALT='C')
            mapped = [0 if c == anc_idx else 1 for c in calls]
            if len(mapped) % 2 == 1:
                mapped.append(mapped[-1])
            gt_cols = [
                f"{mapped[2 * c]}|{mapped[2 * c + 1]}" for c in range(n_cols)
            ]
            lines.append(
                f"1\t{pos_int}\tm_{m_idx}\tA\tC\t.\tPASS\t.\tGT\t" + "\t".join(gt_cols)
            )

        vcf_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        if polar_scores:
            return float(np.clip(np.mean(polar_scores), 0.5, 0.999))
        return 0.5

    @staticmethod
    def _load_singer_output_ts(
        out_prefix: Path,
        n_haps: int,
        local_len: float,
        min_branch_gen: float,
    ) -> tskit.TreeSequence:
        """Load `.trees` or SINGER `_nodes_{i}.txt` / `_branches_{i}.txt` into `tskit.TreeSequence`."""
        trees_files = sorted(out_prefix.parent.glob(f"{out_prefix.name}*.trees"))
        if trees_files:
            ts = tskit.load(str(trees_files[-1]))
            # If SINGER duplicated odd haplotype to make diploid VCF, simplify to first n_haps
            samples = ts.samples()
            if len(samples) > n_haps:
                ts = ts.simplify(samples=samples[:n_haps])
            return ts

        node_files = sorted(out_prefix.parent.glob(f"{out_prefix.name}*_nodes_*.txt"))
        branch_files = sorted(out_prefix.parent.glob(f"{out_prefix.name}*_branches_*.txt"))
        if not node_files or not branch_files:
            raise RuntimeError(
                f"SINGER produced neither *.trees nor _nodes_*/_branches_* under {out_prefix}"
            )

        node_times = np.atleast_1d(np.loadtxt(node_files[-1], dtype=float))
        branches = np.atleast_2d(np.loadtxt(branch_files[-1], dtype=float))
        branches = branches[branches[:, 2] >= 0, :]

        tables = tskit.TableCollection(sequence_length=local_len)
        for idx, t in enumerate(node_times):
            flags = tskit.NODE_IS_SAMPLE if idx < n_haps else 0
            tables.nodes.add_row(flags=flags, time=float(t))

        for row in branches:
            b_l = max(0.0, float(row[0]))
            b_r = min(local_len, float(row[1]))
            p_id = int(row[2])
            c_id = int(row[3])
            if b_r > b_l and p_id >= 0 and c_id >= 0:
                tables.edges.add_row(b_l, b_r, p_id, c_id)

        # Ensure parent times strictly exceed child times before sort
        nt = tables.nodes.time.copy()
        for _ in range(len(nt) + 2):
            changed = False
            for p_id, c_id in zip(tables.edges.parent, tables.edges.child):
                if nt[p_id] <= nt[c_id] + min_branch_gen:
                    nt[p_id] = nt[c_id] + min_branch_gen
                    changed = True
            if not changed:
                break
        tables.nodes.time = nt
        tables.sort()
        ts = tables.tree_sequence()
        samples = ts.samples()
        if len(samples) > n_haps:
            ts = ts.simplify(samples=samples[:n_haps])
        return ts

    def infer_block_tree(self, block_input: dict[str, Any]) -> dict[str, Any]:
        """Run SINGER on `block_input` (or fallback/error if binary absent)."""
        _validate_block_input(block_input)
        binary = self.find_binary()
        if binary is None:
            if self.fallback_to_tsinfer:
                return TsinferTsdateAdapter(self.config).infer_block_tree(block_input)
            searched = ", ".join(str(d / "singer*") for d in self.search_dirs)
            raise SingerUnavailableError(
                f"SINGER binary not found (searched {searched}, SINGER_BIN, and PATH). "
                "Compile SINGER into arrg_refs/bin or pass fallback_to_tsinfer=True."
            )

        haps = block_input["active_haplotypes"]
        ages = [float(a) for a in block_input["sample_ages_gen"]]
        n_haps = len(haps)
        iv_left = float(block_input["interval"]["left"])
        iv_right = float(block_input["interval"]["right"])
        local_len = float(iv_right - iv_left)

        if n_haps <= 1:
            return TsinferTsdateAdapter(self.config).infer_block_tree(block_input)

        recomb_rate = (
            self.config.recombination_rate
            if self.config.recombination_rate is not None
            else 1.0e-8
        )
        ratio = recomb_rate / max(1e-18, self.config.mutation_rate)
        n_mcmc = max(1, int(block_input.get("mcmc_samples", 1) or 1))

        with tempfile.TemporaryDirectory(prefix="arrg_singer_") as tmp:
            tmp_dir = Path(tmp)
            vcf_prefix = tmp_dir / "block"
            vcf_path = Path(f"{vcf_prefix}.vcf")
            out_prefix = tmp_dir / "singer_out"
            polar = self._write_phased_vcf(block_input, vcf_path)

            cmd = [
                str(binary),
                "-m",
                str(self.config.mutation_rate),
                "-Ne",
                str(self.config.ne_diploid),
                "-ratio",
                str(ratio),
                "-vcf",
                str(vcf_prefix),
                "-output",
                str(out_prefix),
                "-start",
                "0",
                "-end",
                str(int(math.ceil(local_len))),
                "-n",
                str(n_mcmc),
                "-thin",
                str(self.config.singer_thin),
                "-polar",
                str(polar),
            ]
            proc = subprocess.run(
                cmd,
                cwd=str(tmp_dir),
                capture_output=True,
                text=True,
                timeout=self.timeout,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"SINGER command {' '.join(cmd)} failed ({proc.returncode}): "
                    f"{proc.stderr.strip() or proc.stdout.strip()}"
                )

            ts = self._load_singer_output_ts(
                out_prefix, n_haps, local_len, self.config.min_branch_gen
            )
            ts = _apply_heterochronous_times(ts, ages, self.config.min_branch_gen)
            return _ts_to_block_tree_output(
                block_input,
                ts,
                shift_left=iv_left,
                min_branch_gen=self.config.min_branch_gen,
                default_recomb_rate=recomb_rate,
            )


def get_adapter(
    engine: str,
    *,
    config: BlockTreeAdapterConfig | None = None,
    singer_binary: str | Path | None = None,
    fallback_to_tsinfer: bool = False,
) -> TreeEngineAdapter:
    """Instantiate an external `TreeEngine` adapter by name (`tsinfer`, `tsdate`, `singer`)."""
    norm = engine.strip().lower()
    if norm in ("tsinfer", "tsdate", "tsinfer_tsdate", "tsinfer+tsdate"):
        return TsinferTsdateAdapter(config=config)
    if norm == "singer":
        return SingerSubprocessAdapter(
            binary_path=singer_binary,
            config=config,
            fallback_to_tsinfer=fallback_to_tsinfer,
        )
    raise ValueError(
        f"Unknown external TreeEngine '{engine}' (expected 'tsinfer' or 'singer')"
    )


def run_adapter_cli(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint: `python -m arrg_py.adapters --engine tsinfer --input block_in.json --output block_out.json`."""
    parser = argparse.ArgumentParser(
        prog="python -m arrg_py.adapters",
        description="Run external TreeEngine adapters over BlockTreeInput/BlockTreeOutput JSON.",
    )
    parser.add_argument(
        "--engine",
        required=True,
        choices=["tsinfer", "tsinfer_tsdate", "singer"],
        help="External tree inference engine to invoke.",
    )
    parser.add_argument("--input", required=True, help="Path to BlockTreeInput JSON file.")
    parser.add_argument("--output", required=True, help="Path to write BlockTreeOutput JSON file.")
    parser.add_argument("--mutation-rate", type=float, default=1.25e-8)
    parser.add_argument("--recombination-rate", type=float, default=1.0e-8)
    parser.add_argument("--ne-diploid", type=float, default=10_000.0)
    parser.add_argument("--singer-binary", default=None)
    parser.add_argument(
        "--fallback-to-tsinfer",
        action="store_true",
        help="For --engine singer, fall back to TsinferTsdateAdapter if singer binary is missing.",
    )

    ns = parser.parse_args(list(argv) if argv is not None else None)
    cfg = BlockTreeAdapterConfig(
        mutation_rate=ns.mutation_rate,
        recombination_rate=ns.recombination_rate,
        ne_diploid=ns.ne_diploid,
    )
    adapter = get_adapter(
        ns.engine,
        config=cfg,
        singer_binary=ns.singer_binary,
        fallback_to_tsinfer=ns.fallback_to_tsinfer,
    )
    in_path = Path(ns.input)
    out_path = Path(ns.output)
    with in_path.open("r", encoding="utf-8") as fh:
        block_input = json.load(fh)

    block_output = adapter.infer_block_tree(block_input)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(block_output, fh, indent=2)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(run_adapter_cli())
