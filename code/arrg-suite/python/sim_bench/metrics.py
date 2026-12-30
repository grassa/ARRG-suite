"""Pre-specified validation metrics and bootstrap CI estimators for Stages A-E and R5-R8."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Iterable, Sequence

import numpy as np
import pandas as pd
from scipy import stats
import tskit


@dataclass(frozen=True)
class BootstrapEstimate:
    """Point estimate with replicate-level bootstrap confidence interval."""

    mean: float
    ci_low: float
    ci_high: float
    n_replicates: int


@dataclass(frozen=True)
class PairedDeltaEstimate:
    """Paired difference (incremental - rebuild) with bootstrap CI and equivalence check."""

    mean_delta: float
    ci_low: float
    ci_high: float
    tolerance: float | None
    equivalent: bool | None
    n_pairs: int


def bootstrap_ci(
    values: Sequence[float] | np.ndarray,
    stat_fn: Callable[[np.ndarray], float] = np.mean,
    n_boot: int = 1000,
    alpha: float = 0.05,
    seed: int = 0,
) -> BootstrapEstimate:
    """Compute a nonparametric replicate-level bootstrap confidence interval."""
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return BootstrapEstimate(float("nan"), float("nan"), float("nan"), 0)
    est = float(stat_fn(arr))
    if len(arr) == 1:
        return BootstrapEstimate(est, est, est, 1)

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    boot_stats = np.array([stat_fn(arr[row]) for row in idx], dtype=float)
    lo = float(np.quantile(boot_stats, 0.5 * alpha))
    hi = float(np.quantile(boot_stats, 1.0 - 0.5 * alpha))
    return BootstrapEstimate(est, lo, hi, int(len(arr)))


def paired_delta_ci(
    incremental_vals: Sequence[float] | np.ndarray,
    rebuild_vals: Sequence[float] | np.ndarray,
    tolerance: float | None = None,
    n_boot: int = 1000,
    alpha: float = 0.05,
    seed: int = 0,
) -> PairedDeltaEstimate:
    """Evaluate paired difference (incremental - rebuild) and optional equivalence tolerance."""
    inc = np.asarray(incremental_vals, dtype=float)
    reb = np.asarray(rebuild_vals, dtype=float)
    if len(inc) != len(reb):
        raise ValueError("incremental_vals and rebuild_vals must have equal length")
    deltas = inc - reb
    b = bootstrap_ci(deltas, stat_fn=np.mean, n_boot=n_boot, alpha=alpha, seed=seed)
    equiv = None
    if tolerance is not None and np.isfinite(b.ci_low) and np.isfinite(b.ci_high):
        equiv = bool(abs(b.ci_low) <= tolerance and abs(b.ci_high) <= tolerance)
    return PairedDeltaEstimate(
        mean_delta=b.mean,
        ci_low=b.ci_low,
        ci_high=b.ci_high,
        tolerance=tolerance,
        equivalent=equiv,
        n_pairs=b.n_replicates,
    )


def _subtree_root_and_depths(
    tree: tskit.Tree, active_leaves: list[int]
) -> tuple[int, dict[int, int]] | None:
    """Find the MRCA of active_leaves and edge-depths from that MRCA."""
    if len(active_leaves) < 2:
        return None
    # Verify all active leaves share a single connected root
    roots = {tree.root_of(u) for u in active_leaves} if hasattr(tree, "root_of") else None
    if roots is None:
        roots = set()
        for u in active_leaves:
            cur = u
            while tree.parent(cur) != tskit.NULL:
                cur = tree.parent(cur)
            roots.add(cur)
    if len(roots) != 1:
        return None

    mrca_all = tree.mrca(*active_leaves)
    if mrca_all == tskit.NULL:
        return None

    depths: dict[int, int] = {mrca_all: 0}
    for u in active_leaves:
        path = []
        cur = u
        while cur != mrca_all and cur != tskit.NULL:
            path.append(cur)
            cur = tree.parent(cur)
        base_d = 0
        for node in reversed(path):
            base_d += 1
            depths[node] = base_d
    return mrca_all, depths


def kendall_colijn_vector(
    tree: tskit.Tree, sample_nodes: Sequence[int], lam: float = 0.0
) -> np.ndarray:
    """Compute the Kendall-Colijn metric vector (m, M) over connected sample_nodes."""
    active = [int(u) for u in sample_nodes if tree.parent(int(u)) != tskit.NULL]
    res = _subtree_root_and_depths(tree, active)
    if res is None:
        return np.zeros(0, dtype=float)
    root_node, depths = res
    root_time = tree.time(root_node)

    n = len(active)
    leaf_idx = {u: i for i, u in enumerate(active)}
    m_mat = np.zeros((n, n), dtype=float)

    # Single postorder pass over active subtree computes all pairwise MRCA scores
    sub_leaves: dict[int, list[int]] = {}
    for u in tree.postorder(root_node):
        if u in leaf_idx:
            sub_leaves[u] = [leaf_idx[u]]
            continue
        child_groups = [sub_leaves[c] for c in tree.children(u) if c in sub_leaves]
        if not child_groups:
            continue
        if len(child_groups) >= 2:
            topo_d = float(depths.get(u, 0))
            len_d = float(max(0.0, root_time - tree.time(u)))
            score = (1.0 - lam) * topo_d + lam * len_d
            for g_i in range(len(child_groups)):
                a_idx = np.asarray(child_groups[g_i], dtype=int)
                for g_j in range(g_i + 1, len(child_groups)):
                    b_idx = np.asarray(child_groups[g_j], dtype=int)
                    m_mat[np.ix_(a_idx, b_idx)] = score
                    m_mat[np.ix_(b_idx, a_idx)] = score
        merged: list[int] = []
        for grp in child_groups:
            merged.extend(grp)
        sub_leaves[u] = merged

    triu_i, triu_j = np.triu_indices(n, k=1)
    m_vals = m_mat[triu_i, triu_j]

    pendant = np.empty(n, dtype=float)
    for i, u in enumerate(active):
        p = tree.parent(u)
        blen = float(max(0.0, tree.time(p) - tree.time(u))) if p != tskit.NULL else 0.0
        pendant[i] = (1.0 - lam) * 1.0 + lam * blen

    return np.concatenate([m_vals, pendant])


def kendall_colijn_tree_distance(
    tree_a: tskit.Tree,
    tree_b: tskit.Tree,
    sample_nodes: Sequence[int],
    lam: float = 0.0,
) -> float:
    """Compute Kendall-Colijn Euclidean distance between two trees on shared active leaves."""
    active = [
        int(u)
        for u in sample_nodes
        if tree_a.parent(int(u)) != tskit.NULL and tree_b.parent(int(u)) != tskit.NULL
    ]
    if len(active) < 2:
        return 0.0
    va = kendall_colijn_vector(tree_a, active, lam=lam)
    vb = kendall_colijn_vector(tree_b, active, lam=lam)
    if len(va) == 0 or len(vb) == 0 or len(va) != len(vb):
        return 0.0
    return float(np.linalg.norm(va - vb))


def tree_interval_distance(
    ts_true: tskit.TreeSequence,
    ts_pred: tskit.TreeSequence,
    sample_nodes: Sequence[int] | None = None,
    lam: float = 0.0,
) -> dict[str, float]:
    """Length-weighted Kendall-Colijn distance and active-leaf Jaccard error across [0, L)."""
    if ts_true.sequence_length != ts_pred.sequence_length:
        raise ValueError("Tree sequences must share sequence_length")
    total_len = float(ts_true.sequence_length)
    samples = list(ts_true.samples()) if sample_nodes is None else [int(u) for u in sample_nodes]

    bps = sorted(set(ts_true.breakpoints()) | set(ts_pred.breakpoints()))
    kc_weighted = 0.0
    leaf_mismatch_weighted = 0.0

    t1 = ts_true.first()
    t2 = ts_pred.first()
    for i in range(len(bps) - 1):
        a, b = bps[i], bps[i + 1]
        span = b - a
        if span <= 0:
            continue
        mid = 0.5 * (a + b)
        t1.seek(mid)
        t2.seek(mid)

        act1 = {u for u in samples if t1.parent(u) != tskit.NULL}
        act2 = {u for u in samples if t2.parent(u) != tskit.NULL}
        union_n = len(act1 | act2)
        if union_n > 0:
            leaf_mismatch_weighted += span * (1.0 - len(act1 & act2) / union_n)

        kc = kendall_colijn_tree_distance(t1, t2, samples, lam=lam)
        kc_weighted += span * kc

    return {
        "kc_distance": kc_weighted / total_len,
        "active_leaf_mismatch": leaf_mismatch_weighted / total_len,
        "n_intervals": float(len(bps) - 1),
    }


def f1_score(y_true: Sequence[int] | np.ndarray, y_pred: Sequence[int] | np.ndarray) -> dict[str, float]:
    """Compute binary precision, recall, and F1 score."""
    yt = np.asarray(y_true, dtype=int) > 0
    yp = np.asarray(y_pred, dtype=int) > 0
    tp = int(np.sum(yt & yp))
    fp = int(np.sum(~yt & yp))
    fn = int(np.sum(yt & ~yp))
    prec = tp / (tp + fp) if (tp + fp) > 0 else (1.0 if fn == 0 else 0.0)
    rec = tp / (tp + fn) if (tp + fn) > 0 else (1.0 if fp == 0 else 0.0)
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
    return {"precision": float(prec), "recall": float(rec), "f1": float(f1)}


def z_f1_score(
    states_true: pd.DataFrame | Sequence[int],
    states_pred: pd.DataFrame | Sequence[int],
) -> dict[str, float]:
    """Compute F1 score for segment presence/absence Z_{i,s}."""
    if isinstance(states_true, pd.DataFrame) and isinstance(states_pred, pd.DataFrame):
        merged = pd.merge(
            states_true[["haplotype_id", "stable_uid", "z_present"]],
            states_pred[["haplotype_id", "stable_uid", "z_present"]],
            on=["haplotype_id", "stable_uid"],
            how="outer",
            suffixes=("_true", "_pred"),
        ).fillna(0)
        return f1_score(merged["z_present_true"].to_numpy(), merged["z_present_pred"].to_numpy())
    return f1_score(states_true, states_pred)


def _canonical_adj(seg_a: str, ext_a: str, seg_b: str, ext_b: str) -> tuple[tuple[str, str], tuple[str, str]]:
    p1 = (str(seg_a), str(ext_a).lower())
    p2 = (str(seg_b), str(ext_b).lower())
    return (p1, p2) if p1 <= p2 else (p2, p1)


def adjacency_f1_score(adj_true: pd.DataFrame, adj_pred: pd.DataFrame) -> dict[str, float]:
    """Compute canonical undirected oriented-extremity adjacency F1."""
    set_true = {
        _canonical_adj(r.seg_a, r.ext_a, r.seg_b, r.ext_b)
        for r in adj_true.itertuples(index=False)
    }
    set_pred = {
        _canonical_adj(r.seg_a, r.ext_a, r.seg_b, r.ext_b)
        for r in adj_pred.itertuples(index=False)
    }
    tp = len(set_true & set_pred)
    fp = len(set_pred - set_true)
    fn = len(set_true - set_pred)
    prec = tp / (tp + fp) if (tp + fp) > 0 else (1.0 if fn == 0 else 0.0)
    rec = tp / (tp + fn) if (tp + fn) > 0 else (1.0 if fp == 0 else 0.0)
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
    return {"precision": float(prec), "recall": float(rec), "f1": float(f1)}


def segment_order_orientation_accuracy(
    states_true: pd.DataFrame, states_pred: pd.DataFrame
) -> dict[str, float]:
    """Evaluate orientation and physical order accuracy across present segments."""
    merged = pd.merge(
        states_true[["haplotype_id", "stable_uid", "z_present", "orientation", "order_rank", "contig"]],
        states_pred[["haplotype_id", "stable_uid", "z_present", "orientation", "order_rank", "contig"]],
        on=["haplotype_id", "stable_uid"],
        suffixes=("_true", "_pred"),
    )
    active = merged[merged["z_present_true"] == 1]
    if len(active) == 0:
        return {"orientation_acc": 1.0, "order_acc": 1.0, "joint_acc": 1.0}
    orient_ok = active["orientation_true"] == active["orientation_pred"]
    order_ok = (active["order_rank_true"] == active["order_rank_pred"]) & (
        active["contig_true"] == active["contig_pred"]
    )
    joint_ok = orient_ok & order_ok
    return {
        "orientation_acc": float(orient_ok.mean()),
        "order_acc": float(order_ok.mean()),
        "joint_acc": float(joint_ok.mean()),
    }


def brier_score(y_true: Sequence[int] | np.ndarray, probs: Sequence[float] | np.ndarray) -> float:
    """Proper scoring rule: Brier score for binary (1D) or multiclass (N x C) probabilities."""
    yt = np.asarray(y_true, dtype=int)
    p = np.asarray(probs, dtype=float)
    if len(yt) == 0:
        return 0.0
    if p.ndim == 1:
        return float(np.mean((p - yt) ** 2))
    n, c = p.shape
    onehot = np.zeros((n, c), dtype=float)
    onehot[np.arange(n), yt] = 1.0
    return float(np.mean(np.sum((p - onehot) ** 2, axis=1)))


def nll_calibration(
    y_true: Sequence[int] | np.ndarray,
    probs: Sequence[float] | np.ndarray,
    eps: float = 1e-12,
) -> float:
    """Proper scoring rule: mean negative log-likelihood."""
    yt = np.asarray(y_true, dtype=int)
    p = np.asarray(probs, dtype=float)
    if len(yt) == 0:
        return 0.0
    if p.ndim == 1:
        p_clipped = np.clip(p, eps, 1.0 - eps)
        return float(-np.mean(yt * np.log(p_clipped) + (1 - yt) * np.log(1.0 - p_clipped)))
    p_true = np.clip(p[np.arange(len(yt)), yt], eps, 1.0)
    return float(-np.mean(np.log(p_true)))


def expected_calibration_error(
    y_true: Sequence[int] | np.ndarray,
    probs: Sequence[float] | np.ndarray,
    n_bins: int = 10,
) -> float:
    """Compute Expected Calibration Error (ECE) over top-class or positive confidence."""
    yt = np.asarray(y_true, dtype=int)
    p = np.asarray(probs, dtype=float)
    if len(yt) == 0:
        return 0.0
    if p.ndim == 1:
        conf = np.where(p >= 0.5, p, 1.0 - p)
        correct = ((p >= 0.5).astype(int) == yt).astype(float)
    else:
        pred_cls = np.argmax(p, axis=1)
        conf = np.max(p, axis=1)
        correct = (pred_cls == yt).astype(float)

    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        mask = (conf >= lo) & (conf <= hi if b == n_bins - 1 else conf < hi)
        if np.any(mask):
            ece += (np.sum(mask) / len(yt)) * abs(float(np.mean(correct[mask])) - float(np.mean(conf[mask])))
    return float(ece)


def genotype_concordance(
    y_true: Sequence[int] | np.ndarray, y_pred: Sequence[int] | np.ndarray
) -> float:
    """Exact genotype dosage/call concordance."""
    yt = np.asarray(y_true, dtype=int)
    yp = np.asarray(y_pred, dtype=int)
    return float(np.mean(yt == yp)) if len(yt) > 0 else 0.0


def phase_switch_error_rate(
    hap1_true: Sequence[int] | np.ndarray,
    hap2_true: Sequence[int] | np.ndarray,
    hap1_pred: Sequence[int] | np.ndarray,
    hap2_pred: Sequence[int] | np.ndarray,
) -> dict[str, float]:
    """Compute switch-error rate across heterozygous sites (modulo global flip)."""
    t1 = np.asarray(hap1_true, dtype=int)
    t2 = np.asarray(hap2_true, dtype=int)
    p1 = np.asarray(hap1_pred, dtype=int)
    p2 = np.asarray(hap2_pred, dtype=int)

    het_mask = (t1 != t2) & (p1 != p2)
    idx = np.where(het_mask)[0]
    if len(idx) < 2:
        return {"switch_error_rate": 0.0, "n_switches": 0.0, "n_het_transitions": 0.0}

    switches = 0
    prev_flipped = p1[idx[0]] != t1[idx[0]]
    for k in idx[1:]:
        curr_flipped = p1[k] != t1[k]
        if curr_flipped != prev_flipped:
            switches += 1
            prev_flipped = curr_flipped

    denom = float(len(idx) - 1)
    return {
        "switch_error_rate": float(switches / denom),
        "n_switches": float(switches),
        "n_het_transitions": denom,
    }


def stratified_phase_switch_error(
    phasing_records: Sequence[dict[str, Any]],
) -> dict[str, float]:
    """Aggregate phase switch-error rate stratified by homokaryotype vs heterokaryotype."""
    overall_sw, overall_tr = 0.0, 0.0
    hom_sw, hom_tr = 0.0, 0.0
    het_sw, het_tr = 0.0, 0.0
    for rec in phasing_records:
        res = phase_switch_error_rate(
            rec["hap1_true"], rec["hap2_true"], rec["hap1_pred"], rec["hap2_pred"]
        )
        overall_sw += res["n_switches"]
        overall_tr += res["n_het_transitions"]
        if rec.get("is_heterokaryotype", False):
            het_sw += res["n_switches"]
            het_tr += res["n_het_transitions"]
        else:
            hom_sw += res["n_switches"]
            hom_tr += res["n_het_transitions"]

    return {
        "overall_ser": float(overall_sw / max(1.0, overall_tr)),
        "homokaryotype_ser": float(hom_sw / max(1.0, hom_tr)),
        "heterokaryotype_ser": float(het_sw / max(1.0, het_tr)),
        "n_hom_transitions": hom_tr,
        "n_het_transitions": het_tr,
    }


def evaluate_stage_d_incremental(
    inc_runs: Sequence[dict[str, Any]],
    rebuild_runs: Sequence[dict[str, Any]],
    kc_tol: float = 0.05,
    z_f1_tol: float = 0.02,
    adj_f1_tol: float = 0.02,
    seed: int = 0,
) -> dict[str, Any]:
    """Compare paired incremental epochs vs clean from-scratch rebuilds (Stage D)."""
    kc_delta = paired_delta_ci(
        [r["kc_distance"] for r in inc_runs],
        [r["kc_distance"] for r in rebuild_runs],
        tolerance=kc_tol,
        seed=seed,
    )
    zf1_delta = paired_delta_ci(
        [r["z_f1"] for r in inc_runs],
        [r["z_f1"] for r in rebuild_runs],
        tolerance=z_f1_tol,
        seed=seed + 1,
    )
    adj_delta = paired_delta_ci(
        [r["adj_f1"] for r in inc_runs],
        [r["adj_f1"] for r in rebuild_runs],
        tolerance=adj_f1_tol,
        seed=seed + 2,
    )
    runtime_ratios = [
        r_i["wall_time_s"] / max(1e-9, r_b["wall_time_s"])
        for r_i, r_b in zip(inc_runs, rebuild_runs)
    ]
    rss_ratios = [
        r_i["peak_rss_mb"] / max(1e-9, r_b["peak_rss_mb"])
        for r_i, r_b in zip(inc_runs, rebuild_runs)
    ]
    fp_stabilities = [float(r_i.get("marker_fingerprint_stability", 1.0)) for r_i in inc_runs]
    return {
        "delta_kc": kc_delta,
        "delta_z_f1": zf1_delta,
        "delta_adj_f1": adj_delta,
        "runtime_ratio_ci": bootstrap_ci(runtime_ratios, seed=seed + 3),
        "peak_rss_ratio_ci": bootstrap_ci(rss_ratios, seed=seed + 4),
        "marker_fingerprint_stability_ci": bootstrap_ci(fp_stabilities, seed=seed + 5),
    }


def evaluate_stage_e_bidirectional(
    y_true: np.ndarray,
    probs_flat: np.ndarray,
    probs_pop: np.ndarray,
    probs_arrg_loo: np.ndarray,
    probs_arrg_noloo: np.ndarray,
) -> dict[str, Any]:
    """Compare flat, population, ARRG-LOO, and ARRG-no-LOO priors + self-priming audit."""
    def _summarize(probs: np.ndarray) -> dict[str, float]:
        pred_call = np.argmax(probs, axis=1) if probs.ndim > 1 else (probs >= 0.5).astype(int)
        return {
            "brier": brier_score(y_true, probs),
            "nll": nll_calibration(y_true, probs),
            "ece": expected_calibration_error(y_true, probs),
            "concordance": genotype_concordance(y_true, pred_call),
        }

    m_flat = _summarize(probs_flat)
    m_pop = _summarize(probs_pop)
    m_loo = _summarize(probs_arrg_loo)
    m_noloo = _summarize(probs_arrg_noloo)

    # Self-priming inflation: optimistic concordance bias or miscalibration delta when LOO is disabled
    self_priming_audit = {
        "concordance_inflation_noloo_minus_loo": m_noloo["concordance"] - m_loo["concordance"],
        "nll_delta_noloo_minus_loo": m_noloo["nll"] - m_loo["nll"],
        "brier_delta_noloo_minus_loo": m_noloo["brier"] - m_loo["brier"],
        "loo_improvement_over_flat_nll": m_flat["nll"] - m_loo["nll"],
    }
    return {
        "flat": m_flat,
        "population": m_pop,
        "arrg_loo": m_loo,
        "arrg_no_loo": m_noloo,
        "self_priming_audit": self_priming_audit,
    }


def evaluate_r5_panel_mismatch(
    gate_records: pd.DataFrame,
    y_true: np.ndarray,
    probs_ungated: np.ndarray,
    probs_gated: np.ndarray,
    alpha_fallback_cutoff: float = 0.5,
) -> dict[str, float]:
    """Audit R5 reliability-gate fallback rate, sensitivity, and conditional calibration."""
    is_mismatched = gate_records["is_mismatched"].to_numpy(dtype=bool)
    alpha = gate_records["alpha_weight"].to_numpy(dtype=float)
    triggered = alpha < alpha_fallback_cutoff

    tp = int(np.sum(is_mismatched & triggered))
    fn = int(np.sum(is_mismatched & ~triggered))
    fp = int(np.sum(~is_mismatched & triggered))
    tn = int(np.sum(~is_mismatched & ~triggered))

    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 1.0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 1.0
    fallback_rate_mismatched = float(np.mean(triggered[is_mismatched])) if np.any(is_mismatched) else 0.0
    fallback_rate_inpanel = float(np.mean(triggered[~is_mismatched])) if np.any(~is_mismatched) else 0.0

    # Conditional calibration on mismatched targets (before vs after reliability gating)
    if np.any(is_mismatched):
        m_idx = np.repeat(is_mismatched, len(y_true) // len(is_mismatched)) if len(y_true) != len(is_mismatched) else is_mismatched
        nll_ungated = nll_calibration(y_true[m_idx], probs_ungated[m_idx])
        nll_gated = nll_calibration(y_true[m_idx], probs_gated[m_idx])
        brier_ungated = brier_score(y_true[m_idx], probs_ungated[m_idx])
        brier_gated = brier_score(y_true[m_idx], probs_gated[m_idx])
    else:
        nll_ungated = nll_gated = brier_ungated = brier_gated = 0.0

    return {
        "gate_sensitivity": float(sensitivity),
        "gate_specificity": float(specificity),
        "mismatched_fallback_rate": fallback_rate_mismatched,
        "inpanel_fallback_rate": fallback_rate_inpanel,
        "mean_alpha_mismatched": float(np.mean(alpha[is_mismatched])) if np.any(is_mismatched) else 1.0,
        "mean_alpha_inpanel": float(np.mean(alpha[~is_mismatched])) if np.any(~is_mismatched) else 1.0,
        "mismatched_nll_ungated": float(nll_ungated),
        "mismatched_nll_gated": float(nll_gated),
        "mismatched_brier_ungated": float(brier_ungated),
        "mismatched_brier_gated": float(brier_gated),
    }


def evaluate_r6_r7_map_identifiability(
    true_rate_map: pd.DataFrame,
    est_rate_map: pd.DataFrame,
) -> dict[str, float]:
    """Evaluate recovery and identifiability of baseline r0(x) vs suppression kappa(x)."""
    merged = pd.merge(
        true_rate_map[true_rate_map["interval_kind"] == "segment"],
        est_rate_map[est_rate_map["interval_kind"] == "segment"],
        on="interval_id",
        suffixes=("_true", "_est"),
    )
    r0_t = merged["r0_cm_mb_true"].to_numpy(dtype=float)
    r0_e = merged["r0_cm_mb_est"].to_numpy(dtype=float)
    kap_t = merged["kappa_het_true"].to_numpy(dtype=float)
    kap_e = merged["kappa_het_est"].to_numpy(dtype=float)

    def _safe_corr(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
        if len(a) < 2 or np.std(a) < 1e-12 or np.std(b) < 1e-12:
            return 0.0, 0.0
        pr = float(stats.pearsonr(a, b).statistic)
        sr = float(stats.spearmanr(a, b).statistic)
        return pr, sr

    r0_pearson, r0_spearman = _safe_corr(r0_t, r0_e)
    kap_pearson, kap_spearman = _safe_corr(kap_t, kap_e)

    r0_sd = merged["r0_sd_est"].to_numpy(dtype=float) if "r0_sd_est" in merged else 0.15 * r0_e
    r0_cov = float(np.mean(np.abs(r0_t - r0_e) <= 1.96 * np.maximum(1e-6, r0_sd)))

    if "kappa_sd_est" in merged:
        kap_sd = merged["kappa_sd_est"].to_numpy(dtype=float)
    else:
        kap_sd = np.full_like(kap_e, 0.08)
    kap_cov = float(np.mean(np.abs(kap_t - kap_e) <= 1.96 * np.maximum(1e-6, kap_sd)))

    return {
        "r0_pearson": r0_pearson,
        "r0_spearman": r0_spearman,
        "r0_bias": float(np.mean(r0_e - r0_t)),
        "r0_rmse": float(np.sqrt(np.mean((r0_e - r0_t) ** 2))),
        "r0_ci_coverage": r0_cov,
        "kappa_pearson": kap_pearson,
        "kappa_spearman": kap_spearman,
        "kappa_bias": float(np.mean(kap_e - kap_t)),
        "kappa_rmse": float(np.sqrt(np.mean((kap_e - kap_t) ** 2))),
        "kappa_ci_coverage": kap_cov,
    }


def evaluate_r8_herbarium_age_bounds(
    true_rearrangements: pd.DataFrame,
    est_rearrangements: pd.DataFrame,
) -> dict[str, float]:
    """Evaluate empirical CI coverage, width, and tip-age lower-bound compliance (R8)."""
    merged = pd.merge(
        true_rearrangements[["event_id", "t_map_gen", "herbarium_min_age_bound"]],
        est_rearrangements[["event_id", "t_map_gen", "t_ci_low", "t_ci_high"]],
        on="event_id",
        suffixes=("_true", "_est"),
    )
    if len(merged) == 0:
        return {"coverage": 0.0, "mean_ci_width": 0.0, "min_age_bound_satisfied": 0.0, "abs_time_error": 0.0}

    t_true = merged["t_map_gen_true"].to_numpy(dtype=float)
    t_est = merged["t_map_gen_est"].to_numpy(dtype=float)
    lo = merged["t_ci_low"].to_numpy(dtype=float)
    hi = merged["t_ci_high"].to_numpy(dtype=float)
    a_u = merged["herbarium_min_age_bound"].to_numpy(dtype=float)

    covered = (t_true >= lo) & (t_true <= hi)
    width = hi - lo
    # Bound satisfied when events with dated tip a_u > 0 have posterior lower CI >= a_u (within tolerance)
    bounded_mask = a_u > 0
    if np.any(bounded_mask):
        bound_ok = float(np.mean(lo[bounded_mask] >= a_u[bounded_mask] - 1e-6))
    else:
        bound_ok = 1.0

    return {
        "coverage": float(np.mean(covered)),
        "mean_ci_width": float(np.mean(width)),
        "min_age_bound_satisfied": bound_ok,
        "abs_time_error": float(np.mean(np.abs(t_est - t_true))),
    }
