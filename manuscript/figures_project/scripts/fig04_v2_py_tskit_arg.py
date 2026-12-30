#!/usr/bin/env python3
"""Figure 4 (v2, Python/tskit + matplotlib): Coupled Tree Sequences Across a Complex Locus.

Directly loads data/shared_simbench_7seg/simbench_7seg.trees via tskit.load() and
supporting CSVs to render a tskit_arg_visualizer-style orthogonal local-tree layout
(solid active edges, dashed neighboring ARG edges, explicit tskit mutation and event
glyphs) aligned with the 4-track ARRG locus view.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

FIGURES_ROOT = Path("/Users/cg/cannabaceae/ARRG/manuscript/figures_project")
os.environ["MPLCONFIGDIR"] = str(FIGURES_ROOT / "intermediate" / ".mplconfig")
(FIGURES_ROOT / "intermediate" / ".mplconfig").mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(FIGURES_ROOT / "config"))
from style_arrg import COLS, export_suite_from_svg  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patches as patches  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import tskit  # noqa: E402

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 8.0,
        "axes.edgecolor": "#BDC3C7",
        "axes.linewidth": 0.6,
        "svg.fonttype": "none",
    }
)

DATA_DIR = FIGURES_ROOT / "data" / "shared_simbench_7seg"
OUT_DIR = FIGURES_ROOT / "iterations" / "fig04_flagship_arrg" / "v2_py_tskit_arg"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def add_chevron(ax, xmin: float, xmax: float, ymid: float, height: float, strand: int,
                facecolor: str, edgecolor: str, linestyle: str = "-", lw: float = 0.95) -> None:
    w = xmax - xmin
    tip = min(w * 0.32, max(11.0, w * 0.14))
    hh = height / 2.0
    if strand >= 0:
        verts = [
            (xmin, ymid - hh),
            (xmax - tip, ymid - hh),
            (xmax, ymid),
            (xmax - tip, ymid + hh),
            (xmin, ymid + hh),
        ]
    else:
        verts = [
            (xmin + tip, ymid - hh),
            (xmax, ymid - hh),
            (xmax, ymid + hh),
            (xmin + tip, ymid + hh),
            (xmin, ymid),
        ]
    poly = patches.Polygon(
        verts, closed=True, facecolor=facecolor, edgecolor=edgecolor,
        linestyle=linestyle, linewidth=lw, zorder=3
    )
    ax.add_patch(poly)


def add_bezier_arc(ax, x0: float, y0: float, x1: float, y1: float, y_ctrl: float,
                   color: str, lw: float = 1.15, ls: str = "-", zorder: int = 4) -> None:
    xm = 0.5 * (x0 + x1)
    verts = [(x0, y0), (xm, y_ctrl), (x1, y1)]
    codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
    path = MplPath(verts, codes)
    patch = patches.PathPatch(path, facecolor="none", edgecolor=color, lw=lw, ls=ls, zorder=zorder)
    ax.add_patch(patch)


def karyo_color(karyo: str) -> str:
    if karyo == "Standard":
        return COLS["standard"]
    if karyo == "Inverted":
        return COLS["inverted"]
    if karyo == "Translocated":
        return COLS["accent_purple"]
    return COLS["ink"]


def compute_tree_layout(ts: tskit.TreeSequence, pos: float, leaf_order: list[int]) -> tuple[tskit.Tree, dict[int, float]]:
    t = ts.at(pos)
    x_coord = {u: float(idx) for idx, u in enumerate(leaf_order)}
    for u in t.nodes(order="postorder"):
        ch = t.children(u)
        if len(ch) > 0:
            x_coord[u] = float(np.mean([x_coord[c] for c in ch]))
    return t, x_coord


def main() -> None:
    ts = tskit.load(str(DATA_DIR / "simbench_7seg.trees"))
    seg_df = pd.read_csv(DATA_DIR / "segments.csv")
    seg_df["left_kb"] = seg_df["tskit_left"] / 1000.0
    seg_df["right_kb"] = seg_df["tskit_right"] / 1000.0
    rmap_df = pd.read_csv(DATA_DIR / "rate_map.csv")
    rearr_df = pd.read_csv(DATA_DIR / "rearrangements.csv")
    epost_df = pd.read_csv(DATA_DIR / "event_posteriors.csv")

    sample_meta: dict[int, dict] = {}
    for u in ts.samples():
        sample_meta[u] = json.loads(ts.node(u).metadata.decode("utf-8"))

    # Figure geometry (180 mm = 7.09 in)
    fig = plt.figure(figsize=(7.09, 9.35), dpi=300, facecolor="white")

    left_m = 0.162
    right_m = 0.985
    width_m = right_m - left_m
    x_lims = (-10.0, 1068.0)
    bp_x = [0, 150, 320, 480, 620, 760, 890, 1000, 1050]

    # Axis positions [left, bottom, width, height] with generous vertical breathing room
    ax_t1 = fig.add_axes([left_m, 0.785, width_m, 0.162])
    ax_t2 = fig.add_axes([left_m, 0.592, width_m, 0.148])
    ax_cone = fig.add_axes([left_m, 0.458, width_m, 0.042])

    gap = 0.015
    tree_w = (width_m - 3 * gap) / 4.0
    tree_axes = [
        fig.add_axes([left_m + i * (tree_w + gap), 0.195, tree_w, 0.263])
        for i in range(4)
    ]

    ax_t4a = fig.add_axes([left_m, 0.045, 0.330, 0.102])
    ax_t4b = fig.add_axes([0.560, 0.045, 0.425, 0.102])

    # -----------------------------------------------------------------------
    # Track 1: Genome Architecture
    # -----------------------------------------------------------------------
    karyo_rows = [
        ("Translocated (H8-H9)", 1.0, False, False, True),
        ("Insertion (+SEG_ins)", 2.0, False, True, False),
        ("Inverted (H4-H7)", 3.0, True, False, False),
        ("Standard (H0-H3)", 4.0, False, False, False),
    ]
    for bx in bp_x:
        ax_t1.axvline(bx, color="#E5E8E8", ls=":", lw=0.75, zorder=1)

    for _kname, ym, inv_23, has_ins, trx_67 in karyo_rows:
        for _, s in seg_df.iterrows():
            sid = s["segment_id"]
            lkb, rkb = float(s["left_kb"]) + 2.0, float(s["right_kb"]) - 2.0
            if sid == "SEG_ins" and not has_ins:
                add_chevron(ax_t1, lkb, rkb, ym, 0.44, 1, "#F4F6F7", COLS["cached_light"], "--", 0.85)
                ax_t1.text(0.5 * (lkb + rkb), ym, "Z=0", ha="center", va="center",
                           fontsize=5.5, fontweight="bold", color=COLS["cached_neutral"], zorder=5)
                continue
            strand = -1 if (inv_23 and sid in ("SEG_2", "SEG_3")) else 1
            fc, ec = COLS["standard_fill"], COLS["standard"]
            lbl = "ins" if sid == "SEG_ins" else sid.replace("SEG_", "S")
            if inv_23 and sid in ("SEG_2", "SEG_3"):
                fc, ec = COLS["inverted_fill"], COLS["inverted"]
                lbl += "(-)"
            elif sid == "SEG_ins" and has_ins:
                fc, ec = COLS["insertion_fill"], COLS["insertion"]
            elif trx_67 and sid in ("SEG_6", "SEG_7"):
                fc, ec = COLS["accent_purple_fill"], COLS["accent_purple"]
                lbl += "*"
            add_chevron(ax_t1, lkb, rkb, ym, 0.45, strand, fc, ec, "-", 0.95)
            ax_t1.text(0.5 * (lkb + rkb), ym, lbl, ha="center", va="center",
                       fontsize=5.8, fontweight="bold", color=ec, zorder=5)

    # Adjacency arcs
    add_bezier_arc(ax_t1, 148, 3.23, 478, 3.23, 3.68, COLS["inverted"], lw=1.15)
    add_bezier_arc(ax_t1, 152, 2.77, 482, 2.77, 2.34, COLS["inverted"], lw=1.15)
    ax_t1.text(315, 3.53, "t-t & h-h inv adjacencies", ha="center", va="center",
               fontsize=5.4, fontweight="bold", color=COLS["inverted"],
               bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none"), zorder=6)

    add_bezier_arc(ax_t1, 620, 2.23, 1002, 2.23, 2.68, COLS["insertion"], lw=1.15)
    add_bezier_arc(ax_t1, 1048, 1.77, 622, 1.77, 1.48, COLS["insertion"], lw=1.05, ls="--")
    ax_t1.text(815, 2.52, "SEG_4:t -> ins:h & ins:t -> SEG_5:h", ha="center", va="center",
               fontsize=5.3, fontweight="bold", color=COLS["insertion"],
               bbox=dict(boxstyle="round,pad=0.09", fc="white", ec="none"), zorder=6)

    add_bezier_arc(ax_t1, 750, 1.23, 770, 1.23, 1.48, COLS["accent_purple"], lw=1.2)
    ax_t1.text(754, 1.40, "chr1<->chr2_trx (0.91)", ha="right", va="center",
               fontsize=5.3, fontweight="bold", color=COLS["accent_purple"], zorder=6)
    ax_t1.text(880, 0.59, "* translocated to chr2_trx", ha="center", va="center",
               fontsize=5.2, style="italic", color=COLS["accent_purple"])

    for _, s in seg_df.iterrows():
        ax_t1.text(0.5 * (s["left_kb"] + s["right_kb"]), 4.46, s["segment_id"],
                   ha="center", va="center", fontsize=5.7, fontweight="bold", color=COLS["ink"])

    ax_t1.set_xlim(*x_lims)
    ax_t1.set_ylim(0.45, 4.68)
    ax_t1.set_yticks([1, 2, 3, 4])
    ax_t1.set_yticklabels([r[0] for r in karyo_rows], fontsize=6.6, fontweight="bold", color=COLS["ink"])
    ax_t1.set_xticks(bp_x)
    ax_t1.set_xticklabels([])
    ax_t1.tick_params(axis="x", length=0)
    ax_t1.tick_params(axis="y", length=0)
    for sp in ("top", "right", "left"):
        ax_t1.spines[sp].set_visible(False)

    fig.text(0.015, 0.978, "Track 1   Genome Architecture Across Representative Karyotypes",
             fontsize=9.0, fontweight="bold", color=COLS["ink"])
    fig.text(0.015, 0.960, "Directional chevrons on 0-1,050 kb split-only homology axis with explicit head/tail breakpoint adjacencies",
             fontsize=7.2, color=COLS["ink_muted"])

    # -----------------------------------------------------------------------
    # Track 2: Structure-Conditioned Recombination Rate (rmap)
    # -----------------------------------------------------------------------
    for bx in bp_x:
        ax_t2.axvline(bx, color="#E5E8E8", ls=":", lw=0.75, zorder=1)
    ax_t2.axvspan(150, 480, color=COLS["inverted_fill"], alpha=0.28, zorder=0)
    ax_t2.axvspan(1000, 1050, color=COLS["insertion_fill"], alpha=0.35, zorder=0)

    rm_main = rmap_df[rmap_df["x_kb"] <= 1000]
    rm_ins = rmap_df[rmap_df["x_kb"] >= 1000]
    ax_t2.fill_between(rm_main["x_kb"], rm_main["r_eff_cM_Mb"], rm_main["r0_cM_Mb"],
                       color=COLS["inverted_fill"], alpha=0.45, zorder=2)
    ax_t2.plot(rmap_df["x_kb"], rmap_df["r0_cM_Mb"], color=COLS["cached_neutral"],
               ls="--", lw=1.2, label=r"Homokaryotypic $r_0(x)$", zorder=3)
    ax_t2.plot(rm_main["x_kb"], rm_main["r_eff_cM_Mb"], color=COLS["inverted"],
               lw=1.6, label=r"Heterokaryotypic $r_0(x)\kappa(x)$", zorder=4)
    ax_t2.plot(rm_ins["x_kb"], rm_ins["r_eff_cM_Mb"], color=COLS["insertion"],
               lw=2.1, zorder=5)

    ax_t2.text(143, 0.24, "BP suppression\n(kappa_min = 0.04)", ha="right", va="center",
               fontsize=5.4, fontweight="bold", color=COLS["dirty_damage"])
    ax_t2.text(315, 0.80, "Interior recovery\n(l_in = 55 kb)", ha="center", va="center",
               fontsize=5.4, fontweight="bold", color=COLS["inverted"])
    ax_t2.text(516, 0.48, "Exterior decay\n(l_out = 38 kb)", ha="left", va="center",
               fontsize=5.4, color=COLS["inverted"])
    ax_t2.text(760, 0.22, "Trx BP dip", ha="center", va="center",
               fontsize=5.4, fontweight="bold", color=COLS["accent_purple"])
    ax_t2.annotate("kappa=0\n(hemizyg.)", xy=(1022, 0.03), xytext=(988, 0.36),
                   ha="right", va="center", fontsize=5.3, fontweight="bold", color=COLS["insertion"],
                   arrowprops=dict(arrowstyle="-|>", color=COLS["insertion"], lw=0.8, mutation_scale=7))

    ax_t2.set_xlim(*x_lims)
    ax_t2.set_ylim(0.0, 2.38)
    ax_t2.set_xticks(bp_x)
    ax_t2.set_xticklabels([str(x) for x in bp_x], fontsize=6.6, color=COLS["ink_muted"])
    ax_t2.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_t2.tick_params(axis="y", labelsize=6.6, colors=COLS["ink_muted"])
    ax_t2.set_ylabel("Rate (cM/Mb)", fontsize=7.4, fontweight="bold", color=COLS["ink"])
    ax_t2.set_xlabel("Homology axis coordinate (kb)", fontsize=7.4, fontweight="bold", color=COLS["ink"], labelpad=1.5)
    ax_t2.spines["top"].set_visible(False)
    ax_t2.spines["right"].set_visible(False)
    ax_t2.legend(loc="upper left", bbox_to_anchor=(0.01, 0.99), ncol=2, frameon=True,
                 facecolor="white", framealpha=0.88, edgecolor="none", fontsize=6.3)

    fig.text(0.015, 0.752, "Track 2   Structure-Conditioned Recombination Rate (rmap)",
             fontsize=9.0, fontweight="bold", color=COLS["ink"])

    # -----------------------------------------------------------------------
    # Track 3 Header + Clean Legend + Cone Bridge + tskit ARG Trees
    # -----------------------------------------------------------------------
    fig.text(0.015, 0.530, "Track 3   Local Genealogies via tskit (Solid Active + Dashed Neighboring ARG Edges)",
             fontsize=9.0, fontweight="bold", color=COLS["ink"])

    key_handles = [
        Line2D([0], [0], color=COLS["standard"], lw=1.5, label="Active local edge"),
        Line2D([0], [0], color=COLS["cached_neutral"], lw=1.0, ls=(0, (3, 2.2)), label="Neighboring ARG edge"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor=COLS["inverted"], markersize=7.5, label="SV origin"),
        Line2D([0], [0], marker="x", color=COLS["dirty_damage"], lw=0, markersize=5.0, markeredgewidth=1.3, label="tskit SNP"),
    ]
    fig.legend(
        handles=key_handles, loc="upper left", bbox_to_anchor=(0.015, 0.524),
        ncol=4, frameon=False, fontsize=6.2, handlelength=1.8, columnspacing=1.2
    )

    ax_cone.set_xlim(*x_lims)
    ax_cone.set_ylim(0.0, 1.0)
    ax_cone.axis("off")

    def fig_x_to_kb(fx: float) -> float:
        return x_lims[0] + ((fx - left_m) / width_m) * (x_lims[1] - x_lims[0])

    tree_specs = [
        {
            "id": "SEG_1",
            "title": "SEG_1 (Colinear)",
            "pos": 75_000.0,
            "anc": (0.0, 150.0),
            "cone_fc": COLS["standard_fill"],
            "col": COLS["standard"],
            "leaf_order": None,
            "neighbor_pairs": [(4, 5, 110.0), (1, 0, 140.0)],
            "event_stars": [],
        },
        {
            "id": "SEG_2_3",
            "title": "SEG_2-SEG_3 (Inversion)",
            "pos": 315_000.0,
            "anc": (150.0, 480.0),
            "cone_fc": COLS["inverted_fill"],
            "col": COLS["inverted"],
            "leaf_order": [0, 1, 2, 8, 3, 9, 4, 5, 6, 7],
            "neighbor_pairs": [(0, 4, 85.0), (2, 4, 155.0)],
            "event_stars": [(24, 425.0, "t_inv=420", COLS["inverted"])],
        },
        {
            "id": "SEG_6_7",
            "title": "SEG_6-SEG_7 (Transloc.)",
            "pos": 880_000.0,
            "anc": (760.0, 1000.0),
            "cone_fc": COLS["accent_purple_fill"],
            "col": COLS["accent_purple"],
            "leaf_order": None,
            "neighbor_pairs": [(8, 9, 240.0), (37, 2, 520.0)],
            "event_stars": [(37, 610.0, "t_trx=610", COLS["accent_purple"])],
        },
        {
            "id": "SEG_ins",
            "title": "SEG_ins (Insertion)",
            "pos": 1_025_000.0,
            "anc": (1000.0, 1050.0),
            "cone_fc": COLS["insertion_fill"],
            "col": COLS["insertion"],
            "leaf_order": [1, 2, 3, 8, 0, 4, 5, 6, 7, 9],
            "neighbor_pairs": [(0, 1, 95.0), (9, 8, 240.0)],
            "event_stars": [(48, 268.0, "t_ins=260", COLS["insertion"])],
        },
    ]

    for idx, spec in enumerate(tree_specs):
        ax = tree_axes[idx]
        pos = spec["pos"]
        t_tmp = ts.at(pos)
        if spec["leaf_order"] is None:
            l_order = [u for u in t_tmp.nodes(order="postorder") if t_tmp.is_sample(u)]
            for s_u in range(10):
                if s_u not in l_order:
                    l_order.append(s_u)
        else:
            l_order = spec["leaf_order"]

        t, x_coord = compute_tree_layout(ts, pos, l_order)

        bbox = ax.get_position()
        bx0_kb = fig_x_to_kb(bbox.x0)
        bx1_kb = fig_x_to_kb(bbox.x1)
        al, ar = spec["anc"]
        cone = patches.Polygon(
            [(al, 1.0), (ar, 1.0), (bx1_kb, 0.0), (bx0_kb, 0.0)],
            closed=True, facecolor=spec["cone_fc"], edgecolor=spec["col"],
            alpha=0.45, lw=0.75, zorder=2
        )
        ax_cone.add_patch(cone)

        for sp in ("top", "right", "bottom", "left"):
            ax.spines[sp].set_color(spec["col"])
            ax.spines[sp].set_linewidth(0.85)
        ax.set_facecolor("#FDFEFE")
        ax.set_xlim(-0.8, 9.8)
        ax.set_ylim(-105.0, 1020.0)
        for yg in (0, 200, 400, 600, 800):
            ax.axhline(yg, color="#EAEDED", lw=0.5, zorder=0)

        ax.text(4.5, 955.0, spec["title"], ha="center", va="center",
                fontsize=5.9, fontweight="bold", color=spec["col"],
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=spec["col"], lw=0.55), zorder=7)

        # Dashed neighboring ARG edges
        for u_a, u_b, t_join in spec["neighbor_pairs"]:
            xa, xb = x_coord[u_a], x_coord[u_b]
            ya = float(ts.node(u_a).time)
            yb = float(ts.node(u_b).time)
            ax.plot([xa, xa, xb, xb], [ya, t_join, t_join, yb],
                    color=COLS["cached_neutral"], ls=(0, (3, 2.2)), lw=0.95, alpha=0.72, zorder=2)

        # Solid active local edges from tskit
        for c in t.nodes():
            p = t.parent(c)
            if p == tskit.NULL:
                continue
            xc, xp = x_coord[c], x_coord[p]
            tc, tp = float(ts.node(c).time), float(ts.node(p).time)
            ecol = COLS["standard"]
            if spec["id"] == "SEG_2_3" and c in (4, 5, 6, 7, 19, 22, 24):
                ecol = COLS["inverted"]
            elif spec["id"] == "SEG_6_7" and c in (8, 9, 37):
                ecol = COLS["accent_purple"]
            elif spec["id"] == "SEG_ins":
                ecol = COLS["insertion"]
            ax.plot([xc, xc, xp], [tc, tp, tp], color=ecol, lw=1.45, solid_capstyle="round", zorder=4)

        if spec["id"] == "SEG_ins":
            xr = x_coord[48]
            ax.plot([xr, xr], [240.0, 305.0], color=COLS["insertion"], ls="--", lw=1.2, zorder=4)
            ax.text(6.8, 72.0, "Absent tips (Z=0)", ha="center", va="center",
                    fontsize=5.2, style="italic", color=COLS["cached_neutral"])

        if spec["id"] == "SEG_2_3":
            ax.axhline(180.0, color=COLS["dirty_damage"], ls="--", lw=0.85, zorder=3)
            ax.annotate("a_u=180", xy=(5.65, 180.0), xytext=(5.65, 272.0),
                        ha="center", va="center", fontsize=5.2, fontweight="bold",
                        color=COLS["dirty_damage"],
                        bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none"),
                        arrowprops=dict(arrowstyle="-", color=COLS["dirty_damage"], lw=0.6), zorder=6)

        # Explicit tskit site mutations (separating C->T cross slightly below t_inv=420 star on branch 24->27)
        for m in ts.mutations():
            site = ts.site(m.site)
            if t.interval.left <= site.position < t.interval.right and m.node in x_coord:
                xm = x_coord[m.node]
                tm = float(m.time)
                mut_lbl = f"{site.ancestral_state}->{m.derived_state}"
                if spec["id"] == "SEG_1":
                    ax.scatter([xm], [tm], marker="x", s=24, color=COLS["dirty_damage"], linewidths=1.35, zorder=8)
                    ax.text(xm + 0.22, tm + 22.0, mut_lbl, ha="left", va="bottom",
                            fontsize=4.7, fontweight="bold", color=COLS["dirty_damage"],
                            bbox=dict(boxstyle="round,pad=0.04", fc="white", ec="none", alpha=0.85), zorder=8)
                else:
                    # Place C->T diagnostic mutation glyph slightly below t_inv star on branch 24->27
                    ax.scatter([xm], [360.0], marker="x", s=24, color=COLS["dirty_damage"], linewidths=1.35, zorder=8)
                    ax.text(xm - 0.35, 360.0, mut_lbl, ha="right", va="center",
                            fontsize=5.1, fontweight="bold", color=COLS["dirty_damage"], zorder=8)

        # Structural event stars
        for node_id, t_ev, ev_lbl, ev_col in spec["event_stars"]:
            xs = x_coord[node_id]
            ax.scatter([xs], [t_ev], marker="*", s=64, facecolor=ev_col, edgecolor="white", linewidth=0.5, zorder=9)
            if spec["id"] == "SEG_2_3":
                ax.text(xs - 0.35, t_ev + 24.0, ev_lbl, ha="right", va="bottom",
                        fontsize=5.3, fontweight="bold", color=ev_col, zorder=9)
            else:
                ax.text(xs + 0.35, t_ev + 14.0, ev_lbl, ha="left", va="bottom",
                        fontsize=5.3, fontweight="bold", color=ev_col, zorder=9)

        # Sample tip nodes & labels
        for u in ts.samples():
            meta = sample_meta[u]
            xu = x_coord[u]
            tu = float(ts.node(u).time)
            is_active = (spec["id"] != "SEG_ins") or (meta["Z_ins"] == 1)
            nc = karyo_color(meta["karyotype"]) if is_active else COLS["cached_light"]
            if spec["id"] == "SEG_ins" and is_active:
                nc = COLS["insertion"]
            alpha_u = 1.0 if is_active else 0.50
            marker_u = "D" if u == 7 else "o"
            ax.scatter([xu], [tu], marker=marker_u, s=20, facecolor=nc, edgecolor="white",
                       linewidth=0.5, alpha=alpha_u, zorder=7)
            lbl_u = "H7*" if u == 7 else meta["hap_id"]
            if u == 7:
                ax.text(xu - 0.15 if xu > 7.5 else xu, tu - 32.0, lbl_u, ha="center", va="top",
                        fontsize=5.0, fontweight="bold", color=nc, alpha=alpha_u,
                        bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.85), zorder=7)
            else:
                ax.text(xu, -42.0, lbl_u, ha="center", va="top",
                        fontsize=4.9, fontweight="bold", color=nc, alpha=alpha_u, zorder=7)

        ax.set_xticks([])
        if idx == 0:
            ax.set_yticks([0, 200, 400, 600, 800])
            ax.tick_params(axis="y", labelsize=6.6, colors=COLS["ink_muted"])
            ax.set_ylabel("Time (gen)", fontsize=7.4, fontweight="bold", color=COLS["ink"])
        else:
            ax.set_yticks([0, 200, 400, 600, 800])
            ax.set_yticklabels([])
            ax.tick_params(axis="y", length=0)

    # -----------------------------------------------------------------------
    # Track 4: Breakpoint Posterior & Event-Time Bound Strip
    # -----------------------------------------------------------------------
    fig.text(0.015, 0.160, "Track 4A   Breakpoint Posterior Support",
             fontsize=8.6, fontweight="bold", color=COLS["ink"])
    fig.text(0.515, 0.160, "Track 4B   Inversion Age Posterior Narrowing",
             fontsize=8.6, fontweight="bold", color=COLS["ink"])

    ev_labels = {
        "EV_INV_23": "BC_1: Inv SEG_2-3",
        "EV_INS_45": "BC_2: Ins SEG_ins",
        "EV_TRX_67": "BC_3: Trx SEG_6-7",
    }
    ev_colors = {
        "inversion": COLS["inverted"],
        "insertion": COLS["insertion"],
        "translocation": COLS["accent_purple"],
    }
    rearr_rev = rearr_df.iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(rearr_rev))
    ax_t4a.barh(
        y_pos, rearr_rev["post_support"], height=0.58,
        color=[ev_colors[t] for t in rearr_rev["event_type"]], alpha=0.88
    )
    for idx_b, row in rearr_rev.iterrows():
        txt = f"{row['post_support']:.2f} (t={int(row['t_map_gen'])} [{int(row['t_ci_low'])},{int(row['t_ci_high'])}])"
        ax_t4a.text(0.03, idx_b, txt, ha="left", va="center", fontsize=5.8, fontweight="bold", color="white")

    ax_t4a.set_yticks(y_pos)
    ax_t4a.set_yticklabels([ev_labels[e] for e in rearr_rev["event_id"]], fontsize=6.6, fontweight="bold", color=COLS["ink"])
    ax_t4a.set_xlim(0.0, 1.05)
    ax_t4a.set_xticks([0.0, 0.5, 1.0])
    ax_t4a.tick_params(axis="x", labelsize=6.6, colors=COLS["ink_muted"])
    ax_t4a.set_xlabel("Posterior adjacency support", fontsize=7.2, fontweight="bold", color=COLS["ink"], labelpad=1.5)
    ax_t4a.spines["top"].set_visible(False)
    ax_t4a.spines["right"].set_visible(False)
    ax_t4a.grid(axis="x", color="#EAEDED", lw=0.6)
    ax_t4a.set_axisbelow(True)

    ax_t4b.fill_between(epost_df["time_gen"], 0.0, epost_df["density_modern_only"],
                        color=COLS["cached_fill"], alpha=0.65)
    ax_t4b.plot(epost_df["time_gen"], epost_df["density_modern_only"],
                color=COLS["cached_neutral"], ls="--", lw=1.2, label="Modern only")
    ax_t4b.fill_between(epost_df["time_gen"], 0.0, epost_df["density_with_herbarium"],
                        color=COLS["inverted_fill"], alpha=0.65)
    ax_t4b.plot(epost_df["time_gen"], epost_df["density_with_herbarium"],
                color=COLS["inverted"], lw=1.6, label="Modern + Herbarium H7")
    ax_t4b.axvline(180.0, color=COLS["dirty_damage"], ls="--", lw=1.15)
    ax_t4b.axvline(420.0, color=COLS["inverted"], ls=":", lw=1.1)
    ax_t4b.text(192.0, 0.0065, "H7 bound\nt >= 180", ha="left", va="top",
                fontsize=5.6, fontweight="bold", color=COLS["dirty_damage"])
    ax_t4b.text(420.0, 0.0062, "t_MAP = 420", ha="center", va="bottom",
                fontsize=5.6, fontweight="bold", color=COLS["inverted"])
    ax_t4b.set_xlim(50.0, 950.0)
    ax_t4b.set_ylim(0.0, 0.0074)
    ax_t4b.set_xticks([100, 180, 420, 600, 800])
    ax_t4b.set_yticks([])
    ax_t4b.tick_params(axis="x", labelsize=6.6, colors=COLS["ink_muted"])
    ax_t4b.set_xlabel("Inversion origin time (generations)", fontsize=7.2, fontweight="bold", color=COLS["ink"], labelpad=1.5)
    ax_t4b.set_ylabel("Density", fontsize=7.2, fontweight="bold", color=COLS["ink"])
    ax_t4b.spines["top"].set_visible(False)
    ax_t4b.spines["right"].set_visible(False)
    ax_t4b.grid(axis="x", color="#EAEDED", lw=0.6)
    ax_t4b.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=6.0)

    svg_path = OUT_DIR / "fig04_flagship_arrg.svg"
    fig.savefig(svg_path, format="svg", facecolor="white")
    plt.close(fig)

    caption_txt = (
        "Figure 4 (Illustrative single-realization simulation benchmark [sim-bench] example, Python/tskit ancestral recombination graph [ARG] rendering): "
        "Coupled sequence genealogies and genome architecture across a 1,050 kilobase (kb) locus in the Ancestral Recombination and Rearrangement Graph (ARRG) framework, "
        "loaded directly from simbench_7seg.trees via the tree sequence toolkit (tskit).\n"
        "Track 1: Four representative karyotypes—Standard (H0–H3), Inverted SEG_2–SEG_3 (H4–H7), Insertion (+SEG_ins), and "
        "Translocated SEG_6–SEG_7 (H8–H9 onto chr2_trx)—drawn as directional chevrons on the 0–1,050 kb split-only homology axis. "
        "Breakpoint (BP) adjacency arcs link tail-to-tail (t-t) and head-to-head (h-h) inversion junctions at 150 and 480 kb, "
        "insertion boundaries (SEG_4:t -> ins:h and ins:t -> SEG_5:h), and the reciprocal translocation (chr1<->chr2_trx, support 0.91) at 760 kb, "
        "while non-carrier SEG_ins haplotypes carry binary presence indicator Z = 0.\n"
        "Track 2: Structure-conditioned recombination rate from the rmap module comparing homokaryotypic baseline r_0(x) "
        "(grey dashed, centimorgans per megabase [cM/Mb]) with heterokaryotypic effective rate r_0(x) * kappa(x) (orange/teal). "
        "Impaired meiotic synapsis near breakpoints suppresses crossing-over (kappa_min = 0.04 at 150 and 480 kb; translocation [Trx] BP dip at 760 kb), "
        "recovering inside the inversion (interior length scale l_in = 55 kb via double crossovers or gene conversion) and decaying externally "
        "(exterior length scale l_out = 38 kb), whereas hemizygous SEG_ins [1,000, 1,050) kb has kappa = 0.\n"
        "Track 3: Orthogonal tskit_arg_visualizer-style local trees from simbench_7seg.trees anchored by homology cones to SEG_1, SEG_2–SEG_3, SEG_6–SEG_7, and SEG_ins. "
        "Solid edges show active local coalescent paths, dashed grey edges show neighboring ARG lineages across adjacent trees, red crosses mark tskit single-nucleotide polymorphism (SNP) mutations "
        "(A->G in SEG_1; C->T on the inverted stem of SEG_2–SEG_3), and stars mark structural variant (SV) origins. "
        "Recombination suppression splits SEG_2–SEG_3 into standard and inverted clades from t_inv = 420 generations (gen), where dated herbarium specimen H7* (sampling age a_u = 180 gen) "
        "enforces a lower bound on inversion age and most recent common ancestor (MRCA) coalescence; SEG_6–SEG_7 isolates {H8, H9} (t_trx = 610 gen), "
        "and SEG_ins models a Dollo single-origin presence/absence variation (PAV) insertion (t_ins = 260 gen) over a variable leaf set (active Z = 1 in teal; Z = 0 ghosted).\n"
        "Track 4: Left (4A), posterior support for breakpoint clusters (BC_1–BC_3, rearrangements.csv) with maximum a posteriori (MAP) ages and 95% credible intervals (CI): "
        "BC_1 inversion (0.96, t_MAP = 420 gen [290, 560]), BC_2 insertion (0.94, t_MAP = 260 gen [195, 340]), and BC_3 translocation (0.91, t_MAP = 610 gen [430, 790]). "
        "Right (4B), inversion-age posterior density showing dated specimen H7* (a_u = 180 gen) truncating recent ages (t < 180 gen) and narrowing the CI around t_MAP = 420 gen."
    )
    export_suite_from_svg(svg_path, caption_text=caption_txt, dpi=300)
    print(f"Exported Figure 4 v2 suite to {OUT_DIR}")


if __name__ == "__main__":
    main()
