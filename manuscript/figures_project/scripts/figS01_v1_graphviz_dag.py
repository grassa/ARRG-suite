#!/usr/bin/env python3
"""
Supplementary Figure S1 (v1) — Content-Addressed Dependency DAG (Graphviz dot)
Standalone architectural schematic across Table 3 parallelism tiers.

Outputs:
  intermediate/figS01/v1_dag.{gv,svg}
  iterations/figS01_epoch_dag/v1_graphviz_dag/figS01_epoch_dag.{svg,pdf,png,txt}
"""

from __future__ import annotations

import csv
import html
import sys
from pathlib import Path

FIGURES_ROOT = Path("/Users/cg/cannabaceae/ARRG/manuscript/figures_project")
sys.path.insert(0, str(FIGURES_ROOT / "config"))

from style_arrg import (
    COLS,
    compose_svg_panels,
    export_suite_from_svg,
    run_dot_to_svg,
)

DATA_DIR = FIGURES_ROOT / "data" / "fig05_epoch_dag"
INTERM_DIR = FIGURES_ROOT / "intermediate" / "figS01"
OUT_DIR = FIGURES_ROOT / "iterations" / "figS01_epoch_dag" / "v1_graphviz_dag"

DIRTY_ROOT_IDS = {"res_2", "cdbg_2", "blk_2", "mkr_2"}
DIRTY_RECOMP_IDS = {"gl_2", "gp_2", "bp_c1"}


def load_nodes() -> dict[str, dict]:
    nodes: dict[str, dict] = {}
    with open(DATA_DIR / "dag_nodes.csv", "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            nodes[row["node_id"]] = row
    return nodes


def load_edges() -> list[tuple[str, str]]:
    edges: list[tuple[str, str]] = []
    with open(DATA_DIR / "dag_edges.csv", "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            edges.append((row["src"], row["dst"]))
    return edges


def format_title_html(node_id: str) -> str:
    if node_id == "res_2":
        return "Residual Assembly"
    if node_id == "cdbg_2":
        return "cDBG Component"
    if node_id.startswith("blk_"):
        idx = node_id.split("_")[1]
        return f"Block &beta;{idx}"
    if node_id.startswith("mkr_"):
        idx = node_id.split("_")[1]
        star = "*" if idx == "2" else ""
        return f"Marker m{idx}{star}"
    if node_id.startswith("gl_"):
        idx = node_id.split("_")[1]
        return f"GL(&beta;{idx})"
    if node_id.startswith("gp_"):
        idx = node_id.split("_")[1]
        return f"GP / T(&beta;{idx})"
    if node_id == "bp_c1":
        return (
            'Breakpoint Cluster c1'
            '<BR/><FONT POINT-SIZE="7.8" COLOR="#566573">'
            '(&plusmn;3 <I>l</I>_out flanking window)</FONT>'
        )
    if node_id == "bp_c2":
        return (
            'Breakpoint Cluster c2'
            '<BR/><FONT POINT-SIZE="7.8" COLOR="#566573">'
            '(&plusmn;3 <I>l</I>_out flanking window)</FONT>'
        )
    if node_id == "glob_rmap":
        return (
            'Global rmap &amp; Nuisance'
            '<BR/><FONT POINT-SIZE="7.8" COLOR="#566573">'
            '(drift &lt; tol &rarr; skip update)</FONT>'
        )
    return html.escape(node_id)


def node_dot_block(node: dict) -> str:
    nid = node["node_id"]
    prev_h = node["sha256_prev"]
    curr_h = node["sha256_curr"]

    if nid in DIRTY_ROOT_IDS:
        border = COLS["dirty_damage"]
        fill = COLS["dirty_damage_fill"]
        badge_bg = "#C0392B"
        badge_fg = "#FFFFFF"
        status_lbl = "DIRTY"
        title_col = "#7B241C"
        penwidth = "1.8"
    elif nid in DIRTY_RECOMP_IDS:
        border = COLS["amber_warn"]
        fill = COLS["amber_warn_fill"]
        badge_bg = "#B7791F"
        badge_fg = "#FFFFFF"
        status_lbl = "RECOMPUTED"
        title_col = "#7E5109"
        penwidth = "1.8"
    else:
        border = COLS["cached_neutral"]
        fill = COLS["cached_fill"]
        badge_bg = "#D5DBDB"
        badge_fg = "#2C3E50"
        status_lbl = "CACHED"
        title_col = COLS["ink"]
        penwidth = "1.1"

    title_html = format_title_html(nid)
    if nid in DIRTY_ROOT_IDS or nid in DIRTY_RECOMP_IDS:
        hash_row = (
            f'<TR><TD BGCOLOR="{badge_bg}" ALIGN="CENTER" CELLPADDING="2">'
            f'<FONT FACE="Menlo,Courier" POINT-SIZE="7.0" COLOR="{badge_fg}">'
            f'<B>{status_lbl}</B> &bull; {curr_h}</FONT>'
            f'</TD></TR>'
            f'<TR><TD ALIGN="CENTER" CELLPADDING="1">'
            f'<FONT FACE="Menlo,Courier" POINT-SIZE="6.3" COLOR="#566573">'
            f'prev: {prev_h}</FONT></TD></TR>'
        )
    else:
        hash_row = (
            f'<TR><TD BGCOLOR="{badge_bg}" ALIGN="CENTER" CELLPADDING="2">'
            f'<FONT FACE="Menlo,Courier" POINT-SIZE="7.0" COLOR="{badge_fg}">'
            f'<B>{status_lbl}</B> &bull; {curr_h}</FONT>'
            f'</TD></TR>'
        )

    label = (
        f'<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="1" CELLPADDING="2">'
        f'<TR><TD ALIGN="CENTER"><FONT FACE="Helvetica" POINT-SIZE="9.2" COLOR="{title_col}">'
        f'<B>{title_html}</B></FONT></TD></TR>'
        f'{hash_row}'
        f'</TABLE>>'
    )
    return (
        f'  {nid} [shape=box, style="rounded,filled", fillcolor="{fill}", '
        f'color="{border}", penwidth={penwidth}, margin="0.06,0.04", label={label}];'
    )


def tier_label_node(nid: str, title: str, subtitle: str, accent: str) -> str:
    label = (
        f'<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="1" CELLPADDING="2" WIDTH="145">'
        f'<TR><TD ALIGN="LEFT"><FONT FACE="Helvetica" POINT-SIZE="9.0" COLOR="{accent}">'
        f'<B>{title}</B></FONT></TD></TR>'
        f'<TR><TD ALIGN="LEFT"><FONT FACE="Helvetica" POINT-SIZE="7.5" COLOR="#566573">'
        f'{subtitle}</FONT></TD></TR>'
        f'</TABLE>>'
    )
    return f'  {nid} [shape=plaintext, margin="0.02,0.02", fixedsize=false, label={label}];'


def build_dot(nodes: dict[str, dict], edges: list[tuple[str, str]]) -> str:
    lines: list[str] = [
        "digraph G_dep {",
        '  graph [rankdir=TB, splines=polyline, nodesep=0.24, ranksep=0.21, '
        'fontname="Helvetica", pad="0.04", bgcolor="white", newrank=true];',
        '  node [fontname="Helvetica"];',
        '  edge [fontname="Helvetica", arrowsize=0.62];',
        "",
        "  // Compact legend strip at top",
        "  subgraph cluster_legend {",
        '    label=""; style="rounded,filled"; color="#D5DBDB"; fillcolor="#FAFBFC"; penwidth=0.8; margin=4;',
        "    { rank=same;",
        '      leg_lbl [shape=plaintext, label=<<FONT POINT-SIZE="8.4" COLOR="#1C2833"><B>SHA-256 Cache State:</B></FONT>>];',
        '      leg_dirty [shape=box, style="rounded,filled", fillcolor="#FADBD8", color="#C0392B", penwidth=1.5, margin="0.08,0.03", '
        'label=<<FONT POINT-SIZE="8.0" COLOR="#7B241C"><B>Invalidated (Dirty)</B> &mdash; new sha256_curr</FONT>>];',
        '      leg_recomp [shape=box, style="rounded,filled", fillcolor="#FEF3C7", color="#B7791F", penwidth=1.5, margin="0.08,0.03", '
        'label=<<FONT POINT-SIZE="8.0" COLOR="#7E5109"><B>Recomputed Downstream</B> &mdash; updated sha256_curr</FONT>>];',
        '      leg_cached [shape=box, style="rounded,filled", fillcolor="#EAECEE", color="#7F8C8D", penwidth=1.0, margin="0.08,0.03", '
        'label=<<FONT POINT-SIZE="8.0" COLOR="#1C2833"><B>Content-Hash Cache Hit</B> &mdash; sha256_curr = prev</FONT>>];',
        "      leg_lbl -> leg_dirty -> leg_recomp -> leg_cached [style=invis];",
        "    }",
        "  }",
        "",
        "  // Tier 1: Streaming Per-Library",
        "  subgraph cluster_streaming {",
        '    label=""; style="dashed,rounded"; color="#5D6D7E"; penwidth=1.1; margin=6;',
        '    bgcolor="#FCFDFD";',
        "    { rank=same;",
        tier_label_node(
            "tier1_lbl",
            "Tier 1: Streaming<BR/>Per-Library",
            "O(N_reads,l) time;<BR/>static frozen dict",
            "#1C2833",
        ),
        node_dot_block(nodes["res_2"]),
        node_dot_block(nodes["cdbg_2"]),
        '      t1_spacer [shape=box, style=invis, fixedsize=true, height=0.05, width=4.85, label=""];',
        "      tier1_lbl -> res_2 [style=invis, weight=20];",
        "      cdbg_2 -> t1_spacer [style=invis, weight=10];",
        "    }",
        "  }",
        "",
        "  // Tier 2: Embarrassingly Parallel Per-Block",
        "  subgraph cluster_perblock {",
        '    label=""; style="dashed,rounded"; color="#1B4F72"; penwidth=1.1; margin=6;',
        '    bgcolor="#F8FBFE";',
        "    { rank=same;",
        tier_label_node(
            "tier2_lbl",
            "Tier 2: Embarrassingly<BR/>Parallel Per-Block",
            "Sharded across P workers;<BR/>invalidated only for<BR/>&beta; &isin; B_dirty (PBWT cached)",
            "#1B4F72",
        ),
    ]

    for i in range(1, 6):
        lines.append("    " + node_dot_block(nodes[f"blk_{i}"]))
    lines.append("      tier2_lbl -> blk_1 -> blk_2 -> blk_3 -> blk_4 -> blk_5 [style=invis, weight=30];")
    lines.append("    }")

    for row_prefix, row_desc in [
        ("mkr", "Marker Selection<BR/>(graph-mark)"),
        ("gl", "Genotype Likelihoods<BR/>(GL evaluation)"),
        ("gp", "Genotype Posteriors<BR/>&amp; Local Tree T(&beta;)"),
    ]:
        lines.append("    { rank=same;")
        lines.append(
            f'      {row_prefix}_lbl [shape=plaintext, '
            f'label=<<TABLE BORDER="0" CELLBORDER="0" WIDTH="145"><TR><TD ALIGN="LEFT">'
            f'<FONT FACE="Helvetica" POINT-SIZE="7.8" COLOR="#566573"><I>{row_desc}</I></FONT>'
            f'</TD></TR></TABLE>>];'
        )
        for i in range(1, 6):
            lines.append("    " + node_dot_block(nodes[f"{row_prefix}_{i}"]))
        chain = " -> ".join(f"{row_prefix}_{i}" for i in range(1, 6))
        lines.append(f"      {row_prefix}_lbl -> {chain} [style=invis, weight=30];")
        lines.append("    }")

    lines += [
        "    tier2_lbl -> mkr_lbl -> gl_lbl -> gp_lbl [style=invis, weight=30];",
        "  }",
        "",
        "  // Tier 3: Neighborhood-Coupled",
        "  subgraph cluster_neighborhood {",
        '    label=""; style="dashed,rounded"; color="#D95F02"; penwidth=1.1; margin=6;',
        '    bgcolor="#FEF9F3";',
        "    { rank=same;",
        tier_label_node(
            "tier3_lbl",
            "Tier 3: Neighborhood-<BR/>Coupled",
            "Incident blocks around<BR/>C_dirty (&plusmn;3 l_out window)",
            "#D95F02",
        ),
        node_dot_block(nodes["bp_c1"]),
        '      t3_mid [shape=box, style=invis, fixedsize=true, height=0.05, width=1.45, label=""];',
        node_dot_block(nodes["bp_c2"]),
        '      t3_right [shape=box, style=invis, fixedsize=true, height=0.05, width=0.95, label=""];',
        "      tier3_lbl -> bp_c1 -> t3_mid -> bp_c2 -> t3_right [style=invis, weight=20];",
        "    }",
        "  }",
        "",
        "  // Tier 4: Sparse Global",
        "  subgraph cluster_global {",
        '    label=""; style="dashed,rounded"; color="#7F8C8D"; penwidth=1.1; margin=6;',
        '    bgcolor="#F8F9F9";',
        "    { rank=same;",
        tier_label_node(
            "tier4_lbl",
            "Tier 4: Sparse<BR/>Global",
            "Cohort hyperparameters;<BR/>skip if drift &lt; tol",
            "#566573",
        ),
        '      t4_left [shape=box, style=invis, fixedsize=true, height=0.05, width=2.3, label=""];',
        node_dot_block(nodes["glob_rmap"]),
        '      t4_right [shape=box, style=invis, fixedsize=true, height=0.05, width=2.85, label=""];',
        "      tier4_lbl -> t4_left -> glob_rmap -> t4_right [style=invis, weight=20];",
        "    }",
        "  }",
        "",
        "  // Align left tier-label column vertically",
        "  leg_lbl -> tier1_lbl [style=invis, weight=20];",
        "  tier1_lbl -> tier2_lbl [style=invis, weight=20];",
        "  gp_lbl -> tier3_lbl [style=invis, weight=20];",
        "  tier3_lbl -> tier4_lbl [style=invis, weight=20];",
        "",
        "  // DAG Edges",
    ]

    dirty_all = DIRTY_ROOT_IDS | DIRTY_RECOMP_IDS
    for src, dst in edges:
        if src == "res_2" and dst == "cdbg_2":
            lines.append(f'  {src} -> {dst} [color="{COLS["dirty_damage"]}", penwidth=2.1, weight=25];')
        elif src in DIRTY_ROOT_IDS and dst in DIRTY_ROOT_IDS:
            lines.append(f'  {src} -> {dst} [color="{COLS["dirty_damage"]}", penwidth=2.1, weight=20];')
        elif src in dirty_all and dst in DIRTY_RECOMP_IDS:
            lines.append(f'  {src} -> {dst} [color="{COLS["amber_warn"]}", penwidth=1.9, weight=20];')
        elif src == "gp_1" and dst == "bp_c1":
            lines.append(
                f'  {src} -> {dst} [color="{COLS["cached_neutral"]}", style=dashed, penwidth=1.25, '
                f'label=<<FONT POINT-SIZE="7.2" COLOR="#566573"> cached read</FONT>>];'
            )
        elif src == "bp_c1" and dst == "glob_rmap":
            lines.append(
                f'  {src} -> {dst} [color="{COLS["amber_warn"]}", style=dashed, penwidth=1.4, '
                f'label=<<FONT POINT-SIZE="7.2" COLOR="#7E5109"> drift &lt; tol (skip)</FONT>>];'
            )
        else:
            lines.append(f'  {src} -> {dst} [color="{COLS["cached_light"]}", penwidth=1.2, weight=15];')

    lines.append("}")
    return "\n".join(lines)


def main() -> None:
    INTERM_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    nodes = load_nodes()
    edges = load_edges()
    dot_src = build_dot(nodes, edges)

    gv_path = INTERM_DIR / "v1_dag.gv"
    dag_svg = INTERM_DIR / "v1_dag.svg"
    gv_path.write_text(dot_src, encoding="utf-8")
    run_dot_to_svg(gv_path, dag_svg, engine="dot")

    out_svg = OUT_DIR / "figS01_epoch_dag.svg"
    compose_svg_panels(
        panels=[
            {
                "svg_path": dag_svg,
                "prefix": "s1_",
                "x_mm": 3.0,
                "y_mm": 13.5,
                "w_mm": 174.0,
                "h_mm": 110.5,
            },
        ],
        out_svg_path=out_svg,
        width_mm=180.0,
        height_mm=126.0,
        header_title="Supplementary Figure S1: Content-Addressed Dependency DAG (G_dep) & Table 3 Parallelism Tiers",
        header_subtitle="Architectural schematic — Incremental SHA-256 invalidation blast radius from a marker edit in block beta2 (v1 Graphviz)",
    )

    # Ensure long title fits comfortably inside 180 mm canvas without right-edge clipping
    svg_txt = out_svg.read_text(encoding="utf-8")
    svg_txt = svg_txt.replace('font-size="10.5"', 'font-size="9.5"', 1)
    out_svg.write_text(svg_txt, encoding="utf-8")

    caption = (
        "Supplementary Figure S1 (v1 — Graphviz). Content-addressed dependency directed acyclic graph (DAG) G_dep "
        "and Table 3 parallelism tiers (architectural schematic). Triggered by slow-lane admission in the Figure 5 "
        "leave-one-individual-out (LOO) gate (either excess novelty mass nu > tau_nu or a structural junction "
        "contradiction), epoch updating propagates incrementally through G_dep across four Table 3 parallelism tiers "
        "spanning five colinear blocks (beta1..beta5) and two breakpoint clusters (c1, c2). Each node records a "
        "12-character truncated Secure Hash Algorithm 256-bit (SHA-256) digest of its inputs and parameters "
        "(sha256_curr vs. sha256_prev). In Tier 1 (Streaming Per-Library; O(N_reads,l) runtime using a static frozen "
        "dictionary), a novel variant in block beta2 invalidates only Residual Assembly (4bc66f6a4247 -> cf1483ac690c) "
        "and its local compacted colored de Bruijn graph (cDBG) component (00dc604aa564 -> fc4bdea7af2d; crimson "
        "DIRTY badges). In Tier 2 (Embarrassingly Parallel Per-Block across P workers), invalidation is confined to "
        "the dirty block set B_dirty = {beta2}: Block beta2 (4626910c0399 -> 8b7542bcbe44) and Marker m2* "
        "(66783488bfd3 -> 1ff232f3c607) become dirty and force downstream recomputation (amber RECOMPUTED badges) of "
        "genotype likelihood GL(beta2) (ee254f5bbb76 -> 22a2aa8b9b07) and genotype posterior with local tree "
        "GP / T(beta2) (d4e460db1ce2 -> 8d7ba9e2972b). Unaffected blocks beta1 and beta3..beta5—together with their "
        "positional Burrows-Wheeler transform (PBWT) indices, markers, GLs, and GP/T artifacts—achieve exact SHA-256 "
        "cache hits (sha256_curr = sha256_prev; slate CACHED badges). In Tier 3 (Neighborhood-Coupled), recomputation "
        "propagates only to incident breakpoint cluster c1 within its +/- 3 l_out flanking window "
        "(09a2b2224c9f -> c68f15acd367), reading GP / T(beta1) via a cached edge while leaving cluster c2 "
        "(443db2f4f643) untouched. In Tier 4 (Sparse Global), global recombination rate map (rmap) and nuisance "
        "hyperparameters (e5a2ed8eea56) evaluate sufficient-statistic drift from c1; because drift remains below "
        "tolerance (tol), global updates are skipped and the cached SHA-256 digest is preserved."
    )

    exported = export_suite_from_svg(out_svg, caption_text=caption, dpi=300)
    for ext, p in exported.items():
        print(f"Exported {ext}: {p}")


if __name__ == "__main__":
    main()
