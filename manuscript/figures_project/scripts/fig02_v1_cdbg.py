#!/Users/cg/miniconda3/bin/python3
"""Figure 2 v1: Graphviz HTML-table multi-stripe unitig cDBGs + R CELF composition."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, "/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config")
from style_arrg import COLS, FIGURES_ROOT, compose_svg_panels, export_suite_from_svg, run_dot_to_svg

INTERM = FIGURES_ROOT / "intermediate" / "fig02"
OUT_DIR = FIGURES_ROOT / "iterations" / "fig02_graphmark" / "v1_graphviz_r"


def _unitig_html(uid: str, seq_hint: str, stripes: list[tuple[str, str]], border_col: str, bg_col: str = "white") -> str:
    """Build a Graphviz HTML-like table node representing a cDBG unitig with color stripes."""
    stripe_cells = "".join(
        f'<TD BGCOLOR="{c}" WIDTH="16" HEIGHT="8"><FONT POINT-SIZE="6.2" COLOR="white"><B>{lbl}</B></FONT></TD>'
        for c, lbl in stripes
    )
    return f"""<
      <TABLE BORDER="1.2" CELLBORDER="0" CELLSPACING="1.2" CELLPADDING="2.2" COLOR="{border_col}" BGCOLOR="{bg_col}" STYLE="ROUNDED">
        <TR><TD COLSPAN="{len(stripes)}" ALIGN="CENTER"><B>{uid}</B> <FONT POINT-SIZE="7" COLOR="{COLS['ink_muted']}">{seq_hint}</FONT></TD></TR>
        <TR>{stripe_cells}</TR>
      </TABLE>
    >"""


def build_panel_a_gv(gv_path: Path) -> None:
    u_anchor = _unitig_html(
        "u1 (flank)", "412 bp",
        [(COLS["standard"], "H1"), (COLS["standard_mid"], "H2"), (COLS["accent_purple"], "T2")],
        COLS["standard"],
    )
    u_hap1 = _unitig_html(
        "u2a (Std)", "268 bp",
        [(COLS["standard"], "H1"), (COLS["standard_mid"], "H2")],
        COLS["standard"],
    )
    u_hap2 = _unitig_html(
        "u2b (Inv/Dip)", "274 bp",
        [(COLS["inverted"], "Inv"), (COLS["accent_purple"], "T2*")],
        COLS["inverted"],
    )
    u_ct_bubble = _unitig_html(
        "C&#8596;T bubble", "damage-confounded (E<SUB>l</SUB> modeled, never corrected)",
        [(COLS["dirty_damage"], "E<SUB>l</SUB>"), (COLS["amber_warn"], "C/T")],
        COLS["dirty_damage"],
        bg_col=COLS["dirty_damage_fill"],
    )
    u_tail = _unitig_html(
        "u3 (sink)", "389 bp",
        [(COLS["standard"], "H1"), (COLS["standard_mid"], "H2"), (COLS["insertion"], "ins")],
        COLS["insertion"],
    )

    gv = f"""digraph Fig2A {{
  graph [
    rankdir=LR,
    newrank=true,
    fontname="Helvetica",
    fontsize=9.5,
    splines=true,
    nodesep=0.22,
    ranksep=0.36,
    bgcolor="white",
    pad="0.05",
    margin="0.02"
  ];
  node [fontname="Helvetica", fontsize=8.5, shape=box, style="rounded,filled", color="{COLS['ink']}"];
  edge [fontname="Helvetica", fontsize=7.3, color="{COLS['ink_muted']}", penwidth=1.0, arrowsize=0.6];

  subgraph cluster_tiers {{
    label=<<B>Assay Tier Inputs</B>>;
    labelloc=t;
    labeljust=l;
    fontsize=9.0;
    fontcolor="{COLS['ink']}";
    style="rounded,filled";
    fillcolor="#F8F9F9";
    color="#BDC3C7";
    margin=8;

    tier1 [
      fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}",
      label=<<B>Tier 1: Phased Assembly</B><BR/><FONT POINT-SIZE="7.2">Emits H1 / H2 colors directly</FONT>>
    ];
    tier2 [
      fillcolor="{COLS['accent_purple_fill']}", color="{COLS['accent_purple']}",
      label=<<B>Tier 2: Modern WGS</B><BR/><FONT POINT-SIZE="7.2">Enters collapsed diploid (T2*)</FONT>>
    ];
    tier3 [
      fillcolor="{COLS['dirty_damage_fill']}", color="{COLS['dirty_damage']}",
      label=<<B>Tier 3: Historic / Herbarium</B><BR/><FONT POINT-SIZE="7.2">Bypasses cDBG build entirely</FONT>>
    ];
  }}

  subgraph cluster_cdbg {{
    label=<<B>Compacted Colored de Bruijn Graph (cDBG Unitigs)</B>>;
    labelloc=t;
    labeljust=l;
    fontsize=9.0;
    fontcolor="{COLS['standard']}";
    style="rounded,filled";
    fillcolor="#F4F8FB";
    color="#AED6F1";
    margin=10;

    u1 [shape=none, fillcolor=none, margin=0, label={u_anchor}];
    u2a [shape=none, fillcolor=none, margin=0, label={u_hap1}];
    u2b [shape=none, fillcolor=none, margin=0, label={u_hap2}];
    u_dmg [shape=none, fillcolor=none, margin=0, label={u_ct_bubble}];
    u3 [shape=none, fillcolor=none, margin=0, label={u_tail}];

    u1 -> u2a [color="{COLS['standard']}", penwidth=1.2];
    u1 -> u2b [color="{COLS['inverted']}", penwidth=1.1];
    u2a -> u_dmg [style=dashed, color="{COLS['dirty_damage']}", label="C>T"];
    u_dmg -> u3 [style=dashed, color="{COLS['dirty_damage']}"];
    u2a -> u3 [color="{COLS['standard']}", penwidth=1.2];
    u2b -> u3 [color="{COLS['inverted']}", penwidth=1.1];
  }}

  subgraph cluster_fastpath {{
    label=<<B>Frozen-Dictionary Fast Path (Tier 3)</B>>;
    labelloc=t;
    labeljust=l;
    fontsize=9.0;
    fontcolor="{COLS['dirty_damage']}";
    style="rounded,filled";
    fillcolor="#FDF6F6";
    color="#E6B0AA";
    margin=8;

    mphf [
      shape=box, style="filled",
      fillcolor="{COLS['amber_warn_fill']}", color="{COLS['amber_warn']}", penwidth=1.2,
      label=<<B>Static MPHF Dictionary</B><BR/><FONT POINT-SIZE="7.2">Frozen k-mer index &#8226; O(1) lookup</FONT>>
    ];
    gl_out [
      shape=box, style="rounded,filled",
      fillcolor="{COLS['white']}", color="{COLS['ink']}",
      label=<<B>Damage-Aware GL</B><BR/><FONT POINT-SIZE="7.2">E<SUB>l</SUB> modeled, never corrected</FONT>>
    ];
    mphf -> gl_out [label="stream match", color="{COLS['dirty_damage']}"];
  }}

  arrgls_fb [
    shape=box, style="rounded,filled,dashed",
    fillcolor="{COLS['accent_purple_fill']}", color="{COLS['accent_purple']}",
    label=<<B>arrg-ls phasing</B><BR/><FONT POINT-SIZE="7.2">Splits T2* &#8594; H1/H2</FONT>>
  ];

  // Vertical stack for Tier 1 (top), Tier 2 (mid), Tier 3 (bottom)
  {{ rank=same; tier1; tier2; tier3; }}
  tier1 -> tier2 -> tier3 [style=invis];

  // Cross-cluster routing
  tier1:e -> u1:w [label="H1, H2", color="{COLS['standard']}", penwidth=1.2];
  tier2:e -> u2b:w [label="collapsed T2*", color="{COLS['accent_purple']}", penwidth=1.1];
  tier3:e -> mphf:w [label="bypass cDBG (stream)", color="{COLS['dirty_damage']}", style=dashed, penwidth=1.2];

  u3:sw -> mphf:ne [label="freeze sigs", color="{COLS['amber_warn']}", style=dotted, constraint=false];
  u2b:e -> arrgls_fb:w [color="{COLS['accent_purple']}", style=dotted];
  arrgls_fb:nw -> u2a:se [label="phase-split feedback", color="{COLS['accent_purple']}", style=dashed, penwidth=1.15, constraint=false];
}}
"""
    gv_path.parent.mkdir(parents=True, exist_ok=True)
    gv_path.write_text(gv, encoding="utf-8")


def build_panel_b_kesc_gv(gv_path: Path) -> None:
    gv = f"""digraph Fig2B_KEsc {{
  graph [
    rankdir=TB,
    fontname="Helvetica",
    fontsize=9.5,
    splines=true,
    nodesep=0.18,
    ranksep=0.28,
    bgcolor="white",
    pad="0.05",
    margin="0.02"
  ];
  node [fontname="Helvetica", fontsize=8.0, shape=box, style="rounded,filled", penwidth=1.0, margin="0.12,0.06"];
  edge [fontname="Helvetica", fontsize=7.0, color="{COLS['ink_muted']}", penwidth=0.95, arrowsize=0.55];

  subgraph cluster_k31 {{
    label=<<B>k<SUB>1</SUB> = 31: Tangled Repeat Bubble</B>>;
    labelloc=t;
    fontsize=8.5;
    fontcolor="{COLS['dirty_damage']}";
    style="rounded,filled";
    fillcolor="#FDF6F6";
    color="#E6B0AA";
    margin=8;

    k31_in [label="In", fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}", width=0.45, height=0.28];
    k31_rep [
      label=<<B>Repeat R</B><BR/><FONT POINT-SIZE="6.8">38 bp &gt; k1</FONT>>,
      fillcolor="{COLS['dirty_damage_fill']}", color="{COLS['dirty_damage']}", width=0.95
    ];
    k31_out1 [label="Out A", fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}", width=0.55, height=0.28];
    k31_out2 [label="Out B", fillcolor="{COLS['inverted_fill']}", color="{COLS['inverted']}", width=0.55, height=0.28];

    k31_in -> k31_rep [color="{COLS['standard']}"];
    k31_in -> k31_rep [color="{COLS['inverted']}", style=dashed];
    k31_rep -> k31_out1 [color="{COLS['dirty_damage']}", style=dashed];
    k31_rep -> k31_out2 [color="{COLS['dirty_damage']}", style=dashed];
    k31_rep -> k31_rep [label="ambig.", color="{COLS['dirty_damage']}"];
  }}

  esc_gate [
    shape=ellipse,
    fillcolor="{COLS['amber_warn_fill']}",
    color="{COLS['amber_warn']}",
    fontsize=7.5,
    label=<<B>Lazy k-escalation</B><BR/>k<SUB>1</SUB>=31 &#8594; k<SUB>2</SUB>=61>
  ];

  subgraph cluster_k61 {{
    label=<<B>k<SUB>2</SUB> = 61: Resolved Anchored Paths</B>>;
    labelloc=t;
    fontsize=8.5;
    fontcolor="{COLS['insertion']}";
    style="rounded,filled";
    fillcolor="#F2FBF8";
    color="#A3E4D7";
    margin=8;

    k61_s1 [label="Flank + R + A", fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}"];
    k61_s2 [label="Flank + R + B", fillcolor="{COLS['inverted_fill']}", color="{COLS['inverted']}"];
    k61_end1 [label="Std anchor", fillcolor="{COLS['insertion_fill']}", color="{COLS['insertion']}"];
    k61_end2 [label="Inv anchor", fillcolor="{COLS['insertion_fill']}", color="{COLS['insertion']}"];

    k61_s1 -> k61_end1 [color="{COLS['standard']}", penwidth=1.2];
    k61_s2 -> k61_end2 [color="{COLS['inverted']}", penwidth=1.2];
  }}

  k31_out1 -> esc_gate [style=invis];
  k31_out2 -> esc_gate [style=invis];
  esc_gate -> k61_s1 [color="{COLS['amber_warn']}", penwidth=1.1];
  esc_gate -> k61_s2 [color="{COLS['amber_warn']}", penwidth=1.1];
}}
"""
    gv_path.parent.mkdir(parents=True, exist_ok=True)
    gv_path.write_text(gv, encoding="utf-8")


def main() -> None:
    INTERM.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    r_script = FIGURES_ROOT / "scripts" / "fig02_v1_celf.R"
    subprocess.run(["/usr/local/bin/Rscript", str(r_script)], check=True)

    gv_a = INTERM / "panel_a_cdbg.gv"
    svg_a = INTERM / "panel_a_cdbg.svg"
    build_panel_a_gv(gv_a)
    run_dot_to_svg(gv_a, svg_a)

    gv_b_left = INTERM / "panel_b_kesc.gv"
    svg_b_left = INTERM / "panel_b_kesc.svg"
    build_panel_b_kesc_gv(gv_b_left)
    run_dot_to_svg(gv_b_left, svg_b_left)

    composed_svg = OUT_DIR / "fig02_graphmark.svg"
    compose_svg_panels(
        panels=[
            {
                "svg_path": svg_a,
                "prefix": "pA_",
                "x_mm": 3.0,
                "y_mm": 12.0,
                "w_mm": 174.0,
                "h_mm": 64.0,
                "label": "A",
                "title": "Tier-Aware cDBG Color Assignment & Frozen-Dictionary Fast Path",
                "border": False,
            },
            {
                "svg_path": svg_b_left,
                "prefix": "pBL_",
                "x_mm": 3.0,
                "y_mm": 77.5,
                "w_mm": 57.0,
                "h_mm": 90.0,
                "label": "B",
                "title": "Lazy k-Escalation",
                "border": False,
            },
            {
                "svg_path": INTERM / "panel_b_celf.svg",
                "prefix": "pBR_",
                "x_mm": 62.0,
                "y_mm": 77.5,
                "w_mm": 115.0,
                "h_mm": 90.0,
                "label": "",
                "title": "Two-Stage CELF Selection & Block Spacing",
                "border": False,
            },
        ],
        out_svg_path=composed_svg,
        width_mm=180.0,
        height_mm=170.0,
        header_title="Figure 2: Multi-k cDBG Color Assignment & Two-Stage Signature Selection (v1 Hybrid)",
        header_subtitle="Methodological Schematic & Algorithmic Trace — graphmark tier routing, damage handling, and CELF selection",
    )

    caption = (
        "Figure 2 (v1 Graphviz and R hybrid rendering). Methodological schematic and algorithmic trace for the "
        "graphmark k-mer signature selection pipeline. (A) Tier-aware color assignment on a compacted colored de Bruijn "
        "graph (cDBG) of oriented unitigs (u1, u2a, u2b, and u3). Tier 1 phased assemblies emit haplotype-specific "
        "colors—haplotype 1 (H1) and haplotype 2 (H2)—directly, whereas Tier 2 modern whole-genome sequencing (WGS) "
        "enters as a collapsed diploid color (T2*) to avoid premature phasing errors and is subsequently split into "
        "H1/H2 via phase-split feedback from the Ancestral Recombination and Rearrangement Graph (ARRG) Li-Stephens "
        "phasing module (arrg-ls). To prevent ancient or historic deoxyribonucleic acid (DNA) cytosine-to-thymine "
        "(C<->T) post-mortem deamination from corrupting reference graph topology or erasing true variation, Tier 3 "
        "historic/herbarium reads bypass cDBG construction entirely and stream against a frozen static minimal perfect "
        "hash function (MPHF) dictionary with O(1) lookup into immutable damage-aware genotype likelihoods (GLs), while "
        "C<->T bubbles are explicitly flagged as damage-confounded with per-read damage parameter E_l modeled rather "
        "than spectrum-corrected. (B) Left: local lazy k-escalation resolves a tangled repeat R (38 base pairs [bp] > "
        "k_1 = 31) by selectively expanding flanking context to k_2 = 61, recovering unambiguous standard (Std) and "
        "inverted (Inv) anchored paths. Right: synthetic algorithmic trace over N = 120 candidates across a 1.2 "
        "kilobase (kb) locus (1,200 bp). Stage 1 linear threshold pruning (uniqueness threshold tau_uniq = 0.55, "
        "detectability threshold tau_det = 0.52, and discrimination threshold tau_disc >= 0.48) reduces the candidate "
        "pool to N = 55 markers. Stage 2 Cost-Effective Lazy Forward (CELF) lazy-greedy submodular optimization "
        "(redundancy penalty gamma_red = 0.55) exploits diminishing marginal gains Delta F(k|S) to achieve cumulative "
        "objective F(S) = 5.9711—within 1.2% of the exact quadratic integer programming (QIP) upper bound of 6.0428—"
        "using 133 CELF evaluations versus 412 naive greedy evaluations (3.1x speedup). The M = 8 selected markers "
        "distribute evenly across U = 4 decorrelated 300 bp genomic blocks wider than typical Tier 3 fragment lengths "
        "(~220 bp), ensuring statistically independent fragment-level genotyping evidence."
    )
    export_suite_from_svg(composed_svg, caption_text=caption, dpi=300)
    print(f"Exported Figure 2 v1 to {OUT_DIR}")


if __name__ == "__main__":
    main()
