#!/Users/cg/miniconda3/bin/python3
"""Figure 1 v1: Graphviz Panel B + SVG composition with R Panel A."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, "/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config")
from style_arrg import COLS, FIGURES_ROOT, compose_svg_panels, export_suite_from_svg, run_dot_to_svg

INTERM = FIGURES_ROOT / "intermediate" / "fig01"
OUT_DIR = FIGURES_ROOT / "iterations" / "fig01_concept_architecture" / "v1_graphviz_hybrid"


def build_panel_b_gv(gv_path: Path) -> None:
    gv = f"""digraph Fig1B {{
  graph [
    rankdir=LR,
    newrank=true,
    fontname="Helvetica",
    fontsize=9.5,
    splines=true,
    nodesep=0.32,
    ranksep=0.34,
    bgcolor="white",
    pad="0.04",
    margin="0.02"
  ];
  node [fontname="Helvetica", fontsize=8.2, shape=box, style="rounded,filled", penwidth=1.0, color="{COLS['ink']}", margin="0.09,0.05"];
  edge [fontname="Helvetica", fontsize=6.9, color="{COLS['ink_muted']}", penwidth=0.9, arrowsize=0.55];

  subgraph cluster_sqlite {{
    label=<<B>SQLite Provenance &amp; Tier Routing</B>>;
    labelloc=t;
    labeljust=l;
    fontsize=8.8;
    fontcolor="{COLS['ink']}";
    style="rounded,filled";
    fillcolor="#F8F9F9";
    color="#BDC3C7";
    penwidth=0.9;
    margin=7;

    ent_ind [
      label=<<B>individuals</B><BR/><FONT POINT-SIZE="6.9" COLOR="{COLS['ink_muted']}">taxon, date a_u</FONT>>,
      fillcolor="{COLS['white']}", color="{COLS['ink']}"
    ];
    ent_samp [
      label=<<B>samples</B><BR/><FONT POINT-SIZE="6.9" COLOR="{COLS['ink_muted']}">tissue, karyotype</FONT>>,
      fillcolor="{COLS['white']}", color="{COLS['ink']}"
    ];
    ent_lib [
      shape=none, fillcolor=none, margin=0,
      label=<
        <TABLE BORDER="1" CELLBORDER="1" CELLSPACING="0" CELLPADDING="2.0" COLOR="{COLS['ink']}" BGCOLOR="white">
          <TR><TD BGCOLOR="#EAECEE"><FONT POINT-SIZE="7.8"><B>libraries (Tiers 1&#8211;4)</B></FONT></TD></TR>
          <TR><TD PORT="t1" ALIGN="LEFT" BGCOLOR="{COLS['standard_fill']}"><FONT POINT-SIZE="7.2"><FONT COLOR="{COLS['standard']}"><B>T1:</B></FONT> Phased Assembly</FONT></TD></TR>
          <TR><TD PORT="t2" ALIGN="LEFT" BGCOLOR="#EBF5FB"><FONT POINT-SIZE="7.2"><FONT COLOR="{COLS['standard_mid']}"><B>T2:</B></FONT> Modern WGS</FONT></TD></TR>
          <TR><TD PORT="t3" ALIGN="LEFT" BGCOLOR="{COLS['dirty_damage_fill']}"><FONT POINT-SIZE="7.2"><FONT COLOR="{COLS['dirty_damage']}"><B>T3:</B></FONT> Historic / Herbarium</FONT></TD></TR>
          <TR><TD PORT="t4" ALIGN="LEFT" BGCOLOR="{COLS['cached_fill']}"><FONT POINT-SIZE="7.2"><FONT COLOR="{COLS['ink_muted']}"><B>T4:</B></FONT> Targeted / RADseq</FONT></TD></TR>
        </TABLE>
      >
    ];
    ent_ind -> ent_samp -> ent_lib;
  }}

  subgraph cluster_core {{
    label=<<B>Core Suite Modules</B>>;
    labelloc=t;
    labeljust=l;
    fontsize=8.8;
    fontcolor="{COLS['standard']}";
    style="rounded,filled";
    fillcolor="#F4F8FB";
    color="#AED6F1";
    penwidth=0.95;
    margin=7;

    mod_gm [
      label=<<B>graphmark</B><BR/><FONT POINT-SIZE="6.9">Multi-k cDBG &amp;<BR/>CELF signatures</FONT>>,
      fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}"
    ];
    mod_cbc [
      label=<<B>cbc</B><BR/><FONT POINT-SIZE="6.9">Colinear blocks &amp;<BR/>split-only UIDs</FONT>>,
      fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}"
    ];
    mod_arrg [
      label=<<B>arrg</B><BR/><FONT POINT-SIZE="6.9">Coupled tskit ARG<BR/>&amp; adjacencies</FONT>>,
      fillcolor="{COLS['standard_fill']}", color="{COLS['standard']}"
    ];
    mod_gm -> mod_cbc [label="cDBG / sigs", color="{COLS['standard']}"];
    mod_cbc -> mod_arrg [label="blocks / UIDs", color="{COLS['standard']}"];
  }}

  subgraph cluster_epoch {{
    label=<<B>Epoch Cycle</B>>;
    labelloc=t;
    labeljust=l;
    fontsize=8.8;
    fontcolor="{COLS['inverted']}";
    style="rounded,filled";
    fillcolor="#FEF9F3";
    color="#F5CBA7";
    penwidth=0.95;
    margin=7;

    mod_epoch [
      label=<<B>epoch</B><BR/><FONT POINT-SIZE="6.9">Content-hash DAG<BR/>fast / slow lane</FONT>>,
      fillcolor="{COLS['inverted_fill']}", color="{COLS['inverted']}"
    ];
  }}

  subgraph cluster_gl_gp {{
    label=<<B>Evidence vs. Prior Separation</B>>;
    labelloc=b;
    labeljust=r;
    fontsize=8.8;
    fontcolor="{COLS['ink']}";
    style="rounded,filled";
    fillcolor="#FAFBFC";
    color="#D5DBDB";
    penwidth=0.9;
    margin=7;

    gl_store [
      shape=box,
      style="filled",
      fillcolor="{COLS['amber_warn_fill']}",
      color="{COLS['amber_warn']}",
      penwidth=1.15,
      label=<<B>Immutable Data-Only GL</B><BR/><FONT POINT-SIZE="6.9" COLOR="{COLS['ink']}">Damage-aware E_l<BR/>store (read-only)</FONT>>
    ];

    gp_layer [
      shape=none, fillcolor=none, margin=0,
      label=<
        <TABLE BORDER="1" CELLBORDER="1" CELLSPACING="0" CELLPADDING="2.2" COLOR="{COLS['accent_purple']}" BGCOLOR="white">
          <TR><TD COLSPAN="3" BGCOLOR="{COLS['accent_purple_fill']}"><FONT POINT-SIZE="7.8"><B>Swappable GP Layer</B></FONT></TD></TR>
          <TR>
            <TD PORT="flat"><FONT POINT-SIZE="7.0">Flat</FONT></TD>
            <TD PORT="pop"><FONT POINT-SIZE="7.0">Pop</FONT></TD>
            <TD PORT="arrg"><FONT POINT-SIZE="7.0">ARRG</FONT></TD>
          </TR>
        </TABLE>
      >
    ];
    gl_store -> gp_layer [style=invis, weight=10];
  }}

  subgraph cluster_inf {{
    label=<<B>Coupled Inference &amp; Benchmark</B>>;
    labelloc=t;
    labeljust=r;
    fontsize=8.8;
    fontcolor="{COLS['inverted']}";
    style="rounded,filled";
    fillcolor="#FEF9F3";
    color="#F5CBA7";
    penwidth=0.95;
    margin=7;

    mod_arrgls [
      label=<<B>arrg-ls</B><BR/><FONT POINT-SIZE="6.9">Lumpable CTMC &amp;<BR/>LOO gate</FONT>>,
      fillcolor="{COLS['inverted_fill']}", color="{COLS['inverted']}"
    ];
    mod_rmap [
      label=<<B>rmap</B><BR/><FONT POINT-SIZE="6.9">Structure-cond.<BR/>r_0(x)&#954;(x)</FONT>>,
      fillcolor="{COLS['inverted_fill']}", color="{COLS['inverted']}"
    ];
    mod_sim [
      label=<<B>sim-bench</B><BR/><FONT POINT-SIZE="6.9">7-seg simulation<BR/>ground truth</FONT>>,
      fillcolor="{COLS['insertion_fill']}", color="{COLS['insertion']}"
    ];
    mod_arrgls -> mod_rmap [style=invis, weight=10];
    mod_rmap -> mod_sim [style=invis, weight=10];
  }}

  // Strict two-row horizontal alignment
  {{ rank=same; mod_gm; gl_store; }}
  {{ rank=same; mod_cbc; gp_layer; }}
  {{ rank=same; mod_arrg; mod_arrgls; }}
  {{ rank=same; mod_epoch; mod_rmap; }}

  // Upper spine coupling (arrg <-> epoch)
  mod_arrg:e -> mod_epoch:w [label="epoch", color="{COLS['ink_muted']}", weight=10];
  mod_arrg:se -> mod_epoch:sw [dir=back, label="dirty window", color="{COLS['inverted']}", style=dashed, constraint=false];

  // Tier routing into upper and lower spines
  ent_lib:t1 -> mod_gm:nw [color="{COLS['standard']}", penwidth=1.1];
  ent_lib:t2 -> mod_gm:sw [color="{COLS['standard_mid']}", penwidth=1.05];
  ent_lib:t3 -> gl_store:nw [label="fast stream", color="{COLS['dirty_damage']}", style=dashed, penwidth=1.05];
  ent_lib:t4 -> gl_store:sw [color="{COLS['ink_muted']}", style=dotted];

  // Lower spine GL/GP -> arrg-ls
  gl_store:s -> mod_arrgls:sw [label="GL", constraint=false];
  gp_layer:e -> mod_arrgls:w [label="GP", color="{COLS['accent_purple']}", style=dashed, weight=10];

  // Short vertical/diagonal cross-links between upper & lower spines
  mod_cbc:sw -> gl_store:ne [label="blocks", constraint=false];
  mod_arrg:sw -> gp_layer:ne [label="ARRG GP", color="{COLS['accent_purple']}", style=dashed, constraint=false];
  mod_arrg:s -> mod_arrgls:n [dir=both, label="phase / post.", color="{COLS['inverted']}", constraint=false];
  mod_arrg:s -> mod_rmap:nw [label="exposure / r(x)", dir=both, color="{COLS['inverted']}", constraint=false];
  mod_arrg:se -> mod_sim:nw [dir=back, label="truth", style=dotted, color="{COLS['insertion']}", constraint=false];
}}
"""
    gv_path.parent.mkdir(parents=True, exist_ok=True)
    gv_path.write_text(gv, encoding="utf-8")


def main() -> None:
    INTERM.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    r_script = FIGURES_ROOT / "scripts" / "fig01_v1_graphviz_r.R"
    subprocess.run(["/usr/local/bin/Rscript", str(r_script)], check=True)

    gv_path = INTERM / "panel_b.gv"
    panel_b_svg = INTERM / "panel_b.svg"
    build_panel_b_gv(gv_path)
    run_dot_to_svg(gv_path, panel_b_svg)

    composed_svg = OUT_DIR / "fig01_concept_architecture.svg"
    compose_svg_panels(
        panels=[
            {
                "svg_path": INTERM / "panel_a.svg",
                "prefix": "pA_",
                "x_mm": 3.0,
                "y_mm": 12.0,
                "w_mm": 174.0,
                "h_mm": 88.0,
                "label": "A",
                "title": "Conceptual Contrast: Linear-Reference ARG vs. Two-Layer ARRG",
                "border": False,
            },
            {
                "svg_path": panel_b_svg,
                "prefix": "pB_",
                "x_mm": 3.0,
                "y_mm": 102.0,
                "w_mm": 174.0,
                "h_mm": 54.0,
                "label": "B",
                "title": "Suite Architecture, Assay Tier Funnel & GL/GP Separation",
                "border": False,
            },
        ],
        out_svg_path=composed_svg,
        width_mm=180.0,
        height_mm=158.0,
        header_title="Figure 1: Separating Sequence Ancestry from Genome Architecture (v1 Hybrid)",
        header_subtitle="Architectural / Conceptual Schematic — Four-segment slice (SEG_1..SEG_3, SEG_ins) and arrg-suite dataflow",
    )

    caption = (
        "Figure 1 (v1 Graphviz and R hybrid rendering). Conceptual and architectural schematic separating sequence ancestry "
        "from genome architecture across the arrg-suite pipeline. (A) Side-by-side comparison on a four-segment genomic "
        "slice (SEG_1, SEG_2, SEG_3, and SEG_ins). A conventional linear-reference ancestral recombination graph (ARG) "
        "projects all haplotypes onto a single collinear coordinate axis; consequently, an inverted karyotype (SEG_3- "
        "followed by SEG_2-) breaks collinearity via clipped or discordant split alignments, creating artifactual "
        "breakpoints and coordinate collisions in the inferred local trees, while an unplaced insertion (SEG_ins) "
        "induces spurious missing-data branches (?). By contrast, the two-layer Ancestral Recombination and Rearrangement "
        "Graph (ARRG) decouples Layer 1 sequence ancestry—represented as tree sequence toolkit (tskit) local trees along "
        "a split-only homology axis anchored by immutable stable unique identifier (UID; stable_uid) keys—from Layer 2 "
        "genome architecture, which tracks oriented segment chevrons, breakpoint-resolved head/tail adjacencies "
        "(including the tail-tail inversion junction), a branch-placed inversion event, and explicit presence/absence "
        "variation (PAV) indicator states (Z = 1 present versus Z = 0 absent) on T_ins. (B) Horizontal two-row "
        "arrg-suite dataflow architecture. A Structured Query Language (SQLite) provenance database routes individuals "
        "(annotated with taxon and sampling date a_u) through samples (tissue and karyotype) to libraries across Assay "
        "Tiers 1-4: Tier 1 phased assemblies (T1) and Tier 2 modern whole-genome sequencing (WGS; T2) feed the upper "
        "spine comprising graphmark (multi-k compacted colored de Bruijn graph, cDBG, construction and Cost-Effective "
        "Lazy Forward, CELF, signature selection), cbc (colinear block constructor with split-only UIDs), arrg "
        "(coupled tskit ARG and adjacency graph), and epoch (content-hash directed acyclic graph, DAG, fast/slow lane "
        "scheduling). Tier 3 historic/herbarium reads (T3) and Tier 4 targeted or restriction-site-associated DNA "
        "sequencing (RADseq; T4) stream into an immutable, data-only genotype likelihood (GL) store parameterized by "
        "per-read damage likelihood E_l. Separating immutable GL evidence from the swappable genotype posterior (GP) "
        "prior layer (flat uniform [Flat], population panel [Pop], or ARRG-derived) prevents circular prior reinforcement while coupling arrg with "
        "arrg-ls (lumpable continuous-time Markov chain, CTMC, phasing with leave-one-out, LOO, reliability gating), "
        "rmap (structure-conditioned recombination map r_0(x)kappa(x)), and sim-bench (seven-segment simulation ground truth)."
    )
    export_suite_from_svg(composed_svg, caption_text=caption, dpi=300)
    print(f"Exported Figure 1 v1 to {OUT_DIR}")


if __name__ == "__main__":
    main()
