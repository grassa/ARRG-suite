#!/Users/cg/miniconda3/bin/python3
"""Figure 1 v2: Standalone TikZ schematic compiled via pdflatex + latex/dvisvgm + rsvg-convert."""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, "/Users/cg/cannabaceae/ARRG/manuscript/figures_project/config")
from style_arrg import DVISVGM_BIN, FIGURES_ROOT, PDFLATEX_BIN, RSVG_BIN

LATEX_BIN = "/Library/TeX/texbin/latex"
INTERM = FIGURES_ROOT / "intermediate" / "fig01"
OUT_DIR = FIGURES_ROOT / "iterations" / "fig01_concept_architecture" / "v2_tikz_schematic"


TEX_SOURCE = r"""\documentclass[tikz,border=2mm]{standalone}
\usepackage[T1]{fontenc}
\usepackage{helvet}
\renewcommand{\familydefault}{\sfdefault}
\usepackage{amsmath,amssymb}
\usepackage{tikz}
\usetikzlibrary{arrows.meta,positioning,shapes.geometric,fit,backgrounds,calc}

% Palette from config/palette.json
\definecolor{stdcol}{HTML}{1B4F72}
\definecolor{stdmid}{HTML}{2E86C1}
\definecolor{stdfill}{HTML}{D6EAF8}
\definecolor{invcol}{HTML}{D95F02}
\definecolor{invfill}{HTML}{FDEBD0}
\definecolor{inscol}{HTML}{1B9E77}
\definecolor{insfill}{HTML}{D1F2EB}
\definecolor{dirtycol}{HTML}{C0392B}
\definecolor{dirtyfill}{HTML}{FADBD8}
\definecolor{neutralcol}{HTML}{7F8C8D}
\definecolor{neutrallight}{HTML}{95A5A6}
\definecolor{neutralfill}{HTML}{EAECEE}
\definecolor{purplecol}{HTML}{6C3483}
\definecolor{purplefill}{HTML}{EBDEF0}
\definecolor{ambercol}{HTML}{B7791F}
\definecolor{amberfill}{HTML}{FEF3C7}
\definecolor{ink}{HTML}{1C2833}
\definecolor{inkmuted}{HTML}{566573}
\definecolor{panelbg}{HTML}{FAFBFC}

\begin{document}
\begin{tikzpicture}[
    x=1mm, y=1mm,
    font=\sffamily\fontsize{7.5}{9}\selectfont,
    >=Stealth,
    modbox/.style={
        draw=#1, fill=#1!14, rounded corners=1.4mm, line width=0.8pt,
        align=center, inner sep=1.6mm, minimum height=9.0mm
    },
    arr/.style={->, line width=0.75pt, color=inkmuted},
    chev/.style={line width=0.75pt}
]

% ============================================================================
% Header Title (canvas width = 176 mm -> + 4 mm border = 180 mm)
% ============================================================================
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{10.5}{12}\selectfont]
    at (0, 162.5) {Figure 1: Separating Sequence Ancestry from Genome Architecture (v2 TikZ)};
\node[anchor=west, text=inkmuted, font=\sffamily\fontsize{7.8}{9.5}\selectfont]
    at (0, 157.8) {Architectural / Conceptual Schematic --- Four-segment slice (SEG\_1..SEG\_3, SEG\_ins) and arrg-suite dataflow};

% ============================================================================
% PANEL A: Conceptual Contrast (y in [77, 152])
% ============================================================================
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{10.5}{12}\selectfont] at (0, 151.2) {A};
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{9}{11}\selectfont] at (5.5, 151.2)
    {Conceptual Contrast: Conventional Linear-Reference ARG vs.\ Two-Layer ARRG};

% Left Box: Conventional Linear-Reference ARG (x in [0, 82], y in [77, 147])
\draw[draw=neutrallight, fill=panelbg, rounded corners=1.5mm, line width=0.6pt] (0, 77) rectangle (82, 147.2);
\node[text=ink, font=\sffamily\bfseries\fontsize{8.5}{10}\selectfont] at (41, 143.5) {Conventional Linear-Reference ARG};
\node[text=inkmuted, font=\sffamily\fontsize{6.8}{8}\selectfont] at (41, 139.5)
    {Single collinear axis forces missing data \& broken trees};

% Linear Reference Axis
\draw[line width=0.9pt, color=ink] (4, 97.5) -- (67, 97.5);
\node[text=ink, font=\sffamily\bfseries\fontsize{6.8}{8}\selectfont] at (35.5, 105.0)
    {Linear Reference Coordinate Axis};

% Reference Blocks
\draw[draw=stdcol, fill=stdfill, line width=0.7pt] (4, 98.5) rectangle (24, 102.8);
\node[text=stdcol, font=\sffamily\bfseries\fontsize{6.8}{8}\selectfont] at (14, 100.65) {SEG\_1};
\draw[draw=invcol, fill=invfill, line width=0.7pt] (25.5, 98.5) rectangle (45.5, 102.8);
\node[text=invcol, font=\sffamily\bfseries\fontsize{6.8}{8}\selectfont] at (35.5, 100.65) {SEG\_2};
\draw[draw=invcol, fill=invfill, line width=0.7pt] (47, 98.5) rectangle (67, 102.8);
\node[text=invcol, font=\sffamily\bfseries\fontsize{6.8}{8}\selectfont] at (57, 100.65) {SEG\_3};

% Unplaced SEG_ins
\draw[draw=dirtycol, fill=dirtyfill, dashed, line width=0.7pt] (69, 97.5) rectangle (80, 103.3);
\node[text=dirtycol, font=\sffamily\bfseries\fontsize{6.2}{7.2}\selectfont, align=center] at (74.5, 100.4)
    {SEG\_ins\\[-1pt](unplaced)};

% Inverted karyotype breakdown below axis (wider box so text never overflows)
\draw[draw=dirtycol, fill=dirtyfill!45, dotted, line width=0.75pt, rounded corners=1mm]
    (17.5, 79.2) rectangle (74.5, 89.2);
\node[text=dirtycol, font=\sffamily\bfseries\fontsize{6.5}{8}\selectfont] at (46.0, 86.2)
    {Inverted karyotype (SEG\_3$-$ $\leftrightarrow$ SEG\_2$-$)};
\node[text=inkmuted, font=\sffamily\fontsize{6.1}{7.5}\selectfont] at (46.0, 82.0)
    {Collinearity broken $\to$ clipped / discordant split};
\draw[dirtycol, dashed, line width=0.8pt] (35.5, 97.2) -- (57, 89.6);
\draw[dirtycol, dashed, line width=0.8pt] (57, 97.2) -- (35.5, 89.6);

% Left local tree (colinear SEG_1)
\draw[stdcol, line width=0.8pt] (7.5, 111) -- (10.5, 118.5) -- (13.5, 111);
\draw[stdcol, line width=0.8pt] (16.5, 111) -- (19.5, 118.5) -- (22.5, 111);
\draw[stdcol, line width=0.8pt] (10.5, 118.5) -- (15, 126.5) -- (19.5, 118.5);
\draw[stdcol, line width=0.8pt] (15, 126.5) -- (15, 129.8);
\foreach \x in {7.5, 13.5, 16.5, 22.5} {\fill[stdcol] (\x, 111) circle (0.9mm);}
\node[text=stdcol, font=\sffamily\fontsize{6.4}{7.5}\selectfont, align=center] at (15, 133.2)
    {Local tree\\[-1pt](colinear)};

% Broken / tangled tree over SEG_2 + SEG_3
\draw[dirtycol, dashed, line width=0.8pt] (28.5, 111) -- (32, 118.5) -- (35.5, 111);
\draw[dirtycol, dashed, line width=0.8pt] (52, 111) -- (56.5, 119.5) -- (61, 111);
\draw[dirtycol, dashed, line width=0.8pt] (32, 118.5) -- (45.5, 128.0) -- (56.5, 119.5);
\draw[dirtycol, dashed, line width=0.8pt] (44, 111) -- (45.5, 129.8);
\foreach \x in {28.5, 35.5, 44, 52, 61} {
    \draw[dirtycol, line width=0.85pt] (\x-0.9, 110.1) -- (\x+0.9, 111.9);
    \draw[dirtycol, line width=0.85pt] (\x-0.9, 111.9) -- (\x+0.9, 110.1);
}
\node[text=dirtycol, font=\sffamily\bfseries\fontsize{6.4}{7.5}\selectfont, align=center] at (46.5, 133.4)
    {Artifactual breakpoints \&\\[-1pt]coordinate collision};

% Missing data branch over SEG_ins
\draw[neutralcol, dotted, line width=0.85pt] (71.5, 111) -- (74.5, 120.5) -- (77.5, 111);
\draw[neutralcol, dotted, line width=0.85pt] (74.5, 120.5) -- (74.5, 129.0);
\node[text=dirtycol, font=\sffamily\bfseries\fontsize{8.5}{9}\selectfont] at (74.5, 111) {?};
\node[text=inkmuted, font=\sffamily\fontsize{6.2}{7.2}\selectfont, align=center] at (74.5, 133.0) {Missing\\[-1pt]data};

% Dotted connectors
\foreach \x in {14, 35.5, 57, 74.5} {
    \draw[neutrallight, dotted, line width=0.55pt] (\x, 106.5) -- (\x, 109.5);
}

% Center transition arrow
\draw[->, stdcol, line width=1.2pt] (83.2, 112.0) -- (87.8, 112.0);

% Right Box: Two-Layer ARRG (x in [89, 176], y in [77, 147.2])
\draw[draw=stdmid!70, fill=stdfill!18, rounded corners=1.5mm, line width=0.7pt] (89, 77) rectangle (176, 147.2);
\node[text=stdcol, font=\sffamily\bfseries\fontsize{8.5}{10}\selectfont] at (132.5, 143.5)
    {Two-Layer ARRG (Sequence Ancestry + Architecture)};
\node[text=inkmuted, font=\sffamily\fontsize{6.8}{8}\selectfont] at (132.5, 139.5)
    {Coupled layers joined by stable homologous segment UIDs};

% Layer 1 box (y in [116.5, 136.8]) -> plenty of headroom for header above trees
\draw[draw=stdmid!50, fill=white, rounded corners=1mm, line width=0.55pt] (91, 116.5) rectangle (174, 136.8);
\node[anchor=west, text=stdcol, font=\sffamily\bfseries\fontsize{6.8}{8}\selectfont] at (92.2, 134.5)
    {Layer 1: Sequence Ancestry (\texttt{tskit} local trees)};

% Layer 2 box (y in [78.4, 102.5])
\draw[draw=neutrallight!70, fill=white, rounded corners=1mm, line width=0.55pt] (91, 78.4) rectangle (174, 102.5);
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{6.8}{8}\selectfont] at (92.2, 100.3)
    {Layer 2: Genome Architecture (oriented segments \& adjacencies)};

% Homology Axis at y = 109.5
\draw[ink, line width=0.8pt] (92.5, 109.5) -- (172.5, 109.5);

% Segment bars & vertical stable_uid anchors
\foreach \xzero/\xone/\lbl/\uid/\col/\fcol in {
    93.5/111.5/SEG\_1/uid\_01/stdcol/stdfill,
    113.0/132.0/SEG\_2/uid\_02/invcol/invfill,
    133.5/152.5/SEG\_3/uid\_03/invcol/invfill,
    154.0/171.5/SEG\_ins/uid\_08/inscol/insfill} {
    \pgfmathsetmacro{\xm}{0.5*(\xzero+\xone)}
    \draw[\col, dashed, line width=0.6pt] (\xm, 111.6) -- (\xm, 116.5);
    \draw[\col, dashed, line width=0.6pt] (\xm, 107.4) -- (\xm, 102.5);
    \draw[draw=\col, fill=\fcol, line width=0.7pt] (\xzero, 107.5) rectangle (\xone, 111.5);
    \node[text=\col, font=\sffamily\bfseries\fontsize{6.4}{7.5}\selectfont] at (\xm, 109.5) {\lbl};
    \node[fill=stdfill!18, inner sep=0.35mm, text=\col, font=\sffamily\itshape\fontsize{5.6}{6.5}\selectfont]
        at (\xm, 114.0) {\uid};
}
\node[fill=stdfill!18, inner sep=0.45mm, text=inkmuted, font=\sffamily\bfseries\fontsize{6.0}{7}\selectfont]
    at (132.5, 104.8) {Split-Only Homology Axis (\texttt{stable\_uid} anchors)};

% Layer 1 Local Trees (y in [118.0, 128.0], labels at 130.3, well below 134.5!)
% T1 (SEG_1)
\draw[stdcol, line width=0.75pt] (95, 118.2) -- (98, 122.8) -- (101, 118.2);
\draw[stdcol, line width=0.75pt] (104.5, 118.2) -- (107.5, 122.8) -- (110.5, 118.2);
\draw[stdcol, line width=0.75pt] (98, 122.8) -- (102.75, 126.8) -- (107.5, 122.8);
\draw[stdcol, line width=0.75pt] (102.75, 126.8) -- (102.75, 128.5);
\foreach \x in {95, 104.5} {\fill[stdcol] (\x, 118.2) circle (0.8mm);}
\foreach \x in {101, 110.5} {\fill[invcol] (\x, 118.2) circle (0.8mm);}
\node[text=stdcol, font=\sffamily\fontsize{5.9}{7}\selectfont] at (102.75, 130.5) {T1 (colinear)};

% T2 (SEG_2 + SEG_3) with branch-placed inversion star
\draw[stdcol, line width=0.8pt] (117, 118.2) -- (121, 123.0) -- (125, 118.2);
\draw[stdcol, line width=0.8pt] (121, 123.0) -- (132.5, 128.0);
\draw[invcol, line width=0.85pt] (139, 118.2) -- (143, 123.0) -- (147, 118.2);
\draw[invcol, line width=0.85pt] (143, 123.0) -- (132.5, 128.0);
\draw[ink, line width=0.75pt] (132.5, 128.0) -- (132.5, 129.3);
\foreach \x in {117, 125} {\fill[stdcol] (\x, 118.2) circle (0.8mm);}
\foreach \x in {139, 147} {\fill[invcol] (\x, 118.2) circle (0.8mm);}
\node[star, star points=6, star point ratio=2.2, fill=dirtycol, draw=dirtycol, inner sep=0.6mm]
    at (137.7, 125.5) {};
\node[text=dirtycol, font=\sffamily\bfseries\fontsize{5.9}{7}\selectfont] at (137.5, 130.7)
    {Inv.\ event on branch};

% T_ins (SEG_ins)
\draw[inscol, line width=0.8pt] (158.5, 118.2) -- (162.8, 124.2) -- (167.1, 118.2);
\draw[inscol, line width=0.8pt] (162.8, 124.2) -- (162.8, 128.2);
\foreach \x in {158.5, 167.1} {\fill[inscol] (\x, 118.2) circle (0.8mm);}
\foreach \x in {155.2, 170.4} {\draw[neutrallight, line width=0.6pt] (\x, 118.2) circle (0.7mm);}
\node[text=inscol, font=\sffamily\bfseries\fontsize{5.9}{7}\selectfont] at (162.8, 130.5) {T\_ins (\textsf{Z=1})};

% Layer 2: Chevrons
% Track 1: Std (y = 94.8, height 3.8mm -> [92.9, 96.7])
\node[anchor=west, text=stdcol, font=\sffamily\bfseries\fontsize{6.5}{7.5}\selectfont] at (92.2, 94.8) {Std:};
\foreach \xzero/\xone/\lbl in {103/121/SEG\_1+, 123/141/SEG\_2+, 143/161/SEG\_3+} {
    \draw[draw=stdcol, fill=stdfill, chev]
        (\xzero, 92.9) -- (\xone-2, 92.9) -- (\xone, 94.8) -- (\xone-2, 96.7) -- (\xzero, 96.7) -- cycle;
    \node[text=stdcol, font=\sffamily\bfseries\fontsize{6.0}{7}\selectfont] at ({0.5*(\xzero+\xone)-0.4}, 94.8) {\lbl};
}
\draw[ink, line width=0.7pt] (121, 94.8) -- (123, 94.8);
\draw[ink, line width=0.7pt] (141, 94.8) -- (143, 94.8);

% Track 2: Inv + Ins (y = 83.2, height 3.8mm -> [81.3, 85.1])
\node[anchor=west, text=invcol, font=\sffamily\bfseries\fontsize{6.5}{7.5}\selectfont] at (92.2, 83.2) {Inv+Ins:};
\draw[draw=stdcol, fill=stdfill, chev]
    (103, 81.3) -- (117, 81.3) -- (119, 83.2) -- (117, 85.1) -- (103, 85.1) -- cycle;
\node[text=stdcol, font=\sffamily\bfseries\fontsize{5.9}{7}\selectfont] at (110.6, 83.2) {SEG\_1+};
\draw[draw=invcol, fill=invfill, chev]
    (123, 81.3) -- (137, 81.3) -- (137, 85.1) -- (123, 85.1) -- (121, 83.2) -- cycle;
\node[text=invcol, font=\sffamily\bfseries\fontsize{5.9}{7}\selectfont] at (129.4, 83.2) {SEG\_3$-$};
\draw[draw=invcol, fill=invfill, chev]
    (141, 81.3) -- (155, 81.3) -- (155, 85.1) -- (141, 85.1) -- (139, 83.2) -- cycle;
\node[text=invcol, font=\sffamily\bfseries\fontsize{5.9}{7}\selectfont] at (147.4, 83.2) {SEG\_2$-$};
\draw[draw=inscol, fill=insfill, chev]
    (157, 81.3) -- (170.5, 81.3) -- (172.5, 83.2) -- (170.5, 85.1) -- (157, 85.1) -- cycle;
\node[text=inscol, font=\sffamily\bfseries\fontsize{5.8}{7}\selectfont] at (164.3, 83.2) {SEG\_ins+};

% Adjacency arc cleanly in gap [85.1, 92.9]
\draw[invcol, line width=0.8pt] (119, 85.1) to[out=35, in=145]
    node[above, yshift=-0.2mm, font=\sffamily\itshape\fontsize{5.7}{6.5}\selectfont] {tail--tail adj.} (137, 85.1);
\draw[ink, line width=0.7pt] (137, 83.2) -- (139, 83.2);
\draw[inscol, line width=0.8pt] (155, 83.2) -- (157, 83.2);
\node[text=inkmuted, font=\sffamily\fontsize{5.7}{6.8}\selectfont] at (146, 79.6)
    {Breakpoint-resolved \texttt{head}/\texttt{tail} adjacencies};


% ============================================================================
% PANEL B: Suite Architecture & Entity Funnel (y in [1, 72])
% ============================================================================
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{10.5}{12}\selectfont] at (0, 72.0) {B};
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{9}{11}\selectfont] at (5.5, 72.0)
    {Suite Architecture, SQLite Entity Funnel \& Immutable GL / Swappable GP Boundary};

% Cluster 1: SQLite Provenance & Tier Routing (x in [0, 42.5], y in [2, 65])
\draw[draw=neutrallight, fill=panelbg, rounded corners=1.5mm, line width=0.6pt] (0, 2) rectangle (42.5, 65);
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{7.3}{8.5}\selectfont] at (1.5, 62.3)
    {SQLite Provenance \& Tiers};

\node[draw=ink, fill=white, rounded corners=1mm, line width=0.7pt, align=center, minimum width=22mm, inner sep=1.2mm]
    (ind) at (12.0, 54.5) {\textbf{individuals}\\ \fontsize{6}{7}\selectfont taxon, date $a_u$};
\node[draw=ink, fill=white, rounded corners=1mm, line width=0.7pt, align=center, minimum width=22mm, inner sep=1.2mm]
    (samp) at (12.0, 41.8) {\textbf{samples}\\ \fontsize{6}{7}\selectfont tissue, karyotype};
\draw[arr] (ind) -- (samp);

% Libraries Tier Funnel Table (x in [2.5, 40.2], y in [4.5, 32.0])
\draw[draw=ink, fill=white, rounded corners=1mm, line width=0.75pt] (2.5, 4.5) rectangle (40.2, 32.0);
\fill[neutralfill] (2.5, 27.0) rectangle (40.2, 32.0);
\draw[ink, line width=0.5pt] (2.5, 27.0) -- (40.2, 27.0);
\node[text=ink, font=\sffamily\bfseries\fontsize{6.6}{8}\selectfont] at (21.35, 29.5) {libraries (Assay Tiers 1--4)};

\fill[stdfill] (2.8, 21.5) rectangle (39.9, 26.7);
\node[anchor=west, text=ink, font=\sffamily\fontsize{6.2}{7.3}\selectfont] (t1) at (3.4, 24.1)
    {\textcolor{stdcol}{\textbf{T1:}} Phased Assembly};
\fill[stdfill!45] (2.8, 16.0) rectangle (39.9, 21.2);
\node[anchor=west, text=ink, font=\sffamily\fontsize{6.2}{7.3}\selectfont] (t2) at (3.4, 18.6)
    {\textcolor{stdmid}{\textbf{T2:}} Modern WGS};
\fill[dirtyfill] (2.8, 10.5) rectangle (39.9, 15.7);
\node[anchor=west, text=ink, font=\sffamily\fontsize{6.2}{7.3}\selectfont] (t3) at (3.4, 13.1)
    {\textcolor{dirtycol}{\textbf{T3:}} Historic / Herbarium};
\fill[neutralfill] (2.8, 4.8) rectangle (39.9, 10.2);
\node[anchor=west, text=inkmuted, font=\sffamily\fontsize{6.2}{7.3}\selectfont] (t4) at (3.4, 7.5)
    {\textbf{T4:} Targeted / RADseq};

\draw[arr] (samp.south) -- (21.35, 32.2);

% Cluster 2: Core Suite Modules (x in [50, 131], y in [33.5, 65])
\draw[draw=stdmid!75, fill=stdfill!22, rounded corners=1.5mm, line width=0.65pt] (50, 33.5) rectangle (131, 65);
\node[anchor=west, text=stdcol, font=\sffamily\bfseries\fontsize{7.3}{8.5}\selectfont] at (51.5, 62.3)
    {Core Suite Modules};

\node[modbox=stdcol, fill=stdfill, minimum width=21mm] (gm) at (62.5, 53.0)
    {\textbf{graphmark}\\ \fontsize{5.9}{6.8}\selectfont Multi-$k$ cDBG \&\\[-1pt]CELF sigs};
\node[modbox=stdcol, fill=stdfill, minimum width=21mm] (cbc) at (90.5, 53.0)
    {\textbf{cbc}\\ \fontsize{5.9}{6.8}\selectfont Colinear blocks\\[-1pt]\& split UIDs};
\node[modbox=stdcol, fill=stdfill, minimum width=21mm] (arrg) at (118.5, 53.0)
    {\textbf{arrg}\\ \fontsize{5.9}{6.8}\selectfont Coupled \texttt{tskit}\\[-1pt]ARG + adj.};
\node[modbox=inscol, fill=insfill, minimum width=21mm, minimum height=7.5mm] (sim) at (118.5, 38.2)
    {\textbf{sim-bench}\\ \fontsize{5.9}{6.8}\selectfont 7-seg truth};

\draw[arr, color=stdcol, line width=0.8pt] (gm) -- node[above, font=\sffamily\fontsize{5.7}{6.8}\selectfont] {cDBG} (cbc);
\draw[arr, color=stdcol, line width=0.8pt] (cbc) -- node[above, font=\sffamily\fontsize{5.7}{6.8}\selectfont] {blocks} (arrg);
\draw[arr, color=inscol, dotted, line width=0.8pt] (sim) -- node[right, font=\sffamily\fontsize{5.7}{6.8}\selectfont] {truth} (arrg);

% Cluster 3: Evidence vs Prior Separation (x in [50, 131], y in [2, 31.2])
\draw[draw=neutrallight, fill=panelbg, rounded corners=1.5mm, line width=0.6pt] (50, 2) rectangle (131, 31.2);
\node[anchor=west, text=ink, font=\sffamily\bfseries\fontsize{7.3}{8.5}\selectfont] at (51.5, 28.6)
    {Evidence vs.\ Prior Separation};

\node[draw=ambercol, fill=amberfill, line width=0.95pt, align=center, minimum width=34mm, inner sep=1.5mm]
    (gl) at (70.5, 16.5) {\textbf{Immutable Data-Only GL}\\ \fontsize{5.9}{7.0}\selectfont Damage-aware $E_l$ store (read-only)};

% Swappable GP Layer box (x in [94.5, 128.8], y in [6.5, 26.2]) -> clean bottom gap [2, 6.5] for GL edge
\draw[draw=purplecol, fill=white, rounded corners=1mm, line width=0.85pt] (94.5, 6.5) rectangle (128.8, 26.2);
\fill[purplefill] (94.5, 21.6) rectangle (128.8, 26.2);
\draw[purplecol, line width=0.5pt] (94.5, 21.6) -- (128.8, 21.6);
\node[text=purplecol, font=\sffamily\bfseries\fontsize{6.6}{8}\selectfont] at (111.65, 23.9) {Swappable GP Layer};
\node[anchor=west, text=ink, font=\sffamily\fontsize{6.1}{7.0}\selectfont] at (95.7, 19.0) {$\bullet$ Flat uniform prior};
\node[anchor=west, text=ink, font=\sffamily\fontsize{6.1}{7.0}\selectfont] at (95.7, 14.0) {$\bullet$ Population panel prior};
\node[anchor=west, text=ink, font=\sffamily\fontsize{6.1}{7.0}\selectfont] at (95.7, 9.0)  {$\bullet$ ARRG-derived prior};

% Cluster 4: Coupling & Inference Modules (x in [138, 176], y in [2, 65])
\draw[draw=invcol!70, fill=invfill!24, rounded corners=1.5mm, line width=0.65pt] (138, 2) rectangle (176, 65);
\node[anchor=west, text=invcol, font=\sffamily\bfseries\fontsize{7.3}{8.5}\selectfont] at (139.5, 62.3)
    {Coupling Modules};

\node[modbox=invcol, fill=invfill, minimum width=30mm] (epoch) at (157.5, 52.5)
    {\textbf{epoch}\\ \fontsize{5.9}{6.8}\selectfont Content-hash DAG\\[-1pt]fast / slow lane};
\node[modbox=invcol, fill=invfill, minimum width=30mm] (rmap) at (157.5, 33.8)
    {\textbf{rmap}\\ \fontsize{5.9}{6.8}\selectfont Structure-cond.\\[-1pt]$r_0(x)\kappa(x)$};
\node[modbox=invcol, fill=invfill, minimum width=30mm] (arrgls) at (157.5, 14.5)
    {\textbf{arrg-ls}\\ \fontsize{5.9}{6.8}\selectfont Lumpable CTMC \&\\[-1pt]LOO reliability gate};

% Routing arrows from Tiers to Core / GL
\draw[arr, color=stdcol, line width=0.8pt] (40.2, 24.1) -- (45.2, 24.1) |- (gm.170);
\draw[arr, color=stdmid, line width=0.8pt] (40.2, 18.6) -- (46.8, 18.6) |- (gm.190);
\draw[arr, color=dirtycol, dashed, line width=0.8pt] (40.2, 13.1) -- (53.2, 13.1);
\node[fill=white, inner sep=0.25mm, text=dirtycol, font=\sffamily\fontsize{5.4}{6.3}\selectfont] at (46.2, 14.9) {fast stream};
\draw[arr, color=neutralcol, dotted, line width=0.75pt] (40.2, 7.5) -- (53.2, 7.5);

% Cross-module connections (routed in clean corridors, zero text collisions)
\draw[arr] (cbc.south) -- node[fill=white, inner sep=0.25mm, pos=0.40, font=\sffamily\fontsize{5.5}{6.4}\selectfont] {blocks} (70.5, 21.4);
% split-only axis neatly routed above all clusters at y=67.2
\draw[arr] (cbc.north) -- (90.5, 67.2) -| node[above, pos=0.28, font=\sffamily\fontsize{5.6}{6.5}\selectfont]
    {split-only axis} (epoch.north);

% arrg <-> epoch
\draw[arr] (arrg.15) -- node[above, font=\sffamily\fontsize{5.6}{6.5}\selectfont] {epoch} (epoch.165);
\draw[arr, color=invcol, dashed] (epoch.195) -- node[below, font=\sffamily\fontsize{5.6}{6.5}\selectfont] {dirty} (arrg.345);

% arrg <-> rmap (routed cleanly in corridor x=133..136)
\draw[arr] (arrg.352) -- (134.2, 51.4) -- (134.2, 36.2) -- (rmap.168);
\node[fill=white, inner sep=0.2mm, text=inkmuted, font=\sffamily\fontsize{5.4}{6.2}\selectfont] at (137.8, 37.8) {exposure};
\draw[arr, color=invcol, dashed] (rmap.192) -- (132.4, 31.8) -- (132.4, 48.2) -- (arrg.332);
\node[fill=white, inner sep=0.2mm, text=invcol, font=\sffamily\fontsize{5.4}{6.2}\selectfont] at (139.8, 29.8) {$r(x)$};

% GL & GP -> arrg-ls (GL cleanly routed at y=4.0 below GP box; GP at y=11.5)
\draw[arr] (gl.south) -- (70.5, 4.0) -| node[below, pos=0.22, font=\sffamily\fontsize{5.6}{6.5}\selectfont] {GL} (arrgls.230);
\draw[arr, color=purplecol, dashed] (128.8, 11.5) -- node[below, pos=0.42, font=\sffamily\fontsize{5.6}{6.5}\selectfont] {GP} (142.5, 11.5);

% arrg-ls -> arrg cleanly from arrgls.162 up corridor x=136.2 without touching GP or rmap!
\draw[arr] (142.5, 17.5) -- (136.2, 17.5) -- (136.2, 46.8) -- (arrg.315);
\node[fill=white, inner sep=0.25mm, text=inkmuted,
      font=\sffamily\fontsize{5.4}{6.2}\selectfont, rotate=90] at (136.2, 23.5) {phase / post.};

% arrg -> GP (ARRG GP) cleanly via x=106.5
\draw[arr, color=purplecol, dashed] (108.0, 49.0) -- (106.5, 49.0) -- (106.5, 36.0) -| (111.65, 26.2);
\node[fill=white, inner sep=0.25mm, text=purplecol, font=\sffamily\fontsize{5.4}{6.3}\selectfont] at (101.2, 34.8) {ARRG GP};

\end{tikzpicture}
\end{document}
"""


def main() -> None:
    INTERM.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    tex_path = INTERM / "fig01_v2.tex"
    tex_path.write_text(TEX_SOURCE, encoding="utf-8")

    # 1. Compile pdflatex -> PDF in intermediate dir
    subprocess.run(
        [PDFLATEX_BIN, "-interaction=nonstopmode", "-halt-on-error", "-output-directory", str(INTERM), str(tex_path)],
        check=True,
    )
    interm_pdf = INTERM / "fig01_v2.pdf"
    out_pdf = OUT_DIR / "fig01_concept_architecture.pdf"
    shutil.copy2(interm_pdf, out_pdf)

    # 2. Compile dvisvgm-driver TeX -> DVI -> SVG via dvisvgm --no-fonts
    svg_tex_path = INTERM / "fig01_v2_svg.tex"
    svg_tex_path.write_text(
        TEX_SOURCE.replace("\\documentclass[tikz,border=2mm]", "\\documentclass[tikz,dvisvgm,border=2mm]"),
        encoding="utf-8",
    )
    subprocess.run(
        [LATEX_BIN, "-interaction=nonstopmode", "-halt-on-error", "-output-directory", str(INTERM), str(svg_tex_path)],
        check=True,
    )
    out_svg = OUT_DIR / "fig01_concept_architecture.svg"
    subprocess.run(
        [DVISVGM_BIN, "--no-fonts", "-n", "-o", str(out_svg), str(INTERM / "fig01_v2_svg.dvi")],
        check=True,
    )

    # 3. Render 300 DPI PNG via rsvg-convert (verified clean on dvisvgm SVG)
    out_png = OUT_DIR / "fig01_concept_architecture.png"
    subprocess.run(
        [RSVG_BIN, "-f", "png", "-d", "300", "-p", "300", "-o", str(out_png), str(out_svg)],
        check=True,
    )

    caption = (
        "Figure 1 (v2 Standalone TikZ rendering). Conceptual and architectural schematic separating sequence ancestry "
        "from genome architecture across the arrg-suite pipeline. (A) Side-by-side contrast on a four-segment genomic "
        "slice (SEG_1, SEG_2, SEG_3, and SEG_ins). A conventional linear-reference ancestral recombination graph (ARG) "
        "forces all haplotypes onto a single collinear coordinate axis; consequently, an inverted karyotype (SEG_3- "
        "followed by SEG_2-) breaks collinearity via clipped or discordant split alignments, creating artifactual "
        "breakpoints and coordinate collisions in the inferred local trees, while an unplaced insertion (SEG_ins) "
        "induces spurious missing-data branches (?). By contrast, the two-layer Ancestral Recombination and Rearrangement "
        "Graph (ARRG) decouples Layer 1 sequence ancestry—represented as tree sequence toolkit (tskit) local trees along "
        "a split-only homology axis anchored by vertical dashed stable unique identifier (UID; stable_uid) keys—from "
        "Layer 2 genome architecture, which encodes oriented segment chevrons, breakpoint-resolved head/tail adjacencies "
        "(including the tail-tail inversion junction), a branch-placed rearrangement star, and explicit presence/absence "
        "variation (PAV) indicator states (Z = 1 present versus Z = 0 absent) on T_ins. (B) Modular arrg-suite dataflow "
        "architecture. A Structured Query Language (SQLite) provenance database routes individuals (with taxon and "
        "sampling date a_u) through samples (tissue and karyotype) to libraries stratified across Assay Tiers 1-4: "
        "Tier 1 phased assemblies (T1) and Tier 2 modern whole-genome sequencing (WGS; T2) enter core modules—"
        "graphmark (multi-k compacted colored de Bruijn graph, cDBG, construction and Cost-Effective Lazy Forward, CELF, "
        "signature selection), cbc (colinear block constructor with split-only UIDs), and arrg (coupled tskit ARG and "
        "adjacency graph validated against sim-bench seven-segment ground truth)—while Tier 3 historic/herbarium reads "
        "(T3) and Tier 4 targeted or restriction-site-associated DNA sequencing (RADseq; T4) stream into an immutable, "
        "data-only genotype likelihood (GL) store parameterized by per-read damage likelihood E_l. Enforcing a strict "
        "boundary between immutable GL evidence and the swappable genotype posterior (GP) prior layer (flat uniform, "
        "population panel, or ARRG-derived prior) prevents circular prior reinforcement across coupling modules epoch "
        "(content-hash directed acyclic graph, DAG, fast/slow lane), rmap (structure-conditioned recombination map "
        "r_0(x)kappa(x)), and arrg-ls (lumpable continuous-time Markov chain, CTMC, phasing with leave-one-out, LOO, "
        "reliability gating)."
    )
    (OUT_DIR / "fig01_concept_architecture.txt").write_text(caption + "\n", encoding="utf-8")
    print(f"Exported Figure 1 v2 TikZ suite to {OUT_DIR}")


if __name__ == "__main__":
    main()
