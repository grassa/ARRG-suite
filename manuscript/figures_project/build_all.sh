#!/usr/bin/env bash
set -euo pipefail

export PATH="/opt/homebrew/bin:/Library/TeX/texbin:/usr/local/bin:$PATH"

PROJECT_DIR="/Users/cg/cannabaceae/ARRG/manuscript/figures_project"
export MPLCONFIGDIR="$PROJECT_DIR/intermediate/.mplconfig"
mkdir -p "$MPLCONFIGDIR"

PY_BASE="/Users/cg/miniconda3/bin/python3"
PY_TSKIT="/Users/cg/miniconda3/envs/TSKITGAIA/bin/python"
RSCRIPT="/usr/local/bin/Rscript"

echo "[1/9] Generating deterministic synthetic & tskit datasets..."
"$PY_TSKIT" "$PROJECT_DIR/scripts/00_generate_synthetic_data.py"

echo "[2/9] Rendering Figure 1 (v1 Graphviz+R, v2 TikZ)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig01_v1_graphviz_r.R"
"$PY_BASE" "$PROJECT_DIR/scripts/fig01_v1_compose.py"
"$PY_BASE" "$PROJECT_DIR/scripts/fig01_v2_tikz.py"

echo "[3/9] Rendering Figure 2 (v1 Graphviz+R, v2 Unified R)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig02_v1_celf.R"
"$PY_BASE" "$PROJECT_DIR/scripts/fig02_v1_cdbg.py"
"$RSCRIPT" "$PROJECT_DIR/scripts/fig02_v2_r_unified.R"

echo "[4/9] Rendering Figure 3 (v1 R Ribbons)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig03_v1_r_ribbons.R"

echo "[5/9] Rendering Figure 4 (v1 R Flagship, v2 Python/tskit)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig04_v1_r_flagship.R"
"$PY_TSKIT" "$PROJECT_DIR/scripts/fig04_v2_py_tskit_arg.py"

echo "[6/10] Rendering Figure 5 (v1 R Admission Gate)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig05_v1_r_gate.R"

echo "[7/10] Rendering Figure 6 (v1 R arrg-ls)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig06_v1_r_arrgls.R"

echo "[8/10] Rendering Figure 7 (v1 R rmap & EIG)..."
"$RSCRIPT" "$PROJECT_DIR/scripts/fig07_v1_r_rmap_eig.R"

echo "[9/10] Rendering Supplementary Figure S1 (v1 Graphviz DAG, v2 R Grid DAG)..."
"$PY_BASE" "$PROJECT_DIR/scripts/figS01_v1_graphviz_dag.py"
"$RSCRIPT" "$PROJECT_DIR/scripts/figS01_v2_r_grid_dag.R"

echo "[10/10] Building content-addressed manifest & validating suite..."
"$PY_BASE" "$PROJECT_DIR/scripts/build_manifest.py"
"$PY_BASE" "$PROJECT_DIR/scripts/build_manifest.py" --check

echo "Build complete. Launch review website with:"
echo "  $PY_BASE $PROJECT_DIR/review_site/server.py --port 8785"
