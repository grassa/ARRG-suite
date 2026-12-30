# `arrg-suite` Whitepaper Figure Suite & Iteration Workbench

Reproducible figure generation pipeline, versioned iterations, synthetic/mathematical data artifacts, plain-text captions, and local interactive review workbench for `arrg_whitepaper.tex`.

## Directory Layout

- `config/` — Locked semantic Okabe–Ito/Tol color palette (`palette.json`), shared R ggplot2 theme & triple-format exporter (`theme_arrg.R`), and Python/Graphviz ID-namespaced SVG composer (`style_arrg.py`).
- `data/` — Deterministic synthetic and mathematical datasets (`seed = 20261202`), including a genuine validated `tskit` tree sequence (`shared_simbench_7seg/simbench_7seg.trees`) and the five ARRG structural tables.
- `scripts/` — Modular data generation (`00_generate_synthetic_data.py`), figure rendering (`fig01_*`–`fig07_*`), and manifest validation (`build_manifest.py`).
- `intermediate/` — Preserved Graphviz `.gv` sources, standalone TikZ `.tex` sources, and sub-panel SVGs.
- `iterations/` — All candidate iterations per figure (`v1_*`, `v2_*`), each containing `.pdf`, `.svg`, `.png` (300 DPI), and `.txt` plain-text captions.
- `suite/` — Currently promoted canonical 7-figure manuscript suite (`fig01`–`fig07` in `.pdf`, `.svg`, `.png`, `.txt`).
- `review_site/` — Local web server (`server.py`) and single-page UI for comparing iterations, inspecting vector/raster/PDF outputs, reading/copying captions and LaTeX snippets, browsing script/data artifacts, promoting iterations to `suite/`, and saving revision notes.
- `manifest.json` — Content-addressed SHA-256 index of all scripts, data files, intermediates, captions, and rendered figures.

## Rebuilding Everything

```bash
chmod +x build_all.sh
./build_all.sh
```

## Launching the Local Review Site

```bash
/Users/cg/miniconda3/bin/python3 review_site/server.py --port 8785
```

Then open <http://127.0.0.1:8785> in your browser.
