#!/Users/cg/miniconda3/bin/python3
"""
Validate all generated figure iterations, populate the canonical active `suite/`,
and write content-addressed `manifest.json` + initial `review_site/review_state.json`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path("/Users/cg/cannabaceae/ARRG/manuscript/figures_project")
CONFIG_PATH = ROOT / "config" / "palette.json"
ITERATIONS_DIR = ROOT / "iterations"
SUITE_DIR = ROOT / "suite"
DATA_DIR = ROOT / "data"
SCRIPTS_DIR = ROOT / "scripts"
INTERMEDIATE_DIR = ROOT / "intermediate"
MANIFEST_PATH = ROOT / "manifest.json"
REVIEW_STATE_PATH = ROOT / "review_site" / "review_state.json"

REQUIRED_EXTS = (".pdf", ".svg", ".png", ".txt")

# Map figure IDs to their data subdirectories
FIG_DATA_MAP = {
    "fig01": ["fig01_concept", "shared_simbench_7seg"],
    "fig02": ["fig02_graphmark"],
    "fig03": ["fig03_cbc_axis"],
    "fig04": ["shared_simbench_7seg"],
    "fig05": ["fig05_epoch_dag"],
    "fig06": ["fig06_arrgls"],
    "fig07": ["fig07_rmap_eig", "shared_simbench_7seg"],
    "figS01": ["fig05_epoch_dag"],
}

DEFAULT_PROMOTED = {
    "fig01": "v1_graphviz_hybrid",
    "fig02": "v2_r_unified",
    "fig03": "v1_r_ribbons",
    "fig04": "v1_r_flagship",
    "fig05": "v1_r_gate",
    "fig06": "v1_r_arrgls",
    "fig07": "v1_r_rmap_eig",
    "figS01": "v1_graphviz_dag",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def file_record(path: Path) -> dict:
    rel = path.relative_to(ROOT).as_posix()
    return {
        "path": rel,
        "name": path.name,
        "size_bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def collect_fig_artifacts(fig_id: str) -> dict:
    scripts = sorted(
        [p for p in SCRIPTS_DIR.iterdir() if p.is_file() and (p.name.startswith(fig_id) or p.name.startswith("00_"))],
        key=lambda p: p.name,
    )
    data_files: list[Path] = []
    for sub in FIG_DATA_MAP.get(fig_id, []):
        d = DATA_DIR / sub
        if d.exists():
            data_files.extend(sorted([p for p in d.iterdir() if p.is_file()], key=lambda p: p.name))

    inter_dir = INTERMEDIATE_DIR / fig_id
    inter_files = (
        sorted([p for p in inter_dir.rglob("*") if p.is_file() and not p.name.startswith(".")], key=lambda p: p.as_posix())
        if inter_dir.exists()
        else []
    )
    return {
        "scripts": [file_record(p) for p in scripts],
        "data": [file_record(p) for p in data_files],
        "intermediate": [file_record(p) for p in inter_files],
    }


def build_and_validate(check_only: bool = False) -> int:
    palette = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    errors: list[str] = []

    existing_state: dict = {}
    if REVIEW_STATE_PATH.exists():
        try:
            existing_state = json.loads(REVIEW_STATE_PATH.read_text(encoding="utf-8"))
        except Exception:
            existing_state = {}

    fig_states = existing_state.get("figures", {})
    manifest_figures: list[dict] = []

    SUITE_DIR.mkdir(parents=True, exist_ok=True)

    for fmeta in palette["figures"]:
        fid = fmeta["id"]
        slug = fmeta["slug"]
        fig_iter_root = ITERATIONS_DIR / slug

        if not fig_iter_root.exists():
            errors.append(f"Missing iteration directory: {fig_iter_root}")
            continue

        iter_dirs = sorted([d for d in fig_iter_root.iterdir() if d.is_dir()], key=lambda d: d.name)
        if not iter_dirs:
            errors.append(f"No iterations found in {fig_iter_root}")
            continue

        iterations_info: list[dict] = []
        for idir in iter_dirs:
            files_map: dict[str, dict] = {}
            for ext in REQUIRED_EXTS:
                fpath = idir / f"{slug}{ext}"
                if not fpath.exists() or fpath.stat().st_size == 0:
                    errors.append(f"Missing or empty artifact: {fpath}")
                else:
                    files_map[ext.lstrip(".")] = file_record(fpath)

            caption_path = idir / f"{slug}.txt"
            caption_text = caption_path.read_text(encoding="utf-8").strip() if caption_path.exists() else ""

            iterations_info.append(
                {
                    "id": idir.name,
                    "label": idir.name.replace("_", " "),
                    "files": files_map,
                    "caption": caption_text,
                }
            )

        # Determine active iteration
        prev = fig_states.get(fid, {})
        active_iter = prev.get("active_iteration") or DEFAULT_PROMOTED.get(fid)
        valid_ids = [it["id"] for it in iterations_info]
        if active_iter not in valid_ids:
            active_iter = valid_ids[0]

        if not check_only:
            src_dir = fig_iter_root / active_iter
            for ext in REQUIRED_EXTS:
                src = src_dir / f"{slug}{ext}"
                dst = SUITE_DIR / f"{slug}{ext}"
                if src.exists():
                    shutil.copy2(src, dst)

        suite_files = {}
        for ext in REQUIRED_EXTS:
            sp = SUITE_DIR / f"{slug}{ext}"
            if sp.exists() and sp.stat().st_size > 0:
                suite_files[ext.lstrip(".")] = file_record(sp)
            else:
                errors.append(f"Missing or empty suite file: {sp}")

        fig_states[fid] = {
            "active_iteration": active_iter,
            "status": prev.get("status", "reviewing"),
            "notes": prev.get("notes", ""),
            "updated_at": prev.get("updated_at"),
            "promoted_at": prev.get("promoted_at"),
        }

        manifest_figures.append(
            {
                **fmeta,
                "active_iteration": active_iter,
                "status": fig_states[fid]["status"],
                "notes": fig_states[fid]["notes"],
                "iterations": iterations_info,
                "suite_files": suite_files,
                "artifacts": collect_fig_artifacts(fid),
            }
        )

    if not check_only:
        manifest = {
            "project": palette["project"],
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "target_width_mm": palette["target_width_mm"],
            "png_dpi": palette["png_dpi"],
            "colors": palette["colors"],
            "config_files": [
                file_record(p) for p in sorted((ROOT / "config").iterdir()) if p.is_file()
            ],
            "figures": manifest_figures,
        }
        MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

        new_state = {
            "updated_at": datetime.now(timezone.utc).isoformat(),
            "figures": fig_states,
        }
        REVIEW_STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
        REVIEW_STATE_PATH.write_text(json.dumps(new_state, indent=2), encoding="utf-8")

    if errors:
        print("Validation errors:", file=sys.stderr)
        for e in errors:
            print("  -", e, file=sys.stderr)
        return 1

    print(
        f"Manifest validated cleanly: {len(manifest_figures)} figures, "
        f"{sum(len(f['iterations']) for f in manifest_figures)} total iterations, "
        f"{sum(len(f['suite_files']) for f in manifest_figures)} suite files."
    )
    return 0


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Validate without overwriting manifest/suite.")
    args = parser.parse_args()
    sys.exit(build_and_validate(check_only=args.check))


if __name__ == "__main__":
    main()
