#!/usr/bin/env python3
"""Automated QA checker for ARRG-suite documentation, links, SVGs, nav, versions, and CLI sync."""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
DOCS_DIR = ROOT / "docs"
EXCLUDED_MD = {DOCS_DIR / "arrg-suite" / "arrg_suite_manual.md"}

LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
HTML_IMG_RE = re.compile(r'<img[^>]+src="([^"]+)"')
FENCE_RE = re.compile(r"```.*?```", re.DOTALL)


def strip_code_fences(text: str) -> str:
    return FENCE_RE.sub("", text)


def parse_mkdocs_nav(mkdocs_path: Path) -> set[str]:
    nav_files: set[str] = set()
    in_nav = False
    for raw in mkdocs_path.read_text(encoding="utf-8").splitlines():
        if raw.startswith("nav:"):
            in_nav = True
            continue
        if in_nav:
            if raw and not raw.startswith(" ") and not raw.startswith("-"):
                break
            m = re.search(r":\s*([A-Za-z0-9_./-]+\.md)\s*$", raw)
            if m:
                nav_files.add(m.group(1))
    return nav_files


def check_links(errors: list[str]) -> int:
    md_files = [
        ROOT / "README.md",
        ROOT / "CONTRIBUTING.md",
        ROOT / "examples" / "mini_cohort" / "README.md",
    ]
    md_files.extend(
        p for p in sorted(DOCS_DIR.rglob("*.md")) if p not in EXCLUDED_MD
    )
    checked = 0
    for md in md_files:
        text = strip_code_fences(md.read_text(encoding="utf-8"))
        targets = LINK_RE.findall(text) + HTML_IMG_RE.findall(text)
        for raw_target in targets:
            target = raw_target.strip().split()[0]
            if not target or target.startswith(("#", "http://", "https://", "mailto:")):
                continue
            path_part = target.split("#", 1)[0]
            if not path_part:
                continue
            resolved = (md.parent / path_part).resolve()
            checked += 1
            if not resolved.exists():
                errors.append(
                    f"Broken link/asset in {md.relative_to(ROOT)}: {target} -> {resolved}"
                )
    return checked


def check_svgs(errors: list[str]) -> int:
    svg_dir = DOCS_DIR / "assets"
    svgs = sorted(svg_dir.glob("*.svg"))
    if not svgs:
        errors.append("No SVGs found under docs/assets/")
        return 0
    for svg in svgs:
        try:
            tree = ET.parse(svg)
            root = tree.getroot()
            if not root.tag.endswith("svg"):
                errors.append(f"SVG root element is not <svg>: {svg.relative_to(ROOT)}")
            if "viewBox" not in root.attrib:
                errors.append(f"SVG missing viewBox: {svg.relative_to(ROOT)}")
        except ET.ParseError as exc:
            errors.append(f"Malformed SVG XML {svg.relative_to(ROOT)}: {exc}")
    return len(svgs)


def check_nav(errors: list[str]) -> int:
    mkdocs_path = ROOT / "mkdocs.yml"
    nav_files = parse_mkdocs_nav(mkdocs_path)
    for rel in sorted(nav_files):
        if not (DOCS_DIR / rel).exists():
            errors.append(f"mkdocs.yml nav entry missing: docs/{rel}")
    disk_md = {
        str(p.relative_to(DOCS_DIR))
        for p in DOCS_DIR.rglob("*.md")
        if p not in EXCLUDED_MD
    }
    orphans = sorted(disk_md - nav_files)
    for o in orphans:
        errors.append(f"Orphaned markdown page not in mkdocs.yml nav: docs/{o}")
    return len(nav_files)


def check_versions(errors: list[str]) -> None:
    expected = "0.2.0"
    cargo_toml = (ROOT / "code" / "arrg-suite" / "Cargo.toml").read_text(encoding="utf-8")
    if f'version = "{expected}"' not in cargo_toml:
        errors.append(f"Cargo.toml does not declare version = \"{expected}\"")
    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    if f'version: "{expected}"' not in citation:
        errors.append(f"CITATION.cff does not declare version: \"{expected}\"")
    manual = (DOCS_DIR / "arrg-suite" / "arrg_suite_manual.md").read_text(encoding="utf-8")
    if f"v{expected}" not in manual[:400]:
        errors.append(f"arrg_suite_manual.md header missing v{expected}")
    for rel in ("README.md", "docs/index.md"):
        content = (ROOT / rel).read_text(encoding="utf-8")
        if expected not in content:
            errors.append(f"{rel} does not mention version {expected}")


def parse_help_subcommands(binary: Path) -> set[str]:
    out = subprocess.check_output([str(binary), "--help"], text=True)
    subs: set[str] = set()
    in_cmds = False
    for line in out.splitlines():
        if line.strip() == "Commands:":
            in_cmds = True
            continue
        if in_cmds:
            if not line.strip():
                break
            cmd = line.strip().split()[0]
            if cmd != "help":
                subs.add(cmd)
    return subs


def check_cli_sync(errors: list[str]) -> None:
    cli_doc = (DOCS_DIR / "reference" / "cli.md").read_text(encoding="utf-8")
    arrg_bin = ROOT / "code" / "arrg-suite" / "target" / "release" / "arrg"
    prep_bin = ROOT / "code" / "arrg-suite" / "target" / "release" / "arrg-prep"
    for label, bin_path in (("arrg", arrg_bin), ("arrg-prep", prep_bin)):
        if not bin_path.exists():
            errors.append(f"Missing binary for --check-cli: {bin_path}")
            continue
        for cmd in sorted(parse_help_subcommands(bin_path)):
            if f"`{cmd}`" not in cli_doc:
                errors.append(f"{label} subcommand '{cmd}' missing from docs/reference/cli.md")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-cli", action="store_true", help="Verify CLI docs match live binaries")
    args = parser.parse_args()

    errors: list[str] = []
    n_links = check_links(errors)
    n_svgs = check_svgs(errors)
    n_nav = check_nav(errors)
    check_versions(errors)
    if args.check_cli:
        check_cli_sync(errors)

    print(f"Checked {n_links} internal links/assets, {n_svgs} SVGs, {n_nav} nav entries.")
    if errors:
        print(f"FAILED with {len(errors)} error(s):", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        return 1
    print("All documentation QA checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
