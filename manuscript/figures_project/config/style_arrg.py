"""Shared Python/Graphviz styling, ID-namespaced SVG composition, and multi-format export."""

from __future__ import annotations

import json
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

FIGURES_ROOT = Path("/Users/cg/cannabaceae/ARRG/manuscript/figures_project")
MPL_CFG = FIGURES_ROOT / "intermediate" / ".mplconfig"
MPL_CFG.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CFG))

DOT_BIN = "/opt/homebrew/bin/dot"
RSVG_BIN = "/opt/homebrew/bin/rsvg-convert"
PDFTOPPM_BIN = "/opt/homebrew/bin/pdftoppm"
PDFLATEX_BIN = "/Library/TeX/texbin/pdflatex"
DVISVGM_BIN = "/Library/TeX/texbin/dvisvgm"


def load_palette() -> dict:
    with open(FIGURES_ROOT / "config" / "palette.json", "r", encoding="utf-8") as fh:
        return json.load(fh)


PALETTE = load_palette()
COLS = PALETTE["colors"]


def run_dot_to_svg(gv_path: Path, svg_path: Path, engine: str = "dot") -> Path:
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    bin_path = DOT_BIN if engine == "dot" else f"/opt/homebrew/bin/{engine}"
    subprocess.run([bin_path, "-Tsvg", str(gv_path), "-o", str(svg_path)], check=True)
    return svg_path


def export_suite_from_svg(svg_path: Path, caption_text: str | None = None, dpi: int = 300) -> dict[str, Path]:
    svg_path = Path(svg_path)
    stem = svg_path.with_suffix("")
    pdf_path = Path(f"{stem}.pdf")
    png_path = Path(f"{stem}.png")
    txt_path = Path(f"{stem}.txt")

    subprocess.run([RSVG_BIN, "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    subprocess.run(
        [RSVG_BIN, "-f", "png", "-d", str(dpi), "-p", str(dpi), "-o", str(png_path), str(svg_path)],
        check=True,
    )
    if caption_text is not None:
        txt_path.write_text(caption_text.strip() + "\n", encoding="utf-8")
    return {"svg": svg_path, "pdf": pdf_path, "png": png_path, "txt": txt_path}


def _parse_len_pt(raw: str | None, fallback: float) -> float:
    if not raw:
        return fallback
    m = re.match(r"^\s*([0-9.eE+-]+)\s*([a-z%]*)\s*$", raw)
    if not m:
        return fallback
    val = float(m.group(1))
    unit = m.group(2).lower()
    if unit in ("", "px"):
        return val * 0.75 if unit == "px" else val
    if unit == "pt":
        return val
    if unit == "in":
        return val * 72.0
    if unit == "mm":
        return val * 72.0 / 25.4
    if unit == "cm":
        return val * 72.0 / 2.54
    return val


def _namespace_svg_ids(svg_text: str, prefix: str) -> tuple[str, tuple[float, float, float, float], list[str]]:
    """Strip XML prolog/doctype, isolate defs/clipPath/node IDs, and extract viewBox + inner SVG body."""
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")

    cleaned = re.sub(r"<\?xml[^>]*\?>", "", svg_text)
    cleaned = re.sub(r"<!DOCTYPE[^>]*>", "", cleaned, flags=re.DOTALL)

    root = ET.fromstring(cleaned.strip())
    vb_str = root.attrib.get("viewBox")
    if vb_str:
        parts = [float(x) for x in re.split(r"[\s,]+", vb_str.strip()) if x]
        vb = (parts[0], parts[1], parts[2], parts[3])
    else:
        w = _parse_len_pt(root.attrib.get("width"), 400.0)
        h = _parse_len_pt(root.attrib.get("height"), 300.0)
        vb = (0.0, 0.0, w, h)

    # Collect all IDs defined in this fragment
    id_set: set[str] = set()
    for elem in root.iter():
        if "id" in elem.attrib:
            id_set.add(elem.attrib["id"])

    # Rename IDs and references safely inside serialized inner elements
    def _rewrite_attrs(elem: ET.Element) -> None:
        if "id" in elem.attrib:
            elem.attrib["id"] = f"{prefix}{elem.attrib['id']}"
        for k, v in list(elem.attrib.items()):
            if k == "id":
                continue
            new_v = v
            if "url(#" in new_v:
                new_v = re.sub(r"url\(#([^)]+)\)", lambda m: f"url(#{prefix}{m.group(1)})" if m.group(1) in id_set else m.group(0), new_v)
            if (k.endswith("href") or k == "href") and new_v.startswith("#"):
                ref = new_v[1:]
                if ref in id_set:
                    new_v = f"#{prefix}{ref}"
            elem.attrib[k] = new_v

    for elem in root.iter():
        _rewrite_attrs(elem)

    # Extract style blocks or inner children
    inner_chunks: list[str] = []
    for child in list(root):
        inner_chunks.append(ET.tostring(child, encoding="unicode"))

    return "\n".join(inner_chunks), vb, []


def compose_svg_panels(
    panels: list[dict],
    out_svg_path: Path,
    width_mm: float = 180.0,
    height_mm: float = 150.0,
    header_title: str | None = None,
    header_subtitle: str | None = None,
) -> Path:
    """
    Compose multiple standalone SVG files into a single vector SVG canvas with
    collision-free ID namespacing.

    Each entry in `panels` is a dict:
      {
        "svg_path": Path,
        "prefix": "pA_",
        "x_mm": 4.0,
        "y_mm": 12.0,
        "w_mm": 172.0,
        "h_mm": 64.0,
        "label": "A",           # optional bold panel tag
        "title": "Panel title"  # optional header next to tag
      }
    """
    mm_to_pt = 72.0 / 25.4
    W_pt = width_mm * mm_to_pt
    H_pt = height_mm * mm_to_pt

    fragments: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{width_mm:.2f}mm" height="{height_mm:.2f}mm" viewBox="0 0 {W_pt:.2f} {H_pt:.2f}">',
        f'<rect x="0" y="0" width="{W_pt:.2f}" height="{H_pt:.2f}" fill="#FFFFFF"/>',
    ]

    if header_title:
        fragments.append(
            f'<text x="{5*mm_to_pt:.2f}" y="{6.5*mm_to_pt:.2f}" font-family="Helvetica, Arial, sans-serif" '
            f'font-size="10.5" font-weight="bold" fill="{COLS["ink"]}">{_xml_escape(header_title)}</text>'
        )
    if header_subtitle:
        fragments.append(
            f'<text x="{5*mm_to_pt:.2f}" y="{10.5*mm_to_pt:.2f}" font-family="Helvetica, Arial, sans-serif" '
            f'font-size="7.8" fill="{COLS["ink_muted"]}">{_xml_escape(header_subtitle)}</text>'
        )

    for p in panels:
        raw_svg = Path(p["svg_path"]).read_text(encoding="utf-8")
        inner_xml, (vx, vy, vw, vh), _ = _namespace_svg_ids(raw_svg, p["prefix"])

        px = p["x_mm"] * mm_to_pt
        py = p["y_mm"] * mm_to_pt
        pw = p["w_mm"] * mm_to_pt
        ph = p["h_mm"] * mm_to_pt

        label_offset_pt = 0.0
        if p.get("label") or p.get("title"):
            tag = p.get("label", "")
            title = p.get("title", "")
            ty = py + 9.5
            if tag:
                fragments.append(
                    f'<text x="{px + 2:.2f}" y="{ty:.2f}" font-family="Helvetica, Arial, sans-serif" '
                    f'font-size="11" font-weight="bold" fill="{COLS["ink"]}">{_xml_escape(tag)}</text>'
                )
            if title:
                tx = px + (16.0 if tag else 2.0)
                fragments.append(
                    f'<text x="{tx:.2f}" y="{ty:.2f}" font-family="Helvetica, Arial, sans-serif" '
                    f'font-size="9.0" font-weight="bold" fill="{COLS["ink"]}">{_xml_escape(title)}</text>'
                )
            label_offset_pt = 13.0

        avail_h = max(10.0, ph - label_offset_pt)
        scale = min(pw / max(vw, 1e-6), avail_h / max(vh, 1e-6))
        draw_w = vw * scale
        draw_h = vh * scale
        dx = px + (pw - draw_w) / 2.0
        dy = py + label_offset_pt + (avail_h - draw_h) / 2.0

        if p.get("border", False):
            fragments.append(
                f'<rect x="{px:.2f}" y="{py + label_offset_pt:.2f}" width="{pw:.2f}" height="{avail_h:.2f}" '
                f'rx="3" ry="3" fill="#FAFBFC" stroke="#E5E8E8" stroke-width="0.6"/>'
            )

        fragments.append(
            f'<g transform="translate({dx:.3f}, {dy:.3f}) scale({scale:.6f}) translate({-vx:.3f}, {-vy:.3f})">'
        )
        fragments.append(inner_xml)
        fragments.append("</g>")

    fragments.append("</svg>")
    out_svg_path.parent.mkdir(parents=True, exist_ok=True)
    out_svg_path.write_text("\n".join(fragments), encoding="utf-8")
    return out_svg_path


def _xml_escape(text: str) -> str:
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )
