"""Several schemes on one page, each under a boxed title, with a legend (``kind: "panels"``).

Journal figures often set two or three schemes one above the other, each under a boxed one-line
title ("(a) examples of ...", "(b) previous work", "(c) this work"), with a legend of variable
groups under the last (BJOC 22-103 figure 1). Each panel is one of:

- ``brief``: an ordinary scheme or mechanism brief, drawn and checked by ``draw_figure``;
- ``gallery``: structures with their names and no arrows (panel (a), the drugs that share a
  motif), packed into rows and each row spread to the widest;
- ``sections``: several briefs, each opened by a boxed line on a dashed rule across the figure
  (panel (b), one section per earlier report).

The parts are put on one page with ``cdxml_compose.merge_cdxml``, which keeps every part's
colours, fonts and chemistry.
"""

from __future__ import annotations

import json
import re
import tempfile
from pathlib import Path
from collections import Counter
from typing import Any

from . import artifact_safety, figure_house

PANEL_BRIEF_KEYS = {
    "kind", "title", "panels", "legend", "style", "max_width", "column_width",
    "layout", "columns", "title_style", "toc", "charges",
}
PANEL_KEYS = {"title", "brief", "gallery", "sections", "color", "accent", "span"}
PANEL_CONTENT = ("brief", "gallery", "sections")
PANEL_LAYOUTS = ("stacked", "side_by_side")
TITLE_STYLES = ("box", "rule", "plain", "badge")
INNER_KINDS = ("scheme", "mechanism", "table", "energy_profile", "dual_cycle")
COLUMN_WIDTH_PRESETS = {"single": 240.0, "double": 504.0}
TOC_PRESETS = {
    "acs": (234.0, 126.0),     # 82.5 x 44.5 mm (3.25 x 1.75 in)
    "wiley": (156.0, 142.0),   # 5.5 x 5.0 cm
    "rsc": (227.0, 113.0),     # 8.0 x 4.0 cm
    "nature": (255.0, 170.0),  # 90 x 60 mm
}
TOC_KEYS = {"preset", "border", "border_color", "banner", "banner_color", "auto_fit"}
SECTION_KEYS = {"title", "brief"}
GALLERY_KEYS = {"id", "smiles", "name", "caption", *figure_house.SPECIES_STYLE_KEYS}
MAX_PANELS = 8
MAX_SECTIONS = 8
MAX_GALLERY = 40
TITLE_HEIGHT = 16.0   # a 10 pt line in its box
TITLE_GAP = 8.0       # between a title box and its panel
PANEL_GAP = 16.0      # between one panel row and the next title
COL_GAP = 20.0        # between side-by-side panel columns
TITLE_INSET = 4.0     # the title's text from the box's left edge
SECTION_LEAD = 8.0    # the dashed piece before a section's box
SECTION_GAP = 4.0     # between a dashed piece and the box
SECTION_SHARE = 0.6   # a section box spans at least this share of the figure (the witness's ~60%)
SECTION_SPACING = 12.0  # between one section's drawing and the next section's rule
GALLERY_GAP = 24.0    # between gallery cells, across and down
GALLERY_WIDTH = 480.0  # the default row width of a gallery, in points
ACS_TOC_MAX_PT = TOC_PRESETS["acs"]
_HEX_RE = re.compile(r"^#[0-9A-Fa-f]{6}$")


def _parse_toc_spec(raw_toc: Any) -> tuple[dict | None, list[str]]:
    if raw_toc is None or raw_toc is False:
        return None, []
    if raw_toc is True:
        return {"preset": "acs", "border": False, "auto_fit": False}, []
    if not isinstance(raw_toc, dict):
        return None, ["toc must be true, false, or an object {preset?, border?, border_color?, banner?, banner_color?, auto_fit?}."]
    errors: list[str] = []
    extra = sorted(set(raw_toc) - TOC_KEYS)
    if extra:
        errors.append(f"toc has unknown keys {extra}.")
    preset = str(raw_toc.get("preset") or "acs").lower()
    if preset not in TOC_PRESETS:
        errors.append(f"toc.preset must be one of {list(TOC_PRESETS)}.")
    for ck in ("border_color", "banner_color"):
        cv = raw_toc.get(ck)
        if cv is not None and not (isinstance(cv, str) and _HEX_RE.match(cv)):
            errors.append(f"toc.{ck} must be a #RRGGBB hex string.")
    for bk in ("border", "auto_fit"):
        bv = raw_toc.get(bk)
        if bv is not None and not isinstance(bv, bool):
            errors.append(f"toc.{bk} must be true or false.")
    banner = raw_toc.get("banner")
    if banner is not None and not (isinstance(banner, str) and banner.strip()):
        errors.append("toc.banner must be a non-empty string.")
    return {
        "preset": preset,
        "border": bool(raw_toc.get("border", False)),
        "border_color": raw_toc.get("border_color"),
        "banner": banner.strip() if isinstance(banner, str) and banner.strip() else None,
        "banner_color": raw_toc.get("banner_color"),
        "auto_fit": bool(raw_toc.get("auto_fit", False)),
    }, errors


def _validate(brief: dict) -> list[str]:
    errors: list[str] = []
    unknown = sorted(set(brief) - PANEL_BRIEF_KEYS - figure_house.RECORD_KEYS)
    if unknown:
        errors.append(f"Unknown brief keys: {unknown}")
    errors += figure_house.record_errors(brief)
    from .figure_draw import charge_errors
    errors += charge_errors(brief)
    if brief.get("layout") is not None and brief["layout"] not in PANEL_LAYOUTS:
        errors.append(f"layout must be one of {list(PANEL_LAYOUTS)}.")
    cols = brief.get("columns")
    if cols is not None and (isinstance(cols, bool) or not isinstance(cols, int) or not 1 <= cols <= 4):
        errors.append("columns must be an integer from 1 to 4.")
    cw = brief.get("column_width")
    if cw is not None:
        if isinstance(cw, str):
            if cw.lower() not in COLUMN_WIDTH_PRESETS:
                errors.append(f"column_width must be one of {list(COLUMN_WIDTH_PRESETS)} or a positive point width.")
        elif isinstance(cw, bool) or not isinstance(cw, (int, float)) or float(cw) < 120.0:
            errors.append("column_width must be 'single', 'double', or a number >= 120 pt.")
    if brief.get("title_style") is not None and brief["title_style"] not in TITLE_STYLES:
        errors.append(f"title_style must be one of {list(TITLE_STYLES)}.")
    _, toc_errs = _parse_toc_spec(brief.get("toc"))
    errors += toc_errs
    panels = brief.get("panels")
    if not isinstance(panels, list) or not 1 <= len(panels) <= MAX_PANELS:
        errors.append(f"panels: give 1 to {MAX_PANELS} panels, each {{title, brief}}.")
        panels = []
    for number, panel in enumerate(panels, 1):
        where = f"panels[{number}]"
        if not isinstance(panel, dict):
            errors.append(f"{where} must be an object {{title, brief}}.")
            continue
        extra = sorted(set(panel) - PANEL_KEYS)
        if extra:
            errors.append(f"{where} has unknown keys {extra}.")
        if not isinstance(panel.get("title"), str) or not panel["title"].strip():
            errors.append(f"{where} needs a title, the one line in its box (\"(a) previous work\").")
        pcolor = panel.get("color")
        if pcolor is not None and not (isinstance(pcolor, str) and _HEX_RE.match(pcolor)):
            errors.append(f"{where}: color must be a #RRGGBB hex string.")
        if panel.get("accent") is not None and not isinstance(panel["accent"], bool):
            errors.append(f"{where}: accent must be true or false.")
        span = panel.get("span")
        if span is not None and (isinstance(span, bool) or not isinstance(span, int) or not 1 <= span <= 4):
            errors.append(f"{where}: span must be an integer from 1 to 4.")
        given = [k for k in PANEL_CONTENT if k in panel]
        if len(given) != 1:
            errors.append(f"{where} needs exactly one of brief, gallery or sections.")
        elif given[0] == "brief":
            errors += _inner_errors(panel["brief"], where)
        elif given[0] == "gallery":
            errors += _gallery_errors(panel["gallery"], where)
        else:
            errors += _sections_errors(panel["sections"], where)
    legend = brief.get("legend")
    if legend is not None:
        if not isinstance(legend, list):
            errors.append("legend must be a list of lines (text, a run {text, color, bold, italic}, or a list of runs).")
        else:
            for number, line in enumerate(legend, 1):
                errors += figure_house.condition_line_errors(line, f"legend line {number}")
    return errors


def _inner_errors(inner: Any, where: str) -> list[str]:
    if not isinstance(inner, dict) or inner.get("kind", "scheme") not in INNER_KINDS:
        return [f"{where}: brief must be a scheme, mechanism, table or energy_profile brief (or dual_cycle; a scope panel is a page of its own)."]
    return []


def _gallery_errors(gallery: Any, where: str) -> list[str]:
    if not isinstance(gallery, list) or not 1 <= len(gallery) <= MAX_GALLERY:
        return [f"{where}: gallery must list 1 to {MAX_GALLERY} structures, each {{id, smiles or name, caption?}}."]
    errors: list[str] = []
    seen: set[str] = set()
    for number, entry in enumerate(gallery, 1):
        at = f"{where} gallery[{number}]"
        if not isinstance(entry, dict):
            errors.append(f"{at} must be an object {{id, smiles or name, caption?}}.")
            continue
        extra = sorted(set(entry) - GALLERY_KEYS)
        if extra:
            errors.append(f"{at} has unknown keys {extra}.")
        ident = str(entry.get("id") or "")
        if not ident or ident in seen:
            errors.append(f"{at} needs an id of its own.")
        seen.add(ident)
        if not entry.get("smiles") and not entry.get("name"):
            errors.append(f"{at} needs a smiles or a name.")
        caption = entry.get("caption")
        if caption is not None and not isinstance(caption, str) and not (
                isinstance(caption, list) and all(isinstance(line, str) for line in caption)):
            errors.append(f"{at}: caption must be text (lines split by \\n) or a list of lines.")
        errors += [f"{at}: {e}" for e in figure_house.species_style_errors({**entry, "id": ident})]
    return errors


def _sections_errors(sections: Any, where: str) -> list[str]:
    if not isinstance(sections, list) or not 1 <= len(sections) <= MAX_SECTIONS:
        return [f"{where}: sections must list 1 to {MAX_SECTIONS} sections, each {{title, brief}}."]
    errors: list[str] = []
    for number, section in enumerate(sections, 1):
        at = f"{where} sections[{number}]"
        if not isinstance(section, dict):
            errors.append(f"{at} must be an object {{title, brief}}.")
            continue
        extra = sorted(set(section) - SECTION_KEYS)
        if extra:
            errors.append(f"{at} has unknown keys {extra}.")
        if not isinstance(section.get("title"), str) or not section["title"].strip():
            errors.append(f"{at} needs a title, the line in its box (\"L. Grimaud 2009 [35]\").")
        errors += _inner_errors(section.get("brief"), at)
    return errors


def _gallery_rows(sizes: list[tuple[float, float]], max_width: float,
                  gap: float = GALLERY_GAP) -> tuple[list[tuple[float, float]], float, float]:
    """Top-left corners of gallery cells: rows filled left to right up to max_width, then each
    row of two or more spread to the widest row's width. Returns (corners, width, height)."""
    rows: list[list[int]] = [[]]
    used = 0.0
    for index, (w, _) in enumerate(sizes):
        if rows[-1] and used + gap + w > max_width:
            rows.append([])
            used = 0.0
        used = w if not rows[-1] else used + gap + w
        rows[-1].append(index)
    natural = [sum(sizes[i][0] for i in row) + gap * (len(row) - 1) for row in rows]
    width = max(natural)
    corners: list[tuple[float, float]] = [(0.0, 0.0)] * len(sizes)
    y = 0.0
    for row, used in zip(rows, natural):
        spread = gap + ((width - used) / (len(row) - 1) if len(row) > 1 else 0.0)
        x = 0.0
        for i in row:
            corners[i] = (x, y)
            x += sizes[i][0] + spread
        y += max(sizes[i][1] for i in row) + gap
    return corners, width, y - gap


def _section_rule(title: str, width: float, text_width: float) -> list[dict]:
    """A section's opening line: a short dashed piece, the boxed title, a dashed rule to the
    figure's right edge, all through the middle of the box (BJOC 22-103 figure 1, panel (b))."""
    mid = TITLE_HEIGHT / 2
    start = SECTION_LEAD + SECTION_GAP
    room = width - start - SECTION_GAP - SECTION_LEAD
    box = min(room, max(SECTION_SHARE * width, text_width + 2 * TITLE_INSET))
    end = start + box
    return [{"type": "line", "start": [0.0, mid], "end": [SECTION_LEAD, mid], "style": "dashed"},
            {"type": "rectangle", "start": [start, 0.0], "end": [end, TITLE_HEIGHT]},
            {"type": "text", "text": title, "position": [start + TITLE_INSET, TITLE_HEIGHT - 4.5]},
            {"type": "line", "start": [end + SECTION_GAP, mid], "end": [width, mid], "style": "dashed"}]


def _caption_lines(entry: dict) -> list[str]:
    caption = entry.get("caption")
    if caption is None:
        return []
    lines = caption.splitlines() if isinstance(caption, str) else list(caption)
    return [line for line in lines if line.strip()]


def _draw_gallery(entries: list[dict], path: Path, max_width: float | None) -> dict:
    """Structures with their caption lines and no arrows, in rows; checked like a scheme."""
    from rdkit import Chem

    from ..cdxml_check import check_cdxml
    from ..chemistry_semantics import document_inventory, semantic_key
    from ..publication.layout import CELL, caption_runs, molecule_coordinates, style_settings, text_width
    from .figure_draw import _ground

    grounded, errors = _ground(entries)
    if errors:
        return {"ok": False, "errors": errors}
    style = style_settings({})
    size = style["font_size"]
    pad = size * CELL["pad"]
    advance = size * CELL["line_advance"] + CELL["line_gap"]
    cells = []
    for entry, item in zip(entries, grounded):
        _, xy, _ = molecule_coordinates(Chem.MolFromSmiles(item["smiles"]), style["bond_length"])
        xs, ys = [p[0] for p in xy], [p[1] for p in xy]
        lines = [caption_runs(line) for line in _caption_lines(entry)]
        molecule_w, molecule_h = max(xs) - min(xs) + 2 * pad, max(ys) - min(ys) + 2 * pad
        caption_w = max([text_width(plain, style) for plain, _ in lines], default=0.0)
        caption_h = (size * CELL["caption_baseline"] - pad + advance * (len(lines) - 1) + size * 0.3) if lines else 0.0
        cells.append({"item": item, "xy": xy, "x0": min(xs), "y0": min(ys), "lines": lines,
                      "mw": molecule_w, "mh": molecule_h, "w": max(molecule_w, caption_w), "h": molecule_h + caption_h})
    corners, _, _ = _gallery_rows([(c["w"], c["h"]) for c in cells], max_width or GALLERY_WIDTH)
    objects: list[dict] = []
    for number, (cell, (x, y)) in enumerate(zip(cells, corners)):
        cx = x + cell["w"] / 2
        dx = cx - cell["mw"] / 2 + pad - cell["x0"]
        dy = y + pad - cell["y0"]
        objects.append({"type": "molecule", "id": f"g{number}", "smiles": cell["item"]["smiles"],
                        "coordinates": [[px + dx, py + dy] for px, py in cell["xy"]]})
        baseline = y + cell["mh"] - pad + size * CELL["caption_baseline"]
        for plain, runs in cell["lines"]:
            objects.append({"type": "text", "text": plain, "align": "Center", "size": size,
                            "position": [cx, baseline], **({"runs": runs} if runs else {})})
            baseline += advance
    _compose(objects, path)
    text, applied, warnings = figure_house.apply_species_styling(
        path.read_text(encoding="utf-8"), {"species": entries}, grounded, None)
    if applied:
        path.write_text(str(text), encoding="utf-8")
    wanted: Counter = Counter()
    for item in grounded:
        wanted.update(semantic_key(m) for m in Chem.GetMolFrags(Chem.MolFromSmiles(item["smiles"]), asMols=True))
    found = document_inventory(str(path), like=wanted)
    check = check_cdxml(str(path), palette=None)
    return {"ok": True, "output_path": str(path), "layout": "gallery",
            "readback": {"status": "matched" if found == wanted else "mismatch"},
            "checks_passed": not check["errors"], "warnings": list(warnings)}


def _stack(sizes: list[tuple[float, float]], title_height: float = TITLE_HEIGHT, gap: float = TITLE_GAP,
           panel_gap: float = PANEL_GAP) -> tuple[list[tuple[float, float]], list[tuple[float, float]], float, float]:
    """Top-left corners of each title box and each panel, one under the other, every title box
    as wide as the widest panel. Returns (titles, panels, width, bottom)."""
    width = max(w for w, _ in sizes)
    titles, panels, y = [], [], 0.0
    for index, (_, height) in enumerate(sizes):
        if index:
            y += panel_gap
        titles.append((0.0, y))
        y += title_height + gap
        panels.append((0.0, y))
        y += height
    return titles, panels, width, y


def _grid_layout(
    sizes: list[tuple[float, float]],
    columns: int,
    title_height: float = TITLE_HEIGHT,
    gap: float = TITLE_GAP,
    panel_gap: float = PANEL_GAP,
    col_gap: float = COL_GAP,
    spans: list[int] | None = None,
) -> tuple[list[tuple[float, float]], list[tuple[float, float]], list[float], float, float]:
    """Place panels in a multi-column grid honoring per-panel ``span`` (1..columns).

    Returns (titles, panels, panel_widths, total_width, bottom).
    """
    if columns <= 1:
        titles, panels, width, bottom = _stack(sizes, title_height, gap, panel_gap)
        return titles, panels, [width] * len(sizes), width, bottom

    eff_spans = [min(max(1, int(s)), columns) for s in (spans or [1] * len(sizes))]
    # Pack panels into rows of up to `columns` slots.
    rows: list[list[tuple[int, int, int]]] = []  # list of (panel_idx, start_col, span)
    cur_row: list[tuple[int, int, int]] = []
    cur_col = 0
    for idx, sp in enumerate(eff_spans):
        if cur_row and cur_col + sp > columns:
            rows.append(cur_row)
            cur_row = []
            cur_col = 0
        cur_row.append((idx, cur_col, sp))
        cur_col += sp
        if cur_col >= columns:
            rows.append(cur_row)
            cur_row = []
            cur_col = 0
    if cur_row:
        rows.append(cur_row)

    # First pass: determine each column's width from single-column items.
    col_widths = [0.0] * columns
    for row in rows:
        for idx, c0, sp in row:
            if sp == 1:
                col_widths[c0] = max(col_widths[c0], sizes[idx][0])
    # Second pass: widen spanned columns proportionally when a multi-column panel is wider.
    for row in rows:
        for idx, c0, sp in row:
            if sp > 1:
                avail = sum(col_widths[c0:c0 + sp]) + col_gap * (sp - 1)
                need = sizes[idx][0]
                if need > avail:
                    extra = (need - avail) / sp
                    for c in range(c0, c0 + sp):
                        col_widths[c] += extra
    # Ensure no zero-width column if all items spanned multiple columns.
    if any(w <= 0.0 for w in col_widths):
        fallback = max(max(col_widths), 120.0)
        col_widths = [w if w > 0.0 else fallback for w in col_widths]

    col_xs = [0.0] * columns
    for c in range(1, columns):
        col_xs[c] = col_xs[c - 1] + col_widths[c - 1] + col_gap
    total_width = col_xs[-1] + col_widths[-1]

    titles: list[tuple[float, float]] = [(0.0, 0.0)] * len(sizes)
    panels: list[tuple[float, float]] = [(0.0, 0.0)] * len(sizes)
    panel_widths: list[float] = [0.0] * len(sizes)
    y = 0.0
    for row_idx, row in enumerate(rows):
        if row_idx:
            y += panel_gap
        row_h = max(sizes[idx][1] for idx, _, _ in row)
        for idx, c0, sp in row:
            x = col_xs[c0]
            pw = sum(col_widths[c0:c0 + sp]) + col_gap * (sp - 1)
            titles[idx] = (x, y)
            panels[idx] = (x, y + title_height + gap)
            panel_widths[idx] = pw
        y += title_height + gap + row_h
    return titles, panels, panel_widths, total_width, y


_BADGE_PREFIX_RE = re.compile(r"^(\(?[A-Za-z0-9]{1,2}[.)]?)\s+(.*)$")


def _title_objects(title: str, width: float, title_style: str, text_w: float,
                   color: str | None = None) -> list[dict]:
    """Title bar objects: boxed header (default), rule-flanked header, plain bold, or JACS/Nature badge."""
    color_opt = {"color": color} if color else {}
    if title_style == "badge":
        accent = color or "#1F4E9E"
        m = _BADGE_PREFIX_RE.match(title.strip())
        if m:
            badge_txt, rest = m.group(1), m.group(2)
            bw = max(16.0, len(badge_txt) * 7.5 + 8.0)
            return [
                {"type": "rectangle", "start": [0.0, 0.5], "end": [bw, TITLE_HEIGHT - 0.5],
                 "color": accent, "fill_type": "solid", "round_edge": True, "background": True},
                {"type": "text", "text": badge_txt, "align": "Center",
                 "runs": [{"text": badge_txt, "bold": True, "color": "#FFFFFF"}],
                 "position": [bw / 2.0, TITLE_HEIGHT - 4.2]},
                {"type": "text", "text": rest,
                 "runs": [{"text": rest, "bold": True, **color_opt}],
                 "position": [bw + 6.0, TITLE_HEIGHT - 4.2]},
            ]
        return [
            {"type": "rectangle", "start": [0.0, 1.0], "end": [3.5, TITLE_HEIGHT - 1.0],
             "color": accent, "fill_type": "solid", "background": True},
            {"type": "text", "text": title,
             "runs": [{"text": title, "bold": True, **color_opt}],
             "position": [8.0, TITLE_HEIGHT - 4.2]},
        ]
    if title_style == "plain":
        return [{"type": "text", "text": title,
                 "runs": [{"text": title, "bold": True, **color_opt}],
                 "position": [0.0, TITLE_HEIGHT - 4.5]}]
    if title_style == "rule":
        mid = TITLE_HEIGHT / 2.0
        pad = 6.0
        text_w = min(text_w, max(20.0, width - 2 * (SECTION_LEAD + pad)))
        left_end = max(SECTION_LEAD, (width - text_w) / 2.0 - pad)
        right_start = min(width - SECTION_LEAD, (width + text_w) / 2.0 + pad)
        objs: list[dict] = [
            {"type": "line", "start": [0.0, mid], "end": [left_end, mid], "style": "line", **color_opt},
            {"type": "text", "text": title, "align": "Center",
             "runs": [{"text": title, "bold": True, **color_opt}],
             "position": [width / 2.0, TITLE_HEIGHT - 4.5]},
            {"type": "line", "start": [right_start, mid], "end": [width, mid], "style": "line", **color_opt},
        ]
        return objs
    return [
        {"type": "rectangle", "start": [0, 0], "end": [width, TITLE_HEIGHT], **color_opt},
        {"type": "text", "text": title,
         **({"runs": [{"text": title, **color_opt}]} if color else {}),
         "position": [TITLE_INSET, TITLE_HEIGHT - 4.5]},
    ]


def _scale_cdxml_to_fit(cdxml_text: str, target_w: float, target_h: float,
                        pad_x: float = 6.0, pad_top: float = 6.0, pad_bottom: float = 6.0) -> tuple[str, float]:
    """Proportionally scale all coordinates and font sizes inside a CDXML document so its content
    fits inside (target_w, target_h) with given margins. Returns (scaled_cdxml, applied_scale)."""
    from xml.etree import ElementTree as ET
    from ..cdxml_compose import content_box, parse_cdxml

    root = parse_cdxml(cdxml_text)
    page = root.find("page")
    if page is None:
        return cdxml_text, 1.0
    x1, y1, x2, y2 = content_box(list(page))
    cw, ch = max(x2 - x1, 1.0), max(y2 - y1, 1.0)
    avail_w = max(target_w - 2.0 * pad_x, 20.0)
    avail_h = max(target_h - pad_top - pad_bottom, 20.0)
    scale = min(1.0, avail_w / cw, avail_h / ch)
    if scale >= 0.995:
        return cdxml_text, 1.0

    scaled_w = cw * scale
    scaled_h = ch * scale
    ox = pad_x + (avail_w - scaled_w) / 2.0
    oy = pad_top + (avail_h - scaled_h) / 2.0

    def _sx(v: float) -> float:
        return ox + (v - x1) * scale

    def _sy(v: float) -> float:
        return oy + (v - y1) * scale

    def _scale_pair_attr(el: ET.Element, attr: str) -> None:
        val = el.get(attr)
        if not val:
            return
        nums = [float(t) for t in val.split()]
        if len(nums) == 2:
            el.set(attr, f"{_sx(nums[0]):.2f} {_sy(nums[1]):.2f}")
        elif len(nums) == 3:
            el.set(attr, f"{_sx(nums[0]):.2f} {_sy(nums[1]):.2f} {nums[2]:.2f}")
        elif len(nums) == 4:
            el.set(attr, f"{_sx(nums[0]):.2f} {_sy(nums[1]):.2f} {_sx(nums[2]):.2f} {_sy(nums[3]):.2f}")

    def _scale_pts_attr(el: ET.Element, attr: str, stride: int) -> None:
        val = el.get(attr)
        if not val:
            return
        nums = [float(t) for t in val.split()]
        if len(nums) % stride != 0:
            return
        out: list[str] = []
        for i in range(0, len(nums), stride):
            out.append(f"{_sx(nums[i]):.2f}")
            out.append(f"{_sy(nums[i + 1]):.2f}")
            if stride == 3:
                out.append(f"{nums[i + 2]:.2f}")
        el.set(attr, " ".join(out))

    for el in root.iter():
        for a in ("p", "BoundingBox", "Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D"):
            _scale_pair_attr(el, a)
        _scale_pts_attr(el, "CurvePoints", 2)
        _scale_pts_attr(el, "CurvePoints3D", 3)
        if el.tag == "s" and el.get("size"):
            new_sz = max(6.0, float(el.get("size")) * scale)
            el.set("size", f"{new_sz:.1f}")
        if el.tag == "CDXML" and el.get("BondLength"):
            el.set("BondLength", f"{float(el.get('BondLength')) * scale:.2f}")
        if el.tag == "CDXML" and el.get("LabelSize"):
            el.set("LabelSize", f"{max(6.0, float(el.get('LabelSize')) * scale):.1f}")
        if el.tag == "CDXML" and el.get("CaptionSize"):
            el.set("CaptionSize", f"{max(6.0, float(el.get('CaptionSize')) * scale):.1f}")
    page_w = max(target_w + 20.0, 260.0)
    page_h = max(target_h + 20.0, 160.0)
    page.set("BoundingBox", f"0 0 {page_w:.2f} {page_h:.2f}")
    root.set("BoundingBox", f"0 0 {page_w:.2f} {page_h:.2f}")

    header = cdxml_text.split("<CDXML", 1)[0]
    return header + ET.tostring(root, encoding="unicode"), scale


def _apply_toc_frame(cdxml_text: str, toc_spec: dict, target_w: float, target_h: float,
                     accent_color: str) -> str:
    """Optionally add a crisp TOC border and/or top banner bar around the exact TOC box."""
    from xml.etree import ElementTree as ET
    from ..cdxml_compose import content_box, parse_cdxml
    from ..text_formatting import build_formatted_s_xml, normalize_condition_text

    if not toc_spec.get("border") and not toc_spec.get("banner"):
        return cdxml_text
    root = parse_cdxml(cdxml_text)
    page = root.find("page")
    if page is None:
        return cdxml_text
    x1, y1, x2, y2 = content_box(list(page))
    # Frame spans at least the preset TOC box (or content box if auto_fit was off and content is larger).
    fx1, fy1 = min(0.0, x1 - 4.0), min(0.0, y1 - 4.0)
    fx2, fy2 = max(fx1 + target_w, x2 + 4.0), max(fy1 + target_h, y2 + 4.0)

    colortable = root.find("colortable")
    if colortable is None:
        colortable = ET.Element("colortable")
        root.insert(0, colortable)

    def _add_hex_color(hex_col: str) -> str:
        h = hex_col.lstrip("#")
        r, g, b = int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0
        ET.SubElement(colortable, "color", {"r": f"{r:.4f}", "g": f"{g:.4f}", "b": f"{b:.4f}"})
        # Colortable entries correspond to ChemDraw color indices 2..N+1 (0=black, 1=white).
        return str(len(list(colortable)) + 1)

    used_ids = {int(el.get("id")) for el in root.iter() if (el.get("id") or "").isdigit()}
    nid = max(used_ids, default=9000)

    def _id() -> str:
        nonlocal nid
        nid += 1
        return str(nid)

    border_hex = toc_spec.get("border_color") or accent_color
    b_cid = _add_hex_color(border_hex)
    if toc_spec.get("banner"):
        banner_h = 16.0
        banner_hex = toc_spec.get("banner_color") or border_hex
        bn_cid = _add_hex_color(banner_hex)
        bn_rect = ET.Element("graphic", {
            "id": _id(),
            "BoundingBox": f"{fx2:.2f} {fy1 + banner_h:.2f} {fx1:.2f} {fy1:.2f}",
            "Z": "1",
            "color": bn_cid,
            "GraphicType": "Rectangle",
            "RectangleType": "Plain Filled",
            "LineWidth": "0.60",
            "Center3D": f"{(fx1 + fx2) / 2:.2f} {fy1 + banner_h / 2:.2f} 0",
            "MajorAxisEnd3D": f"{fx2:.2f} {fy1 + banner_h / 2:.2f} 0",
            "MinorAxisEnd3D": f"{(fx1 + fx2) / 2:.2f} {fy1 + banner_h:.2f} 0",
        })
        page.insert(0, bn_rect)
        norm = normalize_condition_text(str(toc_spec["banner"]))
        runs_xml = build_formatted_s_xml(norm, font="3", size="8.5", color="1")
        runs_xml = re.sub(r'face="(\d+)"', lambda m: f'face="{int(m.group(1)) | 1}"', runs_xml)
        t_el = ET.fromstring(
            f'<t id="{_id()}" p="{(fx1 + fx2) / 2:.2f} {fy1 + banner_h - 4.5:.2f}" '
            f'BoundingBox="{fx1 + 4:.2f} {fy1 + 2:.2f} {fx2 - 4:.2f} {fy1 + banner_h - 2:.2f}" '
            f'Z="{_id()}" CaptionJustification="Center" Justification="Center" InterpretChemically="no">'
            f'{runs_xml}</t>'
        )
        page.append(t_el)

    if toc_spec.get("border"):
        frame_rect = ET.Element("graphic", {
            "id": _id(),
            "BoundingBox": f"{fx2:.2f} {fy2:.2f} {fx1:.2f} {fy1:.2f}",
            "Z": _id(),
            "color": b_cid,
            "GraphicType": "Rectangle",
            "RectangleType": "Plain",
            "LineWidth": "0.80",
            "Center3D": f"{(fx1 + fx2) / 2:.2f} {(fy1 + fy2) / 2:.2f} 0",
            "MajorAxisEnd3D": f"{fx2:.2f} {(fy1 + fy2) / 2:.2f} 0",
            "MinorAxisEnd3D": f"{(fx1 + fx2) / 2:.2f} {fy2:.2f} 0",
        })
        page.append(frame_rect)

    header = cdxml_text.split("<CDXML", 1)[0]
    return header + ET.tostring(root, encoding="unicode")


def _runs(line: Any) -> list[dict]:
    if isinstance(line, str):
        return [{"text": line}]
    if isinstance(line, dict):
        return [dict(line)]
    return [dict(run) for run in line]


def _compose(objects: list[dict], path: Path) -> Path:
    from .figure_tools import compose_chemical_figure

    manifest = path.with_suffix(".json")
    manifest.write_text(json.dumps({"objects": objects}), encoding="utf-8")
    compose_chemical_figure(str(manifest), str(path))
    return path


def draw_panels(brief: dict, output_path: str | None, render: bool) -> dict:
    """Draw each panel with draw_figure, then arrange them (stacked or side_by_side) on one page."""
    from ..cdxml_check import check_cdxml
    from ..cdxml_compose import content_box, merge_cdxml, parse_cdxml
    from ..publication.palettes import resolve_palette
    from .figure_draw import _failure, _png_destination, _render_png, brief_house, brief_style, draw_figure

    errors = _validate(brief)
    if errors:
        return _failure(errors, kind="panels")

    house = brief_house(brief)
    slug = brief_style(brief)[0]
    palette = resolve_palette(house if house is not None else slug)
    accent_color = (
        (house.figure_convention("concept_panel", "this_work_color") if house else None)
        or palette["primary"]
    )
    layout = brief.get("layout")
    if layout is None and house is not None:
        hs_layout = house.figure_convention("concept_panel", "comparison_layout")
        if hs_layout == "side_by_side":
            layout = "side_by_side"
    layout = layout or "stacked"
    columns = brief.get("columns") or (2 if layout == "side_by_side" else 1)
    if columns > 1:
        layout = "side_by_side"
    title_style = brief.get("title_style") or "box"
    toc_spec, _ = _parse_toc_spec(brief.get("toc"))

    # Resolve optional column_width preset ("single"=240 pt, "double"=504 pt, or numeric pt)
    raw_cw = brief.get("column_width")
    cw_preset: str | None = None
    cw_target: float | None = None
    if isinstance(raw_cw, str):
        cw_preset = raw_cw.lower()
        cw_target = COLUMN_WIDTH_PRESETS[cw_preset]
    elif isinstance(raw_cw, (int, float)):
        cw_target = float(raw_cw)

    effective_max_width = brief.get("max_width")
    if effective_max_width is None and cw_target is not None:
        effective_max_width = cw_target

    reports: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="panels-") as scratch:
        work = Path(scratch)

        def size_of(path: Path) -> tuple[float, float]:
            x1, y1, x2, y2 = content_box(list(parse_cdxml(str(path)).find("page")))
            return x2 - x1, y2 - y1

        def drawn(inner_brief: dict, name: str, where: str, panel_span: int = 1) -> tuple[dict | None, list[str]]:
            inner = dict(inner_brief)
            for key in ("style", "charges"):
                if brief.get(key) is not None:
                    inner.setdefault(key, brief[key])
            if effective_max_width is not None and inner.get("max_width") is None:
                eff_span = min(max(1, int(panel_span)), columns)
                slot_w = (float(effective_max_width) - COL_GAP * (columns - 1)) / columns
                inner["max_width"] = slot_w * eff_span + COL_GAP * (eff_span - 1)
            if inner.get("kind") == "scope":
                scope_dir = work / Path(name).stem
                report = draw_figure(inner, output_path=str(scope_dir), render=False)
                if not report.get("ok"):
                    return None, [f"{where}: {e}" for e in report.get("errors", [])]
                pages = sorted(scope_dir.glob("page-*.cdxml"))
                if not pages:
                    return None, [f"{where}: scope produced no CDXML page."]
                if len(pages) > 1:
                    return None, [f"{where}: multi-page scope ({len(pages)} pages) cannot fit inside a single panel."]
                report["output_path"] = str(pages[0])
                return report, []
            report = draw_figure(inner, output_path=str(work / name), render=False)
            if not report.get("ok"):
                return None, [f"{where}: {e}" for e in report.get("errors", [])]
            return report, []

        # Each panel is a list of blocks drawn one under another: (rule title or None, file, size).
        blocks: list[list[tuple[str | None, Path, tuple[float, float]]]] = []
        spans: list[int] = []
        for number, panel in enumerate(brief["panels"], 1):
            where = f"Panel {number} ({panel['title']})"
            pspan = int(panel.get("span") or 1)
            spans.append(pspan)
            if "gallery" in panel:
                report = _draw_gallery(panel["gallery"], work / f"panel-{number}.cdxml", effective_max_width)
                if not report.get("ok"):
                    return _failure([f"{where}: {e}" for e in report["errors"]], kind="panels")
                path = Path(report["output_path"])
                blocks.append([(None, path, size_of(path))])
            elif "sections" in panel:
                parts_of: list[dict] = []
                block = []
                for k, section in enumerate(panel["sections"], 1):
                    report, failed = drawn(section["brief"], f"panel-{number}-{k}.cdxml",
                                           f"{where}, section {k} ({section['title']})", panel_span=pspan)
                    if failed:
                        return _failure(failed, kind="panels")
                    parts_of.append(report)
                    path = Path(report["output_path"])
                    block.append((section["title"], path, size_of(path)))
                blocks.append(block)
                report = {"layout": "sections",
                          "readback": {"status": "matched" if all(r["readback"]["status"] == "matched"
                                                                  for r in parts_of) else "mismatch"},
                          "checks_passed": all(r.get("checks_passed") for r in parts_of),
                          "warnings": [w for r in parts_of for w in r.get("warnings", [])]}
            else:
                report, failed = drawn(panel["brief"], f"panel-{number}.cdxml", where, panel_span=pspan)
                if failed:
                    return _failure(failed, kind="panels")
                path = Path(report["output_path"])
                blocks.append([(None, path, size_of(path))])
            reports.append(report)
        rule_height = TITLE_HEIGHT + TITLE_GAP
        from ..publication.layout import style_settings, text_width
        text_style = style_settings({})
        sizes = [(max(max(w for _, _, (w, _) in block), text_width(panel["title"], text_style, bold=True) + 2 * TITLE_INSET + (20.0 if title_style == "badge" else 0.0)),
                  sum(h + (rule_height if title else 0) for title, _, (_, h) in block)
                  + SECTION_SPACING * (len(block) - 1))
                 for panel, block in zip(brief["panels"], blocks)]
        titles, panels, panel_widths, width, bottom = _grid_layout(sizes, columns, spans=spans)
        parts = []
        if brief.get("title"):
            fig_title = str(brief["title"])
            ft_path = _compose(
                [{"type": "text", "text": fig_title, "align": "Center",
                  "runs": [{"text": fig_title, "bold": True}],
                  "position": [width / 2.0, 12.0]}],
                work / "fig-title.cdxml",
            )
            parts.append({"file": str(ft_path), "at": [width / 2.0, -12.0], "anchor": "bottom"})
        for number, (panel, block) in enumerate(zip(brief["panels"], blocks), 1):
            pwidth = panel_widths[number - 1]
            pcolor = panel.get("color") or (accent_color if panel.get("accent") else None)
            tw = text_width(panel["title"], text_style, bold=(title_style in ("rule", "plain", "badge")))
            title = _compose(_title_objects(panel["title"], pwidth, title_style, tw, pcolor),
                             work / f"title-{number}.cdxml")
            parts.append({"file": str(title), "at": list(titles[number - 1]), "anchor": "top-left"})
            px, y = panels[number - 1]
            for k, (rule, path, (_, height)) in enumerate(block, 1):
                if rule:
                    drawn_rule = _compose(_section_rule(rule, pwidth, text_width(rule, text_style)),
                                          work / f"rule-{number}-{k}.cdxml")
                    parts.append({"file": str(drawn_rule), "at": [px, y], "anchor": "top-left"})
                    y += rule_height
                parts.append({"file": str(path), "at": [px, y], "anchor": "top-left"})
                y += height + SECTION_SPACING
        if brief.get("legend"):
            lines = [{"type": "text", "text": "".join(r["text"] for r in _runs(line)), "runs": _runs(line),
                      "position": [0, 10 + 12 * n]} for n, line in enumerate(brief["legend"])]
            legend = _compose(lines, work / "legend.cdxml")
            parts.append({"file": str(legend), "at": [0.0, bottom + PANEL_GAP], "anchor": "top-left"})
        merged = merge_cdxml(parts)
        final_cdxml = merged["cdxml"]
        applied_toc_scale = 1.0
        if toc_spec is not None:
            preset_w, preset_h = TOC_PRESETS[toc_spec["preset"]]
            if toc_spec.get("auto_fit"):
                top_pad = 22.0 if toc_spec.get("banner") else 6.0
                final_cdxml, applied_toc_scale = _scale_cdxml_to_fit(
                    final_cdxml, preset_w, preset_h, pad_x=6.0, pad_top=top_pad, pad_bottom=6.0
                )
            final_cdxml = _apply_toc_frame(final_cdxml, toc_spec, preset_w, preset_h, accent_color)

        target = artifact_safety.resolve_destination(source=None, output_path=output_path, tag="figure",
                                                     suffix=".cdxml")
        with artifact_safety.staging_file(target) as stage:
            stage.write_text(final_cdxml, encoding="utf-8", newline="")
            artifact_safety.publish_file(stage, target)
    produced = [target]
    native = {"status": "not_run", "reason": "render was not requested"}
    if render:
        try:
            png = _png_destination(target)
            _render_png(str(target), str(png))
            native = {"status": "rendered", "png_path": str(png)}
            produced.append(png)
        except Exception as exc:
            native = {"status": "not_run", "reason": str(exc)}
    allow_sz = (6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5) if (toc_spec and toc_spec.get("auto_fit")) else (8, 8.5, 9, 9.5)
    check_ignore = ("bond_length", "setting") if applied_toc_scale < 0.995 else ()
    check = check_cdxml(str(target), palette=None, allow_sizes=allow_sz, ignore=check_ignore)
    summary = [{"title": p["title"], "layout": r.get("layout") or r.get("kind"), "readback": r["readback"]["status"],
                "checks_passed": r.get("checks_passed"), "warnings": r.get("warnings", [])}
               for p, r in zip(brief["panels"], reports)]
    warnings = list(merged["warnings"])
    bx1, by1, bx2, by2 = content_box(list(parse_cdxml(str(target)).find("page")))
    tw_pt, th_pt = round(bx2 - bx1, 1), round(by2 - by1, 1)

    cw_info = None
    if cw_target is not None:
        cw_fits = tw_pt <= cw_target + 1.0
        cw_info = {"preset": cw_preset, "target_pt": cw_target, "actual_pt": tw_pt, "fits": cw_fits}
        if not cw_fits:
            warnings.append(f"Figure width {tw_pt} pt exceeds target column width {cw_target:g} pt.")

    toc_info = None
    if toc_spec is not None:
        preset_name = toc_spec["preset"]
        max_w, max_h = TOC_PRESETS[preset_name]
        fits = tw_pt <= max_w + 0.5 and th_pt <= max_h + 0.5
        fits_acs = tw_pt <= ACS_TOC_MAX_PT[0] + 0.5 and th_pt <= ACS_TOC_MAX_PT[1] + 0.5
        toc_info = {
            "preset": preset_name,
            "width_pt": tw_pt,
            "height_pt": th_pt,
            "max_pt": [max_w, max_h],
            "acs_max_pt": list(ACS_TOC_MAX_PT),
            "fits": fits,
            "fits_acs_toc": fits_acs,
            "scale": round(applied_toc_scale, 3),
        }
        if not fits:
            warnings.append(
                f"TOC size {tw_pt} x {th_pt} pt exceeds {preset_name.upper()} TOC limit "
                f"{max_w:g} x {max_h:g} pt."
            )
    report: dict[str, Any] = {
        "ok": True,
        "operation": "draw_figure",
        "kind": "panels",
        "layout": layout,
        "title_style": title_style,
        "output_path": str(target),
        "panels": summary,
        "panel_positions": [[round(x, 2), round(y, 2)] for x, y in panels],
        "check": {"errors": check["errors"], "warnings": check["warnings"]},
        "native": native,
        "checks_passed": all(p["checks_passed"] for p in summary) and not check["errors"],
        "warnings": warnings,
    }
    if cw_info is not None:
        report["column_width"] = cw_info
    if toc_info is not None:
        report["toc"] = toc_info
    return artifact_safety.with_artifacts(report, produced)
