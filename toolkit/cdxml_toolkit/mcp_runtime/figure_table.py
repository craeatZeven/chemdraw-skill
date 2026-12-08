"""Optimization and screening tables for ``draw_figure`` (``kind: "table"``).

Draws publication-grade booktabs (three-line) or grid tables with an optional
centered general reaction scheme above, optional inline ligand/catalyst
structure strip, grouped/spanned column headers with booktabs cmidrules,
section dividers and subheaders, automatic word-aware column wrapping to fit
``max_width``, per-cell styling overrides, soft pastel shaded or boxed row
highlighting, automatic chemical formula subscripting and italic-superscript
footnote markers, and word-wrapped footnotes.
"""
from __future__ import annotations

import json
import math
import re
import tempfile
from collections import Counter
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import xml.etree.ElementTree as ET

from rdkit import Chem

from ..chemistry_semantics import document_inventory, semantic_key
from ..chemdraw.style_presets import style_preset, style_preset_as_manifest_style
from ..publication.caption_format import _wrap_caption
from ..publication.house_styles import HouseStyle
from ..publication.layout import (
    _apply_header_styling,
    caption_runs,
    header_identities,
    header_objects,
    molecule_coordinates,
    text_width,
)
from ..publication.palettes import resolve_palette
from . import artifact_safety, figure_house
from .figure_draw import (
    DEFAULT_MAX_WIDTH,
    _failure,
    _png_destination,
    _render_png,
    brief_house,
    brief_style,
    style_preset_error,
    style_report,
)
from .figure_scope import _ground_header, _header_errors
from .figure_tools import compose_chemical_figure

TABLE_KEYS = {
    "kind",
    "variant",
    "title",
    "panel_label",
    "header",
    "ligands",
    "column_groups",
    "columns",
    "rows",
    "footnotes",
    "style",
    "table_style",
    "max_width",
    "highlight_color",
} | set(figure_house.RECORD_KEYS)
COLUMN_KEYS = {"key", "label", "align", "width"}
GROUP_KEYS = {"label", "columns"}
CELL_KEYS = {"text", "bold", "italic", "color"}
LIGAND_KEYS = {"id", "smiles", "name", "label", "color", "abbreviate"}
ALIGNS = ("left", "center", "right")
TABLE_STYLES = ("horizontal_rules", "grid", "none")
TABLE_VARIANTS = ("nature_compact", "jacs_booktabs", "angew_banded")
HIGHLIGHT_MODES = ("bold", "color", "shaded", "boxed")
_HEX_RE = re.compile(r"^#[0-9A-Fa-f]{6}$")
MAX_ROWS = 200
MAX_COLS = 20


def _soft_tint(hex_color: str, white_mix: float = 0.87) -> str:
    """Blend *hex_color* with white for a clean pastel table-row highlight tint."""
    h = hex_color.lstrip("#")
    if len(h) != 6:
        return "#EAF2FA"
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    tr = round(r * (1.0 - white_mix) + 255.0 * white_mix)
    tg = round(g * (1.0 - white_mix) + 255.0 * white_mix)
    tb = round(b * (1.0 - white_mix) + 255.0 * white_mix)
    return f"#{tr:02X}{tg:02X}{tb:02X}"


def _shift_manifest_objects(objs: list[dict[str, Any]], dx: float, dy: float) -> None:
    """Translate manifest objects in-place by *(dx, dy)*."""
    if abs(dx) < 1e-6 and abs(dy) < 1e-6:
        return
    for obj in objs:
        if "position" in obj and isinstance(obj["position"], (list, tuple)) and len(obj["position"]) >= 2:
            obj["position"] = [float(obj["position"][0]) + dx, float(obj["position"][1]) + dy]
        for k in ("start", "end", "center", "at"):
            if k in obj and isinstance(obj[k], (list, tuple)) and len(obj[k]) >= 2:
                obj[k] = [float(obj[k][0]) + dx, float(obj[k][1]) + dy]
        if "coordinates" in obj and isinstance(obj["coordinates"], list):
            obj["coordinates"] = [[float(p[0]) + dx, float(p[1]) + dy] for p in obj["coordinates"]]
        if "atoms" in obj and isinstance(obj["atoms"], list):
            for a in obj["atoms"]:
                if isinstance(a, dict) and "x" in a and "y" in a:
                    a["x"] = float(a["x"]) + dx
                    a["y"] = float(a["y"]) + dy
        if "points" in obj and isinstance(obj["points"], list):
            obj["points"] = [[float(p[0]) + dx, float(p[1]) + dy] for p in obj["points"]]


def _normalise_columns(raw: Any) -> tuple[list[dict[str, Any]], list[str]]:
    errors: list[str] = []
    if not isinstance(raw, list) or not raw:
        return [], ["columns: list at least one column (name or {key, label?, align?, width?})."]
    if len(raw) > MAX_COLS:
        errors.append(f"A table holds at most {MAX_COLS} columns.")
    cols: list[dict[str, Any]] = []
    seen: set[str] = set()
    for idx, item in enumerate(raw, 1):
        if isinstance(item, str):
            item = {"key": item, "label": item}
        if not isinstance(item, dict) or not str(item.get("key") or "").strip():
            errors.append(f"columns[{idx}] must be a column name or {{key, label?, align?, width?}}.")
            continue
        extra = sorted(set(item) - COLUMN_KEYS)
        if extra:
            errors.append(f"columns[{idx}] has unknown keys {extra}.")
        key = str(item["key"])
        if key in seen:
            errors.append(f"columns[{idx}]: duplicate key {key!r}.")
            continue
        seen.add(key)
        label = str(item.get("label") if item.get("label") is not None else key)
        align = str(item.get("align") or "center").lower()
        if align not in ALIGNS:
            errors.append(f"columns[{idx}]: align must be one of {list(ALIGNS)}.")
            align = "center"
        col_w = item.get("width")
        if col_w is not None and not (isinstance(col_w, (int, float)) and not isinstance(col_w, bool) and float(col_w) >= 18.0):
            errors.append(f"columns[{idx}].width must be a number of points >= 18.")
            col_w = None
        cols.append({"key": key, "label": label, "align": align, **({"width": float(col_w)} if col_w is not None else {})})
    return cols, errors


def _validate(brief: dict) -> list[str]:
    errors: list[str] = []
    unknown = sorted(set(brief) - TABLE_KEYS)
    if unknown:
        errors.append(f"Unknown table brief keys: {unknown}")
    errors += figure_house.record_errors(brief)
    style_err = style_preset_error(brief.get("style"))
    if style_err:
        errors.append(style_err)
    if brief.get("header") is not None:
        errors += _header_errors(brief["header"])
    if brief.get("title") is not None and not isinstance(brief["title"], str):
        errors.append("title must be text.")
    if brief.get("panel_label") is not None and not (isinstance(brief["panel_label"], str) and brief["panel_label"].strip()):
        errors.append("panel_label must be a short label such as 'a' or '(b)'.")
    ts = brief.get("table_style")
    if ts is not None and ts not in TABLE_STYLES:
        errors.append(f"table_style must be one of {list(TABLE_STYLES)}.")
    variant = brief.get("variant")
    if variant is not None and variant not in TABLE_VARIANTS:
        errors.append(f"variant must be one of {list(TABLE_VARIANTS)}.")
    hc = brief.get("highlight_color")
    if hc is not None and not (isinstance(hc, str) and _HEX_RE.match(hc)):
        errors.append("highlight_color must be a hex colour like #800000.")
    width = brief.get("max_width")
    if width is not None and not (isinstance(width, (int, float)) and width >= 120):
        errors.append("max_width must be a number of points >= 120.")
    footnotes = brief.get("footnotes")
    if footnotes is not None and not (isinstance(footnotes, list) and all(isinstance(f, str) for f in footnotes)):
        errors.append("footnotes must be a list of text lines.")

    ligands = brief.get("ligands")
    if ligands is not None:
        if not isinstance(ligands, list) or not ligands:
            errors.append("ligands must be a non-empty list of {smiles or name, label?, id?, color?}.")
        else:
            for l_i, lig in enumerate(ligands, 1):
                if not isinstance(lig, Mapping):
                    errors.append(f"ligands[{l_i}] must be an object.")
                    continue
                bad_lk = sorted(set(lig) - LIGAND_KEYS)
                if bad_lk:
                    errors.append(f"ligands[{l_i}] has unknown keys {bad_lk}.")
                if not lig.get("smiles") and not lig.get("name"):
                    errors.append(f"ligands[{l_i}] needs 'smiles' or 'name'.")
                if lig.get("color") is not None and not (isinstance(lig["color"], str) and _HEX_RE.match(lig["color"])):
                    errors.append(f"ligands[{l_i}].color must be a hex colour.")

    cols, col_errors = _normalise_columns(brief.get("columns"))
    errors += col_errors
    col_idx_by_key = {c["key"]: i for i, c in enumerate(cols)}

    col_groups = brief.get("column_groups")
    if col_groups is not None:
        if not isinstance(col_groups, list):
            errors.append("column_groups must be a list of {label, columns: [...]}.")
        else:
            used_gcols: set[str] = set()
            for g_i, grp in enumerate(col_groups, 1):
                if not isinstance(grp, Mapping) or set(grp) - GROUP_KEYS:
                    errors.append(f"column_groups[{g_i}] must be {{label, columns}}.")
                    continue
                if not isinstance(grp.get("label"), str) or not grp["label"].strip():
                    errors.append(f"column_groups[{g_i}].label must be a non-empty string.")
                gcols = grp.get("columns")
                if not isinstance(gcols, list) or not gcols:
                    errors.append(f"column_groups[{g_i}].columns must list at least one column key.")
                    continue
                missing = [k for k in gcols if k not in col_idx_by_key]
                if missing:
                    errors.append(f"column_groups[{g_i}] references unknown column(s) {missing}.")
                    continue
                idxs = sorted(col_idx_by_key[k] for k in gcols)
                if idxs != list(range(idxs[0], idxs[-1] + 1)):
                    errors.append(f"column_groups[{g_i}].columns must be contiguous columns.")
                if used_gcols & set(gcols):
                    errors.append(f"column_groups[{g_i}] overlaps another column group.")
                used_gcols.update(gcols)

    rows = brief.get("rows")
    if not isinstance(rows, list) or not rows:
        errors.append("rows: list at least one data row.")
        return errors
    if len(rows) > MAX_ROWS:
        errors.append(f"A table holds at most {MAX_ROWS} rows.")
    for idx, row in enumerate(rows, 1):
        if isinstance(row, list):
            if cols and len(row) != len(cols):
                errors.append(f"rows[{idx}] has {len(row)} values, expected {len(cols)}.")
        elif isinstance(row, dict):
            if "divider" in row:
                if row["divider"] not in (True, "solid", "dashed"):
                    errors.append(f"rows[{idx}].divider must be true, 'solid', or 'dashed'.")
                continue
            if "section" in row:
                if not isinstance(row["section"], str) or not row["section"].strip():
                    errors.append(f"rows[{idx}].section must be a non-empty string.")
                continue
            hl = row.get("highlight")
            if hl is not None and not (
                isinstance(hl, bool)
                or (isinstance(hl, str) and (hl in HIGHLIGHT_MODES or _HEX_RE.match(hl)))
            ):
                errors.append(
                    f"rows[{idx}].highlight must be true, false, one of {list(HIGHLIGHT_MODES)}, or #RRGGBB."
                )
            for col in cols:
                cell_v = row.get(col["key"])
                if isinstance(cell_v, dict):
                    bad_ck = sorted(set(cell_v) - CELL_KEYS)
                    if bad_ck:
                        errors.append(f"rows[{idx}][{col['key']!r}] has unknown cell keys {bad_ck}.")
                    if cell_v.get("color") is not None and not (
                        isinstance(cell_v["color"], str) and _HEX_RE.match(cell_v["color"])
                    ):
                        errors.append(f"rows[{idx}][{col['key']!r}].color must be a hex colour.")
        else:
            errors.append(f"rows[{idx}] must be an object or a list of cell values.")
    return errors


def _ground_ligands(raw_ligands: Any) -> tuple[list[dict[str, Any]], list[str]]:
    if not raw_ligands:
        return [], []
    from ..naming.mol_builder import resolve_compound

    out: list[dict[str, Any]] = []
    errors: list[str] = []
    for idx, item in enumerate(raw_ligands, 1):
        rec = dict(item)
        if rec.get("smiles"):
            mol = Chem.MolFromSmiles(str(rec["smiles"]))
            if mol is None:
                errors.append(f"ligands[{idx}]: {rec['smiles']!r} is not valid SMILES.")
                continue
            rec["smiles"] = Chem.MolToSmiles(mol)
        else:
            resolved = resolve_compound(str(rec["name"]))
            if not resolved or not resolved.get("smiles"):
                errors.append(f"ligands[{idx}]: could not resolve ligand name {rec['name']!r}.")
                continue
            rec["smiles"] = resolved["smiles"]
        rec.setdefault("label", rec.get("id") or rec.get("name") or f"L{idx}")
        out.append(rec)
    return out, errors


def _ligand_identities(ligands: list[dict[str, Any]]) -> list[str]:
    found: list[str] = []
    for item in ligands:
        mol = Chem.MolFromSmiles(item["smiles"])
        if mol is None:
            continue
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        found += [semantic_key(m) for m in Chem.GetMolFrags(mol, asMols=True)]
    return found


def _build_ligand_strip(
    ligands: list[dict[str, Any]],
    layout_style: dict[str, Any],
    left: float,
    top: float,
) -> tuple[list[dict[str, Any]], float, float]:
    """Build manifest objects for an inline horizontal ligand/catalyst structure strip."""
    if not ligands:
        return [], top, left
    size = float(layout_style["font_size"])
    blen = float(layout_style["bond_length"])
    gap = 26.0
    drawn: list[tuple[dict[str, Any], list[tuple[float, float]], tuple[float, float, float, float], str]] = []
    max_h = 0.0
    for idx, lig in enumerate(ligands):
        mol = Chem.MolFromSmiles(lig["smiles"])
        if mol is None:
            continue
        _, pts, *_ = molecule_coordinates(mol, blen)
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        # Account for terminal heteroatom label overhang
        x1, y1, x2, y2 = min(xs) - 8.0, min(ys) - 8.0, max(xs) + 8.0, max(ys) + 8.0
        max_h = max(max_h, y2 - y1)
        drawn.append((lig, pts, (x1, y1, x2, y2), f"ligand_{idx}"))

    objs: list[dict[str, Any]] = []
    cx_cursor = left
    mid_y = top + max_h / 2.0
    label_baseline = top + max_h + size * 1.15
    for lig, pts, (x1, y1, x2, y2), lid in drawn:
        w = x2 - x1
        lbl = str(lig.get("label") or "")
        lbl_plain, lbl_runs = _format_cell(lbl, bold=True)
        lbl_w = _measure_runs(lbl_plain, lbl_runs, layout_style, bold=True) if lbl else 0.0
        slot_w = max(w, lbl_w)
        slot_cx = cx_cursor + slot_w / 2.0
        dx = slot_cx - (x1 + x2) / 2.0
        dy = mid_y - (y1 + y2) / 2.0
        struct_obj: dict[str, Any] = {
            "type": "molecule",
            "id": lid,
            "smiles": lig["smiles"],
            "coordinates": [[float(px) + dx, float(py) + dy] for px, py in pts],
        }
        if lig.get("color"):
            struct_obj["color"] = lig["color"]
        objs.append(struct_obj)
        if lbl:
            objs.append({
                "type": "text",
                "id": f"{lid}_label",
                "text": lbl_plain,
                "position": [slot_cx, label_baseline],
                "size": size,
                "align": "Center",
                **({"runs": lbl_runs} if lbl_runs else {}),
            })
        cx_cursor += slot_w + gap
    right = cx_cursor - gap if drawn else left
    bottom = label_baseline + size * 0.55 if drawn else top
    return objs, bottom, right


def _format_cell(
    value: Any,
    *,
    bold: bool = False,
    italic: bool = False,
    color: str | None = None,
) -> tuple[str, list[dict] | None]:
    if isinstance(value, dict):
        raw_text = value.get("text")
        bold = bool(value.get("bold", bold))
        italic = bool(value.get("italic", italic))
        color = value.get("color") or color
    else:
        raw_text = value
    text = "-" if raw_text is None or str(raw_text) == "" else str(raw_text)
    plain, runs = caption_runs(text, bold=bold)
    if italic or color:
        if runs is None:
            runs = [{
                "text": plain,
                **({"bold": True} if bold else {}),
                **({"italic": True} if italic else {}),
                **({"color": color} if color else {}),
            }]
        else:
            runs = [{
                **r,
                **({"italic": True} if italic else {}),
                **({"color": color} if color else {}),
            } for r in runs]
    return plain, runs


def _measure_runs(plain: str, runs: list[dict] | None, style: dict, bold: bool = False) -> float:
    size = float(style["font_size"])
    if not runs:
        return text_width(plain, style, size, bold=bold)
    total = 0.0
    for r in runs:
        r_size = size * 0.7 if (r.get("subscript") or r.get("superscript")) else size
        total += text_width(r["text"], style, r_size, bold=bool(r.get("bold") or bold))
    return total


def _align_name(align: str) -> str:
    return {"left": "Left", "center": "Center", "right": "Right"}[align]


def _resolve_highlight_style(
    row_hl: Any,
    house: HouseStyle | None,
    palette: dict[str, Any],
    override_color: str | None,
    variant: str | None = None,
) -> tuple[bool, str | None, str | None]:
    """Return (bold, text_color, box_mode) where box_mode is None, 'shaded', or 'boxed'."""
    if not row_hl:
        return False, None, None
    accent = override_color or ("#0D47A1" if variant == "angew_banded" else palette["primary"])
    if isinstance(row_hl, str) and _HEX_RE.match(row_hl):
        return True, row_hl.upper(), None
    if row_hl == "bold":
        return True, None, None
    if row_hl == "color":
        return True, accent, None
    if row_hl == "shaded":
        return True, accent, "shaded"
    if row_hl == "boxed":
        return True, accent, "boxed"
    if variant == "nature_compact":
        return True, accent, "shaded"
    if variant == "jacs_booktabs":
        return True, None, None
    if variant == "angew_banded":
        return True, accent, "shaded"
    entry_hl = house.figure_convention("optimization_table", "entry_highlight") if house else None
    if entry_hl == "bold_row":
        return True, None, None
    if entry_hl == "shaded_row":
        return True, accent, "shaded"
    if entry_hl == "boxed_row":
        return True, accent, "boxed"
    return True, accent, None


def _split_and_format_lines(
    raw_value: Any,
    *,
    max_col_w: float | None,
    layout_style: dict[str, Any],
    bold: bool = False,
    italic: bool = False,
    color: str | None = None,
) -> list[tuple[str, list[dict] | None]]:
    """Split explicit newlines and optionally word-wrap a cell value to *max_col_w*."""
    if isinstance(raw_value, dict):
        raw_text = raw_value.get("text")
        bold = bool(raw_value.get("bold", bold))
        italic = bool(raw_value.get("italic", italic))
        color = raw_value.get("color") or color
    else:
        raw_text = raw_value
    text = "-" if raw_text is None or str(raw_text) == "" else str(raw_text)
    raw_lines = text.splitlines() or ["-"]
    out: list[tuple[str, list[dict] | None]] = []
    for ln in raw_lines:
        if max_col_w is not None:
            p_check, r_check = _format_cell(ln, bold=bold, italic=italic, color=color)
            if _measure_runs(p_check, r_check, layout_style, bold=bold) > max_col_w:
                wrapped = _wrap_caption(ln, max_col_w, layout_style).splitlines() or [ln]
                for wln in wrapped:
                    out.append(_format_cell(wln, bold=bold, italic=italic, color=color))
                continue
        out.append(_format_cell(ln, bold=bold, italic=italic, color=color))
    return out


def draw_table(brief: dict, output_path: str | None, render: bool) -> dict:
    """Draw a publication-grade optimization or screening table (``kind: "table"``)."""
    errors = _validate(brief)
    if errors:
        return _failure(errors, kind="table")

    header, header_errors = _ground_header(brief.get("header"))
    if header_errors:
        return _failure(header_errors, kind="table")

    ligands, lig_errors = _ground_ligands(brief.get("ligands"))
    if lig_errors:
        return _failure(lig_errors, kind="table")

    cols, _ = _normalise_columns(brief["columns"])
    col_idx_by_key = {c["key"]: i for i, c in enumerate(cols)}
    col_groups = brief.get("column_groups") or []
    slug, _ = brief_style(brief)
    house = brief_house(brief)
    palette = resolve_palette(house if house is not None else slug)
    manifest_style = style_preset_as_manifest_style(slug)

    applied: list[str] = []
    skipped: list[str] = []
    if house is not None:
        measured = house.measured or {}
        bond = float(manifest_style["bond_length"])
        lw = measured.get("line_width_over_bond_length")
        if isinstance(lw, (int, float)) and lw > 0:
            manifest_style["line_width"] = float(f"{min(max(float(lw) * bond, 0.3), 3.0):.3g}")
            applied.append(f"measured.line_width={manifest_style['line_width']:g} pt")
        bw = measured.get("bold_width_over_bond_length")
        if isinstance(bw, (int, float)) and bw > 0:
            manifest_style["bold_width"] = float(f"{min(max(float(bw) * bond, 0.8), 6.0):.3g}")
            applied.append(f"measured.bold_width={manifest_style['bold_width']:g} pt")

    size = float(manifest_style["font_size"])
    variant = brief.get("variant")
    base_lw = float(manifest_style.get("line_width") or 0.6)
    heavy_lw = round(max(base_lw * (1.85 if variant == "jacs_booktabs" else 1.65), 1.0), 2)
    rule_color = "#163A5F" if variant == "angew_banded" else None
    hdr_text_color = "#163A5F" if variant == "angew_banded" else None
    hdr_band_fill = "#E8EEF5" if variant == "angew_banded" else None
    zebra_fill = "#F7F9FC" if variant == "angew_banded" else None
    layout_style = {
        "font": manifest_style.get("font", "Arial"),
        "font_size": size,
        "bond_length": float(manifest_style["bond_length"]),
    }

    table_style = brief.get("table_style")
    if table_style is None and house is not None:
        hs_ts = house.figure_convention("optimization_table", "table_style")
        if hs_ts in TABLE_STYLES:
            table_style = hs_ts
            applied.append(f"optimization_table.table_style={hs_ts}")
    table_style = table_style or "horizontal_rules"
    if variant:
        applied.append(f"optimization_table.variant={variant}")

    if house is not None:
        hs_hl = house.figure_convention("optimization_table", "entry_highlight")
        if hs_hl:
            applied.append(f"optimization_table.entry_highlight={hs_hl}")

    # Normalize row records (supporting data rows, dividers, and section headers)
    parsed_rows: list[dict[str, Any]] = []
    for raw_row in brief["rows"]:
        if isinstance(raw_row, list):
            parsed_rows.append({"kind": "data", "map": {c["key"]: v for c, v in zip(cols, raw_row)}, "highlight": False})
        elif "divider" in raw_row:
            div_style = "line" if variant == "jacs_booktabs" else ("dashed" if raw_row["divider"] == "dashed" else "line")
            parsed_rows.append({"kind": "divider", "style": div_style})
        elif "section" in raw_row:
            parsed_rows.append({"kind": "section", "text": str(raw_row["section"]).strip()})
        else:
            parsed_rows.append({"kind": "data", "map": raw_row, "highlight": raw_row.get("highlight", False)})

    default_max_w = 415.0 if variant == "nature_compact" else (475.0 if variant in ("jacs_booktabs", "angew_banded") else DEFAULT_MAX_WIDTH)
    max_w = float(brief.get("max_width") or default_max_w)
    margin = 14.0 if variant == "nature_compact" else 16.0
    inner_pad = 5.0 if variant == "nature_compact" else 6.0
    col_pad = max(12.0, size * 1.25) if variant == "nature_compact" else max(14.0, size * 1.45)
    override_hl_color = brief.get("highlight_color")

    def _measure_all(col_limits: list[float | None]):
        hdr_cells = [
            _split_and_format_lines(c["label"], max_col_w=col_limits[i], layout_style=layout_style, bold=True, color=hdr_text_color)
            for i, c in enumerate(cols)
        ]
        widths = [
            max(22.0, *(
                _measure_runs(p, r, layout_style, bold=True) for p, r in hdr_cells[i]
            ))
            for i in range(len(cols))
        ]
        if any(c.get("width") is not None for c in cols):
            for i, c in enumerate(cols):
                if c.get("width") is not None:
                    widths[i] = max(widths[i], float(c["width"]))
        fmt_rows: list[dict[str, Any]] = []
        for prow in parsed_rows:
            if prow["kind"] != "data":
                fmt_rows.append(prow)
                continue
            bold, color, box_mode = _resolve_highlight_style(prow["highlight"], house, palette, override_hl_color, variant=variant)
            row_cells: list[list[tuple[str, list[dict] | None]]] = []
            for i, col in enumerate(cols):
                lines_c = _split_and_format_lines(
                    prow["map"].get(col["key"]),
                    max_col_w=col_limits[i],
                    layout_style=layout_style,
                    bold=bold,
                    color=color,
                )
                row_cells.append(lines_c)
                for p, r in lines_c:
                    widths[i] = max(widths[i], _measure_runs(p, r, layout_style, bold=bold))
            fmt_rows.append({
                "kind": "data",
                "cells": row_cells,
                "bold": bold,
                "color": color,
                "box_mode": box_mode,
            })
        return hdr_cells, widths, fmt_rows

    col_limits: list[float | None] = [c.get("width") for c in cols]
    header_cells, col_widths, formatted_rows = _measure_all(col_limits)
    raw_table_w = sum(col_widths) + col_pad * max(len(cols) - 1, 0) + 2 * inner_pad
    relayout_info: dict[str, Any] | None = None

    # Enforce max_width cleanly: tighten column padding first, then word-wrap wide text columns
    if raw_table_w > max_w:
        col_pad = max(10.0, size * 1.0)
        raw_table_w = sum(col_widths) + col_pad * max(len(cols) - 1, 0) + 2 * inner_pad
    if raw_table_w > max_w:
        avail_for_cols = max(80.0, max_w - col_pad * max(len(cols) - 1, 0) - 2 * inner_pad)
        # Only shrink flexible wide columns (> 68 pt) so short columns (Entry, Yield, ee) stay single-line
        fixed_idxs = [i for i, w in enumerate(col_widths) if w <= 68.0]
        flex_idxs = [i for i, w in enumerate(col_widths) if w > 68.0]
        if not flex_idxs:
            flex_idxs = list(range(len(cols)))
            fixed_idxs = []
        fixed_sum = sum(col_widths[i] for i in fixed_idxs)
        flex_budget = max(54.0 * len(flex_idxs), avail_for_cols - fixed_sum)
        flex_sum = sum(col_widths[i] for i in flex_idxs) or 1.0
        new_limits = list(col_limits)
        for i in flex_idxs:
            target_i = max(54.0, col_widths[i] * (flex_budget / flex_sum))
            new_limits[i] = target_i
        prev_w = raw_table_w
        header_cells, col_widths, formatted_rows = _measure_all(new_limits)
        raw_table_w = sum(col_widths) + col_pad * max(len(cols) - 1, 0) + 2 * inner_pad
        relayout_info = {
            "changed": [f"wrapped wide columns to fit max_width ({prev_w:.1f} pt -> {raw_table_w:.1f} pt)"],
        }

    # Pre-build header & ligand strips at y=0 to measure their widths BEFORE title wrapping & column layout
    drawn_header: list[dict[str, Any]] = []
    header_width = 0.0
    header_height = 0.0
    header_contracts: dict[str, Any] = {}
    if header:
        default_h_scale = 0.85 if variant == "nature_compact" else (0.92 if variant in ("jacs_booktabs", "angew_banded") else 1.0)
        h_scale = float(header.get("bond_scale") or default_h_scale)
        h_layout_style = {**layout_style, "font_size": min(size, 8.5)} if variant == "nature_compact" else layout_style
        drawn_header, header_bottom_0, header_right_0, _ = header_objects(
            {"header": header}, h_layout_style, margin, 0.0, bond_scale=h_scale,
            contracts_out=header_contracts, compact=bool(variant),
        )
        header_width = header_right_0 - margin
        header_height = header_bottom_0

    drawn_ligands: list[dict[str, Any]] = []
    lig_width = 0.0
    lig_height = 0.0
    if ligands:
        drawn_ligands, lig_bottom_0, lig_right_0 = _build_ligand_strip(ligands, layout_style, margin, 0.0)
        lig_width = lig_right_0 - margin
        lig_height = lig_bottom_0

    # Final table width aligns cleanly with header / ligand strip if either is wider.
    # Absorb extra width into flexible left-aligned / wide description columns rather than inflating
    # inter-column gaps into wide empty deserts (keeping Entry tightly paired with Variation).
    table_w = max(raw_table_w, header_width, lig_width)
    col_widths = list(col_widths)
    if table_w > raw_table_w and len(cols) > 1:
        extra_w = table_w - raw_table_w
        flex_expand = [i for i, c in enumerate(cols) if c["align"] == "left"]
        if not flex_expand:
            flex_expand = [i for i, w in enumerate(col_widths) if w > 68.0]
        if flex_expand:
            # Keep inter-column gaps snug (at most +4 pt) and give the remainder to description column(s)
            gap_bonus = min(4.0, (extra_w * 0.15) / (len(cols) - 1))
            col_gap = col_pad + gap_bonus
            rem_w = extra_w - gap_bonus * (len(cols) - 1)
            for i in flex_expand:
                col_widths[i] += rem_w / len(flex_expand)
        else:
            col_gap = col_pad + extra_w / (len(cols) - 1)
    else:
        col_gap = col_pad

    objects: list[dict[str, Any]] = []
    y = margin
    right_edge = margin

    title_text = brief.get("title")
    panel_label = brief.get("panel_label")
    if title_text or panel_label:
        full_title = f"{panel_label.strip()}  {title_text}" if (panel_label and title_text) else (title_text or panel_label)
        title_wrap_w = max(table_w, min(max_w, 320.0))
        title_lines = _wrap_caption(full_title, title_wrap_w, layout_style).splitlines() or [full_title]
        for tl_i, tline in enumerate(title_lines):
            title_plain, title_runs = _format_cell(tline, bold=True)
            objects.append({
                "type": "text",
                "id": "table_title" if tl_i == 0 else f"table_title_{tl_i}",
                "text": title_plain,
                "position": [margin, y + size],
                "size": size,
                "align": "Left",
                **({"runs": title_runs} if title_runs else {}),
            })
            right_edge = max(right_edge, margin + _measure_runs(title_plain, title_runs, layout_style, bold=True))
            y += size * (1.35 if tl_i < len(title_lines) - 1 else 1.65)

    # Center header reaction scheme and ligand strip horizontally over the table!
    if drawn_header:
        hx_shift = (table_w - header_width) / 2.0 if table_w > header_width + 1.0 else 0.0
        _shift_manifest_objects(drawn_header, hx_shift, y)
        objects.extend(drawn_header)
        right_edge = max(right_edge, margin + max(table_w, header_width))
        y += header_height + size * (0.65 if variant == "nature_compact" else 0.85)
    if drawn_ligands:
        lx_shift = (table_w - lig_width) / 2.0 if table_w > lig_width + 1.0 else 0.0
        _shift_manifest_objects(drawn_ligands, lx_shift, y)
        objects.extend(drawn_ligands)
        right_edge = max(right_edge, margin + max(table_w, lig_width))
        y += lig_height + size * (0.75 if variant == "nature_compact" else 0.90)

    col_lefts: list[float] = []
    cx = margin + inner_pad
    for w in col_widths:
        col_lefts.append(cx)
        cx += w + col_gap
    table_left = margin
    table_right = margin + table_w
    right_edge = max(right_edge, table_right)

    # Top booktabs rule (heavier outer rule in booktabs mode)
    top_rule_y = y
    line_lead = size * (1.26 if variant == "nature_compact" else 1.32)
    cur_y = top_rule_y

    # Pre-compute header band bottom so angew_banded can place its soft background tint BEFORE header text
    hdr_max_lines = max(len(c_lines) for c_lines in header_cells)
    grp_height = (size * 1.75) if col_groups else 0.0
    hdr_top_baseline_est = top_rule_y + grp_height + size * (1.24 if variant == "nature_compact" else 1.32)
    mid_rule_y_est = hdr_top_baseline_est + (hdr_max_lines - 1) * line_lead + size * (0.52 if variant == "nature_compact" else 0.60)
    if hdr_band_fill:
        objects.append({
            "type": "rectangle",
            "start": [table_left + 0.6, top_rule_y + 0.5],
            "end": [table_right - 0.6, mid_rule_y_est - 0.5],
            "color": hdr_band_fill,
            "fill_type": "solid",
            "background": True,
        })

    if table_style in ("horizontal_rules", "grid"):
        objects.append({
            "type": "line",
            "start": [table_left, top_rule_y],
            "end": [table_right, top_rule_y],
            "style": "line",
            **({"line_width": heavy_lw} if table_style == "horizontal_rules" else {}),
            **({"color": rule_color} if rule_color else {}),
        })

    # Optional grouped / spanned column header row with trimmed booktabs cmidrules
    if col_groups:
        grp_baseline = cur_y + size * 1.30
        cmid_y = grp_baseline + size * 0.45
        for g_idx, grp in enumerate(col_groups):
            idxs = sorted(col_idx_by_key[k] for k in grp["columns"])
            gx1 = col_lefts[idxs[0]]
            gx2 = col_lefts[idxs[-1]] + col_widths[idxs[-1]]
            gplain, gruns = _format_cell(grp["label"], bold=True, color=hdr_text_color)
            objects.append({
                "type": "text",
                "id": f"col_group_{g_idx}",
                "text": gplain,
                "position": [(gx1 + gx2) / 2.0, grp_baseline],
                "size": size,
                "align": "Center",
                **({"runs": gruns} if gruns else {}),
            })
            if table_style in ("horizontal_rules", "grid"):
                inset = min(3.0, (gx2 - gx1) * 0.08)
                objects.append({
                    "type": "line",
                    "start": [gx1 + inset, cmid_y],
                    "end": [gx2 - inset, cmid_y],
                    "style": "line",
                    "line_width": base_lw,
                    **({"color": rule_color} if rule_color else {}),
                })
        cur_y = cmid_y

    # Main column headers (supporting multi-line headers like "ee\n(%)")
    hdr_top_baseline = cur_y + size * (1.24 if variant == "nature_compact" else 1.32)
    for idx, (col, c_lines) in enumerate(zip(cols, header_cells)):
        align = col["align"]
        if align == "left":
            tx = col_lefts[idx]
        elif align == "right":
            tx = col_lefts[idx] + col_widths[idx]
        else:
            tx = col_lefts[idx] + col_widths[idx] / 2.0
        # Bottom-align single-line headers with multi-line headers cleanly
        v_off = (hdr_max_lines - len(c_lines)) * line_lead * 0.5
        for l_i, (plain, runs) in enumerate(c_lines):
            objects.append({
                "type": "text",
                "id": f"col_header_{idx}_{l_i}",
                "text": plain,
                "position": [tx, hdr_top_baseline + v_off + l_i * line_lead],
                "size": size,
                "align": _align_name(align),
                **({"runs": runs} if runs else {}),
            })

    mid_rule_y = hdr_top_baseline + (hdr_max_lines - 1) * line_lead + size * (0.52 if variant == "nature_compact" else 0.60)
    if table_style in ("horizontal_rules", "grid"):
        objects.append({
            "type": "line",
            "start": [table_left, mid_rule_y],
            "end": [table_right, mid_rule_y],
            "style": "line",
            "line_width": base_lw,
            **({"color": rule_color} if rule_color else {}),
        })

    # Data rows, dividers, and section headers with dynamic multi-line row heights
    row_top_y = mid_rule_y + size * (0.24 if variant == "nature_compact" else 0.32)
    row_vpad = size * (0.22 if variant == "nature_compact" else (0.36 if variant == "jacs_booktabs" else 0.28))
    data_row_count = 0
    for r_idx, row_rec in enumerate(formatted_rows):
        rkind = row_rec["kind"]
        if rkind == "divider":
            div_y = row_top_y + size * 0.22
            objects.append({
                "type": "line",
                "start": [table_left, div_y],
                "end": [table_right, div_y],
                "style": row_rec["style"],
                "line_width": base_lw,
                "color": "#999999" if variant == "jacs_booktabs" else "#777777",
            })
            row_top_y = div_y + size * (0.34 if variant == "nature_compact" else 0.42)
            continue
        if rkind == "section":
            sec_baseline = row_top_y + size * 1.12
            sec_plain, sec_runs = _format_cell(row_rec["text"], bold=True, italic=True, color=hdr_text_color)
            objects.append({
                "type": "text",
                "id": f"section_{r_idx}",
                "text": sec_plain,
                "position": [table_left + inner_pad, sec_baseline],
                "size": size,
                "align": "Left",
                **({"runs": sec_runs} if sec_runs else {}),
            })
            row_top_y = sec_baseline + size * (0.45 if variant == "nature_compact" else 0.56)
            continue

        data_row_count += 1
        cells = row_rec["cells"]
        color = row_rec["color"]
        box_mode = row_rec["box_mode"]
        max_lines = max(len(c_lines) for c_lines in cells)
        first_baseline = row_top_y + size * 1.14
        last_line_baseline = first_baseline + (max_lines - 1) * line_lead
        box_top = first_baseline - size * 1.14
        box_bottom = last_line_baseline + size * 0.46

        if box_mode == "shaded":
            tint = _soft_tint(color or palette["primary"], white_mix=0.85 if variant == "angew_banded" else 0.87)
            objects.append({
                "type": "rectangle",
                "start": [table_left + 0.8, box_top],
                "end": [table_right - 0.8, box_bottom],
                "color": tint,
                "fill_type": "solid",
                "background": True,
            })
        elif box_mode == "boxed":
            objects.append({
                "type": "rectangle",
                "start": [table_left + 1.0, box_top],
                "end": [table_right - 1.0, box_bottom],
                "color": color or palette["primary"],
                "fill_type": "none",
            })
        elif zebra_fill and (data_row_count % 2 == 0):
            objects.append({
                "type": "rectangle",
                "start": [table_left + 0.8, box_top],
                "end": [table_right - 0.8, box_bottom],
                "color": zebra_fill,
                "fill_type": "solid",
                "background": True,
            })

        for c_idx, (col, c_lines) in enumerate(zip(cols, cells)):
            align = col["align"]
            if align == "left":
                tx = col_lefts[c_idx]
            elif align == "right":
                tx = col_lefts[c_idx] + col_widths[c_idx]
            else:
                tx = col_lefts[c_idx] + col_widths[c_idx] / 2.0
            for l_i, (plain, runs) in enumerate(c_lines):
                objects.append({
                    "type": "text",
                    "id": f"cell_{r_idx}_{c_idx}_{l_i}",
                    "text": plain,
                    "position": [tx, first_baseline + l_i * line_lead],
                    "size": size,
                    "align": _align_name(align),
                    **({"runs": runs} if runs else {}),
                })

        next_top = box_bottom + row_vpad
        if table_style == "grid" and r_idx < len(formatted_rows) - 1:
            sep_y = (box_bottom + next_top) / 2.0
            objects.append({
                "type": "line",
                "start": [table_left, sep_y],
                "end": [table_right, sep_y],
                "style": "line",
                "line_width": base_lw,
            })
        row_top_y = next_top

    bottom_rule_y = row_top_y + size * 0.15
    if table_style in ("horizontal_rules", "grid"):
        objects.append({
            "type": "line",
            "start": [table_left, bottom_rule_y],
            "end": [table_right, bottom_rule_y],
            "style": "line",
            **({"line_width": heavy_lw} if table_style == "horizontal_rules" else {}),
            **({"color": rule_color} if rule_color else {}),
        })

    # Vertical grid rules in grid mode (left border, column boundaries, right border)
    if table_style == "grid":
        v_xs = [table_left]
        for idx in range(len(cols) - 1):
            v_xs.append((col_lefts[idx] + col_widths[idx] + col_lefts[idx + 1]) / 2.0)
        v_xs.append(table_right)
        for vx in v_xs:
            objects.append({
                "type": "line",
                "start": [vx, top_rule_y],
                "end": [vx, bottom_rule_y],
                "style": "line",
                "line_width": base_lw,
            })

    cursor_y = bottom_rule_y
    footnotes = brief.get("footnotes") or []
    if footnotes:
        foot_size = min(size, 8.0)
        foot_style = {**layout_style, "font_size": foot_size}
        cursor_y += foot_size * 1.45
        wrap_w = table_w if variant else max(table_w, min(max_w, 360.0))
        for f_idx, raw_line in enumerate(footnotes):
            wrapped_lines = _wrap_caption(raw_line, wrap_w, foot_style).splitlines() or [raw_line]
            for w_idx, wline in enumerate(wrapped_lines):
                plain, runs = _format_cell(wline)
                objects.append({
                    "type": "text",
                    "id": f"footnote_{f_idx}_{w_idx}",
                    "text": plain,
                    "position": [table_left, cursor_y],
                    "size": foot_size,
                    "align": "Left",
                    **({"runs": runs} if runs else {}),
                })
                right_edge = max(right_edge, table_left + _measure_runs(plain, runs, foot_style))
                cursor_y += foot_size * 1.48

    page_w = math.ceil(right_edge + margin)
    page_h = math.ceil(cursor_y + margin)

    try:
        target = artifact_safety.resolve_destination(
            source=None, output_path=output_path, tag="table", suffix=".cdxml"
        )
        with tempfile.TemporaryDirectory(prefix="table-figure-") as scratch:
            manifest_path = Path(scratch) / "table.manifest.json"
            staged_cdxml = Path(scratch) / "table.cdxml"
            manifest = {
                "version": 1,
                "style": {
                    k: manifest_style[k]
                    for k in ("font", "font_size", "bond_length", "line_width", "bold_width",
                              "hash_spacing", "margin_width")
                    if k in manifest_style
                },
                "objects": objects,
            }
            manifest_path.write_text(json.dumps(manifest, ensure_ascii=False), encoding="utf-8")
            compose_result = compose_chemical_figure(str(manifest_path), str(staged_cdxml))

            tree = ET.parse(staged_cdxml)
            root = tree.getroot()
            if house is not None:
                cap = (house.measured or {}).get("bond_length_over_cap_height")
                if isinstance(cap, (int, float)) and cap > 0:
                    bond = float(manifest_style["bond_length"])
                    lsize = f"{min(max(bond / float(cap) / 0.716, 6.0), 14.0):.3g}"
                    root.set("LabelSize", lsize)
            page = root.find("page")
            if page is not None and header:
                obj_ids = (compose_result.get("metadata") or {}).get("object_ids") or {}
                next_id = max(
                    (int(el.get("id", "0")) for el in root.iter() if str(el.get("id", "")).isdigit()),
                    default=0,
                ) + 1
                _apply_header_styling(
                    page,
                    obj_ids,
                    header,
                    root,
                    next_id,
                    key_prefix="header_",
                    contracts=header_contracts,
                )
            bbox = f"0 0 {page_w:g} {page_h:g}"
            root.set("BoundingBox", bbox)
            if page is not None:
                page.set("BoundingBox", bbox)
                page.set("Width", f"{page_w:g}")
                page.set("Height", f"{page_h:g}")
                page.set("WidthPages", "1")
                page.set("HeightPages", "1")
            xml_bytes = ET.tostring(root, encoding="utf-8", xml_declaration=True)
            xml_text = xml_bytes.decode("utf-8").replace("encoding='utf-8'", 'encoding="UTF-8"', 1)
            with artifact_safety.staging_file(target) as stage:
                stage.write_text(xml_text, encoding="utf-8", newline="")
                artifact_safety.publish_file(stage, target)
    except ValueError as exc:
        return _failure([str(exc)], kind="table")
    except Exception as exc:
        return _failure([f"The table figure could not be drawn: {exc}"], kind="table")

    # Chemistry readback of optional header scheme + inline ligands
    wanted_keys: list[str] = []
    if header:
        wanted_keys.extend(header_identities({"header": header}))
    if ligands:
        wanted_keys.extend(_ligand_identities(ligands))
    if wanted_keys:
        wanted = Counter(wanted_keys)
        found = document_inventory(target, like=wanted)
        missing = len(list((wanted - found).elements()))
        extra = len(list((found - wanted).elements()))
        readback = {
            "status": "matched" if missing == 0 and extra == 0 else "mismatch",
            "structures_drawn": sum(found.values()),
            "missing": missing,
            "unexpected": extra,
        }
    else:
        readback = {"status": "matched", "structures_drawn": 0, "missing": 0, "unexpected": 0}

    from ..cdxml_check import text_over_ink
    crowded = text_over_ink(ET.parse(target).getroot())
    lint_issues = [{"code": "text_over_ink", "message": msg} for msg in crowded]

    warnings: list[str] = []
    notes: list[str] = []
    if table_w > max_w + 1.0:
        warnings.append(f"Table width {table_w:.1f} pt exceeds max_width {max_w:.1f} pt.")
    for item in lint_issues:
        warnings.append(f"Layout check: {item['message']}")
    if readback["status"] != "matched":
        warnings.append(
            f"The saved structures do not match the brief: "
            f"{readback['missing']} missing, {readback['unexpected']} unexpected."
        )

    produced = [target]
    if not render:
        native: dict[str, Any] = {"status": "not_run", "reason": "native rendering was not requested"}
        notes.append("The drawing has not been rendered natively; look at a render before treating it as final.")
    else:
        png = _png_destination(target)
        try:
            _render_png(str(target), str(png))
            native = {"status": "rendered", "png_path": str(png)}
            produced.append(png)
        except Exception as exc:
            native = {"status": "not_run", "reason": str(exc)}
            notes.append("Native rendering did not run, so the drawing is an unrendered draft.")

    report = {
        "ok": True,
        "operation": "draw_figure",
        "kind": "table",
        "output_path": str(target),
        "table_style": table_style,
        "columns": cols,
        "row_count": data_row_count,
        "style": style_report(slug, house, applied, skipped),
        "lint": {"issues": lint_issues, "relayout": relayout_info, "max_width": max_w, "width_pt": page_w},
        "readback": readback,
        "native": native,
        "checks_passed": not lint_issues and readback["status"] == "matched",
        "notes": notes,
        "warnings": warnings,
    }
    return artifact_safety.with_artifacts(report, produced)


__all__ = ["TABLE_KEYS", "draw_table"]
