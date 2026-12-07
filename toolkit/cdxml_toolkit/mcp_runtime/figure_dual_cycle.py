"""Dual catalytic cycles side-by-side with central transfer/redox bridges (``kind: "dual_cycle"``).

Modern photoredox/metal and cooperative organocatalytic/metal manifolds pair two catalytic cycles
linked by one or more central transfer arrows (SET, EnT, radical transfer, transmetallation, HAT).
Each cycle is drawn and checked by ``draw_figure`` (inheriting ``entry``, ``off_cycle``,
``enter_text``/``leave_text``, ``cycle_center_text``, and collision avoidance), then merged with
a dynamically sized center bridge corridor and optional title/legend via ``cdxml_compose.merge_cdxml``.
"""

from __future__ import annotations

import re
import tempfile
from pathlib import Path
from typing import Any

from . import artifact_safety, figure_house

DUAL_CYCLE_KEYS = {
    "kind", "title", "cycles", "bridges", "bridge_gap", "coupling", "variant", "legend", "style", "charges",
    "label_face", "max_width",
}
BRIDGE_KEYS = {"from_cycle", "to_cycle", "y_fraction", "label", "sublabel", "arrow", "color", "pill", "pill_style"}
BRIDGE_ARROWS = ("solid", "dashed", "reversible", "none")
COUPLING_MODES = ("bridge", "tangent")
DUAL_CYCLE_VARIANTS = ("tangent_badge", "bridge_corridor", "stacked_vertical")
PILL_STYLES = ("pastel", "solid")
_HEX_RE = re.compile(r"^#[0-9A-Fa-f]{6}$")


def _hex_to_rgb(hex_color: str) -> tuple[float, float, float]:
    h = hex_color.lstrip("#")
    return (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)


def _soft_tint(hex_color: str, mix: float = 0.88) -> str:
    r, g, b = _hex_to_rgb(hex_color)
    tr = round((r + (1.0 - r) * mix) * 255)
    tg = round((g + (1.0 - g) * mix) * 255)
    tb = round((b + (1.0 - b) * mix) * 255)
    return f"#{tr:02X}{tg:02X}{tb:02X}"


def _validate(brief: dict) -> list[str]:
    errors: list[str] = []
    unknown = sorted(set(brief) - DUAL_CYCLE_KEYS - figure_house.RECORD_KEYS)
    if unknown:
        errors.append(f"Unknown brief keys: {unknown}")
    errors += figure_house.record_errors(brief)
    from .figure_draw import charge_errors, style_preset_error

    errors += charge_errors(brief)
    style_err = style_preset_error(brief.get("style"))
    if style_err:
        errors.append(style_err)
    if brief.get("coupling", "bridge") not in COUPLING_MODES:
        errors.append(f"coupling must be one of {list(COUPLING_MODES)}.")
    if brief.get("variant") is not None and brief.get("variant") not in DUAL_CYCLE_VARIANTS:
        errors.append(f"variant must be one of {list(DUAL_CYCLE_VARIANTS)}.")
    cycles = brief.get("cycles")
    if not isinstance(cycles, list) or len(cycles) != 2:
        errors.append("cycles must be a list of exactly 2 catalytic cycle briefs [left_cycle, right_cycle].")
    else:
        for idx, cyc in enumerate(cycles, 1):
            if not isinstance(cyc, dict):
                errors.append(f"cycles[{idx}] must be a scheme brief object.")
            elif not cyc.get("species") or not cyc.get("steps"):
                errors.append(f"cycles[{idx}] needs species and steps.")
    bridges = brief.get("bridges")
    if bridges is not None:
        if not isinstance(bridges, list):
            errors.append("bridges must be a list of bridge objects.")
        else:
            for idx, br in enumerate(bridges, 1):
                where = f"bridges[{idx}]"
                if not isinstance(br, dict):
                    errors.append(f"{where} must be an object.")
                    continue
                extra = sorted(set(br) - BRIDGE_KEYS)
                if extra:
                    errors.append(f"{where} has unknown keys {extra}.")
                fc = br.get("from_cycle", 0)
                tc = br.get("to_cycle", 1)
                if fc not in (0, 1) or tc not in (0, 1) or fc == tc:
                    errors.append(f"{where}: from_cycle and to_cycle must be distinct cycle indices (0 or 1).")
                if br.get("arrow", "solid") not in BRIDGE_ARROWS:
                    errors.append(f"{where}: arrow must be one of {list(BRIDGE_ARROWS)}.")
                yf = br.get("y_fraction")
                if yf is not None and (isinstance(yf, bool) or not isinstance(yf, (int, float)) or not 0.1 <= float(yf) <= 0.9):
                    errors.append(f"{where}: y_fraction must be a number between 0.1 and 0.9.")
                col = br.get("color")
                if col is not None and not (isinstance(col, str) and _HEX_RE.match(col)):
                    errors.append(f"{where}: color must be a #RRGGBB hex string.")
                pill = br.get("pill")
                if pill is not None and not isinstance(pill, bool) and not (isinstance(pill, str) and _HEX_RE.match(pill)):
                    errors.append(f"{where}: pill must be true, false, or a #RRGGBB fill color.")
                ps = br.get("pill_style")
                if ps is not None and ps not in PILL_STYLES:
                    errors.append(f"{where}: pill_style must be one of {list(PILL_STYLES)}.")
    return errors


def _default_y_fractions(count: int) -> list[float]:
    if count <= 0:
        return []
    if count == 1:
        return [0.50]
    if count == 2:
        return [0.36, 0.64]
    step = 0.56 / (count - 1)
    return [0.22 + i * step for i in range(count)]


def _wrap_cdxml_doc(elements: list[str], colors: list[tuple[float, float, float]]) -> str:
    ct_xml = "\n".join(f'<color r="{r:.4f}" g="{g:.4f}" b="{b:.4f}" />' for r, g, b in colors)
    body_xml = "\n".join(elements)
    return (
        '<?xml version="1.0" encoding="UTF-8" ?>\n'
        '<CDXML CreationProgram="ChemDraw 16.0.0.82" BoundingBox="0 0 1620 2160" '
        'FractionalWidths="yes" InterpretChemically="yes" LabelFont="3" LabelSize="10" '
        'LabelFace="96" CaptionFont="3" CaptionSize="10" HashSpacing="2.50" MarginWidth="1.60" '
        'LineWidth="0.60" BoldWidth="2" BondLength="14.40" BondSpacing="18" ChainAngle="120" '
        'color="0" bgcolor="1">\n'
        f'<colortable>\n{ct_xml}\n</colortable>\n'
        '<fonttable><font id="3" charset="iso-8859-1" name="Arial" /></fonttable>\n'
        f'<page id="4999" BoundingBox="0 0 1620 2160">\n{body_xml}\n</page>\n'
        '</CDXML>'
    )


def _build_text_part_cdxml(lines: list[tuple[str, float, str, bool]], x: float, justify: str = "Center") -> str:
    from ..text_formatting import build_formatted_s_xml, normalize_condition_text
    from ..publication.layout import style_settings, text_width

    style = style_settings({})
    colors = [
        (1.0, 1.0, 1.0), (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0),
        (0.0, 1.0, 0.0), (0.0, 1.0, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0),
    ]
    elements: list[str] = []
    nid = 6000
    y = 12.0
    for text, size, _col, is_bold in lines:
        norm = normalize_condition_text(str(text))
        tw = text_width(norm, style, bold=is_bold)
        runs = build_formatted_s_xml(norm, font="3", size=f"{size:.1f}", color="0")
        if is_bold:
            runs = re.sub(r'face="(\d+)"', lambda m: f'face="{int(m.group(1)) | 1}"', runs)
        nid += 1
        tid = str(nid)
        nid += 1
        zid = str(nid)
        if justify == "Center":
            bx1, bx2 = x - tw / 2.0, x + tw / 2.0
        else:
            bx1, bx2 = x, x + tw
        elements.append(
            f'<t id="{tid}" p="{x:.2f} {y:.2f}" '
            f'BoundingBox="{bx1:.2f} {y - size * 0.9:.2f} {bx2:.2f} {y + 2.0:.2f}" '
            f'Z="{zid}" CaptionJustification="{justify}" Justification="{justify}" InterpretChemically="no">'
            f'{runs}</t>'
        )
        y += size + 3.5
    return _wrap_cdxml_doc(elements, colors)


def _build_bridges_cdxml(
    x_left: float,
    x_right: float,
    y_top_band: float,
    band_h: float,
    bridges: list[dict],
    coupling: str = "bridge",
) -> str:
    """Build a native ACS 1996 CDXML layer containing only the center coupling bridges."""
    from ..text_formatting import build_formatted_s_xml, normalize_condition_text
    from ..publication.layout import style_settings, text_width

    style = style_settings({})
    colors: list[tuple[float, float, float]] = [
        (1.0, 1.0, 1.0),
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (1.0, 1.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 1.0, 1.0),
        (0.0, 0.0, 1.0),
        (1.0, 0.0, 1.0),
    ]
    color_idx: dict[str, int] = {"#000000": 0, "#FFFFFF": 2}

    def _cid(hex_col: str | None) -> int:
        if not hex_col:
            return 0
        key = hex_col.upper()
        if key not in color_idx:
            colors.append(_hex_to_rgb(key))
            color_idx[key] = len(colors) + 1
        return color_idx[key]

    nid = 5000

    def _id() -> str:
        nonlocal nid
        nid += 1
        return str(nid)

    elements: list[str] = []
    defaults = _default_y_fractions(len(bridges))
    mid_x = (x_left + x_right) / 2.0
    for idx, br in enumerate(bridges):
        yf = float(br.get("y_fraction") if br.get("y_fraction") is not None else defaults[idx])
        by = y_top_band + band_h * yf
        fc = int(br.get("from_cycle", 0))
        tc = int(br.get("to_cycle", 1))
        col_hex = br.get("color")
        c_idx = _cid(col_hex)
        pill = br.get("pill")
        pill_style = str(br.get("pill_style") or "pastel")
        # In tangent coupling, a pill badge without an explicit arrow renders as a clean contact-zone badge.
        default_arrow = "none" if (coupling == "tangent" and pill) else "solid"
        arrow_kind = br.get("arrow") or default_arrow
        ax1, ax2 = (x_left, x_right) if fc < tc else (x_right, x_left)
        x_lo, x_hi = min(ax1, ax2), max(ax1, ax2)

        if arrow_kind == "reversible":
            dy = 1.6
            elements.append(
                f'<arrow id="{_id()}" BoundingBox="{x_lo:.2f} {by - dy - 2:.2f} {x_hi:.2f} {by - dy + 2:.2f}" '
                f'Z="{_id()}" color="{c_idx}" FillType="None" ArrowheadHead="HalfLeft" ArrowheadType="Solid" '
                f'HeadSize="900" ArrowheadCenterSize="788" ArrowheadWidth="225" '
                f'Head3D="{x_hi:.2f} {by - dy:.2f} 0" Tail3D="{x_lo:.2f} {by - dy:.2f} 0" LineWidth="0.60" />'
            )
            elements.append(
                f'<arrow id="{_id()}" BoundingBox="{x_lo:.2f} {by + dy - 2:.2f} {x_hi:.2f} {by + dy + 2:.2f}" '
                f'Z="{_id()}" color="{c_idx}" FillType="None" ArrowheadHead="HalfLeft" ArrowheadType="Solid" '
                f'HeadSize="900" ArrowheadCenterSize="788" ArrowheadWidth="225" '
                f'Head3D="{x_lo:.2f} {by + dy:.2f} 0" Tail3D="{x_hi:.2f} {by + dy:.2f} 0" LineWidth="0.60" />'
            )
        elif arrow_kind != "none":
            ltype = ' LineType="Dashed"' if arrow_kind == "dashed" else ""
            elements.append(
                f'<arrow id="{_id()}" BoundingBox="{x_lo:.2f} {by - 3.0:.2f} {x_hi:.2f} {by + 3.0:.2f}" '
                f'Z="{_id()}" color="{c_idx}" FillType="None"{ltype} ArrowheadHead="Full" ArrowheadType="Solid" '
                f'HeadSize="950" ArrowheadCenterSize="831" ArrowheadWidth="238" '
                f'Head3D="{ax2:.2f} {by:.2f} 0" Tail3D="{ax1:.2f} {by:.2f} 0" LineWidth="0.60" />'
            )

        lbl = br.get("label")
        if lbl:
            norm_lbl = normalize_condition_text(str(lbl))
            lw = text_width(norm_lbl, style, bold=True)
            if arrow_kind == "none":
                ly = by + 3.2
            else:
                ly = by - (9.5 if pill else 6.5)
            text_color_idx = c_idx
            if pill:
                if pill_style == "solid":
                    fill_hex = pill if isinstance(pill, str) else (col_hex or "#1A1A1A")
                    text_color_idx = 2  # crisp white text on solid dark/accent badge
                else:
                    fill_hex = pill if isinstance(pill, str) else _soft_tint(col_hex or "#1F4E9E", 0.86)
                f_idx = _cid(fill_hex)
                pad_x = 3.5 if pill_style == "solid" else 5.5
                corner_r = "80" if pill_style == "solid" else "350"
                px1 = mid_x - lw / 2.0 - pad_x
                px2 = mid_x + lw / 2.0 + pad_x
                py1 = ly - (8.8 if pill_style == "solid" else 9.8)
                py2 = ly + (2.4 if pill_style == "solid" else 3.2)
                # In ChemDraw RoundEdge Filled, `color` sets the fill colour; put pill at lower Z behind text.
                elements.append(
                    f'<graphic id="{_id()}" BoundingBox="{px2:.2f} {py2:.2f} {px1:.2f} {py1:.2f}" '
                    f'Z="{_id()}" color="{f_idx}" GraphicType="Rectangle" FillType="Solid" '
                    f'RectangleType="RoundEdge Filled" CornerRadius="{corner_r}" LineWidth="0.60" '
                    f'Center3D="{(px1 + px2) / 2:.2f} {(py1 + py2) / 2:.2f} 0" '
                    f'MajorAxisEnd3D="{px2:.2f} {(py1 + py2) / 2:.2f} 0" '
                    f'MinorAxisEnd3D="{(px1 + px2) / 2:.2f} {py2:.2f} 0" />'
                )
            runs_xml = build_formatted_s_xml(norm_lbl, font="3", size="10", color=str(text_color_idx))
            runs_xml = re.sub(
                r'face="(\d+)"',
                lambda m: f'face="{int(m.group(1)) | 1}"',
                runs_xml,
            )
            elements.append(
                f'<t id="{_id()}" p="{mid_x:.2f} {ly:.2f}" '
                f'BoundingBox="{mid_x - lw / 2:.2f} {ly - 8.5:.2f} {mid_x + lw / 2:.2f} {ly + 1.8:.2f}" '
                f'Z="{_id()}" CaptionJustification="Center" Justification="Center" InterpretChemically="no">'
                f'{runs_xml}</t>'
            )

        sub = br.get("sublabel")
        if sub:
            norm_sub = normalize_condition_text(str(sub))
            sw = text_width(norm_sub, style)
            sy = by + (15.5 if arrow_kind == "none" else 12.5)
            sub_xml = build_formatted_s_xml(norm_sub, font="3", size="10", color=str(c_idx))
            elements.append(
                f'<t id="{_id()}" p="{mid_x:.2f} {sy:.2f}" '
                f'BoundingBox="{mid_x - sw / 2:.2f} {sy - 8.0:.2f} {mid_x + sw / 2:.2f} {sy + 1.8:.2f}" '
                f'Z="{_id()}" CaptionJustification="Center" Justification="Center" InterpretChemically="no">'
                f'{sub_xml}</t>'
            )

    return _wrap_cdxml_doc(elements, colors)


def _build_vertical_bridges_cdxml(
    x_center: float,
    y_top: float,
    y_bottom: float,
    bridges: list[dict],
) -> str:
    """Build vertical transfer arrows/badges between Cycle 0 (top) and Cycle 1 (bottom)."""
    from ..text_formatting import build_formatted_s_xml, normalize_condition_text
    from ..publication.layout import style_settings, text_width

    style = style_settings({})
    colors: list[tuple[float, float, float]] = [
        (1.0, 1.0, 1.0), (0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0),
        (0.0, 1.0, 0.0), (0.0, 1.0, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0),
    ]
    color_idx: dict[str, int] = {"#000000": 0, "#FFFFFF": 2}

    def _cid(hex_col: str | None) -> int:
        if not hex_col:
            return 0
        key = hex_col.upper()
        if key not in color_idx:
            colors.append(_hex_to_rgb(key))
            color_idx[key] = len(colors) + 1
        return color_idx[key]

    nid = 5500

    def _id() -> str:
        nonlocal nid
        nid += 1
        return str(nid)

    elements: list[str] = []
    n_b = len(bridges)
    spread = 76.0
    xs = [x_center] if n_b == 1 else [x_center - spread * (n_b - 1) / 2.0 + spread * i for i in range(n_b)]
    mid_y = (y_top + y_bottom) / 2.0

    for idx, br in enumerate(bridges):
        bx = xs[idx]
        fc = int(br.get("from_cycle", 0))
        tc = int(br.get("to_cycle", 1))
        col_hex = br.get("color")
        c_idx = _cid(col_hex)
        pill = br.get("pill")
        pill_style = str(br.get("pill_style") or "pastel")
        arrow_kind = br.get("arrow") or "solid"
        ay1, ay2 = (y_top, y_bottom) if fc < tc else (y_bottom, y_top)
        y_lo, y_hi = min(ay1, ay2), max(ay1, ay2)

        if arrow_kind == "reversible":
            dx = 1.6
            elements.append(
                f'<arrow id="{_id()}" BoundingBox="{bx - dx - 2:.2f} {y_lo:.2f} {bx - dx + 2:.2f} {y_hi:.2f}" '
                f'Z="{_id()}" color="{c_idx}" FillType="None" ArrowheadHead="HalfLeft" ArrowheadType="Solid" '
                f'HeadSize="900" ArrowheadCenterSize="788" ArrowheadWidth="225" '
                f'Head3D="{bx - dx:.2f} {y_hi:.2f} 0" Tail3D="{bx - dx:.2f} {y_lo:.2f} 0" LineWidth="0.60" />'
            )
            elements.append(
                f'<arrow id="{_id()}" BoundingBox="{bx + dx - 2:.2f} {y_lo:.2f} {bx + dx + 2:.2f} {y_hi:.2f}" '
                f'Z="{_id()}" color="{c_idx}" FillType="None" ArrowheadHead="HalfLeft" ArrowheadType="Solid" '
                f'HeadSize="900" ArrowheadCenterSize="788" ArrowheadWidth="225" '
                f'Head3D="{bx + dx:.2f} {y_lo:.2f} 0" Tail3D="{bx + dx:.2f} {y_hi:.2f} 0" LineWidth="0.60" />'
            )
        elif arrow_kind != "none":
            ltype = ' LineType="Dashed"' if arrow_kind == "dashed" else ""
            elements.append(
                f'<arrow id="{_id()}" BoundingBox="{bx - 3.0:.2f} {y_lo:.2f} {bx + 3.0:.2f} {y_hi:.2f}" '
                f'Z="{_id()}" color="{c_idx}" FillType="None"{ltype} ArrowheadHead="Full" ArrowheadType="Solid" '
                f'HeadSize="950" ArrowheadCenterSize="831" ArrowheadWidth="238" '
                f'Head3D="{bx:.2f} {ay2:.2f} 0" Tail3D="{bx:.2f} {ay1:.2f} 0" LineWidth="0.60" />'
            )

        lbl = br.get("label")
        if lbl:
            norm_lbl = normalize_condition_text(str(lbl))
            lw = text_width(norm_lbl, style, bold=True)
            lx = bx if arrow_kind == "none" else (bx + lw / 2.0 + (12.0 if pill else 8.0))
            ly = mid_y + 3.2
            text_color_idx = c_idx
            if pill:
                if pill_style == "solid":
                    fill_hex = pill if isinstance(pill, str) else (col_hex or "#1A1A1A")
                    text_color_idx = 2
                else:
                    fill_hex = pill if isinstance(pill, str) else _soft_tint(col_hex or "#1F4E9E", 0.86)
                f_idx = _cid(fill_hex)
                px1 = lx - lw / 2.0 - 5.5
                px2 = lx + lw / 2.0 + 5.5
                py1 = ly - 9.8
                py2 = ly + 3.2
                elements.append(
                    f'<graphic id="{_id()}" BoundingBox="{px2:.2f} {py2:.2f} {px1:.2f} {py1:.2f}" '
                    f'Z="{_id()}" color="{f_idx}" GraphicType="Rectangle" FillType="Solid" '
                    f'RectangleType="RoundEdge Filled" CornerRadius="350" LineWidth="0.60" '
                    f'Center3D="{(px1 + px2) / 2:.2f} {(py1 + py2) / 2:.2f} 0" '
                    f'MajorAxisEnd3D="{px2:.2f} {(py1 + py2) / 2:.2f} 0" '
                    f'MinorAxisEnd3D="{(px1 + px2) / 2:.2f} {py2:.2f} 0" />'
                )
            runs_xml = build_formatted_s_xml(norm_lbl, font="3", size="10", color=str(text_color_idx))
            runs_xml = re.sub(r'face="(\d+)"', lambda m: f'face="{int(m.group(1)) | 1}"', runs_xml)
            elements.append(
                f'<t id="{_id()}" p="{lx:.2f} {ly:.2f}" '
                f'BoundingBox="{lx - lw / 2:.2f} {ly - 8.5:.2f} {lx + lw / 2:.2f} {ly + 1.8:.2f}" '
                f'Z="{_id()}" CaptionJustification="Center" Justification="Center" InterpretChemically="no">'
                f'{runs_xml}</t>'
            )

    return _wrap_cdxml_doc(elements, colors)


def draw_dual_cycle(brief: dict, output_path: str | None, render: bool) -> dict:
    """Draw two coupled catalytic cycles side-by-side with central transfer/redox bridges."""
    from ..cdxml_check import check_cdxml
    from ..cdxml_compose import content_box, merge_cdxml, parse_cdxml
    from ..publication.layout import style_settings, text_width
    from ..text_formatting import normalize_condition_text
    from .figure_draw import _failure, _png_destination, _render_png, draw_figure

    errors = _validate(brief)
    if errors:
        return _failure(errors, kind="dual_cycle")

    bridges = list(brief.get("bridges") or [])
    variant = brief.get("variant")
    if brief.get("coupling") is not None:
        coupling = str(brief["coupling"])
    elif variant == "tangent_badge":
        coupling = "tangent"
    else:
        coupling = "bridge"

    style = style_settings({})
    max_lbl_w = 0.0
    for br in bridges:
        for key in ("label", "sublabel"):
            if br.get(key):
                max_lbl_w = max(max_lbl_w, text_width(normalize_condition_text(str(br[key])), style, bold=(key == "label")))
    if brief.get("bridge_gap") is not None:
        bridge_gap = float(brief["bridge_gap"])
    elif variant == "stacked_vertical":
        bridge_gap = 46.0
    elif variant == "tangent_badge":
        bridge_gap = 0.0  # true zero-gap figure-8 kiss right behind the solid center SET badge
    elif coupling == "tangent":
        bridge_gap = max(16.0, max_lbl_w + 10.0)
    else:
        bridge_gap = max(56.0, max_lbl_w + 26.0)

    cycle_reports: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="dual-cycle-") as scratch:
        work = Path(scratch)
        cycle_paths: list[Path] = []
        cycle_sizes: list[tuple[float, float]] = []
        cycle_inners: list[dict] = []
        for idx, raw_cyc in enumerate(brief["cycles"]):
            inner = dict(raw_cyc)
            inner["kind"] = "scheme"
            inner.setdefault("layout", "catalytic-cycle")
            inner.setdefault("compact", True)
            if variant == "tangent_badge" and idx == 1:
                inner.setdefault("direction", "ccw")
                inner.setdefault("start_angle", -36)
            for inherited in ("style", "charges", "label_face"):
                if brief.get(inherited) is not None:
                    inner.setdefault(inherited, brief[inherited])
            cycle_inners.append(inner)
            cpath = work / f"cycle-{idx}.cdxml"
            rep = draw_figure(inner, output_path=str(cpath), render=False)
            if not rep.get("ok"):
                return _failure([f"Cycle {idx + 1}: {e}" for e in rep.get("errors", [])], kind="dual_cycle")
            cycle_reports.append(rep)
            cycle_paths.append(cpath)
            bx1, by1, bx2, by2 = content_box(list(parse_cdxml(str(cpath)).find("page")))
            cycle_sizes.append((bx2 - bx1, by2 - by1))

        (w0, h0), (w1, h1) = cycle_sizes
        # In tangent mode, read each cycle's EXACT circle geometry (cx, cy, r) from its main ring
        # arcs' Center3D/MajorAxisEnd3D so both circles align center-to-center and kiss at the
        # mathematical tangency point right behind the solid center SET badge.
        def _ring_x_and_y(cpath: Path) -> tuple[float, float, float, float, list[tuple[float, float, float, float]]]:
            root_c = parse_cdxml(str(cpath))
            page_c = root_c.find("page")
            bx1, by1, bx2, by2 = content_box(list(page_c))
            el_boxes = []
            by_center: dict[tuple[float, float], list[float]] = {}
            for el in page_c:
                bb = el.get("BoundingBox")
                if bb:
                    vals = [float(v) for v in bb.split()]
                    if len(vals) == 4 and el.tag != "arrow":
                        rx1, ry1 = min(vals[0], vals[2]) - bx1, min(vals[1], vals[3]) - by1
                        rx2, ry2 = max(vals[0], vals[2]) - bx1, max(vals[1], vals[3]) - by1
                        el_boxes.append((rx1, ry1, rx2, ry2))
                if el.tag == "arrow" and el.get("AngularSize") and el.get("Center3D") and el.get("MajorAxisEnd3D"):
                    if el.get("ArrowheadHead") in ("Full", "HalfLeft") or el.get("ArrowheadTail") in ("Full", "HalfLeft"):
                        c_pt = [float(v) for v in el.get("Center3D").split()[:2]]
                        m_pt = [float(v) for v in el.get("MajorAxisEnd3D").split()[:2]]
                        r_val = abs(m_pt[0] - c_pt[0])
                        if r_val >= 45.0:
                            key = (round(c_pt[0] - bx1, 1), round(c_pt[1] - by1, 1))
                            by_center.setdefault(key, []).append(r_val)
            if by_center:
                # Pick the true main cycle circle (most ring arcs, tie-break largest radius)
                (cx_l, cy_l), rs_l = max(by_center.items(), key=lambda kv: (len(kv[1]), max(kv[1])))
                r_l = max(rs_l)
                return cx_l - r_l, cy_l - r_l, cx_l + r_l, cy_l + r_l, el_boxes
            return 0.0, 0.0, bx2 - bx1, by2 - by1, el_boxes

        def _cycle_true_radius(cpath: Path) -> float:
            root_c = parse_cdxml(str(cpath))
            radii_c = []
            for el in root_c.iter("arrow"):
                if el.get("AngularSize") and el.get("Center3D") and el.get("MajorAxisEnd3D"):
                    if el.get("ArrowheadHead") in ("Full", "HalfLeft") or el.get("ArrowheadTail") in ("Full", "HalfLeft"):
                        c_pt = [float(v) for v in el.get("Center3D").split()[:2]]
                        m_pt = [float(v) for v in el.get("MajorAxisEnd3D").split()[:2]]
                        r_val = abs(m_pt[0] - c_pt[0])
                        if r_val >= 45.0:
                            radii_c.append(r_val)
            return max(radii_c) if radii_c else 0.0

        # In tangent coupling, match a smaller redox cycle's radius up to ~88% of the compact partner
        # cycle (capped at 96 pt) so both rings stay compact, balanced, and high-density.
        if coupling == "tangent":
            r0_m = _cycle_true_radius(cycle_paths[0])
            r1_m = _cycle_true_radius(cycle_paths[1])
            for idx_m, (r_me, r_other) in ((0, (r0_m, r1_m)), (1, (r1_m, r0_m))):
                if cycle_inners[idx_m].get("min_radius") is None and r_other > 0 and r_me < r_other * 0.84:
                    inner_m = dict(cycle_inners[idx_m])
                    inner_m["min_radius"] = round(min(r_other * 0.88, 96.0), 1)
                    cpath_m = work / f"cycle-{idx_m}-matched.cdxml"
                    rep_m = draw_figure(inner_m, output_path=str(cpath_m), render=False)
                    if rep_m.get("ok") and rep_m.get("checks_passed"):
                        cycle_reports[idx_m] = rep_m
                        cycle_paths[idx_m] = cpath_m
                        bx1_m, by1_m, bx2_m, by2_m = content_box(list(parse_cdxml(str(cpath_m)).find("page")))
                        cycle_sizes[idx_m] = (bx2_m - bx1_m, by2_m - by1_m)
                        (w0, h0), (w1, h1) = cycle_sizes

        if variant == "stacked_vertical":
            total_w = max(w0, w1)
            x0 = (total_w - w0) / 2.0
            x1 = (total_w - w1) / 2.0
            y0 = 0.0
            y1 = h0 + bridge_gap
            total_h = y1 + h1
            parts = [
                {"file": str(cycle_paths[0]), "at": [x0, y0], "anchor": "top-left"},
                {"file": str(cycle_paths[1]), "at": [x1, y1], "anchor": "top-left"},
            ]
            if bridges:
                br_cdxml = _build_vertical_bridges_cdxml(
                    x_center=total_w / 2.0,
                    y_top=h0 + 4.0,
                    y_bottom=y1 - 4.0,
                    bridges=bridges,
                )
                br_path = work / "bridges.cdxml"
                br_path.write_text(br_cdxml, encoding="utf-8")
                br_box = content_box(list(parse_cdxml(str(br_path)).find("page")))
                parts.append({"file": str(br_path), "at": [br_box[0], br_box[1]], "anchor": "top-left"})
        elif coupling == "tangent":
            a0x1, a0y1, a0x2, a0y2, boxes0 = _ring_x_and_y(cycle_paths[0])
            a1x1, a1y1, a1x2, a1y2, boxes1 = _ring_x_and_y(cycle_paths[1])
            # Vertically align the centers of the two ring circles
            cy0_local = (a0y1 + a0y2) / 2.0
            cy1_local = (a1y1 + a1y2) / 2.0
            top_align = max(cy0_local, cy1_local)
            y0 = top_align - cy0_local
            y1 = top_align - cy1_local
            # Target ring-to-ring gap of bridge_gap, clamped outward if any outer element of cycle 1 would hit cycle 0
            x1 = (a0x2 + bridge_gap) - a1x1
            for bx0 in boxes0:
                b0 = (bx0[0], bx0[1] + y0, bx0[2], bx0[3] + y0)
                for bx1 in boxes1:
                    b1y1, b1y2 = bx1[1] + y1, bx1[3] + y1
                    if b1y1 < b0[3] + 6.0 and b1y2 > b0[1] - 6.0:
                        min_x1 = (b0[2] + 8.0) - bx1[0]
                        if min_x1 > x1:
                            x1 = min_x1
            bridge_x_left = a0x2
            bridge_x_right = x1 + a1x1
            band_top = top_align - min(a0y2 - a0y1, a1y2 - a1y1) / 2.0
            band_h = min(a0y2 - a0y1, a1y2 - a1y1)
            total_w = max(w0, x1 + w1)
            total_h = max(y0 + h0, y1 + h1)
            parts = [
                {"file": str(cycle_paths[0]), "at": [0.0, y0], "anchor": "top-left"},
                {"file": str(cycle_paths[1]), "at": [x1, y1], "anchor": "top-left"},
            ]
            if bridges:
                br_cdxml = _build_bridges_cdxml(
                    x_left=bridge_x_left,
                    x_right=bridge_x_right,
                    y_top_band=band_top,
                    band_h=band_h,
                    bridges=bridges,
                    coupling=coupling,
                )
                br_path = work / "bridges.cdxml"
                br_path.write_text(br_cdxml, encoding="utf-8")
                br_box = content_box(list(parse_cdxml(str(br_path)).find("page")))
                parts.append({"file": str(br_path), "at": [br_box[0], br_box[1]], "anchor": "top-left"})
        else:
            total_h = max(h0, h1)
            y0 = (total_h - h0) / 2.0
            y1 = (total_h - h1) / 2.0
            x1 = w0 + bridge_gap
            total_w = x1 + w1
            bridge_x_left = w0 + 6.0
            bridge_x_right = x1 - 6.0
            band_top = max(y0, y1)
            band_h = min(h0, h1)
            parts = [
                {"file": str(cycle_paths[0]), "at": [0.0, y0], "anchor": "top-left"},
                {"file": str(cycle_paths[1]), "at": [x1, y1], "anchor": "top-left"},
            ]
            if bridges:
                br_cdxml = _build_bridges_cdxml(
                    x_left=bridge_x_left,
                    x_right=bridge_x_right,
                    y_top_band=band_top,
                    band_h=band_h,
                    bridges=bridges,
                    coupling=coupling,
                )
                br_path = work / "bridges.cdxml"
                br_path.write_text(br_cdxml, encoding="utf-8")
                br_box = content_box(list(parse_cdxml(str(br_path)).find("page")))
                parts.append({"file": str(br_path), "at": [br_box[0], br_box[1]], "anchor": "top-left"})
        if brief.get("title"):
            title_path = work / "title.cdxml"
            title_path.write_text(
                _build_text_part_cdxml([(str(brief["title"]), 11.0, "0", True)], total_w / 2.0, "Center"),
                encoding="utf-8",
            )
            parts.append({"file": str(title_path), "at": [total_w / 2.0, -14.0], "anchor": "bottom"})
        if brief.get("legend"):
            leg_path = work / "legend.cdxml"
            leg_path.write_text(
                _build_text_part_cdxml([(str(l), 9.0, "0", False) for l in brief["legend"]], 0.0, "Left"),
                encoding="utf-8",
            )
            parts.append({"file": str(leg_path), "at": [0.0, total_h + 14.0], "anchor": "top-left"})

        merged = merge_cdxml(parts, margin=14.0)
        target = artifact_safety.resolve_destination(
            source=None, output_path=output_path, tag="dual-cycle", suffix=".cdxml"
        )
        with artifact_safety.staging_file(target) as stage:
            stage.write_text(merged["cdxml"], encoding="utf-8", newline="")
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

    check = check_cdxml(str(target), palette=None, allow_sizes=(8, 9, 9.5, 11))
    all_matched = all((r.get("readback") or {}).get("status") == "matched" for r in cycle_reports)
    warnings = list(merged.get("warnings") or [])
    for idx, r in enumerate(cycle_reports, 1):
        for w in r.get("warnings") or []:
            warnings.append(f"Cycle {idx}: {w}")

    report = {
        "ok": True,
        "operation": "draw_figure",
        "kind": "dual_cycle",
        "output_path": str(target),
        "cycles": [
            {
                "index": idx,
                "readback": r.get("readback"),
                "checks_passed": r.get("checks_passed"),
                "warnings": r.get("warnings", []),
            }
            for idx, r in enumerate(cycle_reports)
        ],
        "bridges": bridges,
        "bridge_gap": round(bridge_gap, 1),
        "readback": {"status": "matched" if all_matched else "mismatch"},
        "check": {"errors": check["errors"], "warnings": check["warnings"]},
        "native": native,
        "checks_passed": all(r.get("checks_passed") for r in cycle_reports) and not check["errors"],
        "warnings": warnings,
    }
    return artifact_safety.with_artifacts(report, produced)
