"""House-rule check of a saved CDXML, without ChemDraw or RDKit.

Checks what a file can be held to mechanically: document settings (ACS Document 1996 by
default), fonts (Arial; CJK text in SimSun), text sizes, the colour palette, measured bond
lengths, broken id references and constructs ChemDraw is known to drop or render blank.
It does not judge the chemistry: a wrong ring size, a misplaced electron or two isomers
drawn alike pass this check and must be caught by looking at the native render.
"""
from __future__ import annotations

import math
import re
import statistics
from pathlib import Path
from typing import Any, Iterable, Mapping
from xml.etree import ElementTree as ET

from .cdxml_compose import ID_REFERENCES

PROFILES: dict[str, dict[str, Any]] = {
    'acs1996': {
        'settings': {'BondLength': 14.4, 'LineWidth': 0.6, 'BoldWidth': 2.0, 'HashSpacing': 2.5,
                     'MarginWidth': 1.6, 'LabelSize': 10.0, 'CaptionSize': 10.0, 'ChainAngle': 120.0},
        'latin_fonts': ('Arial',), 'cjk_fonts': ('SimSun',), 'text_size': 10.0, 'min_text_size': 6.0,
        # Grey marks a subordinate structure: a secondary product beside the main one in a scope.
        'palette': ('#000000', '#FFFFFF', '#FF6600', '#336699', '#808080'),
    },
}
_CJK = re.compile(r'[\u3000-\u303f\u3400-\u9fff\uff00-\uffef]')
_CJK_ONLY_PUNCT = re.compile(r'[\u3000-\u303f\uff00-\uffef]')
_COLOR_ATTRS = ('color', 'bgcolor', 'fgcolor')
_MARKUP_LEFT = re.compile(r'\{(i|b|bi|sub|sup):')
# Page size used when writing WidthPages/HeightPages (with room to spare), and the width per page
# beyond which a native render has been seen to wrap text (text at x = 537 pt on one page did not).
PAGE_WIDTH, PAGE_HEIGHT = 500.0, 650.0
WRAP_WIDTH = 600.0


def pages_needed(width, height):
    """WidthPages and HeightPages that keep a drawing of this size from wrapping its text."""
    import math
    return max(2, math.ceil(width / PAGE_WIDTH) + 1), max(2, math.ceil(height / PAGE_HEIGHT) + 1)


# ChemDraw's own SaveAs rounds root settings: 2.5 is written 2.49 and 1.6 as 1.59. An exact
# comparison reported every natively saved file, including ones ChemDraw wrote itself, so
# the signal was lost. 0.02 absorbs the rounding and keeps a real deviation visible.
SETTING_TOLERANCE = 0.02


def _issue(bucket, code, message, **extra):
    bucket.append({'code': code, 'message': message, **extra})


def _hex(rgb):
    return '#%02X%02X%02X' % tuple(max(0, min(255, round(v * 255))) for v in rgb)


def normalize_palette(palette: Iterable[str] | None | str):
    if palette is None:
        return None
    if isinstance(palette, str):
        from .publication.palettes import resolve_palette
        return resolve_palette(palette)['allowed']
    out = []
    for item in palette:
        text = str(item).strip()
        if re.fullmatch(r'#?[0-9a-fA-F]{6}', text):
            out.append('#' + text.lstrip('#').upper())
        else:
            raise ValueError(f'A palette colour is #RRGGBB, not {item!r}')
    return tuple(out)


def resolve_profile(profile: str) -> dict[str, Any]:
    """Return checker rules for ``acs1996``, any measurement preset, or any house style."""
    if profile in PROFILES:
        return PROFILES[profile]
    from .chemdraw.style_presets import STYLE_PRESETS, style_preset, style_preset_slug
    from .publication.house_styles import house_style, load_house_styles
    from .publication.palettes import resolve_palette

    house = None
    houses = load_house_styles()
    if profile in houses:
        house = house_style(profile)
        slug = house.base_preset
    else:
        try:
            slug = style_preset_slug(profile)
        except ValueError as exc:
            available = ', '.join(list(PROFILES) + sorted(STYLE_PRESETS) + sorted(houses))
            raise ValueError(f'Unknown profile {profile!r}; available: {available}') from exc

    preset = style_preset(slug)
    attrs = preset['attributes']
    settings = {
        'BondLength': float(attrs['BondLength']),
        'LineWidth': float(attrs['LineWidth']),
        'BoldWidth': float(attrs['BoldWidth']),
        'HashSpacing': float(attrs['HashSpacing']),
        'MarginWidth': float(attrs['MarginWidth']),
        'LabelSize': float(attrs['LabelSize']),
        'CaptionSize': float(attrs['CaptionSize']),
        'ChainAngle': float(attrs['ChainAngle']),
    }
    if house is not None:
        measured = house.measured or {}
        bond = settings['BondLength']
        line = measured.get('line_width_over_bond_length')
        if isinstance(line, (int, float)) and line > 0:
            settings['LineWidth'] = float(f'{min(max(float(line) * bond, 0.3), 3.0):.3g}')
        bold = measured.get('bold_width_over_bond_length')
        if isinstance(bold, (int, float)) and bold > 0:
            settings['BoldWidth'] = float(f'{min(max(min(float(bold), 0.18) * bond, 0.8), 6.0):.3g}')
        cap = measured.get('bond_length_over_cap_height')
        if isinstance(cap, (int, float)) and cap > 0:
            settings['LabelSize'] = float(f'{min(max(bond / float(cap) / 0.716, 6.0), 14.0):.3g}')

    latin_fonts: list[str] = []
    for role in ('label', 'caption'):
        fname = preset['fonts'][role][0]
        if fname not in latin_fonts:
            latin_fonts.append(fname)
    if 'Arial' not in latin_fonts and 'Helvetica' in latin_fonts:
        latin_fonts.append('Arial')

    pal = resolve_palette(house if house is not None else slug)
    caption_size = settings['CaptionSize']
    label_size = settings['LabelSize']
    extra_sizes = tuple(sorted({label_size, caption_size} - {caption_size}))
    return {
        'settings': settings,
        'latin_fonts': tuple(latin_fonts),
        'cjk_fonts': ('SimSun',),
        'text_size': caption_size,
        'extra_text_sizes': extra_sizes,
        'min_text_size': min(6.0, label_size, caption_size),
        'palette': pal['allowed'],
    }


def _run_markup(run) -> str:
    face = int(run.get('face', '0') or 0) & 96
    # 96 is ChemDraw's "formula" face (digits lowered), read here as plain text.
    return ('{sub:%s}' if face == 32 else '{sup:%s}' if face == 64 else '%s') % (run.text or '')


def _free_text_boxes(root) -> list[tuple[str, tuple[float, float, float, float]]]:
    """Estimated boxes of captions that are not atom labels (ChemDraw computes the real ones)."""
    from .scientific.canvas import caption_box
    # Atom labels and the text of native objects (TLC plates, stoichiometry grids) place themselves.
    atom_text = {id(t) for owner in ('fragment', 'objecttag') for item in root.iter(owner) for t in item.iter('t')}
    boxes = []
    for t in root.iter('t'):
        if id(t) in atom_text or not t.get('p'):
            continue
        runs = list(t.iter('s'))
        markup = ''.join(_run_markup(r) for r in runs)
        if not markup.strip():
            continue
        if t.get('BoundingBox'):  # ChemDraw wrote its own measurement when it saved the file
            v = [float(c) for c in t.get('BoundingBox').split()[:4]]
            boxes.append((markup, (min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3]))))
            continue
        x, y = (float(v) for v in t.get('p').split()[:2])
        if x == 0 and y == 0:  # a placeholder position (table cells are placed by their table)
            continue
        size = max((float(r.get('size', 10) or 10) for r in runs), default=10.0)
        boxes.append((markup, caption_box(x, y, markup, size, t.get('Justification', 'Left'))))
    return boxes


def _white_indices(root) -> set[str]:
    """Colour indices that are white: 1, and colour-table entries (numbered from 2) of 1 1 1."""
    white = {'1'}
    for k, color in enumerate(root.findall('./colortable/color'), start=2):
        if all(abs(float(color.get(c, 0)) - 1.0) < 1e-6 for c in 'rgb'):
            white.add(str(k))
    return white


def _strokes(root) -> list[tuple[tuple[float, float], tuple[float, float], int]]:
    """Straight pieces of the drawn lines, rectangles, straight arrows and curves, each with
    the position of its element in drawing order."""
    order = {id(el): k for k, el in enumerate(root.iter())}
    pieces = []
    for graphic in root.iter('graphic'):
        if not graphic.get('BoundingBox'):
            continue
        k = order[id(graphic)]
        v = [float(x) for x in graphic.get('BoundingBox').split()[:4]]
        if graphic.get('GraphicType') == 'Line':
            pieces.append(((v[0], v[1]), (v[2], v[3]), k))
        elif graphic.get('GraphicType') == 'Rectangle':
            corners = [(v[0], v[1]), (v[2], v[1]), (v[2], v[3]), (v[0], v[3])]
            pieces += [(a, b, k) for a, b in zip(corners, corners[1:] + corners[:1])]
    for arrow in root.iter('arrow'):
        if arrow.get('Head3D') and arrow.get('Tail3D') and not arrow.get('Center3D'):
            head = tuple(float(x) for x in arrow.get('Head3D').split()[:2])
            tail = tuple(float(x) for x in arrow.get('Tail3D').split()[:2])
            pieces.append((tail, head, order[id(arrow)]))
    for curve in root.iter('curve'):
        k = order[id(curve)]
        v = _curve_floats(curve)
        pts = list(zip(v[0::2], v[1::2]))
        # CurvePoints are (in-handle, anchor, out-handle) triples: one cubic Bezier per pair of anchors.
        triples = [pts[i:i + 3] for i in range(0, len(pts) - 2, 3)]
        for (_, a, out), (into, b, _) in zip(triples, triples[1:]):
            samples = [tuple((1 - u) ** 3 * a[i] + 3 * (1 - u) ** 2 * u * out[i] + 3 * (1 - u) * u * u * into[i]
                             + u ** 3 * b[i] for i in (0, 1)) for u in (n / 8 for n in range(9))]
            pieces += [(p, q, k) for p, q in zip(samples, samples[1:])]
    return pieces


def _knockouts(root) -> list[tuple[tuple[float, float, float, float], int]]:
    """Opaque filled patches (white knockouts or solid filled rectangle badges) and their drawing order."""
    order = {id(el): k for k, el in enumerate(root.iter())}
    white = _white_indices(root)
    patches = []
    for el in root.iter():
        is_white_solid = el.tag in ('curve', 'graphic') and el.get('FillType') == 'Solid' and el.get('color', '0') in white
        is_filled_badge = (
            (el.tag == 'graphic' and el.get('GraphicType') == 'Rectangle' and 'Filled' in (el.get('RectangleType') or ''))
            or (el.tag == 'curve' and el.get('Closed') == 'yes' and el.get('FillType') == 'Solid' and el.get('LineType') == 'None')
        )
        if not (is_white_solid or is_filled_badge):
            continue
        if el.tag == 'curve':
            v = _curve_floats(el)
            xs, ys = v[0::2], v[1::2]
            if not xs:
                continue
            box = (min(xs), min(ys), max(xs), max(ys))
        elif el.get('BoundingBox'):
            v = [float(x) for x in el.get('BoundingBox').split()[:4]]
            box = (min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3]))
        else:
            continue
        patches.append((box, order[id(el)]))
    return patches


def _crosses(a, b, box) -> bool:
    """Whether the segment a-b enters ``box`` (Liang-Barsky)."""
    x0, y0, x1, y1 = box
    if x1 <= x0 or y1 <= y0:
        return False
    dx, dy = b[0] - a[0], b[1] - a[1]
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, a[0] - x0), (dx, x1 - a[0]), (-dy, a[1] - y0), (dy, y1 - a[1])):
        if p == 0:
            if q < 0:
                return False
            continue
        r = q / p
        if p < 0:
            t0 = max(t0, r)
        else:
            t1 = min(t1, r)
        if t0 > t1:
            return False
    return True


def text_over_ink(source, inset: float = 1.0) -> list[str]:
    """Captions (not atom labels) that a line, arrow, curve or another caption runs through.

    A line drawn before a white filled patch that covers the caption does not count. Text
    boxes are estimated from the font metrics ChemDraw uses for Arial and SimSun, so a
    graze within ``inset`` points of a box edge is not counted.
    """
    if hasattr(source, 'iter'):
        root = source
    else:
        text = str(source)
        if not text.lstrip().startswith('<'):
            text = Path(text).read_text(encoding='utf-8-sig')
        body = re.sub(r'^\s*<\?xml[^>]*\?>', '', text, count=1)
        root = ET.fromstring(re.sub(r'<!DOCTYPE[^>]*>', '', body, count=1).encode('utf-8'))
    boxes = _free_text_boxes(root)
    pieces = _strokes(root)
    patches = _knockouts(root)
    found = []
    for markup, (x0, y0, x1, y1) in boxes:
        inner = (x0 + inset, y0 + inset, x1 - inset, y1 - inset)
        # A stroke drawn before a white patch that covers the caption is hidden by it.
        covers = [k for (px0, py0, px1, py1), k in patches
                  if px0 <= x0 + inset and py0 <= y0 + inset and px1 >= x1 - inset and py1 >= y1 - inset]
        hidden = max(covers, default=-1)
        if any(order > hidden and _crosses(a, b, inner) for a, b, order in pieces):
            found.append(f'a line runs through {markup!r}')
    # Two captions' boxes include room for sub- and superscripts that seldom meet the other
    # line's glyphs, so tight leading (lines 1.04 sizes apart) is allowed.
    for i, (ma, a) in enumerate(boxes):
        for mb, b in boxes[i + 1:]:
            if min(a[2], b[2]) - max(a[0], b[0]) > inset and min(a[3], b[3]) - max(a[1], b[1]) > 1.5 * inset:
                found.append(f'{ma!r} overlaps {mb!r}')
    return found


def _point3(value: str | None) -> tuple[float, float] | None:
    parts = (value or '').split()
    return (float(parts[0]), float(parts[1])) if len(parts) >= 2 else None


def _curved_arrows(root) -> list[tuple[str, list[tuple[float, float]]]]:
    """Curved arrows sampled from their source to the end that carries the head.

    An arc arrow runs from Tail3D anticlockwise on the page through AngularSize degrees (as
    ChemDraw writes it); a curve with an arrowhead is a chain of cubic Beziers.
    """
    found = []
    for arrow in root.iter('arrow'):
        centre, tail = _point3(arrow.get('Center3D')), _point3(arrow.get('Tail3D'))
        if not arrow.get('AngularSize') or centre is None or tail is None:
            continue
        r = math.dist(centre, tail)
        start = math.atan2(-(tail[1] - centre[1]), tail[0] - centre[0])
        sweep = math.radians(float(arrow.get('AngularSize')))
        pts = [(centre[0] + r * math.cos(start + sweep * k / 24), centre[1] - r * math.sin(start + sweep * k / 24))
               for k in range(25)]
        if arrow.get('ArrowheadHead', 'None') == 'None':
            pts.reverse()
        found.append((f'<arrow id="{arrow.get("id")}">', pts))
    for curve in root.iter('curve'):
        heads = [curve.get(end, 'None') != 'None' for end in ('ArrowheadHead', 'ArrowheadTail')]
        if not any(heads):
            continue
        v = _curve_floats(curve)
        pts3 = list(zip(v[0::2], v[1::2]))
        triples = [pts3[i:i + 3] for i in range(0, len(pts3) - 2, 3)]
        pts = []
        for (_, a, out), (into, b, _) in zip(triples, triples[1:]):
            pts += [tuple((1 - u) ** 3 * a[i] + 3 * (1 - u) ** 2 * u * out[i] + 3 * (1 - u) * u * u * into[i]
                          + u ** 3 * b[i] for i in (0, 1)) for u in (n / 12 for n in range(13))]
        if len(pts) < 2:
            continue
        if not heads[0]:
            pts.reverse()
        found.append((f'<curve id="{curve.get("id")}">', pts))
    return found


def _segment_gap(p, q, a, b) -> float:
    """Shortest distance between the segments p-q and a-b."""
    def to_segment(c, s, t):
        dx, dy = t[0] - s[0], t[1] - s[1]
        length = dx * dx + dy * dy
        u = 0.0 if not length else max(0.0, min(1.0, ((c[0] - s[0]) * dx + (c[1] - s[1]) * dy) / length))
        return math.hypot(c[0] - s[0] - u * dx, c[1] - s[1] - u * dy)

    def turn(o, s, t):
        return (t[0] - s[0]) * (o[1] - s[1]) - (t[1] - s[1]) * (o[0] - s[0])
    if turn(a, p, q) * turn(b, p, q) < 0 and turn(p, a, b) * turn(q, a, b) < 0:
        return 0.0
    return min(to_segment(p, a, b), to_segment(q, a, b), to_segment(a, p, q), to_segment(b, p, q))


def arrows_collide(source) -> list[str]:
    """Pairs of curved arrows whose heads come within 6 pt or whose bodies within 3 pt.

    The first fifth of each arrow, from its tail, is left out: two arrows may leave one atom.
    Headless catalytic-cycle merge connectors (ArrowheadHead="None" and ArrowheadTail="None")
    join their parent cycle arc at one endpoint by design; their merge tip (last fifth) is left
    out when checking against the arc they meet, while true mid-body crossings still report.
    """
    root = source if hasattr(source, 'iter') else ET.fromstring(
        re.sub(r'<!DOCTYPE[^>]*>', '', re.sub(r'^\s*<\?xml[^>]*\?>', '', str(source), count=1), count=1).encode('utf-8'))
    headless_names = {
        f'<arrow id="{a.get("id")}">'
        for a in root.iter('arrow')
        if a.get('ArrowheadHead', 'None') == 'None' and a.get('ArrowheadTail', 'None') == 'None'
    }
    half_centers = {
        f'<arrow id="{a.get("id")}">': _point3(a.get('Center3D'))
        for a in root.iter('arrow')
        if a.get('AngularSize') and a.get('Center3D')
        and (a.get('ArrowheadHead') in ('HalfLeft', 'HalfRight') or a.get('ArrowheadTail') in ('HalfLeft', 'HalfRight'))
    }
    el_order = {f'<arrow id="{a.get("id")}">': k for k, a in enumerate(root.iter()) if a.tag == 'arrow'}
    el_order.update({f'<curve id="{c.get("id")}">': k for k, c in enumerate(root.iter()) if c.tag == 'curve'})
    badge_patches = _knockouts(root)

    def _hidden_under_badge(pt: tuple[float, float], ord_a: int, ord_b: int, pad: float = 2.0) -> bool:
        top_arrow = max(ord_a, ord_b)
        return any(
            k_ord > top_arrow and bx0 - pad <= pt[0] <= bx1 + pad and by0 - pad <= pt[1] <= by1 + pad
            for (bx0, by0, bx1, by1), k_ord in badge_patches
        )

    arc_geom = {}
    for a in root.iter('arrow'):
        if a.get('AngularSize') and a.get('Center3D') and a.get('Tail3D'):
            c_pt = _point3(a.get('Center3D'))
            t_pt = _point3(a.get('Tail3D'))
            if c_pt and t_pt:
                arc_geom[f'<arrow id="{a.get("id")}">'] = (c_pt, math.dist(c_pt, t_pt))

    def _is_tangent_kiss_pair(name_a: str, name_b: str, ord_a: int, ord_b: int, pt: tuple[float, float]) -> bool:
        """Two externally tangent arcs whose centers lie on opposite sides of their contact point
        (two kissing catalytic cycles, or a paired side-conversion arc kissing a cycle arc)."""
        ga, gb = arc_geom.get(name_a), arc_geom.get(name_b)
        if not ga or not gb:
            return False
        (ca, ra), (cb, rb) = ga, gb
        dist_c = math.dist(ca, cb)
        # Pure external tangency (non-penetrating kiss from opposite sides) or badge-masked kiss
        if max(ra, rb) >= 45.0:
            if dist_c >= (ra + rb) - 6.0:
                return True
            if dist_c >= (ra + rb) - 18.0 and _hidden_under_badge(pt, ord_a, ord_b, pad=24.0):
                return True
        return False

    arrows = _curved_arrows(root)
    found = []
    for i, (name_a, a) in enumerate(arrows):
        a_headless = name_a in headless_names
        ord_a = el_order.get(name_a, -1)
        for name_b, b in arrows[i + 1:]:
            b_headless = name_b in headless_names
            ord_b = el_order.get(name_b, -1)
            # Concentric reversible equilibrium cycle-arc pairs intentionally run 3 pt apart around one center.
            if name_a in half_centers and name_b in half_centers and math.dist(half_centers[name_a], half_centers[name_b]) < 1.0:
                continue
            if not a_headless and not b_headless and math.dist(a[-1], b[-1]) < 6.0:
                found.append(f'{name_a} and {name_b} point at the same spot')
                continue
            ra = a[len(a) // 5: len(a) - len(a) // 5] if a_headless else a[len(a) // 5:]
            rb = b[len(b) // 5: len(b) - len(b) // 5] if b_headless else b[len(b) // 5:]
            if any(
                _segment_gap(p, q, r, t) < 3.0
                and not _hidden_under_badge(((p[0] + q[0] + r[0] + t[0]) / 4.0, (p[1] + q[1] + r[1] + t[1]) / 4.0), ord_a, ord_b)
                and not _is_tangent_kiss_pair(name_a, name_b, ord_a, ord_b, ((p[0] + q[0] + r[0] + t[0]) / 4.0, (p[1] + q[1] + r[1] + t[1]) / 4.0))
                for p, q in zip(ra, ra[1:]) for r, t in zip(rb, rb[1:])
            ):
                found.append(f'{name_a} and {name_b} run into each other')
    return found


def _overlay_outlines(root) -> list[tuple[str, list[tuple[float, float]]]]:
    """Dashed outlines with no arrowhead and no fill, sampled as ChemDraw draws them.

    ChemDraw draws a cubic segment between consecutive (in, anchor, out) triples; the way back
    from the last anchor to the first is drawn only when the curve is closed (CurveType bit 1
    or Closed="yes"), so an open curve keeps its gap here too.
    """
    found = []
    for curve in root.iter('curve'):
        flags = int(curve.get('CurveType', '0') or 0) if (curve.get('CurveType') or '0').isdigit() else 0
        dashed = curve.get('LineType') == 'Dashed' or flags & 2
        if not dashed or curve.get('FillType') \
                or any(curve.get(end, 'None') != 'None' for end in ('ArrowheadHead', 'ArrowheadTail')):
            continue
        v = _curve_floats(curve)
        pts = list(zip(v[0::2], v[1::2]))
        triples = [pts[i:i + 3] for i in range(0, len(pts) - 2, 3)]
        if len(triples) < 2:
            continue
        closed = flags & 1 or curve.get('Closed') == 'yes'
        ring = []
        for (_, a, out), (into, b, _) in zip(triples, triples[1:] + (triples[:1] if closed else [])):
            ring += [tuple((1 - u) ** 3 * a[i] + 3 * (1 - u) ** 2 * u * out[i] + 3 * (1 - u) * u * u * into[i]
                           + u ** 3 * b[i] for i in (0, 1)) for u in (n / 8 for n in range(8))]
        found.append((f'<curve id="{curve.get("id")}">', ring + [triples[0][1] if closed else triples[-1][1]]))
    return found


def overlays_collide(source) -> list[str]:
    """Arrows within 3 pt of a dashed overlay (the gap ``arrows_collide`` allows between two
    arrows) and captions that the overlay's line runs through."""
    root = source if hasattr(source, 'iter') else ET.fromstring(
        re.sub(r'<!DOCTYPE[^>]*>', '', re.sub(r'^\s*<\?xml[^>]*\?>', '', str(source), count=1), count=1).encode('utf-8'))
    outlines = _overlay_outlines(root)
    if not outlines:
        return []
    arrows = [(f'<arrow id="{a.get("id")}">', [_point3(a.get('Tail3D')), _point3(a.get('Head3D'))])
              for a in root.iter('arrow')
              if a.get('Head3D') and a.get('Tail3D') and not a.get('Center3D')]
    arrows += _curved_arrows(root)
    captions = _free_text_boxes(root)
    found = []
    for name, ring in outlines:
        pieces = list(zip(ring, ring[1:]))
        for arrow, path in arrows:
            if any(_segment_gap(p, q, a, b) < 3.0 for p, q in zip(path, path[1:]) for a, b in pieces):
                found.append(f'{arrow} runs into the overlay {name}')
        for markup, (x0, y0, x1, y1) in captions:
            if any(_crosses(a, b, (x0 + 1.0, y0 + 1.0, x1 - 1.0, y1 - 1.0)) for a, b in pieces):
                found.append(f'{markup!r} sits on the overlay {name}')
    return found


def check_cdxml(source, *, profile: str = 'acs1996', palette: Iterable[str] | None | str = 'profile',
                allow_sizes: Iterable[float] = (), bond_tolerance: float = 0.03,
                ignore: Iterable[str] = ()) -> dict[str, Any]:
    """Check one CDXML file or text. Returns ``{"ok", "errors", "warnings", "summary"}``.

    ``palette`` is ``"profile"`` (the profile's colours), ``None`` (any colour) or a list of
    ``#RRGGBB``. ``allow_sizes`` lists text sizes accepted besides the profile's. ``ignore``
    drops issue codes (``bond_length`` for a Newman projection, whose template draws 24 pt
    bonds on purpose). Errors are things ChemDraw would drop, misdraw or that break the house
    rules; warnings need a look.
    """
    rules = resolve_profile(profile)
    allowed = rules['palette'] if palette == 'profile' else normalize_palette(palette)
    errors: list[dict] = []
    warnings: list[dict] = []
    text = str(source)
    path = None
    if not text.lstrip().startswith('<'):
        path = Path(text)
        text = path.read_text(encoding='utf-8-sig')
    declaration = re.match(r'\s*<\?xml[^>]*encoding=["\']([^"\']+)["\']', text)
    if declaration and declaration.group(1).lower() == 'utf8':
        _issue(errors, 'xml_encoding', 'The XML declaration says "utf8"; ChemDraw needs "UTF-8" and fails to open the file')
    try:
        body = re.sub(r'^\s*<\?xml[^>]*\?>', '', text, count=1)      # the declaration was read above
        root = ET.fromstring(re.sub(r'<!DOCTYPE[^>]*>', '', body, count=1).encode('utf-8'))
    except ET.ParseError as exc:
        return {'ok': False, 'file': str(path) if path else None, 'profile': profile,
                'errors': [{'code': 'not_xml', 'message': f'Not well-formed XML: {exc}'}], 'warnings': [], 'summary': {}}
    if root.tag != 'CDXML':
        return {'ok': False, 'file': str(path) if path else None, 'profile': profile,
                'errors': [{'code': 'not_cdxml', 'message': f'The root element is <{root.tag}>, not <CDXML>'}],
                'warnings': [], 'summary': {}}

    # ---- document settings
    accepted = {rules['text_size'], *rules.get('extra_text_sizes', ()), *(float(v) for v in allow_sizes)}
    for name, expected in rules['settings'].items():
        value = root.get(name)
        if value is None:
            _issue(warnings, 'setting_missing', f'{name} is not set (expected {expected:g})', setting=name)
        elif abs(float(value) - expected) > SETTING_TOLERANCE:
            if name == 'CaptionSize' and any(abs(float(value) - s) <= SETTING_TOLERANCE for s in accepted):
                continue
            _issue(errors, 'setting', f'{name} is {value}, expected {expected:g}', setting=name, found=value)

    # ---- fonts and text
    fonts = {}
    fonttable = root.find('fonttable')
    if fonttable is not None:
        fonts = {font.get('id'): font.get('name') for font in fonttable.findall('font')}
    for attr in ('LabelFont', 'CaptionFont'):
        value = root.get(attr)
        if value is not None and fonts.get(value) not in rules['latin_fonts']:
            _issue(errors, 'font', f'{attr} is {fonts.get(value, "font " + value)}, expected {rules["latin_fonts"][0]}')
    sizes: dict[float, int] = {}
    default_font = root.get('CaptionFont') or root.get('LabelFont')
    for run in root.iter('s'):
        content = run.text or ''
        if not content.strip():
            continue
        font = fonts.get(run.get('font', default_font))
        has_cjk = bool(_CJK.search(content))
        latin = _CJK.sub('', content).strip()
        if _MARKUP_LEFT.search(content):
            _issue(errors, 'unresolved_markup', f'"{content[:20]}" still contains markup such as {{sub:..}}; it would '
                                                'print literally')
        if has_cjk and re.search(r'[A-Za-z0-9]', latin):
            _issue(errors, 'mixed_script_run', f'"{content[:12]}" mixes Chinese and Latin in one run; split it so the '
                                               'Chinese is SimSun and the rest Arial')
        if has_cjk and font not in rules['cjk_fonts']:
            _issue(errors, 'cjk_font', f'Chinese text "{content[:12]}" is in {font or "an undefined font"}; it must be '
                                       f'{rules["cjk_fonts"][0]} or ChemDraw draws boxes')
        elif latin and font in rules['cjk_fonts'] and not has_cjk:
            _issue(warnings, 'latin_in_cjk_font', f'"{content[:12]}" is set in {font}; Latin text belongs in '
                                                  f'{rules["latin_fonts"][0]}')
        elif not has_cjk and font is not None and font not in rules['latin_fonts'] and font != 'Symbol':
            _issue(errors, 'font', f'"{content[:12]}" is in {font}, expected {rules["latin_fonts"][0]}')
        elif font is None:
            _issue(errors, 'font_undefined', f'"{content[:12]}" uses a font id that is not in the font table')
        size = float(run.get('size', root.get('CaptionSize', rules['text_size'])))
        sizes[size] = sizes.get(size, 0) + 1
    accepted = {rules['text_size'], *rules.get('extra_text_sizes', ()), *(float(v) for v in allow_sizes)}
    for size, count in sorted(sizes.items()):
        if size < rules['min_text_size']:
            _issue(errors, 'text_too_small', f'{count} text run(s) at {size:g} pt are below the {rules["min_text_size"]:g} pt minimum')
        elif size not in accepted:
            _issue(warnings, 'text_size', f'{count} text run(s) at {size:g} pt (the house size is {rules["text_size"]:g} pt)',
                   size=size)

    # ---- colours
    table = {0: '#000000', 1: '#FFFFFF'}
    colortable = root.find('colortable')
    if colortable is not None:
        for i, color in enumerate(colortable.findall('color'), start=2):
            table[i] = _hex([float(color.get(k, '0')) for k in 'rgb'])
    used: dict[str, int] = {}
    for node in root.iter():
        if node.tag in ('CDXML', 'color'):
            continue
        for attr in _COLOR_ATTRS:
            value = node.get(attr)
            if value is None or not value.isdigit():
                continue
            index = int(value)
            if index not in table:
                _issue(errors, 'color_index', f'<{node.tag}> uses colour index {index}, which is not in the colour table')
                continue
            used[table[index]] = used.get(table[index], 0) + 1
    if allowed is not None:
        for color, count in sorted(used.items()):
            if color not in allowed:
                _issue(errors, 'palette', f'{color} is used {count} time(s) but the palette is {", ".join(allowed)}',
                       color=color)

    # ---- ids and references
    ids: dict[str, int] = {}
    for node in root.iter():
        if node.get('id') is not None and node.tag != 'font':      # font ids are their own namespace
            ids[node.get('id')] = ids.get(node.get('id'), 0) + 1
    for value, count in ids.items():
        if count > 1 and value != '0':
            _issue(errors, 'duplicate_id', f'id {value} is used by {count} objects')
    for node in root.iter():
        for attr in ID_REFERENCES:
            value = node.get(attr)
            if value is None:
                continue
            missing = [token for token in value.split() if token != '0' and token not in ids]
            if missing:
                _issue(errors, 'dangling_reference', f'<{node.tag} id="{node.get("id")}"> {attr} refers to missing '
                                                     f'object(s) {" ".join(missing)}')

    # ---- constructs ChemDraw drops or renders blank
    _check_curves(root, errors, warnings, bond_length=rules['settings']['BondLength'])
    _check_native_graphics_and_marks(root, errors, warnings)
    for arrow in root.iter('arrow'):
        if arrow.get('ArrowheadHead') == 'None' and arrow.get('ArrowheadTail') in (None, 'None'):
            continue
        try:
            head = float(arrow.get('HeadSize', '1000'))
            centre = float(arrow.get('ArrowheadCenterSize', head * 0.875))
            width = float(arrow.get('ArrowheadWidth', head * 0.25))
        except ValueError:
            continue
        # Half heads keep the same proportions (ChemDraw writes them at 600/525/150).
        if abs(centre - 0.875 * head) > 1.5 or abs(width - 0.25 * head) > 1.5:
            _issue(warnings, 'arrowhead_ratio', f'<arrow id="{arrow.get("id")}"> head {head:g}/{centre:g}/{width:g} '
                                                'is not the house 1 : 0.875 : 0.25 shape')
    for line_width in {n.get('LineWidth') for n in root.iter() if n.tag != 'CDXML' and n.get('LineWidth')}:
        if abs(float(line_width) - rules['settings']['LineWidth']) > 1e-6:
            _issue(warnings, 'line_width', f'Some objects set LineWidth {line_width} (the house width is '
                                           f'{rules["settings"]["LineWidth"]:g})')
    lengths = []
    fragments = 0
    for fragment in root.iter('fragment'):
        fragments += 1
        nodes = {n.get('id'): n for n in fragment.findall('n')}
        bonds = fragment.findall('b')
        positions = {}
        for nid, node in nodes.items():
            if node.get('p'):
                positions[nid] = tuple(float(v) for v in node.get('p').split()[:2])
        for bond in bonds:
            a, b = positions.get(bond.get('B')), positions.get(bond.get('E'))
            if a and b and nodes[bond.get('B')].get('NodeType') is None and nodes[bond.get('E')].get('NodeType') is None:
                lengths.append(math.dist(a, b))
        visible = bool(bonds) or any(n.find('t') is not None or n.get('Element') not in (None, '6')
                                     or n.get('NodeType') for n in nodes.values())
        if nodes and not visible:
            _issue(errors, 'blank_structure', f'<fragment id="{fragment.get("id")}"> is a lone carbon with no label '
                                              'and no bonds: it renders as nothing; write the hydrogens explicitly')
        elif len(nodes) == 2 and len(bonds) == 1:
            bare = [n for n in nodes.values() if n.find('t') is None and n.get('Element') in (None, '6')
                    and not n.get('NodeType')]
            # A line ending at a labelled atom reads as a methyl halide (CH3-Br), which is
            # the skeletal convention — quiet. Both ends unlabelled is a bare line that
            # identifies nothing, and that is what the warning is for.
            if len(bare) == 2:
                _issue(warnings, 'bare_terminal_carbon',
                       f'<fragment id="{fragment.get("id")}"> is a two-atom molecule with no label at either end: '
                       'it renders as a bare line that identifies nothing; label an end (CH3, H2C)')
    # ---- the page: coordinates outside it, and drawings wider than its pages (text wraps)
    page = root.find('page')
    if page is not None and page.get('Width') and page.get('Height'):
        width, height = float(page.get('Width')), float(page.get('Height'))
        outside = 0
        right = 0.0
        for node in root.iter():
            for attr in ('p', 'Head3D', 'Tail3D'):
                if node.get(attr):
                    x, y = (float(v) for v in node.get(attr).split()[:2])
                    right = max(right, x)
                    if not (-1 <= x <= width + 1 and -1 <= y <= height + 1):
                        outside += 1
        if outside:
            _issue(warnings, 'outside_page', f'{outside} object position(s) lie outside the {width:.0f} x {height:.0f} pt page')
        pages = float(page.get('WidthPages', '1'))
        if right > pages * WRAP_WIDTH:
            need = pages_needed(width, height)
            _issue(warnings, 'text_may_wrap', f'the drawing reaches x = {right:.0f} pt but the page is {pages:g} page(s) '
                                              f'wide; ChemDraw may wrap text there (set WidthPages="{need[0]}")')
    collided = arrows_collide(root)
    if collided:
        _issue(warnings, 'arrows_collide', f'{len(collided)} pair(s) of curved arrows meet: ' + '; '.join(collided[:5]),
               cases=collided)
    blocked = overlays_collide(root)
    if blocked:
        _issue(warnings, 'overlay_collides', f'{len(blocked)} arrow(s) or caption(s) meet a dashed overlay: '
               + '; '.join(blocked[:5]), cases=blocked)
    crowded = text_over_ink(root)
    if crowded:
        _issue(warnings, 'text_over_ink', f'{len(crowded)} caption(s) sit on other ink: ' + '; '.join(crowded[:5]),
               cases=crowded)
    summary: dict[str, Any] = {'fragments': fragments, 'colors': used, 'text_sizes': {f'{k:g}': v for k, v in sizes.items()}}
    if lengths:
        median = statistics.median(lengths)
        summary['median_bond_length'] = round(median, 2)
        expected = rules['settings']['BondLength']
        if abs(median - expected) / expected > bond_tolerance:
            _issue(errors, 'bond_length', f'The median drawn bond is {median:.2f} pt, expected {expected:g} pt')
        outliers = sum(1 for length in lengths if abs(length - median) / median > 0.25)
        if outliers:
            _issue(warnings, 'bond_length_spread', f'{outliers} of {len(lengths)} bonds differ from the median by more '
                                                   'than 25% (normal for chairs, cages and Newman projections)')
    skipped = {str(code) for code in ignore}
    errors = [e for e in errors if e['code'] not in skipped]
    warnings = [w for w in warnings if w['code'] not in skipped]
    return {'ok': not errors, 'file': str(path) if path else None, 'profile': profile, 'errors': errors,
            'warnings': warnings, 'summary': summary,
            'not_checked': 'chemical correctness (ring sizes, electron counts, stereo, identity): inspect the native render'}


# ---- curve universal encoding and curved mechanism-arrow rules
# CDXML CurveType bitmask (kCDXProp_Curve_Type):
#   1 Closed, 2 Dashed, 4 Bold, 8 ArrowAtEnd (full), 16 ArrowAtStart (full),
#   32 HalfArrowAtEnd (fishhook), 64 HalfArrowAtStart (fishhook),
#   128 Filled (Solid), 256 Shaded, 512 Doubled.
_CURVE_TYPE_CLOSED = 1
_CURVE_TYPE_ARROW_HEAD_FULL = 8
_CURVE_TYPE_ARROW_TAIL_FULL = 16
_CURVE_TYPE_ARROW_HEAD_HALF = 32
_CURVE_TYPE_ARROW_TAIL_HALF = 64
_CURVE_TYPE_FILLED = 128
_CURVE_TYPE_SHADED = 256
_CURVE_TYPE_VALID_MASK = 0x03FF
_CURVE_HEAD_ARROW_BITS = _CURVE_TYPE_ARROW_HEAD_FULL | _CURVE_TYPE_ARROW_HEAD_HALF
_CURVE_TAIL_ARROW_BITS = _CURVE_TYPE_ARROW_TAIL_FULL | _CURVE_TYPE_ARROW_TAIL_HALF
_CURVE_ARROW_BITS = _CURVE_HEAD_ARROW_BITS | _CURVE_TAIL_ARROW_BITS

_CURVE_CLOSED_VALUES = frozenset({'yes', 'no'})
_CURVE_FILL_VALUES = frozenset({'None', 'Solid', 'Shaded', 'Faded', 'Unspecified'})
_CURVE_ARROWHEAD_VALUES = frozenset({'None', 'Full', 'HalfLeft', 'HalfRight'})
_CURVE_ARROWHEAD_TYPE_VALUES = frozenset({'Solid', 'Hollow', 'Angle'})
_CURVE_ACTIVE_HEADS = frozenset({'Full', 'HalfLeft', 'HalfRight'})


def _curve_floats(curve) -> list[float]:
    """Parse CurvePoints as finite floats; return [] on missing or malformed coordinates."""
    tokens = (curve.get('CurvePoints') or '').split()
    if not tokens:
        return []
    out: list[float] = []
    for token in tokens:
        try:
            val = float(token)
        except ValueError:
            return []
        if not math.isfinite(val):
            return []
        out.append(val)
    return out


def _fragment_anchors(root) -> list[tuple[float, float]]:
    """Atom positions and bond midpoints of every <fragment> in the document."""
    anchors: list[tuple[float, float]] = []
    for fragment in root.iter('fragment'):
        pos: dict[str, tuple[float, float]] = {}
        for node in fragment.findall('n'):
            raw = node.get('p')
            if not raw:
                continue
            parts = raw.split()
            if len(parts) < 2:
                continue
            try:
                xy = (float(parts[0]), float(parts[1]))
            except ValueError:
                continue
            if math.isfinite(xy[0]) and math.isfinite(xy[1]):
                pos[node.get('id') or ''] = xy
                anchors.append(xy)
        for bond in fragment.findall('b'):
            a = pos.get(bond.get('B') or '')
            b = pos.get(bond.get('E') or '')
            if a and b:
                anchors.append(((a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5))
    return anchors


def _point_to_line_distance(pt: tuple[float, float], a: tuple[float, float], b: tuple[float, float]) -> float:
    """Perpendicular distance from ``pt`` to the segment ``a``-``b``."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    length = math.hypot(dx, dy)
    if length < 1e-9:
        return math.dist(pt, a)
    return abs(dy * (pt[0] - a[0]) - dx * (pt[1] - a[1])) / length


def _classify_arrow_curve(
    curve,
    triples: list[list[tuple[float, float]]],
    flags: int | None,
    head_active: bool,
    tail_active: bool,
    anchors: list[tuple[float, float]],
    bond_length: float,
) -> dict[str, Any]:
    """Identify whether an arrowhead <curve> is a confirmed curved mechanism arrow,
    an ambiguous candidate with insufficient mechanism evidence, or non-mechanism."""
    open_unfilled = (
        curve.get('Closed') != 'yes'
        and curve.get('FillType') in (None, 'None')
        and not (flags is not None and (flags & (_CURVE_TYPE_CLOSED | _CURVE_TYPE_FILLED | _CURVE_TYPE_SHADED)))
    )
    single_ended = head_active != tail_active
    n_triples = len(triples)
    start_pt, end_pt = triples[0][1], triples[-1][1]
    max_handle_offset = max(
        max(math.dist(triple[0], triple[1]), math.dist(triple[2], triple[1]))
        for triple in triples
    )
    interior_pts = [pt for triple in triples for pt in triple]
    chord_sag = max((_point_to_line_distance(pt, start_pt, end_pt) for pt in interior_pts), default=0.0)
    is_curved = chord_sag > 0.5 or max_handle_offset > 0.5
    is_polyline_like = n_triples > 2 and max_handle_offset <= 0.1

    if not open_unfilled or not single_ended:
        return {
            'kind': 'non_mechanism',
            'evidence': 'non_mechanism',
            'n_triples': n_triples,
            'is_curved': is_curved,
            'is_polyline_like': is_polyline_like,
            'd_start': None,
            'd_end': None,
        }

    anchor_radius = max(14.0, 1.15 * bond_length)
    d_start = min((math.dist(start_pt, a) for a in anchors), default=None)
    d_end = min((math.dist(end_pt, a) for a in anchors), default=None)
    both_anchored = (
        d_start is not None
        and d_end is not None
        and d_start <= anchor_radius
        and d_end <= anchor_radius
    )
    evidence = 'confirmed' if both_anchored else 'insufficient'
    return {
        'kind': 'mechanism_arrow',
        'evidence': evidence,
        'n_triples': n_triples,
        'is_curved': is_curved,
        'is_polyline_like': is_polyline_like,
        'd_start': d_start,
        'd_end': d_end,
        'anchor_radius': anchor_radius,
    }


def _expected_arrow_curve_type(head: str | None, tail: str | None) -> int:
    expected = 0
    if head == 'Full':
        expected |= _CURVE_TYPE_ARROW_HEAD_FULL
    elif head in ('HalfLeft', 'HalfRight'):
        expected |= _CURVE_TYPE_ARROW_HEAD_HALF
    if tail == 'Full':
        expected |= _CURVE_TYPE_ARROW_TAIL_FULL
    elif tail in ('HalfLeft', 'HalfRight'):
        expected |= _CURVE_TYPE_ARROW_TAIL_HALF
    return expected


def _check_curves(root, errors: list[dict], warnings: list[dict], *, bond_length: float) -> None:
    """Universal <curve> encoding checks plus curved mechanism-arrow rules with
    warning downgrade when mechanism context evidence is insufficient."""
    raw_bl = root.get('BondLength')
    try:
        effective_bl = float(raw_bl) if raw_bl is not None else float(bond_length)
        if not math.isfinite(effective_bl) or effective_bl <= 0:
            effective_bl = float(bond_length)
    except ValueError:
        effective_bl = float(bond_length)

    anchors: list[tuple[float, float]] | None = None

    for curve in root.iter('curve'):
        cid = curve.get('id')
        tag = f'<curve id="{cid}">'

        # ---- 1. Universal <curve> encoding hard checks (all <curve> elements)
        raw_points = (curve.get('CurvePoints') or '').split()
        coords = _curve_floats(curve)
        if not raw_points or len(coords) != len(raw_points):
            _issue(errors, 'curve_points',
                   f'{tag} has missing, non-numeric, or non-finite CurvePoints; ChemDraw drops invalid curves',
                   curve_id=cid)
            continue
        # One triple (handle, point, handle) is six numbers and is the smallest curve
        # ChemDraw draws; Clipware stationery is full of them and they render (deleting
        # 13 of them from a native apparatus drawing changed 9k pixels). Only a count
        # that is not a whole number of triples is dropped.
        if len(coords) % 6 or len(coords) < 6:
            _issue(errors, 'curve_points',
                   f'{tag} has {len(coords) // 2} points; ChemDraw needs whole (handle, point, handle) triples '
                   'and silently drops other curves',
                   curve_id=cid)
            continue

        pts = list(zip(coords[0::2], coords[1::2]))
        triples = [pts[i:i + 3] for i in range(0, len(pts), 3)]

        # Validate CurveType bitmask when present
        ct_raw = curve.get('CurveType')
        flags: int | None = None
        ct_valid = True
        if ct_raw is not None:
            stripped = ct_raw.strip()
            if not re.fullmatch(r'\d+', stripped):
                ct_valid = False
                _issue(errors, 'curve_type_invalid',
                       f'{tag} has non-integer CurveType={ct_raw!r}; expected a non-negative bitmask integer',
                       curve_id=cid, found=ct_raw)
            else:
                flags = int(stripped)
                bad_bits = flags & ~_CURVE_TYPE_VALID_MASK
                exclusive_conflict = (
                    ((flags & _CURVE_TYPE_ARROW_HEAD_FULL) and (flags & _CURVE_TYPE_ARROW_HEAD_HALF))
                    or ((flags & _CURVE_TYPE_ARROW_TAIL_FULL) and (flags & _CURVE_TYPE_ARROW_TAIL_HALF))
                    or ((flags & _CURVE_TYPE_FILLED) and (flags & _CURVE_TYPE_SHADED))
                )
                if bad_bits or exclusive_conflict:
                    ct_valid = False
                    _issue(errors, 'curve_type_invalid',
                           f'{tag} has invalid CurveType={flags} bitmask (unknown or mutually exclusive flags)',
                           curve_id=cid, found=ct_raw)

        # Validate known enum attributes on <curve>
        closed = curve.get('Closed')
        fill = curve.get('FillType')
        head = curve.get('ArrowheadHead')
        tail = curve.get('ArrowheadTail')
        head_type = curve.get('ArrowheadType')
        for attr_name, attr_val, allowed_vals in (
            ('Closed', closed, _CURVE_CLOSED_VALUES),
            ('FillType', fill, _CURVE_FILL_VALUES),
            ('ArrowheadHead', head, _CURVE_ARROWHEAD_VALUES),
            ('ArrowheadTail', tail, _CURVE_ARROWHEAD_VALUES),
            ('ArrowheadType', head_type, _CURVE_ARROWHEAD_TYPE_VALUES),
        ):
            if attr_val is not None and attr_val not in allowed_vals:
                _issue(errors, 'curve_attr_invalid',
                       f'{tag} sets {attr_name}={attr_val!r}, expected one of {", ".join(sorted(allowed_vals))}',
                       curve_id=cid, attribute=attr_name, found=attr_val)

        head_active = (head in _CURVE_ACTIVE_HEADS) or bool(ct_valid and flags is not None and (flags & _CURVE_HEAD_ARROW_BITS))
        tail_active = (tail in _CURVE_ACTIVE_HEADS) or bool(ct_valid and flags is not None and (flags & _CURVE_TAIL_ARROW_BITS))
        has_arrow = head_active or tail_active

        # Hard bitmask vs explicit attribute contradictions
        if ct_valid and flags is not None:
            conflicts: list[str] = []
            if closed == 'yes' and not (flags & _CURVE_TYPE_CLOSED):
                conflicts.append('Closed="yes" requires CurveType bit 1')
            elif closed == 'no' and (flags & _CURVE_TYPE_CLOSED):
                conflicts.append('Closed="no" conflicts with CurveType closed bit 1')
            if fill == 'Solid' and not (flags & _CURVE_TYPE_FILLED):
                conflicts.append('FillType="Solid" requires CurveType bit 128')
            elif fill == 'Shaded' and not (flags & _CURVE_TYPE_SHADED):
                conflicts.append('FillType="Shaded" requires CurveType bit 256')
            elif fill == 'None' and (flags & (_CURVE_TYPE_FILLED | _CURVE_TYPE_SHADED)):
                conflicts.append('FillType="None" conflicts with CurveType fill bits 128/256')
            if head == 'Full' and not (flags & _CURVE_TYPE_ARROW_HEAD_FULL):
                conflicts.append('ArrowheadHead="Full" requires CurveType bit 8')
            elif head in ('HalfLeft', 'HalfRight') and not (flags & _CURVE_TYPE_ARROW_HEAD_HALF):
                conflicts.append(f'ArrowheadHead="{head}" requires CurveType bit 32')
            elif head == 'None' and (flags & _CURVE_HEAD_ARROW_BITS):
                conflicts.append('ArrowheadHead="None" conflicts with CurveType head-arrow bits 8/32')
            if tail == 'Full' and not (flags & _CURVE_TYPE_ARROW_TAIL_FULL):
                conflicts.append('ArrowheadTail="Full" requires CurveType bit 16')
            elif tail in ('HalfLeft', 'HalfRight') and not (flags & _CURVE_TYPE_ARROW_TAIL_HALF):
                conflicts.append(f'ArrowheadTail="{tail}" requires CurveType bit 64')
            elif tail == 'None' and (flags & _CURVE_TAIL_ARROW_BITS):
                conflicts.append('ArrowheadTail="None" conflicts with CurveType tail-arrow bits 16/64')
            if conflicts:
                _issue(errors, 'curve_type_conflict',
                       f'{tag} CurveType={flags} contradicts explicit attributes: ' + '; '.join(conflicts),
                       curve_id=cid, curve_type=flags, conflicts=conflicts)

        # A non-arrow (or closed/filled) curve that states Closed or FillType without CurveType
        # is dropped from ChemDraw's native render. Unfilled open arrowhead curves (FillType="None"
        # without Closed) are opened by ChemDraw and handled under mechanism-arrow rules below.
        if ct_raw is None and (
            closed is not None
            or (fill is not None and not (has_arrow and fill == 'None'))
        ):
            _issue(errors, 'curve_type_missing',
                   f'{tag} sets Closed/FillType without CurveType; ChemDraw drops such a curve from the native render',
                   curve_id=cid)

        if not has_arrow:
            continue

        # Universal geometry hard check for any arrowhead curve: must span at least one segment.
        if len(triples) < 2:
            _issue(errors, 'curve_points',
                   f'{tag} carries an arrowhead but has only {len(triples)} triple; at least 2 triples (12 numbers) '
                   'are required to form a Bezier segment',
                   curve_id=cid)
            continue
        span = max(math.dist(pts[0], pt) for pt in pts[1:])
        if span < 1e-3:
            _issue(errors, 'curve_points',
                   f'{tag} carries an arrowhead but all CurvePoints collapse to one spot (zero-length curve)',
                   curve_id=cid)
            continue

        # Check explicit arrowhead proportions on <curve> if provided
        if any(curve.get(k) is not None for k in ('HeadSize', 'ArrowheadCenterSize', 'ArrowheadWidth')):
            try:
                h_size = float(curve.get('HeadSize', '1000'))
                c_size = float(curve.get('ArrowheadCenterSize', h_size * 0.875))
                w_size = float(curve.get('ArrowheadWidth', h_size * 0.25))
            except ValueError:
                pass
            else:
                if abs(c_size - 0.875 * h_size) > 1.5 or abs(w_size - 0.25 * h_size) > 1.5:
                    _issue(warnings, 'arrowhead_ratio',
                           f'{tag} head {h_size:g}/{c_size:g}/{w_size:g} is not the house 1 : 0.875 : 0.25 shape',
                           curve_id=cid)

        # ---- 2. Curved mechanism-arrow identification & evidence-based rule grading
        if anchors is None:
            anchors = _fragment_anchors(root)
        info = _classify_arrow_curve(curve, triples, flags if ct_valid else None,
                                     head_active, tail_active, anchors, effective_bl)
        if info['kind'] != 'mechanism_arrow':
            continue

        evidence = info['evidence']
        n_triples = info['n_triples']

        # Missing CurveType on an open unfilled arrowhead curve: warn with expected native bitmask
        # (ChemDraw 26 opens legacy FillType="None" arrowhead curves and assigns CurveType="8",
        # so keep this non-fatal to avoid false rejections while flagging missing native metadata).
        if ct_raw is None:
            expected_ct = _expected_arrow_curve_type(head, tail)
            _issue(warnings, 'mechanism_arrow_curve_type_missing',
                   f'{tag} omits CurveType on a curved arrow (set CurveType="{expected_ct}" so ChemDraw keeps '
                   'native editable Bezier handles)',
                   curve_id=cid, evidence=evidence, expected_curve_type=str(expected_ct))
        elif ct_valid and flags is not None:
            if (flags & _CURVE_HEAD_ARROW_BITS) and head is None:
                _issue(warnings, 'curve_arrowhead_attr_missing',
                       f'{tag} sets CurveType={flags} head-arrow bit without explicit ArrowheadHead attribute',
                       curve_id=cid, evidence=evidence)
            if (flags & _CURVE_TAIL_ARROW_BITS) and tail is None:
                _issue(warnings, 'curve_arrowhead_attr_missing',
                       f'{tag} sets CurveType={flags} tail-arrow bit without explicit ArrowheadTail attribute',
                       curve_id=cid, evidence=evidence)
            if flags & ~_CURVE_ARROW_BITS:
                _issue(warnings, 'mechanism_arrow_style',
                       f'{tag} uses CurveType={flags} with non-standard styling bits on a curved mechanism arrow '
                       '(standard native values are 8 for 2e- or 32 for 1e- fishhook)',
                       curve_id=cid, evidence=evidence, curve_type=flags)

        # Multi-segment polyline masquerading as a curved mechanism arrow:
        # Hard error when confirmed by molecular anchor proximity; downgraded to warning when
        # mechanism context evidence is insufficient (e.g., no fragments or unanchored diagram curve).
        if n_triples > 4 or info['is_polyline_like']:
            if evidence == 'confirmed':
                _issue(errors, 'mechanism_arrow_polyline',
                       f'{tag} is a {n_triples}-anchor polyline used as a curved mechanism arrow; use a native '
                       '2-triple (12-number) cubic Bezier with CurveType="8" or "32"',
                       curve_id=cid, evidence=evidence, triples=n_triples)
            else:
                _issue(warnings, 'mechanism_arrow_polyline',
                       f'{tag} has {n_triples} anchors with an arrowhead (downgraded to warning: insufficient '
                       'molecular anchor evidence to confirm a curved mechanism arrow)',
                       curve_id=cid, evidence=evidence, downgraded_from='error', triples=n_triples)
        elif n_triples > 2:
            _issue(warnings, 'mechanism_arrow_segments',
                   f'{tag} uses {n_triples} Bezier triples instead of the standard single-segment (2-triple / '
                   '12-number) curved mechanism arrow',
                   curve_id=cid, evidence=evidence, triples=n_triples)
        elif not info['is_curved']:
            _issue(warnings, 'mechanism_arrow_flat',
                   f'{tag} has collapsed Bezier handles (straight path); use <arrow> for straight arrows or '
                   'offset handles for a curved mechanism arrow',
                   curve_id=cid, evidence=evidence)


def _point_to_segment_distance(pt: tuple[float, float], a: tuple[float, float], b: tuple[float, float]) -> float:
    """Euclidean distance from ``pt`` to the finite segment ``a``-``b``."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    l2 = dx * dx + dy * dy
    if l2 < 1e-12:
        return math.dist(pt, a)
    t = max(0.0, min(1.0, ((pt[0] - a[0]) * dx + (pt[1] - a[1]) * dy) / l2))
    return math.dist(pt, (a[0] + t * dx, a[1] + t * dy))


def _check_native_graphics_and_marks(root, errors: list[dict], warnings: list[dict]) -> None:
    """Textbook-figure native object & mark geometry gates (P0-2, P1-1, Redline #4):
    - Vertical brackets with unequal x coordinates tilt in ChemDraw.
    - Tiny decorative <graphic GraphicType="Oval"> (radius <= 2.0 pt, unfilled) are dropped by ChemDraw.
    - Free-standing Symbol marks must keep clearance to bonds (>= r+0.6), captions (>= r+1.5), and other marks.
    """
    bond_segments: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for frag in root.iter('fragment'):
        pos: dict[str, tuple[float, float]] = {}
        for n in frag.findall('n'):
            if n.get('p'):
                parts = n.get('p').split()
                if len(parts) >= 2:
                    try:
                        pos[n.get('id') or ''] = (float(parts[0]), float(parts[1]))
                    except ValueError:
                        pass
        for b in frag.findall('b'):
            pa, pb = pos.get(b.get('B') or ''), pos.get(b.get('E') or '')
            if pa and pb:
                bond_segments.append((pa, pb))

    symbol_marks: list[tuple[str, tuple[float, float], float]] = []
    for g in root.iter('graphic'):
        gid = g.get('id') or '?'
        gtype = g.get('GraphicType') or ''
        bb_raw = (g.get('BoundingBox') or '').split()
        bb: list[float] = []
        if len(bb_raw) >= 4:
            try:
                bb = [float(v) for v in bb_raw[:4]]
            except ValueError:
                bb = []

        if gtype == 'Bracket' and len(bb) == 4:
            dx, dy = abs(bb[0] - bb[2]), abs(bb[1] - bb[3])
            if dx > 0.5 and dy > 0.5:
                _issue(
                    errors,
                    'bracket_slanted',
                    f'<graphic id="{gid}"> Bracket BoundingBox has unequal x ({bb[0]:g} vs {bb[2]:g}) '
                    'and unequal y: ChemDraw renders it slanted instead of vertical',
                    graphic_id=gid,
                )
        elif gtype == 'Oval' and len(bb) == 4:
            rx = abs(bb[2] - bb[0]) * 0.5
            ry = abs(bb[3] - bb[1]) * 0.5
            r = max(rx, ry)
            oval_type = g.get('OvalType') or ''
            # Small decorative circles (radius <= 2.0 pt) used as radical/electron dots are dropped by ChemDraw.
            # Large ovals (orbital lobes, atom halos) are excluded.
            if r <= 2.0 and 'Filled' not in oval_type:
                _issue(
                    errors,
                    'decorative_oval_mark',
                    f'<graphic id="{gid}"> small Oval (r={r:.2f} pt, OvalType={oval_type!r}) is dropped by native '
                    'ChemDraw; use <n Radical="Doublet"> or GraphicType="Symbol"',
                    graphic_id=gid,
                    radius=round(r, 2),
                )
        elif gtype == 'Symbol' and len(bb) == 4:
            cx, cy = (bb[0] + bb[2]) * 0.5, (bb[1] + bb[3]) * 0.5
            r = max(abs(bb[2] - bb[0]), abs(bb[3] - bb[1])) * 0.5
            if 0.0 < r <= 4.0:
                symbol_marks.append((gid, (cx, cy), r))

    # Mark-to-bond and mark-to-mark clearance warnings (P1-1)
    for idx, (gid, center, r) in enumerate(symbol_marks):
        for pa, pb in bond_segments:
            d = _point_to_segment_distance(center, pa, pb)
            if d < r + 0.6:
                _issue(
                    warnings,
                    'mark_bond_clearance',
                    f'<graphic id="{gid}"> Symbol mark sits {d:.2f} pt from a bond (min {r + 0.6:.2f} pt)',
                    graphic_id=gid,
                    distance=round(d, 2),
                )
                break
        for gid2, center2, r2 in symbol_marks[idx + 1:]:
            d_mm = math.dist(center, center2)
            if d_mm < r + r2:
                _issue(
                    warnings,
                    'mark_overlap',
                    f'<graphic id="{gid}"> and <graphic id="{gid2}"> Symbol marks overlap ({d_mm:.2f} pt apart)',
                    graphic_ids=[gid, gid2],
                    distance=round(d_mm, 2),
                )

    # Native curved <arrow AngularSize=...> geometry gates (textbook arrow-standard §3):
    # - AngularSize > 180 deg loops back on itself (hard error)
    # - Very tight (< 45 deg) or overly wide (> 150 deg) short electron-pushing arcs warn
    for arrow in root.iter('arrow'):
        ang_raw = arrow.get('AngularSize')
        if not ang_raw:
            continue
        aid = arrow.get('id') or '?'
        try:
            ang = abs(float(ang_raw))
        except ValueError:
            _issue(errors, 'arc_angle_invalid', f'<arrow id="{aid}"> has non-numeric AngularSize={ang_raw!r}', arrow_id=aid)
            continue
        if ang > 180.0 + 1e-3:
            _issue(
                errors,
                'arc_angle_over_180',
                f'<arrow id="{aid}"> has AngularSize={ang:.1f} deg (> 180 deg loops back on itself)',
                arrow_id=aid,
                angular_size=round(ang, 2),
            )
            continue
        if arrow.get('Head3D') and arrow.get('Tail3D'):
            try:
                h_pt = tuple(float(v) for v in arrow.get('Head3D').split()[:2])
                t_pt = tuple(float(v) for v in arrow.get('Tail3D').split()[:2])
                chord = math.dist(h_pt, t_pt)
                c_raw = arrow.get('Center3D')
                arc_radius = math.dist(tuple(float(v) for v in c_raw.split()[:2]), t_pt) if c_raw else 0.0
            except ValueError:
                chord = 999.0
                arc_radius = 999.0
            # Only apply electron-pushing arc sweep guidance to short molecular-scale arcs (not large catalytic-cycle ring arcs)
            if chord <= 70.0 and arc_radius <= 50.0 and (ang > 155.0 or ang < 35.0):
                _issue(
                    warnings,
                    'arc_angle_range',
                    f'<arrow id="{aid}"> short curved arrow has AngularSize={ang:.1f} deg (recommended 90-150 deg)',
                    arrow_id=aid,
                    angular_size=round(ang, 2),
                )
