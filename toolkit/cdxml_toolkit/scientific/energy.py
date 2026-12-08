"""Energy diagrams: reaction energy profiles, enthalpy cycles and Jablonski diagrams.

Each builder takes a JSON-like spec, writes one editable CDXML and returns a report. The
report carries what the drawing implies (barriers, overall change, step sums) and every
inconsistency found, so a figure cannot silently contradict its own numbers.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Mapping

from .canvas import BLACK, BLUE, ORANGE, SERIES_COLORS, Canvas, plain, resolve_color, text_width
from .common import number

DAGGER = '‡'
MINUS = '−'


def _fmt(value, pattern='{:g}'):
    """A number for a caption, with a true minus sign."""
    return pattern.format(value).replace('-', MINUS)


def _energy(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f'{name} needs a numeric energy')
    return number(value, name, -1e9, 1e9)


def _result(canvas, output, report, margin=12.0):
    saved, xml = canvas.write(output, margin)
    report['warnings'] = list(dict.fromkeys(report.get('warnings', [])))
    return {'output_path': saved, 'cdxml': xml, **report}


def _save_text(text, output):
    """Publish CDXML text the way :meth:`Drawing.save` does (never over an existing file)."""
    from ..mcp_runtime import artifact_safety
    target = artifact_safety.resolve_destination(source=None, output_path=str(output), tag='scientific', suffix='.cdxml')
    with artifact_safety.staging_file(target) as stage:
        Path(stage).write_text(text, encoding='utf-8')
        artifact_safety.publish_file(stage, target)
    return str(target)


# ---------------------------------------------------------------------------- energy profile
def _kinds(points, name):
    """Classify each stationary point; reject a transition state that is not a maximum."""
    warnings = []
    for i, pt in enumerate(points):
        left = points[i - 1]['energy'] if i else None
        right = points[i + 1]['energy'] if i + 1 < len(points) else None
        peak = left is not None and right is not None and pt['energy'] > left and pt['energy'] > right
        # A truncated disfavored pathway may terminate (or start) at a high-energy transition state.
        terminal_peak = (
            (left is not None and right is None and pt['energy'] > left)
            or (left is None and right is not None and pt['energy'] > right)
        )
        kind = pt.get('kind')
        if kind is None:
            pt['kind'] = 'ts' if peak else 'minimum'
        elif kind == 'ts':
            if not (peak or terminal_peak):
                raise ValueError(
                    f'{name}: {pt["name"]} is marked as a transition state but is not higher than its '
                    'neighbours; a transition state is an energy maximum along the reaction coordinate')
        elif kind in ('minimum', 'intermediate', 'reactant', 'product'):
            pt['kind'] = 'minimum'
            if peak:
                warnings.append(f'{name}: {pt["name"]} is drawn as a minimum but lies above both neighbours '
                                '(set "kind": "ts" if it is a transition state)')
        else:
            raise ValueError(f'{name}: unknown kind {kind!r} for {pt["name"]}')
    return warnings


_UNIT_MARKUP = {'kj/mol': 'kJ mol{sup:\u22121}', 'kcal/mol': 'kcal mol{sup:\u22121}', 'ev': 'eV',
                'kj mol-1': 'kJ mol{sup:\u22121}', 'kcal mol-1': 'kcal mol{sup:\u22121}'}
# Keys of the species-list format that only tuned its fixed layout; this builder places text itself.
_LEGACY_LAYOUT_KEYS = {'unit_width', 'energy_height', 'curve_width', 'bars', 'bar_width', 'tail', 'y_tick_decimals',
                       'label_layout', 'max_width', 'annotation_color', 'unit_markup'}


def _energy_axis_label(symbol, unit, style):
    """'{i:E} (kJ mol{sup:-1})' from an energy symbol such as E, G or \u0394G and a unit."""
    symbol = str(symbol or 'E')
    head = '\u0394' if symbol.startswith(('\u0394', 'Delta')) else ''
    letter = symbol[1:] if symbol.startswith('\u0394') else symbol[5:] if symbol.startswith('Delta') else symbol
    text = f'{head}{{i:{letter}}}' if letter else head
    if not unit:
        return text
    unit_text = _UNIT_MARKUP.get(str(unit).strip().lower(), str(unit))
    return f'{text} / ({unit_text})' if style == 'slash' else f'{text} ({unit_text})'


def from_species_spec(spec: Mapping[str, Any]) -> tuple[dict[str, Any], list[str]]:
    """Translate the species-list energy-profile format into this builder's pathway format.

    That format lists ``species`` (``id``, ``energy``, ``label``, ``ts``, ``x``,
    ``label_position``, ``show_value``, ``structure``), ``pathways`` (``nodes``: species ids)
    and ``annotations`` (``type: gap``, ``from``, ``to``, ``label`` with ``{value}``, ``x``,
    ``heads``), with ``reference``, ``decimals``, ``show_plus``, ``value_brackets``,
    ``label_face``, ``energy_symbol``, ``y_label_style`` and ``ts_marker`` at the top. Returns
    the translated spec and the layout keys that were dropped.
    """
    ignored = sorted(k for k in spec if k in _LEGACY_LAYOUT_KEYS)
    species = spec.get('species')
    if not isinstance(species, list) or len(species) < 2:
        raise ValueError('"species" needs at least two entries')
    by_id = {}
    for i, item in enumerate(species):
        sid = str(item.get('id', ''))
        if not sid or sid in by_id:
            raise ValueError(f'species {i + 1}: id missing or repeated')
        by_id[sid] = dict(item, _order=i)
    base = 0.0
    if spec.get('reference') is not None:
        ref = str(spec['reference'])
        if ref not in by_id:
            raise ValueError(f'reference {ref!r} is not a species id')
        base = float(by_id[ref]['energy'])
    xs = {sid: float(item['x']) if item.get('x') is not None else float(item['_order']) for sid, item in by_id.items()}
    x0, x1 = min(xs.values()), max(xs.values())
    span = (x1 - x0) or 1.0

    def frac(value):
        return (float(value) - x0) / span

    decimals = int(spec.get('decimals', 1))
    sign = '+' if spec.get('show_plus') else ''
    value_format = '{:%s.%df}' % (sign, decimals)
    raw_paths = spec.get('pathways') or [{'nodes': [s['id'] for s in species]}]
    pathways = []
    for k, raw in enumerate(raw_paths):
        nodes = [str(n) for n in raw.get('nodes', [])]
        if len(nodes) < 2 or any(n not in by_id for n in nodes):
            raise ValueError(f'pathway {k + 1}: "nodes" must list at least two species ids')
        points = []
        for n in nodes:
            item = by_id[n]
            label = str(item.get('label', n))
            side = item.get('label_position')
            if side == 'none':
                label = ''
            point = {'id': n, 'label': label, 'energy': float(item['energy']) - base, 'x': frac(xs[n]),
                     'kind': 'ts' if item.get('ts') else 'minimum'}
            if side in ('above', 'below'):
                point['label_side'] = side
            if item.get('show_value') is not None:
                point['show_value'] = bool(item['show_value'])
            if item.get('structure') is not None:
                point['structure'] = item['structure']
            ignored += [f'species.{key}' for key in ('dx', 'dy', 'color', 'value') if key in item]
            points.append(point)
        path = {'points': points}
        for key in ('label', 'color', 'dashed'):
            if raw.get(key) is not None:
                path[key] = raw[key]
        ignored += [f'pathways.{key}' for key in ('width', 'label_x', 'label_position', 'label_dy') if key in raw]
        pathways.append(path)
    arrows = []
    for k, note in enumerate(spec.get('annotations') or []):
        if note.get('type', 'gap') != 'gap':
            raise ValueError(f'annotation {k + 1}: only "gap" annotations exist')
        src, dst = str(note.get('from')), str(note.get('to'))
        if src not in by_id or dst not in by_id:
            raise ValueError(f'annotation {k + 1}: from/to must be species ids')
        owner = next((i for i, path in enumerate(pathways) if {src, dst} <= {pt['id'] for pt in path['points']}), None)
        if owner is None:
            raise ValueError(f'annotation {k + 1}: no pathway contains both {src} and {dst}')
        delta = float(by_id[dst]['energy']) - float(by_id[src]['energy'])
        label = note.get('label')
        if label is not None and '{value}' in str(label):
            label = str(label).replace('{value}', _fmt(delta, value_format))
        heads = str(note.get('heads', 'both'))
        if heads == 'from':
            src, dst, heads = dst, src, 'to'
        arrow = {'from': src, 'to': dst, 'pathway': owner, 'heads': heads}
        if label is not None:
            arrow['label'] = label
        if note.get('color') is not None:
            arrow['color'] = note['color']
        if note.get('x') is not None:
            arrow['x'] = frac(xs[str(note['x'])]) if str(note['x']) in by_id else frac(note['x'])
        ignored += [f'annotations.{key}' for key in ('side', 'at', 'ref', 'label_dx', 'label_dy') if key in note]
        arrows.append(arrow)
    style = spec.get('y_label_style', 'paren')
    out = {'style': spec.get('style', 'smooth'), 'pathways': pathways, 'arrows': arrows,
           'show_values': spec.get('show_values', True), 'value_format': value_format,
           'value_brackets': bool(spec.get('value_brackets', False)),
           'ts_marker': spec.get('ts_marker', 'none') == 'dagger',
           'label_bold': spec.get('label_face', 'bold') == 'bold',
           'y_label': spec.get('y_label') or _energy_axis_label(spec.get('energy_symbol', 'E'), spec.get('unit'), style),
           'x_label': spec.get('x_label', 'Reaction coordinate'), 'unit': spec.get('unit')}
    if spec.get('y_ticks'):
        out['y_ticks'] = True
    return out, sorted(set(ignored))


def _visible_frag_box(frag_el) -> tuple[float, float, float, float]:
    """Tight bounding box of a CDXML <fragment>, ignoring hidden internal atoms inside
    collapsed NodeType='Fragment' abbreviation superatoms."""
    xs: list[float] = []
    ys: list[float] = []
    for n in frag_el.findall("n"):
        p = n.get("p")
        if p:
            parts = p.split()
            if len(parts) >= 2:
                xs.append(float(parts[0]))
                ys.append(float(parts[1]))
        t = n.find("t")
        if t is not None and t.get("BoundingBox"):
            b = [float(v) for v in t.get("BoundingBox").split()]
            if len(b) == 4:
                xs.extend((b[0], b[2]))
                ys.extend((b[1], b[3]))
    if not xs:
        return (0.0, 0.0, 20.0, 20.0)
    return (min(xs), min(ys), max(xs), max(ys))


def _wrap_ts_bracket(cdxml_text: str) -> str:
    """Wrap the first <fragment> in native ChemDraw square TS brackets with superscript ‡."""
    from ..cdxml_compose import parse_cdxml

    root = parse_cdxml(cdxml_text)
    page = root.find("page")
    frag = page.find("fragment") if page is not None else None
    if page is None or frag is None:
        return cdxml_text
    x1, y1, x2, y2 = _visible_frag_box(frag)
    pad_x, pad_y = 6.0, 5.0
    bx1, by1, bx2, by2 = x1 - pad_x, y1 - pad_y, x2 + pad_x, y2 + pad_y
    used_ids = {int(el.get("id")) for el in root.iter() if (el.get("id") or "").isdigit()}
    nid = max(used_ids, default=1000)

    def _nid() -> str:
        nonlocal nid
        nid += 1
        return str(nid)

    node_ids = [n.get("id") for n in frag.findall("n") if n.get("id")]
    g_left, g_right, bg_id, ba1, ba2, t_id = _nid(), _nid(), _nid(), _nid(), _nid(), _nid()
    bracket_xml = (
        f'<graphic id="{g_left}" BoundingBox="{bx1:.2f} {by2:.2f} {bx1:.2f} {by1:.2f}" '
        f'GraphicType="Bracket" BracketType="Square" LipSize="4.5" />'
        f'<graphic id="{g_right}" BoundingBox="{bx2:.2f} {by1:.2f} {bx2:.2f} {by2:.2f}" '
        f'GraphicType="Bracket" BracketType="Square" LipSize="4.5" />'
        f'<bracketedgroup id="{bg_id}" BracketedObjectIDs="{" ".join(node_ids)}" BracketType="Square">'
        f'<bracketattachment id="{ba1}" GraphicID="{g_left}" />'
        f'<bracketattachment id="{ba2}" GraphicID="{g_right}" />'
        f'</bracketedgroup>'
        f'<t id="{t_id}" p="{bx2 + 2.0:.2f} {by1 - 1.0:.2f}" '
        f'BoundingBox="{bx2 + 2.0:.2f} {by1 - 8.5:.2f} {bx2 + 7.5:.2f} {by1:.2f}" '
        f'InterpretChemically="no"><s font="3" size="9.5" color="0" face="0">\u2021</s></t>'
    )
    close_page = cdxml_text.rfind("</page>")
    if close_page != -1:
        return cdxml_text[:close_page] + "\n" + bracket_xml + "\n" + cdxml_text[close_page:]
    return cdxml_text


def _build_profile_structure_cdxml(struct_spec: Mapping[str, Any]) -> str:
    """Build a self-contained CDXML snippet for an inline energy-profile stationary-point structure.

    Accepts either a conformer template dict (``template`` key) or an inline molecule dict
    (``smiles`` or ``name`` key, with optional ``bond_scale``, ``abbreviate``, ``color``,
    ``atom_colors``, ``bond_colors``, ``ts_bracket``).
    """
    import json
    import re
    import tempfile

    from ..mcp_runtime import figure_house

    spec_d = dict(struct_spec)
    ts_bracket = spec_d.pop("ts_bracket", None)
    spec_d.pop("side", None)
    spec_d.pop("structure_side", None)

    if spec_d.get("template"):
        from ..templates.conformers import build_conformer_cdxml
        cdxml_text = build_conformer_cdxml(spec_d)
        # Keep the document BondLength at ACS 14.40 so merge_cdxml does not warn on setting mismatch.
        cdxml_text = re.sub(r'BondLength="[^"]+"', 'BondLength="14.40"', cdxml_text, count=1)
        if ts_bracket:
            cdxml_text = _wrap_ts_bracket(cdxml_text)
        return cdxml_text

    if not spec_d.get("smiles") and not spec_d.get("name"):
        raise ValueError("Inline structure requires 'template', 'smiles', or 'name'")

    from rdkit import Chem
    from ..mcp_runtime.figure_draw import _ground
    from ..mcp_runtime.figure_tools import compose_chemical_figure
    from ..publication.layout import molecule_coordinates, style_settings

    entry = {"id": "sp", **{k: v for k, v in spec_d.items() if k in (
        "smiles", "name", "abbreviate", "color", "atom_colors", "bond_colors", "ring_fills", "atom_halos"
    )}}
    grounded, errs = _ground([entry])
    if errs:
        raise ValueError("; ".join(errs))
    smi = grounded[0]["smiles"]
    bond_scale = float(spec_d.get("bond_scale", 1.0))
    style = style_settings({})
    blen = style["bond_length"] * max(0.55, min(bond_scale, 1.4))
    _, xy, _ = molecule_coordinates(Chem.MolFromSmiles(smi), blen)
    xs, ys = [p[0] for p in xy], [p[1] for p in xy]
    dx, dy = 100.0 - min(xs), 100.0 - min(ys)
    obj = {
        "type": "molecule",
        "id": "sp",
        "smiles": smi,
        "coordinates": [[px + dx, py + dy] for px, py in xy],
    }
    with tempfile.TemporaryDirectory(prefix="ep-struct-") as tmp:
        manifest = Path(tmp) / "m.json"
        out_cdx = Path(tmp) / "s.cdxml"
        manifest.write_text(json.dumps({"objects": [obj]}), encoding="utf-8")
        compose_chemical_figure(str(manifest), str(out_cdx))
        cdxml_text = out_cdx.read_text(encoding="utf-8")

    styled_entry = dict(entry)
    styled_text, applied, _ = figure_house.apply_species_styling(
        cdxml_text, {"species": [styled_entry]}, grounded, None
    )
    if applied:
        cdxml_text = str(styled_text)

    if ts_bracket:
        cdxml_text = _wrap_ts_bracket(cdxml_text)
    return cdxml_text


def _side_arc_markup(raw: str) -> str:
    """Format simple chemical formulas (e.g. H2O, CO2) for Canvas markup while preserving codes like CP5."""
    import re as _re
    s = str(raw).strip()
    if '{' in s:
        return s
    if _re.fullmatch(r'[+\u2212-]?\s*(?:[A-Z][a-z]?\d*)+(?:\s*[+\u2212-])?', s) and not _re.match(r'^(?:CP|TS|INT|SM|IM|P)\d', s):
        s = _re.sub(r'(?<=[A-Za-z\)])(\d+)', r'{sub:\1}', s)
    return s


def _draw_profile_side_arc(
    c: Canvas,
    p0: tuple[float, float],
    p1: tuple[float, float],
    is_enter: bool,
    text: str,
    color: str,
    base_frac: float = 0.45,
) -> bool:
    """Draw a compact native ChemDraw curved peel-in/peel-out arrow along an energy-profile connector."""
    tang = (p1[0] - p0[0], p1[1] - p0[1])
    t_len = math.hypot(tang[0], tang[1]) or 1.0
    tx, ty = tang[0] / t_len, tang[1] / t_len
    normals = [(ty, -tx), (-ty, tx)]
    normals.sort(key=lambda n: n[1])  # prefer upper side when both sides are equally clear

    markup = _side_arc_markup(text)
    best = None
    frac_order = [base_frac] + [f for f in (0.50, 0.36, 0.64) if abs(f - base_frac) > 0.05]
    for frac in frac_order:
        ax = p0[0] + tang[0] * frac
        ay = p0[1] + tang[1] * frac
        for n_idx, (nx, ny) in enumerate(normals):
            out_len = 16.0
            along_shift = -8.0 if is_enter else 8.0
            ox = ax + nx * out_len + tx * along_shift
            oy = ay + ny * out_len + ty * along_shift
            start_pt = (ox, oy) if is_enter else (ax, ay)
            end_pt = (ax, ay) if is_enter else (ox, oy)
            sx, sy = start_pt
            ex, ey = end_pt
            chord = max(math.hypot(ex - sx, ey - sy), 1.0)
            ux, uy = (ex - sx) / chord, (ey - sy) / chord
            pnx, pny = -uy, ux
            dot_nt = pnx * tx + pny * ty
            side = (-1.0 if dot_nt >= 0.0 else 1.0) if is_enter else (1.0 if dot_nt >= 0.0 else -1.0)
            height = min(max(0.28 * chord, 3.8), 7.5)
            radius = chord * chord / (8.0 * height) + height / 2.0
            mx, my = (sx + ex) / 2.0, (sy + ey) / 2.0
            ccx = mx - pnx * side * (radius - height)
            ccy = my - pny * side * (radius - height)
            total = 4.0 * math.atan(2.0 * height / chord)
            begin = math.atan2(-(sy - ccy), sx - ccx)
            apex = (mx + pnx * side * height, my + pny * side * height)

            def _at(ang: float) -> tuple[float, float]:
                return ccx + radius * math.cos(ang), ccy - radius * math.sin(ang)

            turn = 1.0 if math.dist(_at(begin + total / 2.0), apex) <= math.dist(_at(begin - total / 2.0), apex) else -1.0
            pts = [_at(begin + turn * total * k / 12) for k in range(13)]
            # Check clearance along all arc points away from the connector attachment point
            check_pts = pts[:-2] if is_enter else pts[2:]
            arc_free = c.path_is_free(check_pts, step=1.5)
            align = 'Left' if nx >= 0 else 'Right'
            lx = ox + (4.5 if nx >= 0 else -4.5)
            ly = oy + (-3.0 if ny < 0 else 7.0)
            cands = [
                ((lx, ly), align, 'middle'),
                ((ox, oy - 6.0 if ny < 0 else oy + 10.0), 'Center', 'baseline'),
                ((ox + (6.0 if nx >= 0 else -6.0), oy + (-8.0 if ny < 0 else 12.0)), align, 'middle'),
            ]
            _, lbl_clear = c.choose(cands, markup, size=8.0)
            score = (0 if (arc_free and lbl_clear) else 1, 0 if lbl_clear else 1, 0 if arc_free else 1, n_idx)
            if best is None or score < best[0]:
                best = (score, pts, turn, total, ccx, ccy, radius, cands)
            if score[0] == 0:
                break
        if best is not None and best[0][0] == 0:
            break

    _, pts, turn, total, ccx, ccy, radius, cands = best
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    if turn >= 0.0:
        tail, head = pts[0], pts[-1]
        head_attr, tail_attr = ('None', 'None') if is_enter else ('Full', 'None')
    else:
        tail, head = pts[-1], pts[0]
        head_attr, tail_attr = ('None', 'None') if is_enter else ('None', 'Full')
    attrs = {
        'BoundingBox': f'{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}',
        'FillType': 'None',
        'LineWidth': '0.60',
        'ArrowheadHead': head_attr,
        'ArrowheadTail': tail_attr,
        'ArrowheadType': 'Solid',
        'HeadSize': '750',
        'ArrowheadCenterSize': '656',
        'ArrowheadWidth': '188',
        'AngularSize': f'{math.degrees(total):.2f}',
        'Head3D': f'{head[0]:.2f} {head[1]:.2f} 0',
        'Tail3D': f'{tail[0]:.2f} {tail[1]:.2f} 0',
        'Center3D': f'{ccx:.2f} {ccy:.2f} 0',
        'MajorAxisEnd3D': f'{ccx + radius:.2f} {ccy:.2f} 0',
        'MinorAxisEnd3D': f'{ccx:.2f} {ccy - radius:.2f} 0',
        'color': c.color(color),
    }
    c.add('arrow', attrs)
    c.see_box((min(xs), min(ys), max(xs), max(ys)))
    c.block_path(pts, 1.5)
    _, clear = c.place(cands, markup, size=8.0, color=color)
    return clear


ENERGY_PROFILE_VARIANTS: dict[str, dict[str, Any]] = {
    'nature_levels': {
        'style': 'levels',
        'bar_thickness': 2.4,
        'connector_width': 0.9,
        'connector_style': 'auto',
        'axis_style': 'minimal_y',
        'value_brackets': False,
        'legend_position': 'top_inline',
        'zero_line': False,
        'step': 64.0,
        'height': 178.0,
    },
    'jacs_classic': {
        'style': 'levels',
        'bar_thickness': 2.0,
        'connector_width': 0.8,
        'connector_style': 'dashed',
        'axis_style': 'arrows',
        'value_brackets': True,
        'legend_position': 'inside_top_right',
        'zero_line': False,
        'step': 66.0,
        'height': 180.0,
    },
    'angew_smooth': {
        'style': 'smooth',
        'curve_width': 1.5,
        'axis_style': 'arrows',
        'value_brackets': False,
        'legend_position': 'top_inline',
        'zero_line': False,
        'step': 64.0,
        'height': 186.0,
    },
}


def _auto_value_format(energies: list[float]) -> str:
    """Infer consistent decimal formatting across all stationary-point energies."""
    max_dec = 0
    for e in energies:
        if abs(e - round(e)) > 1e-9:
            s = f'{e:.2f}'.rstrip('0')
            dec = len(s.split('.')[1]) if '.' in s else 0
            max_dec = max(max_dec, min(dec, 2))
    return f'{{:.{max_dec}f}}' if max_dec > 0 else '{:g}'


def energy_profile(spec: Mapping[str, Any], output=None) -> dict[str, Any]:
    """Reaction energy profile (potential energy against reaction coordinate).

    ``style`` is ``"smooth"`` (one continuous curve through the stationary points) or
    ``"levels"`` (a bar per species joined by connectors). Optional ``variant`` selects a
    journal preset: ``"nature_levels"``, ``"jacs_classic"``, or ``"angew_smooth"``.
    ``pathways`` is a list of
    ``{"label", "color", "dashed", "points": [{"label", "energy", "id", "kind", "x"}]}``;
    a point with no ``kind`` is a transition state when it lies above both neighbours.
    ``arrows`` mark energy differences: ``{"from", "to", "label", "pathway", "heads", "x"}``.
    A spec in the species-list format (``species``, ``pathways.nodes``, ``annotations``) is
    translated first (:func:`from_species_spec`).
    """
    legacy_ignored = None
    if spec.get('species') is not None:
        spec, legacy_ignored = from_species_spec(spec)
    variant = spec.get('variant')
    if variant is not None:
        vkey = str(variant).strip().lower()
        if vkey not in ENERGY_PROFILE_VARIANTS:
            raise ValueError(
                f'Unknown energy_profile variant {variant!r}: choose one of '
                f'{", ".join(sorted(ENERGY_PROFILE_VARIANTS))}'
            )
        merged = dict(ENERGY_PROFILE_VARIANTS[vkey])
        for k, v in spec.items():
            if v is not None:
                merged[k] = v
        spec = merged
    house_applied: list[str] = []
    series_colors: tuple[str, ...] = tuple(SERIES_COLORS)
    default_style = 'smooth'
    default_unit = None
    house_ref = spec.get('house_style')
    if house_ref is not None:
        from ..publication.house_styles import HouseStyle, house_style as load_house_style
        from ..publication.palettes import resolve_palette
        house = house_ref if isinstance(house_ref, HouseStyle) else load_house_style(str(house_ref))
        pcols = house.figure_convention('energy_profile', 'pathway_colors')
        if pcols:
            series_colors = tuple(pcols)
            house_applied.append('energy_profile.pathway_colors')
        else:
            series_colors = tuple(resolve_palette(house)['band_colors'])
        lstyle = house.figure_convention('energy_profile', 'level_style')
        if lstyle in ('bars_dashed_connectors', 'bars_solid_connectors'):
            default_style = 'levels'
            if spec.get('style') is None:
                house_applied.append(f'energy_profile.level_style={lstyle}')
        elif lstyle == 'smooth_curve':
            default_style = 'smooth'
            if spec.get('style') is None:
                house_applied.append(f'energy_profile.level_style={lstyle}')
        hunit = house.figure_convention('energy_profile', 'energy_unit')
        if hunit:
            default_unit = str(hunit)
            if spec.get('unit') is None:
                house_applied.append(f'energy_profile.energy_unit={hunit}')
    if spec.get('palette') is not None:
        from ..publication.palettes import resolve_palette
        series_colors = tuple(resolve_palette(spec['palette'])['band_colors'])
    if default_unit is not None and spec.get('unit') is None:
        spec = {**spec, 'unit': default_unit}
    style = str(spec.get('style') or default_style).lower()
    if style not in ('smooth', 'levels'):
        raise ValueError('style must be "smooth" or "levels"')
    raw_paths = spec.get('pathways')
    if raw_paths is None and spec.get('points') is not None:
        raw_paths = [{'points': spec['points'], 'label': spec.get('label')}]
    if not isinstance(raw_paths, list) or not raw_paths:
        raise ValueError('An energy profile needs "pathways" (or a single "points" list)')
    if len(raw_paths) > 6:
        raise ValueError('At most six pathways fit one energy profile')

    warnings: list[str] = []
    paths = []
    for p_idx, raw in enumerate(raw_paths):
        name = str(raw.get('label') or f'pathway {p_idx + 1}')
        raw_points = raw.get('points')
        if not isinstance(raw_points, list) or len(raw_points) < 2:
            raise ValueError(f'{name}: at least two points are needed')
        points = []
        for i, item in enumerate(raw_points):
            label = str(item.get('label', ''))
            pid = str(item.get('id') or plain(label) or f'p{i + 1}')
            points.append({'id': pid, 'name': pid, 'label': label, 'kind': item.get('kind'),
                           'energy': _energy(item.get('energy'), f'{name} point {pid}'),
                           'x': item.get('x'), 'side': item.get('label_side'), 'show_value': item.get('show_value'),
                           'structure': item.get('structure'),
                           'enter': item.get('enter'), 'leave': item.get('leave')})
        ids = [pt['id'] for pt in points]
        if len(set(ids)) != len(ids):
            raise ValueError(f'{name}: point ids must be unique (give "id" where labels repeat)')
        warnings += _kinds(points, name)
        paths.append({'name': name, 'label': raw.get('label'), 'points': points, 'dashed': bool(raw.get('dashed')),
                      'color': resolve_color(raw.get('color'), series_colors[p_idx % len(series_colors)])})

    # ---- structures drawn at stationary points (inline SMILES, conformer template, or CDXML file)
    structures = []
    for p in paths:
        for pt in p['points']:
            if pt['structure']:
                from ..cdxml_compose import content_box, parse_cdxml
                if isinstance(pt['structure'], Mapping):
                    pt['structure_side'] = pt['structure'].get('side') or pt['structure'].get('structure_side')
                    pt['structure_text'] = _build_profile_structure_cdxml(pt['structure'])
                else:
                    pt['structure_side'] = None
                    pt['structure_text'] = Path(str(pt['structure'])).read_text(encoding='utf-8-sig')
                root = parse_cdxml(pt['structure_text'])
                box = content_box([child for page in root.findall('page') for child in page])
                pt['structure_size'] = (box[2] - box[0] + 6.0, box[3] - box[1] + 6.0)
                structures.append(pt)

    # ---- geometry
    count = max(len(p['points']) for p in paths)
    step = float(spec.get('step', 62.0 if style == 'smooth' else 70.0))
    if structures and spec.get('step') is None:
        step = max(step, max(pt['structure_size'][0] for pt in structures) + 10.0)
    lead = 16.0
    half = min(16.0, step * 0.26)
    span = float(spec.get('width', max(step * (count - 1), 170.0)))
    plot_h = float(spec.get('height', 170.0))
    if span < 60 or plot_h < 60:
        raise ValueError('width and height must be at least 60')
    energies = [pt['energy'] for p in paths for pt in p['points']]
    e_min, e_max = min(energies), max(energies)
    if e_max - e_min < 1e-12:
        raise ValueError('All energies are equal; there is no profile to draw')
    inner_top, inner_bottom = 30.0, plot_h - 30.0

    def y_of(energy):
        return inner_bottom - (energy - e_min) / (e_max - e_min) * (inner_bottom - inner_top)

    # Room beside the first and last species so that a centred caption clears the axis.
    reach = lead if style == 'smooth' else half
    pad_left = max([reach + 6.0] + [text_width(p['points'][0]['label']) / 2 + 6.0 for p in paths])
    pad_right = max([reach + 6.0] + [text_width(p['points'][-1]['label']) / 2 + 6.0 for p in paths])
    # A gap arrow beside the first species stands in the left margin; widen it to hold the
    # arrow and its label on the outer side, clear of the axis. (The right side is open.)
    for arrow in spec.get('arrows') or []:
        if arrow.get('x') is not None or arrow.get('label') in (None, ''):
            continue
        try:
            first = paths[int(arrow.get('pathway', 0))]['points'][0]
        except (IndexError, ValueError, TypeError):
            continue
        if str(arrow.get('to')) == str(first['id']):
            pad_left = max(pad_left, reach + 8.0 + 5.0 + text_width(str(arrow['label'])) + 6.0)
    axis_x = 20.0
    plot_w = pad_left + span + pad_right
    for p in paths:
        n = len(p['points'])
        last = -math.inf
        for i, pt in enumerate(p['points']):
            if pt['x'] is None:
                frac = i / (n - 1)
            else:
                frac = number(pt['x'], f'{p["name"]} x', 0.0, 1.0)
            if frac <= last and i:
                raise ValueError(f'{p["name"]}: x positions must increase along the reaction coordinate')
            last = frac
            pt['px'] = axis_x + pad_left + frac * span
            pt['py'] = y_of(pt['energy'])

    c = Canvas()
    axis_y = plot_h
    show_axis = spec.get('axis', True)
    axis_style = str(spec.get('axis_style') or 'arrows').lower()
    if axis_style not in ('arrows', 'minimal_y'):
        raise ValueError('axis_style must be "arrows" or "minimal_y"')
    unit = spec.get('unit')
    if show_axis:
        y_label = spec.get('y_label', (f'Energy / ({unit})' if '/' in str(unit) else f'Energy / {unit}')
                           if unit else 'Energy')
        x_label = spec.get('x_label', 'Reaction coordinate')
        if axis_style == 'minimal_y':
            c.arrow((axis_x, 30.0), (axis_x, 2.0), head_size=850)
            c.block((axis_x, 2.0, axis_x, 30.0), 2.0)
            if y_label:
                box = c.label((axis_x + 7.0, 12.0), y_label, align='Left', valign='middle')
                c.block(box)
        else:
            c.arrow((axis_x, axis_y), (axis_x, 2.0))
            c.arrow((axis_x, axis_y), (axis_x + plot_w + 14.0, axis_y))
            c.block((axis_x, 2.0, axis_x, axis_y), 2.0)
            c.block((axis_x, axis_y, axis_x + plot_w + 14.0, axis_y), 2.0)
            if y_label:
                box = c.label((axis_x - 6.0, -4.0), y_label, align='Left')
                c.block(box)
            if x_label:
                box = c.label((axis_x + plot_w + 14.0, axis_y + 13.0), x_label, align='Right')
                c.block(box)
            if spec.get('y_ticks'):
                e_span = e_max - e_min
                raw_step = e_span / 4
                mag = 10 ** math.floor(math.log10(raw_step))
                tick = min((m * mag for m in (1, 2, 2.5, 5, 10)), key=lambda v: abs(v - raw_step))
                value = math.ceil(e_min / tick) * tick
                while value <= e_max + 1e-9:
                    ty = y_of(value)
                    c.segment((axis_x - 3.0, ty), (axis_x, ty))
                    c.block(c.label((axis_x - 5.0, ty), _fmt(value), align='Right', valign='middle'))
                    value += tick

    if spec.get('zero_line') and e_min < 0.0 < e_max:
        y0 = y_of(0.0)
        zseg = [(axis_x + 4.0, y0), (axis_x + plot_w, y0)]
        c.segment(*zseg, color='#808080', dashed=True, line_width=0.55)
        c.block_path(_subdivide(zseg, 8), 1.0)

    # ---- curves first, so captions can avoid every pathway
    bar_thickness = float(spec.get('bar_thickness', 2.0)) if style == 'levels' else None
    connector_width = float(spec.get('connector_width', 0.8)) if style == 'levels' else None
    connector_style = str(spec.get('connector_style') or 'dashed').lower()
    if connector_style not in ('auto', 'dashed', 'solid'):
        raise ValueError('connector_style must be "auto", "dashed" or "solid"')
    curve_width = float(spec['curve_width']) if spec.get('curve_width') is not None else None
    drawn_bars: set[tuple[int, int]] = set()
    drawn_links: set[tuple[int, int, int, int]] = set()
    for p in paths:
        pts = p['points']
        if style == 'levels':
            for i, pt in enumerate(pts):
                seg = [(pt['px'] - half, pt['py']), (pt['px'] + half, pt['py'])]
                bar_key = (round(pt['px'] * 2), round(pt['py'] * 2))
                if bar_key not in drawn_bars:
                    c.segment(*seg, color=p['color'], line_width=bar_thickness)
                    c.block_path(seg, max(2.2, (bar_thickness or 2.0) * 0.75 + 1.0))
                    drawn_bars.add(bar_key)
                if i + 1 < len(pts):
                    nxt = pts[i + 1]
                    link = [(pt['px'] + half, pt['py']), (nxt['px'] - half, nxt['py'])]
                    link_key = (
                        round(link[0][0] * 2), round(link[0][1] * 2),
                        round(link[1][0] * 2), round(link[1][1] * 2),
                    )
                    if link_key not in drawn_links:
                        is_dashed = True if connector_style == 'dashed' else bool(p['dashed'])
                        c.segment(*link, color=p['color'], dashed=is_dashed, line_width=connector_width)
                        c.block_path(_subdivide(link, 8), 1.0)
                        drawn_links.add(link_key)
        else:
            start_at_edge = pts[0]['px'] <= axis_x + pad_left + 1.0
            end_at_edge = pts[-1]['px'] >= axis_x + pad_left + span - 1.0
            samples = [(pts[0]['px'] - lead, pts[0]['py'])] if start_at_edge else []
            for a, b in zip(pts, pts[1:]):
                for k in range(25):
                    t = k / 24
                    samples.append((a['px'] + (b['px'] - a['px']) * t,
                                    a['py'] + (b['py'] - a['py']) * (1 - math.cos(math.pi * t)) / 2))
            if end_at_edge:
                samples.append((pts[-1]['px'] + lead, pts[-1]['py']))
            elif pts[-1]['kind'] == 'ts':
                samples.append((pts[-1]['px'] + 6.0, pts[-1]['py']))
            c.path(samples, color=p['color'], dashed=p['dashed'], line_width=curve_width)
            c.block_path(samples, max(1.5, (curve_width or 1.0) * 0.8 + 0.8))

    # ---- energy-difference arrows
    by_path = [{pt['id']: pt for pt in p['points']} for p in paths]
    all_points = {pt['id']: pt for p in paths for pt in p['points']}
    arrow_report = []
    for a_idx, arrow in enumerate(spec.get('arrows') or []):
        p_idx = int(arrow.get('pathway', 0))
        if not 0 <= p_idx < len(paths):
            raise ValueError(f'arrow {a_idx + 1}: pathway {p_idx} does not exist')
        lookup = by_path[p_idx]
        src_key, dst_key = str(arrow['from']), str(arrow['to'])
        src = lookup.get(src_key) or all_points.get(src_key)
        dst = lookup.get(dst_key) or all_points.get(dst_key)
        if src is None:
            raise ValueError(f'arrow {a_idx + 1}: no point {src_key!r} in {paths[p_idx]["name"]}')
        if dst is None:
            raise ValueError(f'arrow {a_idx + 1}: no point {dst_key!r} in {paths[p_idx]["name"]}')
        delta = dst['energy'] - src['energy']
        if abs(delta) < 1e-12:
            raise ValueError(f'arrow {a_idx + 1}: {src["id"]} and {dst["id"]} have the same energy')
        pts = paths[p_idx]['points']
        color = resolve_color(arrow.get('color'), paths[p_idx]['color'])
        if arrow.get('x') is not None:
            ax = axis_x + pad_left + number(arrow['x'], f'arrow {a_idx + 1} x', -0.2, 1.2) * span
        elif dst is pts[-1]:
            ax = dst['px'] + reach + 8.0
        elif dst is pts[0]:
            ax = dst['px'] - reach - 8.0
        else:
            ax = dst['px']
            # Step aside when another species sits on the arrow's line.
            lo, hi = sorted((src['py'], dst['py']))
            others = [q for path in paths for q in path['points'] if q is not src and q is not dst]
            for shift in (0.0, 18.0, -18.0, 32.0, -32.0):
                if not any(abs(q['px'] - (ax + shift)) < 12.0 and lo - 16.0 < q['py'] < hi + 16.0 for q in others):
                    ax += shift
                    break
        ax += float(arrow.get('dx', 0.0))
        # Dashed guides carry both energy levels to the arrow.
        for pt in (src, dst):
            side = 1.0 if ax >= pt['px'] else -1.0
            edge = pt['px'] + side * (half if style == 'levels' else (lead if pt in (pts[0], pts[-1]) else 0.0))
            if (ax - edge) * side > 3.0:
                guide = [(edge, pt['py']), (ax + side * 4.0, pt['py'])]
                c.segment(*guide, color=color, dashed=True)
                c.block_path(guide, 1.5)
        heads = str(arrow.get('heads', 'both')).lower()
        if heads not in ('both', 'to', 'none'):
            raise ValueError(f'arrow {a_idx + 1}: heads must be "both", "to" or "none"')
        gap = 1.2
        y1 = src['py'] + (gap if dst['py'] > src['py'] else -gap)
        y2 = dst['py'] - (gap if dst['py'] > src['py'] else -gap)
        c.arrow((ax, y1), (ax, y2), color=color, head_style=None if heads == 'none' else 'Full',
                tail_style='Full' if heads == 'both' else None, head_size=800)
        c.block((ax, y1, ax, y2), 3.0)
        label = arrow.get('label')
        if label is None and arrow.get('show_value'):
            label = _fmt(delta, str(spec.get('value_format', '{:+g}')))
        if label:
            candidates = []
            upper, lower = sorted((y1, y2))
            for frac in (0.5, 0.7, 0.85, 0.3, 0.15):  # a hump is widest near its base
                at = upper + (lower - upper) * frac
                candidates += [((ax + 5.0, at), 'Left', 'middle'), ((ax - 5.0, at), 'Right', 'middle')]
            # When two pathways share x (e.g. ΔΔG‡ between TS1 and TS1'), also allow clear
            # positions just past the bar edges or above the upper bar so labels never hit connectors.
            if abs(src['px'] - dst['px']) < 4.0:
                mid_y = (upper + lower) / 2.0
                for dx_off in (half + 8.0, -(half + 8.0), half + 18.0, -(half + 18.0)):
                    align = 'Left' if dx_off > 0 else 'Right'
                    candidates.append(((ax + dx_off, mid_y), align, 'middle'))
                    candidates.append(((ax + dx_off, upper - 6.0), align, 'baseline'))
            _, clear = c.place(candidates, label, color=color)
            if not clear:
                warnings.append(f'the label of arrow {a_idx + 1} ({plain(label)}) overlaps other ink')
        arrow_report.append({'from': src['id'], 'to': dst['id'], 'pathway': paths[p_idx]['name'], 'difference': delta})

    # ---- species captions (polarity-aware for vertically stacked pathways)
    show_values = bool(spec.get('show_values', False))
    pattern = str(spec['value_format']) if spec.get('value_format') is not None else _auto_value_format(energies)
    ts_marker = spec.get('ts_marker', True)
    drawn: set[tuple[float, float]] = set()
    caption_items: list[dict[str, Any]] = []
    for p in paths:
        for pt in p['points']:
            text = pt['label']
            if text and pt['kind'] == 'ts' and ts_marker and DAGGER not in text:
                text += '{sup:%s}' % DAGGER
            show = show_values if pt['show_value'] is None else bool(pt['show_value'])
            if show:
                value = _fmt(pt['energy'], pattern)
                shown = f'({value})' if spec.get('value_brackets', True) else value
                text = f'{text}\n{shown}' if text else value
            if not text:
                continue
            pos_key = (round(pt['px'], 1), round(pt['py'], 1))
            if pos_key in drawn:
                continue
            drawn.add(pos_key)
            caption_items.append({'p': p, 'pt': pt, 'text': text, 'stack_role': None,
                                  'upper_py': None, 'lower_py': None})

    # Cluster stationary points that share an x-column so higher-energy bars always claim
    # the upper label slot and never invert vertical order with a lower-energy competitor.
    col_tol = max(half * 1.4, 18.0)
    columns: list[list[dict[str, Any]]] = []
    for item in caption_items:
        placed_col = False
        for col in columns:
            if abs(col[0]['pt']['px'] - item['pt']['px']) <= col_tol:
                col.append(item)
                placed_col = True
                break
        if not placed_col:
            columns.append([item])

    ordered_items: list[dict[str, Any]] = []
    for col in columns:
        if len(col) == 1:
            ordered_items.append(col[0])
            continue
        col.sort(key=lambda it: it['pt']['py'])  # smallest py = highest energy first
        for idx_c, it in enumerate(col):
            if idx_c == 0:
                it['stack_role'] = 'top'
                it['lower_item'] = col[1]
            elif idx_c == len(col) - 1:
                it['stack_role'] = 'bottom'
                it['upper_item'] = col[-2]
            else:
                it['stack_role'] = 'middle'
                it['upper_item'] = col[idx_c - 1]
                it['lower_item'] = col[idx_c + 1]
        # Place top first, bottom second, then middle entries so extremes anchor cleanly.
        ordered_items.append(col[0])
        ordered_items.append(col[-1])
        ordered_items.extend(col[1:-1])

    for item in ordered_items:
        p, pt, text = item['p'], item['pt'], item['text']
        role = item['stack_role']
        lines = text.count('\n') + 1
        above = ((pt['px'], pt['py'] - 6.0 - (lines - 1) * 12.0), 'Center', 'baseline')
        below = ((pt['px'], pt['py'] + 13.0), 'Center', 'baseline')
        shift = half + 5.0 if style == 'levels' else 9.0
        right = ((pt['px'] + shift, pt['py']), 'Left', 'middle')
        left = ((pt['px'] - shift, pt['py']), 'Right', 'middle')
        if role == 'top':
            order = [above, right, left, below]
        elif role == 'bottom':
            if style == 'smooth' and pt['kind'] == 'ts':
                # Inside a smooth peak arch, try deeper centered positions right under the crest
                # before drifting sideways away from the peak.
                below_deep = ((pt['px'], pt['py'] + 20.0), 'Center', 'baseline')
                below_deeper = ((pt['px'], pt['py'] + 27.0), 'Center', 'baseline')
                order = [below, below_deep, below_deeper, right, left, above]
            else:
                order = [below, right, left, above]
        elif role == 'middle':
            # Keep middle stacked labels flush beside their own bar (slightly above downward TS slopes),
            # never jumping above the upper bar's caption.
            lower_py = item['lower_item']['pt']['py']
            room_below = lower_py - pt['py']
            order = [left, right, below] if room_below >= 28.0 else [left, right]
        else:
            order = [above, below, right, left] if pt['kind'] == 'ts' else [below, above, right, left]
        named = {'above': above, 'below': below, 'right': right, 'left': left}
        if pt['side'] is not None:
            if pt['side'] not in named:
                raise ValueError(f'label_side must be one of {", ".join(named)}')
            order = [named[pt['side']]] + [cand for cand in order if cand is not named[pt['side']]]
        # Then the same sides further out and shifted sideways, for crowded crossings.
        extra = []
        for dist in (6.0, 12.0, 20.0):
            for (x, y), align, valign in order:
                vertical = align == 'Center'
                sign = -1.0 if y < pt['py'] else 1.0
                if vertical:
                    for dx in (0.0, 14.0, -14.0, 24.0, -24.0):
                        extra.append(((x + dx, y + sign * dist), align, valign))
                else:
                    side = 1.0 if x > pt['px'] else -1.0
                    for dy in (0.0, -4.0, -8.0, 5.0, -13.0, 12.0):
                        extra.append(((x + side * dist, y + dy), align, valign))
        all_cands = order + extra
        if role is not None and pt['side'] is None:
            # Enforce chemical vertical polarity: a lower state's caption must sit strictly
            # below an upper state's caption (or bar if not yet placed), and vice versa.
            upper_it = item.get('upper_item')
            lower_it = item.get('lower_item')
            upper_bound = None
            if upper_it is not None:
                ubox = upper_it['pt'].get('label_box')
                upper_bound = (ubox[1] + ubox[3]) / 2.0 + 4.0 if ubox else (upper_it['pt']['py'] + 1.0)
            lower_bound = None
            if lower_it is not None:
                lbox = lower_it['pt'].get('label_box')
                lower_bound = (lbox[1] + lbox[3]) / 2.0 - 4.0 if lbox else (lower_it['pt']['py'] - 1.0)

            def _respects_polarity(cand):
                (_, cy), _, valign = cand
                est_mid = cy if valign == 'middle' else (cy + (lines - 1) * 6.0 - 4.0)
                if upper_bound is not None and est_mid < upper_bound:
                    return False
                if lower_bound is not None and est_mid > lower_bound:
                    return False
                return True
            filtered = [cand for cand in all_cands if _respects_polarity(cand)]
            if filtered:
                all_cands = filtered
        box, clear = c.place(all_cands, text, color=p['color'] if len(paths) > 1 else None,
                             bold=bool(spec.get('label_bold', False)))
        if not clear:
            warnings.append(f'the label of {pt["id"]} in {p["name"]} overlaps other ink; set "label_side" '
                            'or move the point with "x"')
        pt['label_box'] = box
    for pt in structures:
        # Place each stationary-point structure cleanly away from curves, bars, arrows, and labels.
        width, height = pt['structure_size']
        box = pt.get('label_box') or (pt['px'], pt['py'] - 4.0, pt['px'], pt['py'] + 4.0)
        label_above = (box[1] + box[3]) / 2 < pt['py']
        pref_side = pt.get('structure_side')
        if pref_side == 'above':
            side_order = ('above', 'below')
        elif pref_side == 'below':
            side_order = ('below', 'above')
        else:
            side_order = ('above', 'below') if label_above else ('below', 'above')
        cx0 = (box[0] + box[2]) / 2

        def _cand(side_name: str, gap: float, dx: float = 0.0):
            cx = cx0 + dx
            if side_name == 'above':
                ref_y = min(box[1], pt['py'] - 4.0) if label_above else (pt['py'] - 6.0)
                tbox = (cx - width / 2, ref_y - gap - height, cx + width / 2, ref_y - gap)
                return tbox, (cx, ref_y - gap - 3.0), 'bottom'
            ref_y = max(box[3], pt['py'] + 4.0) if not label_above else (pt['py'] + 6.0)
            tbox = (cx - width / 2, ref_y + gap, cx + width / 2, ref_y + gap + height)
            return tbox, (cx, ref_y + gap + 3.0), 'top'

        candidates = []
        for s_name in side_order:
            for gap in (4.0, 12.0, 22.0, 34.0):
                candidates.append(_cand(s_name, gap, 0.0))
        for s_name in side_order:
            for dx in (-18.0, 18.0, -34.0, 34.0):
                for gap in (6.0, 16.0):
                    candidates.append(_cand(s_name, gap, dx))

        def _overlap_area(tbox):
            area = 0.0
            for a in c.obstacles:
                ox = min(a[2], tbox[2]) - max(a[0], tbox[0])
                oy = min(a[3], tbox[3]) - max(a[1], tbox[1])
                if ox > 0 and oy > 0:
                    area += ox * oy
            return area

        chosen = None
        best_score = (float('inf'), float('inf'))
        for idx_c, cand in enumerate(candidates):
            tbox = cand[0]
            ov = _overlap_area(tbox)
            # Prefer keeping structures inside the plot area (above the x-axis) unless forced.
            below_axis = 1 if tbox[3] > plot_h - 2.0 else 0
            score = (ov, below_axis, idx_c)
            if score < best_score:
                best_score = score
                chosen = cand
            if ov == 0.0 and below_axis == 0:
                break

        target, pt['structure_at'], pt['structure_anchor'] = chosen
        if best_score[0] > 0.0:
            warnings.append(f'the structure of {pt["id"]} overlaps other ink; widen "step" or change "label_side"')
        c.block(target)
        c.see_box(target)

    # ---- optional curved enter/leave side arrows on reaction-coordinate segments
    for p in paths:
        pts = p['points']
        for i, pt in enumerate(pts):
            for field_name, is_enter in (('enter', True), ('leave', False)):
                raw_val = pt.get(field_name)
                if not raw_val:
                    continue
                items = [raw_val] if isinstance(raw_val, str) else list(raw_val)
                # Anchor on the outgoing segment (pt -> next) when available, else incoming (prev -> pt).
                if i + 1 < len(pts):
                    a, b = pt, pts[i + 1]
                    x0 = a['px'] + (half if style == 'levels' else 0.0)
                    x1 = b['px'] - (half if style == 'levels' else 0.0)
                    p0, p1 = (x0, a['py']), (x1, b['py'])
                    frac = 0.45 if is_enter else 0.38
                elif i > 0:
                    a, b = pts[i - 1], pt
                    x0 = a['px'] + (half if style == 'levels' else 0.0)
                    x1 = b['px'] - (half if style == 'levels' else 0.0)
                    p0, p1 = (x0, a['py']), (x1, b['py'])
                    frac = 0.55 if is_enter else 0.62
                else:
                    continue
                for item_i, txt in enumerate(items):
                    f_i = min(0.8, max(0.2, frac + item_i * 0.16))
                    _draw_profile_side_arc(c, p0, p1, is_enter, str(txt), p['color'], base_frac=f_i)

    # ---- legend for several pathways (in-plot / top-inline compact placement)
    legend = [p for p in paths if p['label']]
    legend_pos = str(spec.get('legend_position') or 'auto').lower()
    if legend_pos not in ('auto', 'inside_top_right', 'inside_top_left', 'top_inline', 'outside_right', 'none'):
        raise ValueError(
            'legend_position must be "auto", "inside_top_right", "inside_top_left", '
            '"top_inline", "outside_right" or "none"'
        )
    if len(paths) > 1 and legend and spec.get('legend', True) and legend_pos != 'none':
        leg_size = 8.0
        swatch_w = 16.0
        swatch_gap = 5.0
        row_h = 12.5

        def _leg_overlap(tbox: tuple[float, float, float, float]) -> float:
            area = 0.0
            for a in c.obstacles:
                ox = min(a[2], tbox[2]) - max(a[0], tbox[0])
                oy = min(a[3], tbox[3]) - max(a[1], tbox[1])
                if ox > 0 and oy > 0:
                    area += ox * oy
            return area

        def _draw_swatch(sx: float, sy: float, p_item: dict[str, Any]):
            if style == 'levels':
                if connector_style == 'dashed' or p_item['dashed']:
                    c.segment((sx, sy), (sx + swatch_w, sy), color=p_item['color'],
                              dashed=True, line_width=max(connector_width or 0.9, 1.0))
                else:
                    c.segment((sx, sy), (sx + swatch_w, sy), color=p_item['color'],
                              line_width=min(bar_thickness or 2.0, 2.0))
            else:
                c.segment((sx, sy), (sx + swatch_w, sy), color=p_item['color'],
                          dashed=p_item['dashed'], line_width=curve_width or 1.2)

        def _try_inside_box(corner: str) -> bool:
            max_tw = max(text_width(str(p['label']), leg_size) for p in legend)
            pad_x, pad_y = 6.0, 5.0
            bw = swatch_w + swatch_gap + max_tw + 2 * pad_x
            bh = len(legend) * row_h + 2 * pad_y - 2.0
            if corner == 'right':
                xs_try = [axis_x + plot_w + 14.0 - bw, axis_x + plot_w - bw + 6.0, axis_x + plot_w - bw - 6.0]
            else:
                xs_try = [axis_x + 10.0, axis_x + 22.0]
            for bx1 in xs_try:
                for by1 in (-6.0, 2.0, 10.0, 20.0):
                    tbox = (bx1 - 2.0, by1 - 2.0, bx1 + bw + 2.0, by1 + bh + 2.0)
                    if _leg_overlap(tbox) == 0.0:
                        c.rect(bx1, by1, bx1 + bw, by1 + bh, color='#808080', rounded=True)
                        lx = bx1 + pad_x
                        ly = by1 + pad_y + row_h * 0.45
                        for p in legend:
                            _draw_swatch(lx, ly, p)
                            c.label((lx + swatch_w + swatch_gap, ly), str(p['label']),
                                    size=leg_size, valign='middle', color=p['color'])
                            ly += row_h
                        c.block((bx1, by1, bx1 + bw, by1 + bh), 2.0)
                        return True
            return False

        def _draw_top_inline():
            item_gap = 14.0
            widths = [swatch_w + swatch_gap + text_width(str(p['label']), leg_size) for p in legend]
            total_w = sum(widths) + item_gap * (len(legend) - 1)
            x_end = axis_x + plot_w + (10.0 if axis_style == 'arrows' else 4.0)
            x0 = max(axis_x + 4.0, x_end - total_w)
            # Align cleanly on the top y_label line when clear, else step upward above the tallest caption.
            ly = 12.0 if axis_style == 'minimal_y' else -4.0
            for _ in range(12):
                tbox = (x0 - 3.0, ly - 7.0, x0 + total_w + 3.0, ly + 7.0)
                if _leg_overlap(tbox) == 0.0:
                    break
                ly -= 13.0
            cx = x0
            for p, w_i in zip(legend, widths):
                _draw_swatch(cx, ly, p)
                c.label((cx + swatch_w + swatch_gap, ly), str(p['label']),
                        size=leg_size, valign='middle', color=p['color'])
                cx += w_i + item_gap
            c.block((x0, ly - 6.0, x0 + total_w, ly + 6.0), 1.5)

        if legend_pos == 'outside_right':
            lx, ly = axis_x + plot_w + 26.0, 20.0
            for p in legend:
                _draw_swatch(lx, ly, p)
                c.label((lx + swatch_w + swatch_gap, ly), str(p['label']), valign='middle', color=p['color'])
                ly += 15.0
        elif legend_pos == 'top_inline':
            _draw_top_inline()
        elif legend_pos == 'inside_top_right':
            if not _try_inside_box('right'):
                _draw_top_inline()
        elif legend_pos == 'inside_top_left':
            if not _try_inside_box('left'):
                _draw_top_inline()
        else:  # auto
            if not (_try_inside_box('right') or _try_inside_box('left')):
                _draw_top_inline()

    # ---- what the drawing says
    report_paths = []
    for p in paths:
        pts = p['points']
        barriers = []
        for i, pt in enumerate(pts):
            if pt['kind'] != 'ts':
                continue
            before = [q for q in pts[:i] if q['kind'] == 'minimum']
            after = [q for q in pts[i + 1:] if q['kind'] == 'minimum']
            entry = {'ts': pt['id']}
            if before:
                entry.update({'from': before[-1]['id'], 'forward_barrier': pt['energy'] - before[-1]['energy']})
            if after:
                entry.update({'to': after[0]['id'], 'reverse_barrier': pt['energy'] - after[0]['energy']})
            barriers.append(entry)
        forward = [b for b in barriers if 'forward_barrier' in b]
        report_paths.append({
            'label': p['name'],
            'points': [{'id': pt['id'], 'energy': pt['energy'], 'kind': pt['kind']} for pt in pts],
            'barriers': barriers,
            'overall_change': pts[-1]['energy'] - pts[0]['energy'],
            'thermodynamics': 'exothermic' if pts[-1]['energy'] < pts[0]['energy'] else
                              'endothermic' if pts[-1]['energy'] > pts[0]['energy'] else 'thermoneutral',
            'largest_forward_barrier': max(forward, key=lambda b: b['forward_barrier'])['ts'] if forward else None,
        })
    report = {'diagram': 'energy_profile', 'style': style, 'unit': unit, 'pathways': report_paths,
              'arrows': arrow_report, 'warnings': warnings}
    if legacy_ignored is not None:
        report['translated_from'] = 'species-list format'
        report['layout_keys_ignored'] = legacy_ignored
    if not structures:
        return _result(c, output, report)
    from ..cdxml_compose import content_box, merge_cdxml, parse_cdxml
    margin = 12.0
    x1, y1, _x2, _y2 = c.extent
    c.finish(margin)
    shift = (margin - x1, margin - y1)
    base = c.to_string()
    origin = content_box(list(parse_cdxml(base).find('page')))
    parts = [{'cdxml': base, 'at': [origin[0], origin[1]], 'anchor': 'top-left'}]
    for pt in structures:
        parts.append({'cdxml': pt['structure_text'], 'anchor': pt['structure_anchor'],
                      'at': [pt['structure_at'][0] + shift[0], pt['structure_at'][1] + shift[1]]})
    merged = merge_cdxml(parts, margin=margin)
    report['structures'] = [pt['id'] for pt in structures]
    report['warnings'] = list(dict.fromkeys(warnings + [w for w in merged['warnings'] if 'overlap' not in w]))
    saved = _save_text(merged['cdxml'], output) if output is not None else None
    return {'output_path': saved, 'cdxml': merged['cdxml'], **report}


def _subdivide(segment, parts):
    (x1, y1), (x2, y2) = segment
    return [(x1 + (x2 - x1) * i / parts, y1 + (y2 - y1) * i / parts) for i in range(parts + 1)]


# ---------------------------------------------------------------------------- enthalpy cycle
def _spread(levels, key, height, min_gap):
    """Map energies to y so that the order is kept and neighbours stay ``min_gap`` apart."""
    ordered = sorted(levels, key=lambda lv: lv[key])
    low, high = ordered[0][key], ordered[-1][key]
    span = (high - low) or 1.0
    adjusted = False
    previous = None
    for lv in ordered:
        y = height - (lv[key] - low) / span * height
        if previous is not None and abs(lv[key] - previous[key]) > 1e-12 and previous['y'] - y < min_gap:
            y = previous['y'] - min_gap
            adjusted = True
        elif previous is not None and abs(lv[key] - previous[key]) <= 1e-12:
            y = previous['y']
        lv['y'] = y
        previous = lv
    return adjusted


def energy_cycle(spec: Mapping[str, Any], output=None) -> dict[str, Any]:
    """Enthalpy-level diagram with stepwise arrows: Born-Haber and Hess cycles.

    ``levels`` is a list of ``{"id", "label", "energy"}``; ``steps`` is a list of
    ``{"from", "to", "label", "value"}`` drawn left to right in the given order. Level
    energies may be omitted when the step values determine them; values that disagree
    with the level energies, or that do not close around a cycle, are an error.
    """
    raw_levels = spec.get('levels')
    raw_steps = spec.get('steps')
    if not isinstance(raw_levels, list) or len(raw_levels) < 2:
        raise ValueError('An energy cycle needs at least two "levels"')
    if not isinstance(raw_steps, list) or not raw_steps:
        raise ValueError('An energy cycle needs "steps"')
    levels = {}
    for i, item in enumerate(raw_levels):
        lid = str(item.get('id') or f'L{i + 1}')
        if lid in levels:
            raise ValueError(f'Duplicate level id {lid!r}')
        energy = item.get('energy')
        levels[lid] = {'id': lid, 'label': str(item.get('label', lid)),
                       'energy': None if energy is None else _energy(energy, f'level {lid}')}
    steps = []
    for i, item in enumerate(raw_steps):
        src, dst = str(item.get('from')), str(item.get('to'))
        if src not in levels or dst not in levels:
            raise ValueError(f'step {i + 1}: unknown level in {src!r} -> {dst!r}')
        if src == dst:
            raise ValueError(f'step {i + 1}: a step joins two different levels')
        value = item.get('value')
        steps.append({'from': src, 'to': dst, 'label': item.get('label'),
                      'value': None if value is None else _energy(value, f'step {i + 1}'),
                      'color': item.get('color'), 'dashed': bool(item.get('dashed'))})

    tolerance = float(spec.get('tolerance', 0.5))
    # Fill in level energies from step values, then verify every step (Hess's law).
    if all(lv['energy'] is None for lv in levels.values()):
        next(iter(levels.values()))['energy'] = 0.0
    changed = True
    while changed:
        changed = False
        for st in steps:
            a, b = levels[st['from']], levels[st['to']]
            if st['value'] is None:
                continue
            if a['energy'] is not None and b['energy'] is None:
                b['energy'] = a['energy'] + st['value']; changed = True
            elif b['energy'] is not None and a['energy'] is None:
                a['energy'] = b['energy'] - st['value']; changed = True
    missing = [lv['id'] for lv in levels.values() if lv['energy'] is None]
    if missing:
        raise ValueError(f'The energy of {", ".join(missing)} is neither given nor fixed by the step values')
    step_report = []
    for i, st in enumerate(steps):
        delta = levels[st['to']]['energy'] - levels[st['from']]['energy']
        if abs(delta) < 1e-12:
            raise ValueError(f'step {i + 1}: {st["from"]} and {st["to"]} have the same energy')
        if st['value'] is not None and abs(delta - st['value']) > tolerance:
            raise ValueError(
                f'step {i + 1} ({st["from"]} -> {st["to"]}) is given as {st["value"]:g} but the level energies '
                f'differ by {delta:g}; the cycle does not close (Hess\'s law)')
        st['delta'] = delta
        step_report.append({'from': st['from'], 'to': st['to'], 'difference': delta, 'given': st['value']})

    ordered = list(levels.values())
    height = float(spec.get('height', max(150.0, 30.0 * (len({lv['energy'] for lv in ordered}) - 1))))
    warnings = []
    if _spread(ordered, 'energy', height, 26.0):
        warnings.append('close levels were moved apart: the vertical spacing is not to scale')

    unit = spec.get('unit')
    show_values = bool(spec.get('show_values', True))
    pattern = str(spec.get('value_format', '{:+g}'))
    captions = []
    for st in steps:
        text = str(st['label']) if st['label'] else ''
        if show_values and (st['value'] is not None or not text):
            value = _fmt(st['delta'], pattern)
            text = f'{text} = {value}' if text else value
        captions.append(text)
    column = float(spec.get('column', max(46.0, max(text_width(t) for t in captions) + 16.0)))
    half = 15.0
    for i, st in enumerate(steps):
        st['x'] = 30.0 + i * column
    for lv in ordered:
        touching = [st['x'] for st in steps if lv['id'] in (st['from'], st['to'])]
        if not touching:
            raise ValueError(f'level {lv["id"]} is not used by any step')
        lv['x1'], lv['x2'] = min(touching) - half, max(touching) + half

    c = Canvas()
    for lv in ordered:
        c.segment((lv['x1'], lv['y']), (lv['x2'], lv['y']))
        c.block((lv['x1'], lv['y'], lv['x2'], lv['y']), 1.5)
    for st in steps:
        a, b = levels[st['from']], levels[st['to']]
        sign = 1.0 if b['y'] > a['y'] else -1.0
        color = resolve_color(st['color']) if st['color'] else None
        c.arrow((st['x'], a['y'] + sign * 1.0), (st['x'], b['y'] - sign * 1.2), color=color, dashed=st['dashed'],
                head_size=800)
        c.block((st['x'], a['y'], st['x'], b['y']), 3.0)
    for st, text in zip(steps, captions):
        if not text:
            continue
        mid = (levels[st['from']]['y'] + levels[st['to']]['y']) / 2
        _, clear = c.place([((st['x'] + 5.0, mid), 'Left', 'middle'), ((st['x'] - 5.0, mid), 'Right', 'middle'),
                            ((st['x'] + 5.0, mid - 12.0), 'Left', 'middle'), ((st['x'] + 5.0, mid + 12.0), 'Left', 'middle')],
                           text, color=resolve_color(st['color']) if st['color'] else None)
        if not clear:
            warnings.append(f'the label of step {st["from"]} -> {st["to"]} overlaps other ink; widen "column"')
    for lv in sorted(ordered, key=lambda item: -item['y']):
        candidates = [((lv['x2'] + 5.0, lv['y']), 'Left', 'middle'), ((lv['x1'] - 5.0, lv['y']), 'Right', 'middle'),
                      ((lv['x1'] + 1.0, lv['y'] - 4.0), 'Left', 'baseline'), ((lv['x1'] + 1.0, lv['y'] + 11.0), 'Left', 'baseline')]
        _, clear = c.place(candidates, lv['label'])
        if not clear:
            warnings.append(f'the label of level {lv["id"]} overlaps other ink; widen "column"')
    if spec.get('axis', True):
        ax = min(lv['x1'] for lv in ordered) - 14.0
        left = min([ax] + [box[0] for box in c.text_boxes]) - 10.0
        bottom, top = max(lv['y'] for lv in ordered) + 8.0, min(lv['y'] for lv in ordered) - 18.0
        c.arrow((left, bottom), (left, top))
        c.label((left - 4.0, top - 6.0), spec.get('y_label', f'Enthalpy / {unit}' if unit else 'Enthalpy'))
    report = {'diagram': 'energy_cycle', 'unit': unit, 'steps': step_report,
              'levels': [{'id': lv['id'], 'energy': lv['energy']} for lv in levels.values()], 'warnings': warnings}
    return _result(c, output, report)


# ---------------------------------------------------------------------------- Jablonski diagram
_TRANSITIONS = {
    'absorption': {'radiative': True, 'direction': 'up', 'spin': 'same', 'color': BLUE, 'label': 'A'},
    'fluorescence': {'radiative': True, 'direction': 'down', 'spin': 'same', 'color': ORANGE, 'label': 'F'},
    'phosphorescence': {'radiative': True, 'direction': 'down', 'spin': 'different', 'color': ORANGE, 'label': 'P'},
    'ic': {'radiative': False, 'direction': 'down', 'spin': 'same', 'color': BLACK, 'label': 'IC'},
    'isc': {'radiative': False, 'direction': 'any', 'spin': 'different', 'color': BLACK, 'label': 'ISC'},
    'vr': {'radiative': False, 'direction': 'down', 'spin': 'same', 'color': BLACK, 'label': 'VR'},
}
_JABLONSKI_PRESET = {
    'states': [
        {'id': 'S0', 'label': 'S{sub:0}', 'energy': 0.0, 'multiplicity': 'singlet'},
        {'id': 'S1', 'label': 'S{sub:1}', 'energy': 3.0, 'multiplicity': 'singlet'},
        {'id': 'S2', 'label': 'S{sub:2}', 'energy': 4.6, 'multiplicity': 'singlet'},
        {'id': 'T1', 'label': 'T{sub:1}', 'energy': 2.1, 'multiplicity': 'triplet'},
    ],
    'transitions': [
        {'from': 'S0', 'to': 'S1', 'kind': 'absorption'},
        {'from': 'S0', 'to': 'S2', 'kind': 'absorption'},
        {'from': 'S2', 'to': 'S1', 'kind': 'ic'},
        {'from': 'S1', 'to': 'S0', 'kind': 'fluorescence'},
        {'from': 'S1', 'to': 'T1', 'kind': 'isc'},
        {'from': 'T1', 'to': 'S0', 'kind': 'phosphorescence'},
    ],
}


def jablonski(spec: Mapping[str, Any], output=None) -> dict[str, Any]:
    """Jablonski diagram: electronic states with vibrational levels and their transitions.

    ``states``: ``{"id", "label", "energy", "multiplicity": "singlet"|"triplet", "vib"}``.
    ``transitions``: ``{"from", "to", "kind", "label"}`` with ``kind`` one of absorption,
    fluorescence, phosphorescence, ic, isc, vr. Radiative transitions are straight arrows,
    non-radiative ones wavy. ``{"preset": "standard"}`` draws S0, S1, S2 and T1.
    """
    if spec.get('preset') is not None:
        if str(spec['preset']).lower() != 'standard':
            raise ValueError('The only Jablonski preset is "standard"')
        spec = {**_JABLONSKI_PRESET, **{k: v for k, v in spec.items() if k != 'preset'}}
    raw_states = spec.get('states')
    if not isinstance(raw_states, list) or len(raw_states) < 2:
        raise ValueError('A Jablonski diagram needs at least two "states"')
    default_vib = int(spec.get('vib', 3))
    states = {}
    for item in raw_states:
        sid = str(item.get('id'))
        if sid in states or sid == 'None':
            raise ValueError(f'Every state needs a unique "id" ({sid!r})')
        mult = str(item.get('multiplicity', 'triplet' if sid.upper().startswith('T') else 'singlet')).lower()
        if mult not in ('singlet', 'triplet'):
            raise ValueError(f'state {sid}: multiplicity must be "singlet" or "triplet"')
        vib = int(item.get('vib', default_vib))
        if not 0 <= vib <= 6:
            raise ValueError(f'state {sid}: "vib" must be 0 to 6')
        states[sid] = {'id': sid, 'label': str(item.get('label', sid)), 'mult': mult, 'vib': vib,
                       'energy': _energy(item.get('energy'), f'state {sid}')}
    ground = min(states.values(), key=lambda s: s['energy'])
    warnings = []
    transitions = []
    for i, item in enumerate(spec.get('transitions') or []):
        kind = str(item.get('kind', '')).lower()
        if kind not in _TRANSITIONS:
            raise ValueError(f'transition {i + 1}: kind must be one of {", ".join(_TRANSITIONS)}')
        rule = _TRANSITIONS[kind]
        src_id, dst_id = str(item.get('from')), str(item.get('to', item.get('from')))
        if src_id not in states or dst_id not in states:
            raise ValueError(f'transition {i + 1}: unknown state in {src_id!r} -> {dst_id!r}')
        src, dst = states[src_id], states[dst_id]
        name = f'{kind} {src_id} -> {dst_id}'
        if kind == 'vr':
            if src is not dst:
                raise ValueError(f'{name}: vibrational relaxation stays within one electronic state')
            if src['vib'] == 0:
                raise ValueError(f'{name}: the state has no vibrational levels to relax through')
        else:
            if src is dst:
                raise ValueError(f'{name}: the two states must differ')
            if rule['direction'] == 'up' and dst['energy'] <= src['energy']:
                raise ValueError(f'{name}: absorption must end in a higher state')
            if rule['direction'] == 'down' and dst['energy'] >= src['energy']:
                raise ValueError(f'{name}: {kind} must end in a lower state')
            same = src['mult'] == dst['mult']
            if rule['spin'] == 'same' and not same:
                raise ValueError(f'{name}: {kind} keeps the spin multiplicity; between a singlet and a triplet '
                                 'use "isc" (non-radiative) or "phosphorescence" (radiative)')
            if rule['spin'] == 'different' and same:
                raise ValueError(f'{name}: {kind} changes the spin multiplicity; both states are {src["mult"]}s')
            if kind == 'isc' and dst['energy'] > src['energy']:
                warnings.append(f'{name} goes uphill (reverse intersystem crossing, thermally activated)')
        transitions.append({'kind': kind, 'src': src, 'dst': dst, 'label': item.get('label', rule['label']),
                            'color': resolve_color(item.get('color'), rule['color'])})

    height = float(spec.get('height', 190.0))
    ordered = list(states.values())
    if _spread(ordered, 'energy', height, 36.0):
        warnings.append('close states were moved apart: the vertical spacing is not to scale')
    vib_gap = 5.0
    singlet_n = sum(1 for t in transitions if t['kind'] != 'isc' and t['src']['mult'] == 'singlet'
                    and t['dst']['mult'] == 'singlet')
    triplet_n = sum(1 for t in transitions if t['kind'] != 'isc' and 'triplet' in (t['src']['mult'], t['dst']['mult']))
    slot = 20.0
    s_width = max(70.0, 18.0 + slot * max(singlet_n, 1))
    has_triplet = any(s['mult'] == 'triplet' for s in ordered)
    t_left = s_width + 34.0
    t_width = max(46.0, 18.0 + slot * max(triplet_n, 1))
    c = Canvas()
    for s in ordered:
        if s['mult'] == 'singlet':
            s['x1'], s['x2'] = 0.0, s_width
        else:
            s['x1'], s['x2'] = t_left, t_left + t_width
        if s is ground and has_triplet:
            s['x2'] = t_left + t_width
        c.segment((s['x1'], s['y']), (s['x2'], s['y']))
        c.block((s['x1'], s['y'], s['x2'], s['y']), 1.5)
        for v in range(1, s['vib'] + 1):
            c.segment((s['x1'], s['y'] - v * vib_gap), (s['x2'], s['y'] - v * vib_gap))
        if s['mult'] == 'singlet':
            c.block(c.label((s['x1'] - 6.0, s['y']), s['label'], align='Right', valign='middle'))
        else:
            c.block(c.label((s['x2'] + 6.0, s['y']), s['label'], align='Left', valign='middle'))

    def top(state):
        return state['y'] - state['vib'] * vib_gap

    next_slot = {'singlet': 14.0, 'triplet': t_left + 14.0}
    drawn = []
    for t in transitions:
        src, dst, kind = t['src'], t['dst'], t['kind']
        if kind == 'isc':
            left, right = (src, dst) if src['x1'] <= dst['x1'] else (dst, src)
            a = (src['x2'] if src is left else src['x1'], src['y'])
            b = (dst['x1'] if dst is right else dst['x2'], top(dst) if dst['energy'] < src['energy'] else dst['y'])
            c.wavy(a, b, color=t['color'])
            anchor = ((a[0] + b[0]) / 2, min(a[1], b[1]) - 5.0)
            candidates = [(anchor, 'Center', 'baseline'), ((anchor[0], max(a[1], b[1]) + 12.0), 'Center', 'baseline')]
        else:
            column = 'triplet' if 'triplet' in (src['mult'], dst['mult']) else 'singlet'
            x = next_slot[column]
            next_slot[column] += slot
            if kind == 'vr':
                a, b = (x, top(src) ), (x, src['y'] - 1.0)
            elif kind == 'absorption':
                a, b = (x, src['y'] - 1.0), (x, top(dst) + 1.0)
            elif kind == 'ic':
                a, b = (x, src['y'] + 1.0), (x, top(dst) - 1.0)
            else:  # emission ends on an excited vibrational level of the lower state
                a, b = (x, src['y'] + 1.0), (x, dst['y'] - min(dst['vib'], 2) * vib_gap - 1.0)
            if _TRANSITIONS[kind]['radiative']:
                c.arrow(a, b, color=t['color'], head_size=800)
            else:
                c.wavy(a, b, color=t['color'])
            c.block((x, a[1], x, b[1]), 3.0)
            mid = (a[1] + b[1]) / 2
            candidates = [((x + 5.0, mid), 'Left', 'middle'), ((x - 5.0, mid), 'Right', 'middle'),
                          ((x + 5.0, mid - 12.0), 'Left', 'middle'), ((x + 5.0, mid + 12.0), 'Left', 'middle')]
        if t['label']:
            _, clear = c.place(candidates, str(t['label']), color=t['color'])
            if not clear:
                warnings.append(f'the label of {kind} {src["id"]} -> {dst["id"]} overlaps other ink')
        drawn.append({'kind': kind, 'from': src['id'], 'to': dst['id'],
                      'radiative': _TRANSITIONS[kind]['radiative'], 'energy_change': dst['energy'] - src['energy']})
    if spec.get('axis', True):
        left = min(box[0] for box in c.text_boxes) - 12.0
        c.arrow((left, ground['y'] + 6.0), (left, min(top(s) for s in ordered) - 14.0))
        c.label((left - 4.0, min(top(s) for s in ordered) - 20.0), spec.get('y_label', 'Energy'))
    report = {'diagram': 'jablonski', 'states': [{'id': s['id'], 'energy': s['energy'], 'multiplicity': s['mult']}
                                                  for s in states.values()],
              'transitions': drawn, 'warnings': warnings}
    return _result(c, output, report)
