"""Apply a house style's drawing conventions to a scheme drawn by ``draw_figure``.

The scheme is drawn at ACS geometry first; this module then edits the CDXML:
compound-number face and colour, where the yield goes, which groups become
abbreviation labels, substrate colours and the colour of bonds formed in a step.
The measurement preset is applied afterwards by ``figure_draw.styled``. Every
convention that is not applied is reported with the reason, never guessed.
"""
from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET
from collections.abc import Mapping
from typing import Any

from rdkit import Chem
from rdkit.Chem import rdDepictor

from ..chemistry_semantics import read_fragments, semantic_key
from ..constants import ACS_LABEL_FACE, ACS_LABEL_FONT, ACS_LABEL_SIZE
from ..overlay_geometry import (CLOSED_DASHED_CURVE, GENERIC_RING_CLEARANCE, OVERLAY_PAD, choose_generic_ring,
                                overlay_curve_points)  # noqa: F401  (OVERLAY_PAD re-exported)
from ..chemdraw.style_presets import style_preset
from ..publication.house_styles import (
    ABBREVIATIONS, APPLIED_FIGURE_CONVENTIONS, CONVENTION_KEYS, HouseStyle, group_name, resolve_abbreviation,
)
from ..render import renderer

_YIELD_VALUE = re.compile(r"\s*\(?\s*(\d+(?:\.\d+)?)\s*%?\s*(?:yield)?\s*\)?\s*", re.IGNORECASE)


def _as_list(value: Any) -> list:
    if value is None:
        return []
    return list(value) if isinstance(value, (list, tuple)) else [value]


def format_yield(text: str, template: str | None) -> str:
    """``template`` filled with the number of a yield such as "85%"; other text is kept."""
    match = _YIELD_VALUE.fullmatch(str(text))
    if not template or not match:
        return str(text)
    return template.replace("{value}", match.group(1))


def step_yield(step: Mapping, house: HouseStyle | None) -> str | None:
    """The yield text drawn under the arrow, or None when the house style moves it."""
    raw = step.get("yield")
    if raw in (None, ""):
        return None
    if house is None:
        return str(raw)
    if house.convention("yield_placement", "under_arrow") != "under_arrow":
        return None
    return format_yield(str(raw), house.convention("yield_format"))


def split_conditions(above: list[str], below: list[str], house: HouseStyle | None) -> tuple[list, list]:
    split = house.convention("conditions_split") if house else None
    if split == "all_above":
        return above + below, []
    if split == "all_below":
        return [], above + below
    return above, below


def final_products(brief: Mapping) -> list[str]:
    substrates = {s for step in brief["steps"] for s in _as_list(step.get("substrates"))}
    out: list[str] = []
    for step in brief["steps"]:
        for p in _as_list(step.get("products")):
            if p not in substrates and p not in out:
                out.append(p)
    return out


def add_highlight_fills(brief: dict, grounded: list[dict], house: HouseStyle | None) -> str | None:
    """Ask the ring_fills decoration for the largest ring of each final product."""
    color = house.convention("highlight_fill") if house else None
    if not color:
        return None
    smiles = {g["id"]: g["smiles"] for g in grounded}
    filled = 0
    for entry in brief["species"]:
        if not isinstance(entry, dict) or entry.get("id") not in final_products(brief) or entry.get("ring_fills"):
            continue
        mol = Chem.MolFromSmiles(smiles.get(str(entry["id"])) or "")
        rings = list(mol.GetRingInfo().AtomRings()) if mol is not None else []
        if rings:
            largest = max(range(len(rings)), key=lambda i: len(rings[i]))
            entry["ring_fills"] = [{"ring_index": largest, "color": color}]
            filled += 1
    return "highlight_fill" if filled else None


# --- document helpers ----------------------------------------------------------

class _Colors:
    """Colour-table indices, adding entries as needed (entry k is index k + 2)."""

    def __init__(self, root: ET.Element):
        self.table = root.find("colortable")
        if self.table is None:
            self.table = ET.Element("colortable")
            root.insert(0, self.table)

    def index(self, hex_color: str) -> str:
        text = hex_color.lstrip("#")
        rgb = tuple(round(int(text[i:i + 2], 16) / 255.0, 4) for i in (0, 2, 4))
        if rgb == (0.0, 0.0, 0.0):
            return "0"
        for k, entry in enumerate(self.table.findall("color")):
            if tuple(round(float(entry.get(c, "0")), 4) for c in "rgb") == rgb:
                return str(k + 2)
        ET.SubElement(self.table, "color", {c: f"{v:g}" for c, v in zip("rgb", rgb)})
        return str(len(self.table.findall("color")) + 1)

    def hex_of(self, color_index: str | None) -> str:
        """Resolve a CDXML color attribute to canonical uppercase #RRGGBB (default/black -> #000000)."""
        if not color_index or color_index in ("0", "1"):
            return "#000000"
        try:
            idx = int(color_index) - 2
        except ValueError:
            return "#000000"
        entries = self.table.findall("color")
        if not (0 <= idx < len(entries)):
            return "#000000"
        entry = entries[idx]
        r = max(0, min(255, round(float(entry.get("r", "0")) * 255)))
        g = max(0, min(255, round(float(entry.get("g", "0")) * 255)))
        b = max(0, min(255, round(float(entry.get("b", "0")) * 255)))
        return f"#{r:02X}{g:02X}{b:02X}"


def _text_of(t: ET.Element) -> str:
    return "".join(s.text or "" for s in t.iter("s"))


def _point(el: ET.Element) -> tuple[float, float]:
    x, y = (el.get("p") or "0 0").split()[:2]
    return float(x), float(y)


def _with_weight(face: str | None, bold: bool) -> str:
    """A run's face made bold or plain, its other bits (italic, subscript, formula) kept."""
    value = int(face or 0) if str(face or "0").isdigit() else 0
    return str((value & ~1) | (1 if bold else 0))


def _species_fragments(root: ET.Element, cdxml: str, grounded: list[dict]):
    """(species id, fragment element, fragment mol) for every drawn species, in document order."""
    page = root.find("page")
    frag_els = {f.get("id", ""): f for f in page.iter("fragment")}
    key_to_ids: dict[str, list[str]] = {}
    flat_to_ids: dict[str, list[str]] = {}
    for g in grounded:
        if g.get("conformer"):
            for key in g.get("inventory") or []:
                key_to_ids.setdefault(key, []).append(g["id"])
            continue
        if not g.get("smiles"):
            continue
        mol = Chem.MolFromSmiles(g["smiles"])
        if mol is not None:
            key_to_ids.setdefault(semantic_key(mol), []).append(g["id"])
            flat_to_ids.setdefault(Chem.MolToSmiles(mol, isomericSmiles=False), []).append(g["id"])
    seen: dict[str, int] = {}
    out = []
    for frag_id, frag_mol in read_fragments(cdxml):
        el = frag_els.get(str(frag_id))
        if el is None:
            continue
        key = semantic_key(frag_mol)
        ids = key_to_ids.get(key, [])
        if not ids:
            flat = Chem.MolToSmiles(frag_mol, isomericSmiles=False)
            ids = flat_to_ids.get(flat, [])
            key = f"flat:{flat}"
        if not ids:
            continue
        n = seen.get(key, 0)
        seen[key] = n + 1
        out.append((ids[min(n, len(ids) - 1)], el, frag_mol))
    return out


def _atom_nodes(frag_el: ET.Element, frag_mol: Any, src_mol: Any) -> list[ET.Element] | None:
    """The drawn <n> of every atom of the species SMILES (by substructure match and position)."""
    top_nodes = [n for n in frag_el.findall("n") if n.get("NodeType") != "ExternalConnectionPoint"]
    if not top_nodes or frag_mol is None or src_mol is None or not frag_mol.GetNumConformers():
        return None
    targets: list[tuple[tuple[float, float], ET.Element]] = []
    for n in top_nodes:
        if n.get("p"):
            targets.append((_point(n), n))
        # Readback expands nested <fragment> inside NodeType="Fragment"; map inner atoms back
        # to their enclosing top-level fragment node instead of stealing a distant ring atom.
        if n.get("NodeType") == "Fragment":
            for inner in n.iter("n"):
                if inner is not n and inner.get("NodeType") != "ExternalConnectionPoint" and inner.get("p"):
                    targets.append((_point(inner), n))
    if not targets:
        return None
    match = frag_mol.GetSubstructMatch(src_mol)
    if len(match) != src_mol.GetNumAtoms():
        return None
    conf = frag_mol.GetConformer()
    out = []
    used_plain: set[int] = set()
    for idx in match:
        pos = conf.GetAtomPosition(idx)
        x, y = pos.x / 65536.0, -pos.y / 65536.0
        # Prefer unused plain <n> nodes on coordinate ties (e.g. overlapping phenyl vertices pre-abbreviation)
        # so two distinct atoms never collapse onto the same <n> and orphan the other.
        chosen = min(
            targets,
            key=lambda item: (
                round((item[0][0] - x) ** 2 + (item[0][1] - y) ** 2, 3),
                1 if (item[1].get("NodeType") != "Fragment" and id(item[1]) in used_plain) else 0,
            ),
        )[1]
        if chosen.get("NodeType") != "Fragment":
            used_plain.add(id(chosen))
        out.append(chosen)
    return out


def _bond_elements(frag_el: ET.Element) -> dict[frozenset, ET.Element]:
    return {frozenset((b.get("B"), b.get("E"))): b for b in frag_el.findall("b")}


def _frag_box(frag_el: ET.Element) -> tuple[float, float, float, float]:
    pts = [_point(n) for n in frag_el.findall("n")]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return min(xs), min(ys), max(xs), max(ys)


def _visible_frag_box(frag_el: ET.Element) -> tuple[float, float, float, float]:
    """Visible bounding box of direct (non-hidden) nodes plus their direct atom/abbreviation labels."""
    x1, y1, x2, y2 = _frag_box(frag_el)
    for n in frag_el.findall("n"):
        nx, ny = _point(n)
        for t in n.findall("t"):
            bb = t.get("BoundingBox")
            if bb:
                parts = [float(v) for v in bb.split()[:4]]
                if len(parts) == 4:
                    x1 = min(x1, parts[0], parts[2])
                    y1 = min(y1, parts[1], parts[3])
                    x2 = max(x2, parts[0], parts[2])
                    y2 = max(y2, parts[1], parts[3])
                    continue
            txt = _text_of(t).strip()
            if txt:
                hw = max(3.5, _label_width(txt) / 2.0)
                x1, x2 = min(x1, nx - hw), max(x2, nx + hw)
                y1, y2 = min(y1, ny - 5.0), max(y2, ny + 5.0)
    return x1, y1, x2, y2


def _label_of(page: ET.Element, frag_el: ET.Element, label: str | None) -> ET.Element | None:
    """The compound-number <t> drawn under (or above, on a catalytic cycle) a fragment."""
    if not label:
        return None
    x1, y1, x2, y2 = _frag_box(frag_el)
    atom_labels = {id(t) for f in page.iter("fragment") for t in f.iter("t")}
    candidates = [t for t in page.iter("t") if id(t) not in atom_labels and _text_of(t) == label
                  and x1 - 12 <= _point(t)[0] <= x2 + 12
                  and (y1 - 36 <= _point(t)[1] <= y2 + 72)]
    return min(candidates, key=lambda t: min(abs(_point(t)[1] - y2), abs(_point(t)[1] - y1)), default=None)


def _paint(el: ET.Element, index: str) -> None:
    el.set("color", index)
    for s in el.iter("s"):
        s.set("color", index)


# --- conventions ---------------------------------------------------------------

# Arial cap height as a fraction of the font size, to turn a measured bond/cap ratio into points.
_CAP_HEIGHT_EM = 0.716
_LABEL_SIZE_RANGE = (6.0, 14.0)
_ARROW_BONDS_RANGE = (3.0, 16.0)


def measured_arrow_bonds(house: HouseStyle | None) -> float | None:
    """The shortest arrow in bond lengths from the card's measurements, or None."""
    value = (house.measured or {}).get("arrow_length_over_bond_length") if house else None
    if not isinstance(value, (int, float)) or value <= 0:
        return None
    return min(max(float(value), _ARROW_BONDS_RANGE[0]), _ARROW_BONDS_RANGE[1])


def apply_measured_geometry(
    cdxml: Any,
    house: HouseStyle,
    slug: str,
    *,
    overrides: Mapping[str, Any] | None = None,
) -> tuple[Any, list[str], list[str]]:
    """Line width, bold width and atom-label size from the card's ``measured`` ratios.

    The preset fixes the bond length; the ratios measured on the published figures then set
    the bond line width, the wedge width and the atom-label size relative to it.
    Any explicit ``overrides`` (``line_width``, ``bold_width``, ``hash_spacing``) from the
    brief take precedence over the card's measured ratios.
    """
    measured = house.measured or {}
    ov = overrides or {}
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    bond = float(root.get("BondLength") or style_preset(slug)["attributes"]["BondLength"])
    applied: list[str] = []
    skipped: list[str] = []

    def ratio(key: str) -> float | None:
        value = measured.get(key)
        return float(value) if isinstance(value, (int, float)) and value > 0 else None

    line = ratio("line_width_over_bond_length")
    if line and ov.get("line_width") is None:
        width = min(max(line * bond, 0.3), 3.0)
        old = root.get("LineWidth")
        root.set("LineWidth", f"{width:.3g}")
        for el in root.iter():
            if el is not root and "LineWidth" in el.attrib and el.get("LineWidth") == old:
                el.set("LineWidth", f"{width:.3g}")
        applied.append(f"measured.line_width={width:.3g} pt")
    bold = ratio("bold_width_over_bond_length")
    if bold and ov.get("bold_width") is None:
        # Cap raster-measured wedge ratios at ChemDraw's publication ceiling (0.18 * BondLength;
        # stock ACS 1996 / Nature / Wiley sheets sit at 0.13-0.16) so anti-aliased crops never
        # bloat wedges to > 4 pt; explicit brief bold_width overrides remain unrestricted up to 6 pt.
        eff_bold = min(bold, 0.18) * bond
        root.set("BoldWidth", f"{min(max(eff_bold, 0.8), 6.0):.3g}")
        applied.append(f"measured.bold_width={root.get('BoldWidth')} pt")
    if ov.get("hash_spacing") is not None:
        root.set("HashSpacing", f"{float(ov['hash_spacing']):.3g}")
    cap = ratio("bond_length_over_cap_height")
    if cap:
        size = min(max(bond / cap / _CAP_HEIGHT_EM, _LABEL_SIZE_RANGE[0]), _LABEL_SIZE_RANGE[1])
        old_size = root.get("LabelSize")
        text_size = f"{size:.3g}"
        root.set("LabelSize", text_size)
        # Atom labels are the text inside nodes; compound numbers and conditions keep their size.
        for node in root.iter("n"):
            for run in node.iter("s"):
                if old_size is None or run.get("size") in (None, old_size):
                    run.set("size", text_size)
        applied.append(f"measured.atom_label_size={text_size} pt")
    if measured_arrow_bonds(house):
        applied.append(f"measured.arrow_length>={measured_arrow_bonds(house):.3g} bonds")
    if not applied:
        return cdxml, applied, skipped
    wrapped = renderer._ValidatedCDXML('<?xml version="1.0" encoding="UTF-8" ?>\n'
                                       + ET.tostring(root, encoding="unicode"))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped, applied, skipped


# Curved-arrow width as a multiple of the preset's bond line width.
_ARROW_WEIGHTS = {"thin": 0.75, "bond": 1.0, "bold": 1.5}


def apply_figure_type_conventions(cdxml: Any, house: HouseStyle, figure_type: str,
                                  slug: str) -> tuple[Any, list[str], list[str]]:
    """Apply a card's ``figure_types`` section to a styled drawing; (cdxml, applied, skipped).

    Mechanisms take ``curved_arrow_color`` and ``curved_arrow_weight`` on their curved arrows;
    catalytic cycles take ``cycle_arrow_color`` on the cycle arrows. Every other convention of
    the section is guidance for whoever finishes the figure and is listed as skipped.
    """
    section = house.figure_types.get(figure_type) or {}
    conventions = {k: v for k, v in (section.get("conventions") or {}).items() if v is not None}
    if not section:
        return cdxml, [], [f"{house.slug} describes no {figure_type} figures; only its base preset was applied"]
    applied: list[str] = []
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    colors = _Colors(root)
    width = float(root.get("LineWidth") or style_preset(slug)["attributes"]["LineWidth"])
    if figure_type == "mechanism":
        # Curved arrows: ChemDraw's arc arrows, and Bezier curves drawn by hand or by older files.
        curves = list(root.iter("curve")) + [a for a in root.iter("arrow") if a.get("AngularSize")]
        color = conventions.get("curved_arrow_color")
        if color and curves:
            index = colors.index(color)
            for curve in curves:
                curve.set("color", index)
            applied.append(f"mechanism.curved_arrow_color={color}")
        weight = conventions.get("curved_arrow_weight")
        if weight in _ARROW_WEIGHTS and curves:
            for curve in curves:
                curve.set("LineWidth", f"{width * _ARROW_WEIGHTS[weight]:g}")
            applied.append(f"mechanism.curved_arrow_weight={weight}")
    elif figure_type == "catalytic_cycle":
        color = conventions.get("cycle_arrow_color")
        arrows = list(root.iter("arrow"))
        if color and arrows:
            index = colors.index(color)
            for arrow in arrows:
                arrow.set("color", index)
            applied.append(f"catalytic_cycle.cycle_arrow_color={color}")
    done = {entry.split("=", 1)[0].split(".", 1)[1] for entry in applied}
    tool_keys = set(APPLIED_FIGURE_CONVENTIONS.get(figure_type, ()))
    skipped = [f"{figure_type}.{key}={value}: guidance for finishing the figure, not drawn by the tool"
               for key, value in conventions.items() if key not in done and key not in tool_keys]
    skipped += [f"{figure_type}.{key}: nothing to apply it to in this drawing"
                for key in conventions if key in tool_keys and key not in done]
    if not applied:
        return cdxml, applied, skipped
    wrapped = renderer._ValidatedCDXML('<?xml version="1.0" encoding="UTF-8" ?>\n'
                                       + ET.tostring(root, encoding="unicode"))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped, applied, skipped


def apply_house_conventions(cdxml: Any, brief: Mapping, grounded: list[dict],
                            house: HouseStyle) -> tuple[Any, list[str], list[str], list[str]]:
    """Edit the drawn scheme; returns (cdxml, applied, skipped reasons, warnings)."""
    applied: list[str] = []
    skipped: list[str] = []
    warnings: list[str] = []
    root = ET.fromstring(str(cdxml))
    page = root.find("page")
    colors = _Colors(root)
    labels = {g["id"]: (str(g["label"]) if g.get("label") else None) for g in grounded}
    smiles = {g["id"]: g["smiles"] for g in grounded}
    drawn = _species_fragments(root, str(cdxml), grounded)
    first: dict[str, tuple] = {}
    for sp_id, el, mol in drawn:
        first.setdefault(sp_id, (el, mol))
    used_ids = [int(v) for el in root.iter() for v in [el.get("id")] if v and v.isdigit()]
    ids = renderer._IDGen(max(used_ids, default=1000) + 1)

    # Compound numbers: face and colour.
    face = house.convention("compound_label_face")
    label_color = house.convention("compound_label_color")
    label_els = [(sp_id, _label_of(page, el, labels.get(sp_id))) for sp_id, el, _ in drawn]
    label_els = [(sp_id, t) for sp_id, t in label_els if t is not None]
    if face in ("bold", "plain"):
        for _, t in label_els:
            for s in t.iter("s"):
                s.set("face", _with_weight(s.get("face"), face == "bold"))
        applied.append(f"compound_label_face={face}")
    if label_color and label_color.upper() != "#000000":
        index = colors.index(label_color)
        for _, t in label_els:
            _paint(t, index)
        applied.append("compound_label_color")
    if house.convention("compound_label_italic_suffix"):
        skipped.append("compound_label_italic_suffix: not applied yet; labels keep one face")

    # Yield placement.
    placement = house.convention("yield_placement", "under_arrow")
    template = house.convention("yield_format")
    yields = [(n, step) for n, step in enumerate(brief["steps"], 1) if step.get("yield") not in (None, "")]
    if placement == "under_arrow":
        if yields and house.convention("yield_placement") == "under_arrow":
            applied.append("yield_placement=under_arrow")
        if yields and template:
            applied.append("yield_format")
    elif yields:
        label_by_id = dict(label_els)
        for number, step in yields:
            text = format_yield(str(step["yield"]), template)
            product = _as_list(step.get("products"))[0]
            if product not in first:
                warnings.append(f"Step {number}: the product is not drawn, so its yield {text} was not placed.")
                continue
            frag_el = first[product][0]
            label_t = label_by_id.get(product)
            if placement.startswith("after_product_label") and label_t is not None:
                if placement == "after_product_label_parenthesised":
                    suffix = " " + (text if text.startswith("(") else f"({text})")
                else:
                    suffix = house.convention("yield_separator", ", ") + text
                last = list(label_t.iter("s"))[-1]
                run = ET.SubElement(label_t, "s", dict(last.attrib))
                run.set("face", "0")
                run.text = suffix
                _resize_text_box(label_t)
                continue
            if label_t is not None:
                x, y = _point(label_t)
                y += renderer._LINE_ADVANCE
            else:
                x1, _, x2, y2 = _frag_box(frag_el)
                x, y = (x1 + x2) / 2.0, y2 + 14.0
                if placement.startswith("after_product_label"):
                    skipped.append(f"step {number}: the product has no label, so the yield is drawn under it")
            xml, _ = renderer._build_text_element([text], x, y, ids, use_formatting=False)
            new_t = ET.fromstring(xml)
            if label_t is not None:
                for s in new_t.iter("s"):
                    s.set("face", "0")
            page.append(new_t)
        applied.append(f"yield_placement={placement}")

    # Colours of substrates and of the bonds formed in each step.
    substrate_colors = house.convention("substrate_colors")
    if substrate_colors:
        made = set(final_products(brief)) | {p for st in brief["steps"] for p in _as_list(st.get("products"))}
        painted: set[str] = set()
        for step in brief["steps"]:
            for i, sp_id in enumerate(_as_list(step.get("substrates"))):
                if i >= len(substrate_colors) or sp_id in made or sp_id in painted or sp_id not in first:
                    continue
                index = colors.index(substrate_colors[i])
                frag_el = first[sp_id][0]
                for el in list(frag_el.findall("n")) + list(frag_el.findall("b")):
                    _paint(el, index)
                painted.add(sp_id)
        applied.append("substrate_colors")
    new_bond_color = house.convention("new_bond_color")
    if new_bond_color:
        coloured = _color_new_bonds(brief, smiles, first, colors.index(new_bond_color), warnings)
        if coloured:
            applied.append("new_bond_color")
        else:
            skipped.append("new_bond_color: no formed bond could be mapped; bonds left black")

    # Reagent text colour.
    reagent_color = house.convention("reagent_text_color")
    if reagent_color and reagent_color.upper() != "#000000":
        index = colors.index(reagent_color)
        texts = {t.get("id"): t for t in page.findall("t")}
        for step_el in root.iter("step"):
            for attr in ("ReactionStepObjectsAboveArrow", "ReactionStepObjectsBelowArrow"):
                for tid in (step_el.get(attr) or "").split():
                    if tid in texts:
                        _paint(texts[tid], index)
        applied.append("reagent_text_color")

    if house.convention("show_plus_sign") is False:
        for t in [t for t in page.findall("t") if _text_of(t).strip() == "+"]:
            page.remove(t)
        applied.append("show_plus_sign=false")
    elif house.convention("show_plus_sign") is True:
        applied.append("show_plus_sign=true")
    if reagent_color and reagent_color.upper() == "#000000":
        applied.append("reagent_text_color=#000000")
    layout = house.convention("substrate_layout")
    if layout and any(len(_as_list(st.get("substrates"))) > 1 for st in brief["steps"]):
        applied.append(f"substrate_layout={layout}")

    # abbreviate_groups is applied by apply_species_styling, after the brief's own colours.

    if house.convention("aromatic_rings") == "circle":
        skipped.append("aromatic_rings=circle: rings are drawn as Kekule structures")
    if house.convention("conditions_split") in ("all_above", "all_below"):
        applied.append(f"conditions_split={house.convention('conditions_split')}")
    if house.convention("conditions_split") == "reagents_above_solvent_below":
        skipped.append("conditions_split: the brief's above/below lines are kept as given")

    for key in CONVENTION_KEYS:
        if house.conventions.get(key) is None:
            skipped.append(f"{key}: not specified by the card")
    text = '<?xml version="1.0" encoding="UTF-8" ?>\n' + ET.tostring(root, encoding="unicode")
    wrapped = renderer._ValidatedCDXML(text)
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped, applied, skipped, warnings


SPECIES_STYLE_KEYS = (
    "color", "atom_colors", "bond_colors", "abbreviate", "disconnections",
    "dashed_bonds", "atom_badges",
)
DISCONNECTION_STYLES = ("wavy", "dashed", "colored")
DASHED_BOND_STYLES = ("dash", "partial_double")
ATOM_BADGE_SHAPES = ("circle", "rounded_box", "dot")
FACE_BITS = {"bold": 1, "italic": 2}


def species_style_errors(entry: Mapping) -> list[str]:
    """Problems with a species' colour, abbreviation and disconnection keys, for the brief check."""
    ident = entry.get("id")
    errors: list[str] = []

    def bad_color(value: Any) -> bool:
        return not (isinstance(value, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", value))

    if "color" in entry and bad_color(entry["color"]):
        errors.append(f"Species {ident}: color must be a hex colour like #D55E00.")
    for key, item_key in (("atom_colors", "atoms"), ("bond_colors", "bonds")):
        for item in _as_list(entry.get(key)):
            if not isinstance(item, Mapping) or bad_color(item.get("color")):
                errors.append(f"Species {ident}: every {key} entry needs a hex color.")
                continue
            members = item.get(item_key)
            if item_key == "atoms":
                ok = isinstance(members, list) and members and all(isinstance(i, int) for i in members)
            else:
                ok = isinstance(members, list) and members and all(
                    isinstance(p, list) and len(p) == 2 and all(isinstance(i, int) for i in p) for p in members)
            if not ok:
                shape = "atom indices" if item_key == "atoms" else "[i, j] pairs of atom indices"
                errors.append(f"Species {ident}: {key}.{item_key} must be a list of {shape} (SMILES order, from 0).")
            if key == "bond_colors" and "bold" in item and not isinstance(item["bold"], bool):
                errors.append(f"Species {ident}: bond_colors.bold must be a boolean.")
    if "disconnections" in entry:
        for item in _as_list(entry.get("disconnections")):
            if not isinstance(item, Mapping):
                errors.append(f"Species {ident}: every disconnections entry must be an object {{bond: [i, j], color?, style?}}.")
                continue
            pair = item.get("bond")
            if not (isinstance(pair, list) and len(pair) == 2 and all(isinstance(i, int) for i in pair)):
                errors.append(f"Species {ident}: disconnections.bond must be a pair [i, j] of atom indices.")
            if item.get("color") is not None and bad_color(item["color"]):
                errors.append(f"Species {ident}: disconnections.color must be a hex colour like #DC3220.")
            if item.get("style") is not None and item["style"] not in DISCONNECTION_STYLES:
                errors.append(f"Species {ident}: disconnections.style must be one of {list(DISCONNECTION_STYLES)}.")
    if "abbreviate" in entry:
        groups = entry["abbreviate"]
        if not isinstance(groups, list):
            errors.append(f"Species {ident}: abbreviate must be a list of group names, or [] for none.")
        else:
            bad = [g for g in groups if resolve_abbreviation(str(g)) is None]
            if bad:
                errors.append(f"Species {ident}: abbreviate names unknown groups {bad}; known: {', '.join(ABBREVIATIONS)}")
    if "dashed_bonds" in entry:
        raw_db = entry.get("dashed_bonds")
        if not isinstance(raw_db, list):
            errors.append(f"Species {ident}: dashed_bonds must be a list of [i, j] pairs or {{atoms: [i, j], style?, color?}}.")
        else:
            for item in raw_db:
                if isinstance(item, (list, tuple)):
                    pair, style, color = item, "dash", None
                elif isinstance(item, Mapping):
                    extra_db = sorted(set(item) - {"atoms", "style", "color"})
                    if extra_db:
                        errors.append(f"Species {ident}: dashed_bonds has unknown keys {extra_db}.")
                    pair = item.get("atoms")
                    style = item.get("style", "dash")
                    color = item.get("color")
                else:
                    errors.append(f"Species {ident}: each dashed_bonds item must be [i, j] or {{atoms: [i, j], style?, color?}}.")
                    continue
                if not (isinstance(pair, (list, tuple)) and len(pair) == 2
                        and all(isinstance(i, int) and not isinstance(i, bool) and i >= 0 for i in pair)
                        and pair[0] != pair[1]):
                    errors.append(f"Species {ident}: dashed_bonds atoms must be two distinct non-negative indices [i, j].")
                if style not in DASHED_BOND_STYLES:
                    errors.append(f"Species {ident}: dashed_bonds style must be one of {list(DASHED_BOND_STYLES)}.")
                if color is not None and bad_color(color):
                    errors.append(f"Species {ident}: dashed_bonds color must be a hex colour like #000000.")
    if "atom_badges" in entry:
        raw_ab = entry.get("atom_badges")
        if not isinstance(raw_ab, list):
            errors.append(f"Species {ident}: atom_badges must be a list of {{atom, shape?, fill?, text_color?, border?, radius?}}.")
        else:
            for item in raw_ab:
                if not isinstance(item, Mapping):
                    errors.append(f"Species {ident}: each atom_badges entry must be an object.")
                    continue
                extra_ab = sorted(set(item) - {
                    "atom", "shape", "fill", "text_color", "border", "radius", "width", "height",
                    "suffix", "suffix_side",
                })
                if extra_ab:
                    errors.append(f"Species {ident}: atom_badges has unknown keys {extra_ab}.")
                atom_idx = item.get("atom")
                if not (isinstance(atom_idx, int) and not isinstance(atom_idx, bool) and atom_idx >= 0):
                    errors.append(f"Species {ident}: atom_badges.atom must be a non-negative integer.")
                shape = item.get("shape", "circle")
                if shape not in ATOM_BADGE_SHAPES:
                    errors.append(f"Species {ident}: atom_badges.shape must be one of {list(ATOM_BADGE_SHAPES)}.")
                if item.get("suffix") is not None and not (isinstance(item["suffix"], str) and item["suffix"].strip()):
                    errors.append(f"Species {ident}: atom_badges.suffix must be a non-empty string.")
                if item.get("suffix_side") not in (None, "right", "left"):
                    errors.append(f"Species {ident}: atom_badges.suffix_side must be 'right' or 'left'.")
                for ck in ("fill", "text_color", "border"):
                    if item.get(ck) is not None and bad_color(item[ck]):
                        errors.append(f"Species {ident}: atom_badges.{ck} must be a hex colour like #000000.")
                for nk in ("radius", "width", "height"):
                    val = item.get(nk)
                    if val is not None and not (isinstance(val, (int, float)) and not isinstance(val, bool) and val > 0):
                        errors.append(f"Species {ident}: atom_badges.{nk} must be a positive number.")
    return errors


def condition_line_errors(line: Any, where: str) -> list[str]:
    """A condition line is text, a run {text, color?, bold?, italic?} or a list of runs."""
    if isinstance(line, str):
        return []
    runs = line if isinstance(line, list) else [line]
    errors = []
    for run in runs:
        if not isinstance(run, Mapping) or not isinstance(run.get("text"), str) or not run["text"]:
            errors.append(f"{where}: a styled condition run needs a non-empty text.")
            continue
        unknown = sorted(set(run) - {"text", "color", "bold", "italic"})
        if unknown:
            errors.append(f"{where}: unknown keys {unknown} in a condition run.")
        color = run.get("color")
        if color is not None and not (isinstance(color, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", color)):
            errors.append(f"{where}: a condition run colour must be hex like #1F4E9E.")
    return errors


def condition_text(line: Any) -> str:
    """The plain text of a condition line."""
    if isinstance(line, str):
        return line
    runs = line if isinstance(line, list) else [line]
    return "".join(str(run.get("text", "")) for run in runs if isinstance(run, Mapping))


def _styled_runs(brief: Mapping) -> list[Mapping]:
    out = []
    for step in brief.get("steps") or []:
        for side in ("above", "below"):
            for line in _as_list(step.get(side)):
                if isinstance(line, str):
                    continue
                for run in (line if isinstance(line, list) else [line]):
                    if isinstance(run, Mapping) and (run.get("color") or run.get("bold") or run.get("italic")):
                        out.append(run)
    return out


def _style_text_span(t: ET.Element, run: Mapping, colors: "_Colors", done: set) -> bool:
    """Colour or set the face of the first not yet styled occurrence of ``run['text']`` in ``t``."""
    runs = list(t.findall("s"))
    text = "".join(s.text or "" for s in runs)
    # A long line may have been broken after a comma, so any whitespace matches any whitespace.
    pattern = r"\s+".join(re.escape(part) for part in str(run["text"]).split())
    for found in re.finditer(pattern, text):
        key = (id(t), found.start())
        if key in done:
            continue
        done.add(key)
        start, end = found.span()
        new_runs: list[ET.Element] = []
        pos = 0
        for s in runs:
            value = s.text or ""
            a, b = pos, pos + len(value)
            pos = b
            cuts = sorted({a, b, min(max(start, a), b), min(max(end, a), b)})
            for lo, hi in zip(cuts, cuts[1:]):
                piece = ET.Element("s", dict(s.attrib))
                piece.text = value[lo - a:hi - a]
                if start <= lo and hi <= end:
                    face = int(piece.get("face") or 0)
                    for name, bit in FACE_BITS.items():
                        if run.get(name):
                            face |= bit
                    piece.set("face", str(face))
                    if run.get("color"):
                        piece.set("color", colors.index(run["color"]))
                new_runs.append(piece)
        for s in runs:
            t.remove(s)
        for piece in new_runs:
            t.append(piece)
        return True
    return False


def _add_disconnection_mark(
    page: ET.Element,
    p1: tuple[float, float],
    p2: tuple[float, float],
    color_idx: str,
    style: str,
    ids: renderer._IDGen,
    line_width: str | None = None,
) -> None:
    """Draw a wavy or dashed retrosynthesis disconnection mark perpendicularly across bond p1-p2."""
    mx, my = (p1[0] + p2[0]) / 2.0, (p1[1] + p2[1]) / 2.0
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    blen = math.hypot(dx, dy) or 14.4
    ux, uy = dx / blen, dy / blen        # along bond
    nx, ny = -uy, ux                     # perpendicular to bond
    half = max(5.5, min(9.0, blen * 0.45))
    amp = 2.2
    if style == "dashed":
        x0, y0 = mx - nx * half, my - ny * half
        x1, y1 = mx + nx * half, my + ny * half
        attrs = {
            "id": str(ids.next()),
            "Z": str(ids.next()),
            "GraphicType": "Line",
            "LineType": "Dashed",
            "color": color_idx,
            "BoundingBox": f"{x0:.2f} {y0:.2f} {x1:.2f} {y1:.2f}",
        }
        if line_width:
            attrs["LineWidth"] = line_width
        ET.SubElement(page, "graphic", attrs)
        return
    # Native wavy S-curve: 3 anchor triples = 9 (x, y) points = 18 floats (multiple of 6)
    a0 = (mx - nx * half, my - ny * half)
    a1 = (mx, my)
    a2 = (mx + nx * half, my + ny * half)
    h0_out = (mx - nx * (half * 0.5) + ux * amp, my - ny * (half * 0.5) + uy * amp)
    h1_in = (mx - nx * (half * 0.25) + ux * amp, my - ny * (half * 0.25) + uy * amp)
    h1_out = (mx + nx * (half * 0.25) - ux * amp, my + ny * (half * 0.25) - uy * amp)
    h2_in = (mx + nx * (half * 0.5) - ux * amp, my + ny * (half * 0.5) - uy * amp)
    triples = [a0, a0, h0_out, h1_in, a1, h1_out, h2_in, a2, a2]
    xs = [pt[0] for pt in triples]
    ys = [pt[1] for pt in triples]
    pts_str = " ".join(f"{x:.2f} {y:.2f}" for x, y in triples)
    attrs = {
        "id": str(ids.next()),
        "Z": str(ids.next()),
        "CurveType": "0",
        "color": color_idx,
        "BoundingBox": f"{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}",
        "CurvePoints": pts_str,
    }
    if line_width:
        attrs["LineWidth"] = line_width
    ET.SubElement(page, "curve", attrs)


def _is_dark_hex(hex_color: str) -> bool:
    h = hex_color.lstrip("#")
    if len(h) != 6:
        return True
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    return (0.299 * r + 0.587 * g + 0.114 * b) < 140.0


def _cubic_line_curve_points(x1: float, y1: float, x2: float, y2: float) -> str:
    """Two ChemDraw (in-handle, anchor, out-handle) triples (6 points = 12 floats) for a straight segment."""
    return (
        f"{x1:.2f} {y1:.2f} {x1:.2f} {y1:.2f} {x1:.2f} {y1:.2f} "
        f"{x2:.2f} {y2:.2f} {x2:.2f} {y2:.2f} {x2:.2f} {y2:.2f}"
    )


def _apply_dashed_bond(
    page: ET.Element,
    node_a: ET.Element,
    node_b: ET.Element,
    bond_el: ET.Element | None,
    style: str,
    color_idx: str | None,
    ids: Any,
    doc_lw: str | None,
    frag_el: ET.Element | None = None,
) -> None:
    """Render an existing or forming/breaking bond as dashed or partial-double without altering graph readback."""
    if bond_el is not None:
        if style == "partial_double" and bond_el.get("Order") == "2":
            bond_el.set("Display2", "Dash")
            if color_idx is not None:
                _paint(bond_el, color_idx)
            return
        if style == "partial_double":
            # A partial-double backbone bond must stay a plain solid sigma bond + parallel dashed
            # curve, never a hashed/wedged bond stacked with dashes. If RDKit put stereo Display on
            # this bond, transfer it to an adjacent non-partial single substituent bond on the
            # chiral endpoint (which preserves CIP parity on any standard 120-deg 3-bond vertex).
            old_disp = bond_el.get("Display")
            if old_disp in ("WedgeBegin", "WedgedHashBegin", "WedgeEnd", "WedgedHashEnd"):
                bond_el.attrib.pop("Display", None)
                if frag_el is not None:
                    chiral_id = bond_el.get("B") if old_disp.endswith("Begin") else bond_el.get("E")
                    new_disp = "WedgeBegin" if "Hash" not in old_disp else "WedgedHashBegin"
                    for nb_b in frag_el.findall("b"):
                        if nb_b is bond_el or nb_b.get("Order") not in (None, "1") or nb_b.get("Display"):
                            continue
                        if nb_b.get("B") == chiral_id:
                            nb_b.set("Display", new_disp)
                            break
                        if nb_b.get("E") == chiral_id:
                            other_end = nb_b.get("B")
                            nb_b.set("B", chiral_id)
                            nb_b.set("E", other_end)
                            nb_b.set("Display", new_disp)
                            break
            # Existing single bond styled as partial double: keep Order="1" for exact readback and
            # add a parallel dashed curve offset to one side.
            ax, ay = _point(node_a)
            bx, by = _point(node_b)
            dx, dy = bx - ax, by - ay
            length = math.hypot(dx, dy)
            if length > 1e-3:
                ux, uy = dx / length, dy / length
                nx, ny = -uy, ux
                trim = min(2.2, length * 0.2)
                off = 2.4
                p1x, p1y = ax + ux * trim + nx * off, ay + uy * trim + ny * off
                p2x, p2y = bx - ux * trim + nx * off, by - uy * trim + ny * off
                attrs = {
                    "id": str(ids.next()),
                    "Z": str(ids.next()),
                    "LineType": "Dashed",
                    "CurveType": "2",
                    "BoundingBox": f"{min(p1x, p2x):.2f} {min(p1y, p2y):.2f} {max(p1x, p2x):.2f} {max(p1y, p2y):.2f}",
                    "CurvePoints": _cubic_line_curve_points(p1x, p1y, p2x, p2y),
                }
                if color_idx is not None:
                    attrs["color"] = color_idx
                if doc_lw:
                    attrs["LineWidth"] = doc_lw
                ET.SubElement(page, "curve", attrs)
            return
        bond_el.set("Display", "Dash")
        if color_idx is not None:
            _paint(bond_el, color_idx)
        return

    # Non-bonded pair (forming/breaking TS bond or intramolecular H-bond/coordination): draw a dashed
    # line trimmed back by atom label reach so heteroatom labels stay legible and readback stays exact.
    ax, ay = _point(node_a)
    bx, by = _point(node_b)
    dx, dy = bx - ax, by - ay
    length = math.hypot(dx, dy)
    if length <= 1e-3:
        return
    ux, uy = dx / length, dy / length
    reach_a = 6.5 if node_a.find("t") is not None else 2.5
    reach_b = 6.5 if node_b.find("t") is not None else 2.5
    max_trim = 0.35 * length
    ta, tb = min(reach_a, max_trim), min(reach_b, max_trim)
    p1x, p1y = ax + ux * ta, ay + uy * ta
    p2x, p2y = bx - ux * tb, by - uy * tb
    attrs = {
        "id": str(ids.next()),
        "Z": str(ids.next()),
        "LineType": "Dashed",
        "CurveType": "2",
        "BoundingBox": f"{min(p1x, p2x):.2f} {min(p1y, p2y):.2f} {max(p1x, p2x):.2f} {max(p1y, p2y):.2f}",
        "CurvePoints": _cubic_line_curve_points(p1x, p1y, p2x, p2y),
    }
    if color_idx is not None:
        attrs["color"] = color_idx
    if doc_lw:
        attrs["LineWidth"] = doc_lw
    ET.SubElement(page, "curve", attrs)


def _apply_atom_badge(
    page: ET.Element,
    node: ET.Element,
    badge: Mapping,
    colors: _Colors,
    ids: Any,
    doc_lw: str | None,
) -> None:
    """Draw a circular or rounded-box catalyst/metal badge behind an atom node."""
    ax, ay = _point(node)
    t_el = node.find("t")
    lbl = _text_of(t_el).strip() if t_el is not None else ""
    shape = str(badge.get("shape", "circle"))
    fill_hex = str(badge.get("fill") or ("#000000" if shape == "circle" else "#FFFFFF"))
    border_hex = badge.get("border")
    text_hex = str(badge.get("text_color") or ("#FFFFFF" if _is_dark_hex(fill_hex) else "#000000"))

    if shape == "dot":
        # Small solid synthon-origin marker dot placed cleanly on top of the atom vertex.
        r = float(badge.get("radius") or 2.4)
        dot_attrs = {
            "id": str(ids.next()),
            "GraphicType": "Oval",
            "OvalType": "Circle Filled",
            "FillType": "Solid",
            "color": colors.index(fill_hex),
            "Z": str(ids.next()),
            "BoundingBox": f"{ax - r:.2f} {ay - r:.2f} {ax + r:.2f} {ay + r:.2f}",
            "Center3D": f"{ax:.2f} {ay:.2f} 0",
            "MajorAxisEnd3D": f"{ax + r:.2f} {ay:.2f} 0",
            "MinorAxisEnd3D": f"{ax:.2f} {ay + r:.2f} 0",
        }
        page.append(ET.Element("graphic", dot_attrs))
        return

    if shape == "circle":
        r = float(badge.get("radius") or max(7.2, len(lbl) * 3.1 + 1.5))
        badge_hw = r
        fill_attrs = {
            "id": str(ids.next()),
            "GraphicType": "Oval",
            "OvalType": "Circle Filled",
            "FillType": "Solid",
            "color": colors.index(fill_hex),
            "Z": "1",
            "BoundingBox": f"{ax - r:.2f} {ay - r:.2f} {ax + r:.2f} {ay + r:.2f}",
            "Center3D": f"{ax:.2f} {ay:.2f} 0",
            "MajorAxisEnd3D": f"{ax + r:.2f} {ay:.2f} 0",
            "MinorAxisEnd3D": f"{ax:.2f} {ay + r:.2f} 0",
        }
        page.insert(0, ET.Element("graphic", fill_attrs))
        if border_hex and border_hex.upper() != fill_hex.upper():
            ring_attrs = {
                "id": str(ids.next()),
                "GraphicType": "Oval",
                "OvalType": "Circle",
                "FillType": "None",
                "color": colors.index(str(border_hex)),
                "Z": "2",
                "BoundingBox": f"{ax - r:.2f} {ay - r:.2f} {ax + r:.2f} {ay + r:.2f}",
                "Center3D": f"{ax:.2f} {ay:.2f} 0",
                "MajorAxisEnd3D": f"{ax + r:.2f} {ay:.2f} 0",
                "MinorAxisEnd3D": f"{ax:.2f} {ay + r:.2f} 0",
            }
            if doc_lw:
                ring_attrs["LineWidth"] = doc_lw
            page.insert(1, ET.Element("graphic", ring_attrs))
    else:
        hw = float(badge.get("width") or max(18.0, len(lbl) * 6.5 + 8.0)) / 2.0
        hh = float(badge.get("height") or 14.0) / 2.0
        badge_hw = hw
        bbox = f"{ax - hw:.2f} {ay - hh:.2f} {ax + hw:.2f} {ay + hh:.2f}"
        fill_attrs = {
            "id": str(ids.next()),
            "GraphicType": "Rectangle",
            "RectangleType": "RoundEdge",
            "FillType": "Solid",
            "color": colors.index(fill_hex),
            "Z": "1",
            "BoundingBox": bbox,
        }
        page.insert(0, ET.Element("graphic", fill_attrs))
        outline_attrs = {
            "id": str(ids.next()),
            "GraphicType": "Rectangle",
            "RectangleType": "RoundEdge",
            "FillType": "None",
            "color": colors.index(str(border_hex or "#000000")),
            "Z": "2",
            "BoundingBox": bbox,
        }
        if doc_lw:
            outline_attrs["LineWidth"] = doc_lw
        page.insert(1, ET.Element("graphic", outline_attrs))

    t_cidx = colors.index(text_hex)
    if t_el is not None:
        t_el.set("color", t_cidx)
        for s in t_el.iter("s"):
            s.set("color", t_cidx)

    suffix = badge.get("suffix")
    if suffix:
        side = str(badge.get("suffix_side") or "right")
        sx = (ax + badge_hw + 3.0) if side == "right" else (ax - badge_hw - 3.0)
        sy = ay + 3.3
        just = "Left" if side == "right" else "Right"
        est_w = max(8.0, len(str(suffix)) * 5.2)
        bx1 = sx if side == "right" else sx - est_w
        bx2 = sx + est_w if side == "right" else sx
        t_suf = ET.Element("t", {
            "id": str(ids.next()),
            "p": f"{sx:.2f} {sy:.2f}",
            "BoundingBox": f"{bx1:.2f} {sy - 7.5:.2f} {bx2:.2f} {sy + 2.0:.2f}",
            "Z": str(ids.next()),
            "CaptionJustification": just,
            "Justification": just,
            "InterpretChemically": "no",
        })
        s_suf = ET.SubElement(t_suf, "s", {
            "font": str(ACS_LABEL_FONT),
            "size": str(ACS_LABEL_SIZE),
            "color": "0",
            "face": "0",
        })
        s_suf.text = str(suffix)
        page.append(t_suf)


def apply_radical_dots(cdxml: Any) -> tuple[Any, int]:
    """Attach visible native ChemDraw Electron symbols to visible ``Radical="Doublet"`` atoms,
    and promote crowded inline ``+`` charges on ring heteroatoms with up-right double bonds to
    a clean overhead native ChemDraw ``SymbolType="Plus"`` graphic."""
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    if page is None:
        return cdxml, 0
    hidden = {id(inner) for n in root.iter("n") for frag in n.findall("fragment") for inner in frag.iter()}
    existing_dots = [
        tuple(float(v) for v in g.get("BoundingBox").split()[:2])
        for g in root.iter("graphic")
        if g.get("GraphicType") == "Symbol" and g.get("SymbolType") == "Electron" and g.get("BoundingBox")
    ]
    # Also skip radical atoms that already carry a native 2-lobe p-orbital graphic (radical_lobe)
    lobe_boxes = []
    for c_el in page.findall("curve"):
        if c_el.get("Closed") == "yes" and c_el.get("BoundingBox"):
            parts = [float(v) for v in c_el.get("BoundingBox").split()[:4]]
            if len(parts) == 4:
                lobe_boxes.append((min(parts[0], parts[2]), min(parts[1], parts[3]), max(parts[0], parts[2]), max(parts[1], parts[3])))
    ids = _new_ids(root)
    added = 0
    charge_promoted = 0
    # Candidate unit directions: directly above preferred first (per ChemDraw convention)
    dirs = [
        (0.0, -1.0),
        (0.707, -0.707),
        (-0.707, -0.707),
        (0.0, 1.0),
        (1.0, 0.0),
        (-1.0, 0.0),
    ]
    for frag in page.findall("fragment"):
        nodes = [n for n in frag.findall("n") if id(n) not in hidden and n.get("p")]
        node_by_id = {n.get("id"): n for n in nodes}
        neighbors: dict[str, list[tuple[float, float]]] = {}
        adj_ids: dict[str, list[str]] = {}
        double_nbs: dict[str, list[tuple[float, float]]] = {}
        for b in frag.findall("b"):
            bid, eid = b.get("B"), b.get("E")
            na, nb = node_by_id.get(bid), node_by_id.get(eid)
            if na is not None and nb is not None:
                pa, pb = _point(na), _point(nb)
                neighbors.setdefault(bid, []).append(pb)
                neighbors.setdefault(eid, []).append(pa)
                adj_ids.setdefault(bid, []).append(eid)
                adj_ids.setdefault(eid, []).append(bid)
                if b.get("Order") in ("2", "3"):
                    double_nbs.setdefault(bid, []).append(pb)
                    double_nbs.setdefault(eid, []).append(pa)

        def _is_in_ring(nid: str) -> bool:
            nbs = adj_ids.get(nid, [])
            if len(nbs) < 2:
                return False
            for start in nbs:
                seen = {nid, start}
                stack = [start]
                while stack:
                    cur = stack.pop()
                    for nxt in adj_ids.get(cur, []):
                        if nxt == nid and cur != start:
                            return True
                        if nxt not in seen:
                            seen.add(nxt)
                            stack.append(nxt)
            return False

        # Promote inline '+' on endocyclic N+/O+ (e.g. ring iminium C=[N+]) when a double bond enters the upper-right quadrant
        for n in nodes:
            nid = n.get("id")
            if n.get("Charge") != "1" or n.get("Element") not in ("7", "8") or not nid or not _is_in_ring(nid):
                continue
            t_el = n.find("t")
            if t_el is None or "+" not in _text_of(t_el):
                continue
            ax, ay = _point(n)
            ur_double = any(nx > ax + 2.0 and ny < ay - 1.0 for nx, ny in double_nbs.get(nid, []))
            if not ur_double:
                continue
            # Strip trailing inline '+' from <t> runs and place a crisp native SymbolType="Plus" directly above
            for s in t_el.iter("s"):
                if s.text and "+" in s.text:
                    s.text = s.text.replace("+", "")
            g_plus = ET.Element("graphic", {
                "id": str(ids.next()),
                "BoundingBox": f"{ax:.2f} {ay - 9.0:.2f} {ax:.2f} {ay:.2f}",
                "Z": str(ids.next()),
                "GraphicType": "Symbol",
                "SymbolType": "Plus",
            })
            ET.SubElement(g_plus, "represent", {"attribute": "Charge", "object": nid})
            frag.append(g_plus)
            charge_promoted += 1
        # Promote inline stubby '-' on standalone monoatomic anions (e.g. Cl-, Br-, I-) to crisp native SymbolType="Minus"
        for n in nodes:
            nid = n.get("id")
            if n.get("Charge") != "-1" or not nid or neighbors.get(nid):
                continue
            t_el = n.find("t")
            if t_el is None or "-" not in _text_of(t_el):
                continue
            ax, ay = _point(n)
            for s in t_el.iter("s"):
                if s.text and "-" in s.text:
                    s.text = s.text.replace("-", "")
            base_txt = _text_of(t_el).strip() or "Cl"
            # Left-justified label starts at ax - 3.25; account for narrow glyphs ('l', 'I') so Minus sits tightly at upper-right
            glyph_w = sum(
                2.4 if ch in "ilI1" else (3.4 if ch in "rftj" else (7.2 if ch in "MW" else 6.2))
                for ch in base_txt
            )
            mx = ax - 3.25 + glyph_w + 2.2
            my = ay - 5.2
            g_minus = ET.Element("graphic", {
                "id": str(ids.next()),
                "BoundingBox": f"{mx:.2f} {my:.2f} {ax:.2f} {ay:.2f}",
                "Z": str(ids.next()),
                "GraphicType": "Symbol",
                "SymbolType": "Minus",
            })
            ET.SubElement(g_minus, "represent", {"attribute": "Charge", "object": nid})
            frag.append(g_minus)
            charge_promoted += 1
        for n in nodes:
            is_rad = n.get("Radical") == "Doublet" or (
                n.get("NodeType") == "Fragment"
                and any(inner.get("Radical") == "Doublet" for inner in n.findall("./fragment/n"))
            )
            if not is_rad:
                continue
            ax, ay = _point(n)
            if any(math.hypot(dx - ax, dy - ay) < 14.0 for dx, dy in existing_dots):
                continue
            if any(bx1 - 2.5 <= ax <= bx2 + 2.5 and by1 - 2.5 <= ay <= by2 + 2.5 for bx1, by1, bx2, by2 in lobe_boxes):
                continue
            # ChemDraw scales SymbolType="Electron" visibly by the BoundingBox vector length;
            # 9.2 pt keeps the radical dot crisp and readable while closer to its radical atom.
            dist = 9.2
            nbs = neighbors.get(n.get("id"), [])

            def _pt_seg_dist(px: float, py: float, x1: float, y1: float, x2: float, y2: float) -> float:
                vx, vy = x2 - x1, y2 - y1
                l2 = vx * vx + vy * vy
                u = 0.0 if l2 < 1e-9 else max(0.0, min(1.0, ((px - x1) * vx + (py - y1) * vy) / l2))
                return math.hypot(px - (x1 + u * vx), py - (y1 + u * vy))

            # Prefer the FIRST direction in preference order (directly above first) that has
            # clean clearance from neighbor atoms and incident bonds; fall back to argmax.
            chosen: tuple[float, float] | None = None
            best_pt = (ax, ay - dist)
            best_score = -1e9
            for rank, (ux, uy) in enumerate(dirs):
                px, py = ax + ux * dist, ay + uy * dist
                min_nb = min((math.hypot(px - nx, py - ny) for nx, ny in nbs), default=30.0)
                min_bond = min((_pt_seg_dist(px, py, ax, ay, nx, ny) for nx, ny in nbs), default=30.0)
                if chosen is None and min_nb >= 8.5 and min_bond >= 5.0:
                    chosen = (px, py)
                score = min(min_nb, min_bond + 2.5) - rank * 0.35
                if score > best_score:
                    best_score = score
                    best_pt = (px, py)
            dx, dy = chosen if chosen is not None else best_pt
            g = ET.Element("graphic", {
                "id": str(ids.next()),
                "BoundingBox": f"{dx:.2f} {dy:.2f} {ax:.2f} {ay:.2f}",
                "Z": str(ids.next()),
                "GraphicType": "Symbol",
                "SymbolType": "Electron",
            })
            ET.SubElement(g, "represent", {"attribute": "Radical"})
            frag.append(g)
            existing_dots.append((dx, dy))
            added += 1
    if not added and not charge_promoted:
        return cdxml, 0
    return _wrap(root, cdxml), added


def apply_label_face(cdxml: Any, brief: Mapping, grounded: list[dict], face: str | None) -> tuple[Any, list[str]]:
    """Set bold or plain weight on compound number labels drawn beneath species."""
    if face not in ("bold", "plain"):
        return cdxml, []
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    if page is None:
        return cdxml, []
    labels = {g["id"]: (str(g["label"]) if g.get("label") else None) for g in grounded}
    bold = face == "bold"
    updated = 0
    seen_texts: set[int] = set()
    for sp_id, frag_el, _ in _species_fragments(root, str(cdxml), grounded):
        label_t = _label_of(page, frag_el, labels.get(sp_id))
        if label_t is None or id(label_t) in seen_texts:
            continue
        seen_texts.add(id(label_t))
        runs = list(label_t.findall("s"))
        if bold and len(runs) == 1 and runs[0].text:
            m = re.fullmatch(r"([A-Za-z0-9\-']+)(,\s*\d+(?:\.\d+)?%.*)", runs[0].text.strip())
            if m:
                base_attrs = dict(runs[0].attrib)
                runs[0].text = m.group(1)
                runs[0].set("face", _with_weight(runs[0].get("face"), True))
                rest_s = ET.SubElement(label_t, "s", {**base_attrs, "face": _with_weight(base_attrs.get("face"), False)})
                rest_s.text = m.group(2)
                updated += 1
                continue
        for s in label_t.iter("s"):
            s.set("face", _with_weight(s.get("face"), bold))
        updated += 1
    # Also apply label_face to compound labels beneath text-only catalyst nodes (e.g. A, B, D, H).
    text_node_labels = [
        str(g["label"]).strip()
        for g in grounded
        if g.get("source") == "text" and g.get("label") and str(g["label"]).strip()
    ]
    if text_node_labels:
        from collections import Counter as _Counter
        wanted_lbls = _Counter(text_node_labels)
        for t_el in page.findall("t"):
            if id(t_el) in seen_texts:
                continue
            txt = "".join(t_el.itertext()).strip()
            if wanted_lbls.get(txt, 0) > 0:
                wanted_lbls[txt] -= 1
                seen_texts.add(id(t_el))
                for s in t_el.iter("s"):
                    s.set("face", _with_weight(s.get("face"), bold))
                updated += 1
    if not updated:
        return cdxml, []
    return _wrap(root, cdxml), [f"label_face={face} ({updated})"]


def apply_species_styling(cdxml: Any, brief: Mapping, grounded: list[dict],
                          house: HouseStyle | None = None) -> tuple[Any, list[str], list[str]]:
    """The brief's own colours, disconnections, dashed bonds, atom badges, abbreviations and condition-text runs; returns (cdxml, applied, warnings).

    Runs after the house conventions so a colour the brief asks for wins over the card's.
    Abbreviations come last because they replace atoms that were painted: a species'
    ``abbreviate`` list replaces the card's ``abbreviate_groups`` for that species.
    """
    species = {str(sp.get("id")): sp for sp in brief.get("species") or [] if isinstance(sp, Mapping)}
    card_groups = list(house.convention("abbreviate_groups") or []) if house is not None else []
    has_brief_abbrev = "abbreviate" in brief and brief.get("abbreviate") is not None
    brief_groups = list(brief.get("abbreviate") or []) if has_brief_abbrev else None
    styled_runs = _styled_runs(brief)
    wants_paint = any(
        any(k in sp for k in ("color", "atom_colors", "bond_colors", "disconnections", "dashed_bonds", "atom_badges"))
        for sp in species.values()
    )
    wants_abbrev = bool(card_groups) or has_brief_abbrev or any("abbreviate" in sp for sp in species.values())
    if not (wants_paint or wants_abbrev or styled_runs):
        return cdxml, [], []
    applied: list[str] = []
    warnings: list[str] = []
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    colors = _Colors(root)
    smiles = {g["id"]: g["smiles"] for g in grounded}
    drawn = _species_fragments(root, str(cdxml), grounded) if (wants_paint or wants_abbrev) else []
    used_ids = [int(v) for el in root.iter() for v in [el.get("id")] if v and v.isdigit()]
    ids = renderer._IDGen(max(used_ids, default=1000) + 1)

    hs_disc_color = house.figure_convention("retrosynthesis", "disconnection_color") if house is not None else None
    hs_disc_mark = house.figure_convention("retrosynthesis", "disconnection_mark") if house is not None else None
    default_disc_style = {"wavy_line": "wavy", "dashed_line": "dashed", "colored_bond": "colored"}.get(
        str(hs_disc_mark or ""), "wavy"
    )
    default_disc_color = str(hs_disc_color or "#DC3220")
    doc_lw = root.get("LineWidth")

    painted = 0
    disconnections_drawn = 0
    dashed_drawn = 0
    badges_drawn = 0
    for sp_id, frag_el, frag_mol in drawn:
        sp = species.get(sp_id) or {}
        if not any(k in sp for k in ("color", "atom_colors", "bond_colors", "disconnections", "dashed_bonds", "atom_badges")):
            continue
        if sp.get("color"):
            index = colors.index(sp["color"])
            for el in list(frag_el.findall("n")) + list(frag_el.findall("b")):
                _paint(el, index)
        if any(sp.get(k) for k in ("atom_colors", "bond_colors", "disconnections", "dashed_bonds", "atom_badges")):
            src = Chem.MolFromSmiles(smiles[sp_id] or "")
            nodes = _atom_nodes(frag_el, frag_mol, src)
            if nodes is None:
                warnings.append(f"Species {sp_id}: the drawn structure could not be matched, so atom_colors, "
                                "bond_colors, disconnections, dashed_bonds and atom_badges were not applied.")
            else:
                bonds = _bond_elements(frag_el)
                n_atoms = len(nodes)
                for item in sp.get("atom_colors") or []:
                    index = colors.index(item["color"])
                    atoms = [i for i in item["atoms"] if 0 <= i < n_atoms]
                    if len(atoms) < len(item["atoms"]):
                        warnings.append(f"Species {sp_id}: atom_colors names atoms outside 0..{n_atoms - 1}.")
                    for i in atoms:
                        _paint(nodes[i], index)
                    # A bond between two coloured atoms takes their colour, as in a highlighted fragment.
                    chosen = {nodes[i].get("id") for i in atoms}
                    # Also propagate colour to any attached hydrogen-backed Markush marker (e.g. G = H).
                    frag_nodes_by_id = {n.get("id"): n for n in frag_el.findall("n")}
                    for pair, b in bonds.items():
                        if pair <= chosen and len(pair) == 2:
                            _paint(b, index)
                        elif len(pair) == 2 and (pair & chosen):
                            other_id = next(iter(pair - chosen))
                            other_node = frag_nodes_by_id.get(other_id)
                            if other_node is not None and other_node.get("NodeType") == "Fragment":
                                inner_n = [n for n in other_node.findall("./fragment/n")
                                           if n.get("NodeType") != "ExternalConnectionPoint"]
                                if len(inner_n) == 1 and inner_n[0].get("Element") == "1":
                                    _paint(other_node, index)
                                    _paint(b, index)
                for item in sp.get("bond_colors") or []:
                    index = colors.index(item["color"])
                    make_bold = bool(item.get("bold"))
                    for i, j in item["bonds"]:
                        b = None
                        if 0 <= i < n_atoms and 0 <= j < n_atoms:
                            if nodes[i] is nodes[j]:
                                continue  # both atoms contracted into the same Fragment node
                            b = bonds.get(frozenset((nodes[i].get("id"), nodes[j].get("id"))))
                        if b is None:
                            warnings.append(f"Species {sp_id}: atoms {i} and {j} are not bonded.")
                            continue
                        _paint(b, index)
                        if make_bold:
                            b.set("Display", "Bold")
                for item in _as_list(sp.get("disconnections")):
                    i, j = item["bond"]
                    b = None
                    if 0 <= i < n_atoms and 0 <= j < n_atoms:
                        b = bonds.get(frozenset((nodes[i].get("id"), nodes[j].get("id"))))
                    if b is None:
                        warnings.append(f"Species {sp_id}: disconnection bond {i}-{j} was not found.")
                        continue
                    dcolor = item.get("color") or default_disc_color
                    dstyle = item.get("style") or default_disc_style
                    cidx = colors.index(dcolor)
                    if dstyle == "colored":
                        _paint(b, cidx)
                    else:
                        _add_disconnection_mark(page, _point(nodes[i]), _point(nodes[j]), cidx, dstyle, ids, doc_lw)
                    disconnections_drawn += 1
                for item in sp.get("dashed_bonds") or []:
                    if isinstance(item, (list, tuple)):
                        i, j = item
                        dstyle, dcolor = "dash", None
                    else:
                        i, j = item["atoms"]
                        dstyle = item.get("style", "dash")
                        dcolor = item.get("color")
                    if not (0 <= i < n_atoms and 0 <= j < n_atoms):
                        warnings.append(f"Species {sp_id}: dashed_bonds names atoms outside 0..{n_atoms - 1}.")
                        continue
                    b = bonds.get(frozenset((nodes[i].get("id"), nodes[j].get("id"))))
                    cidx = colors.index(dcolor) if dcolor else None
                    _apply_dashed_bond(page, nodes[i], nodes[j], b, dstyle, cidx, ids, doc_lw, frag_el=frag_el)
                    dashed_drawn += 1
                for badge in sp.get("atom_badges") or []:
                    idx = badge["atom"]
                    if not (0 <= idx < n_atoms):
                        warnings.append(f"Species {sp_id}: atom_badges names atom {idx} outside 0..{n_atoms - 1}.")
                        continue
                    _apply_atom_badge(page, nodes[idx], badge, colors, ids, doc_lw)
                    badges_drawn += 1
        if any(k in sp for k in ("color", "atom_colors", "bond_colors")):
            painted += 1
    if painted:
        applied.append(f"species colours ({painted} structures)")
    if disconnections_drawn:
        applied.append(f"retrosynthesis.disconnection_mark ({disconnections_drawn})")
    if dashed_drawn:
        applied.append(f"dashed_bonds ({dashed_drawn})")
    if badges_drawn:
        applied.append(f"atom_badges ({badges_drawn})")

    if styled_runs:
        texts = list(page.findall("t"))
        done: set = set()
        missing = [run["text"] for run in styled_runs
                   if not any(_style_text_span(t, run, colors, done) for t in texts)]
        applied.append(f"condition text runs ({len(styled_runs) - len(missing)} styled)")
        for text in missing:
            warnings.append(f"The condition run {text!r} was not found in the drawn text, so it is unstyled.")

    if wants_abbrev:
        count = 0
        from_card = False
        paint_attach = brief.get("highlight_attaching_bond", True) is not False
        prot_atoms, prot_bonds = move_protected_atoms(brief)
        for sp_id, frag_el, frag_mol in drawn:
            sp = species.get(sp_id) or {}
            if "abbreviate" in sp and sp["abbreviate"] is not None:
                groups = sp["abbreviate"]
            elif has_brief_abbrev:
                groups = brief_groups
            else:
                groups = card_groups
                from_card = from_card or bool(card_groups)
            if not groups:
                continue
            src = Chem.MolFromSmiles(smiles[sp_id] or "")
            nodes = _atom_nodes(frag_el, frag_mol, src)
            if nodes is None:
                warnings.append(f"Species {sp_id}: the drawn structure could not be matched, so no group was abbreviated.")
                continue
            contracted = _abbreviate(
                frag_el, src, nodes, [str(g) for g in groups], ids, colors=colors,
                paint_attaching_bond=paint_attach,
                protected_atoms=prot_atoms.get(sp_id),
                protected_bond_atoms=prot_bonds.get(sp_id),
            )
            if contracted:
                vx1, vy1, vx2, vy2 = _visible_frag_box(frag_el)
                frag_el.set("BoundingBox", f"{vx1:.2f} {vy1:.2f} {vx2:.2f} {vy2:.2f}")
            count += contracted
        if from_card:
            applied.append(f"abbreviate_groups ({count} contracted)")
        else:
            applied.append(f"species abbreviations ({count} contracted)")

    text = '<?xml version="1.0" encoding="UTF-8" ?>\n' + ET.tostring(root, encoding="unicode")
    wrapped = renderer._ValidatedCDXML(text)
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped, applied, warnings


BOX_KEYS = {"color", "fill", "style", "rounded", "line_width", "shape"}
BOX_STYLES = ("solid", "dashed")
BOX_SHAPES = ("rect", "circle")
PILL_KEYS = {"fill", "text_color", "border", "rounded", "min_width", "target", "on_arc"}
ECELL_KEYS = {"anode", "cathode", "legend", "wire_color", "divided", "source_label", "electron_flow"}
ECELL_ELECTRODE_KEYS = {"label", "from", "to", "color", "full_height", "join_first", "events"}
ECELL_EVENT_KEYS = {"from", "to", "join_first", "y_frac"}
ECELL_DIVIDED_KEYS = {"label", "style", "color", "x_frac"}
ECELL_LEGEND_KEYS = {"text", "fill", "color", "border"}


def electrochemical_cell_errors(brief: Mapping) -> list[str]:
    """Validate optional top-level ``electrochemical_cell`` wrapper on a mechanism/scheme brief."""
    cell = brief.get("electrochemical_cell")
    if cell is None:
        return []
    if not isinstance(cell, Mapping):
        return ["electrochemical_cell must be an object with anode, cathode, and optional legend."]
    errors: list[str] = []
    extra = sorted(set(cell) - ECELL_KEYS)
    if extra:
        errors.append(f"electrochemical_cell: unknown keys {extra}.")

    def _bad_hex(val: Any) -> bool:
        return not (isinstance(val, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", val))

    if cell.get("wire_color") is not None and _bad_hex(cell["wire_color"]):
        errors.append("electrochemical_cell.wire_color must be a hex colour like #000000.")
    if cell.get("source_label") is not None and not (isinstance(cell["source_label"], str) and cell["source_label"].strip()):
        errors.append("electrochemical_cell.source_label must be a non-empty string.")
    if cell.get("electron_flow") is not None and not isinstance(cell["electron_flow"], bool):
        errors.append("electrochemical_cell.electron_flow must be true or false.")
    divided = cell.get("divided")
    if divided not in (None, False, True):
        if not isinstance(divided, Mapping):
            errors.append("electrochemical_cell.divided must be true, false, or {label?, style?, color?, x_frac?}.")
        else:
            bad_d = sorted(set(divided) - ECELL_DIVIDED_KEYS)
            if bad_d:
                errors.append(f"electrochemical_cell.divided: unknown keys {bad_d}.")
            if divided.get("style") not in (None, "dashed", "double"):
                errors.append("electrochemical_cell.divided.style must be 'dashed' or 'double'.")
            if divided.get("color") is not None and _bad_hex(divided["color"]):
                errors.append("electrochemical_cell.divided.color must be a hex colour.")
            xf = divided.get("x_frac")
            if xf is not None and not (isinstance(xf, (int, float)) and not isinstance(xf, bool) and 0.15 <= float(xf) <= 0.85):
                errors.append("electrochemical_cell.divided.x_frac must be a number in [0.15, 0.85].")
    for side in ("anode", "cathode"):
        spec = cell.get(side)
        if spec is None:
            continue
        if not isinstance(spec, Mapping):
            errors.append(f"electrochemical_cell.{side} must be an object.")
            continue
        bad_k = sorted(set(spec) - ECELL_ELECTRODE_KEYS)
        if bad_k:
            errors.append(f"electrochemical_cell.{side}: unknown keys {bad_k}.")
        if spec.get("color") is not None and _bad_hex(spec["color"]):
            errors.append(f"electrochemical_cell.{side}.color must be a hex colour like #336699.")
        for bk in ("full_height", "join_first"):
            if spec.get(bk) is not None and not isinstance(spec[bk], bool):
                errors.append(f"electrochemical_cell.{side}.{bk} must be true or false.")
        events = spec.get("events")
        if events is not None:
            if not isinstance(events, list) or not events:
                errors.append(f"electrochemical_cell.{side}.events must be a non-empty list of {{from?, to?, join_first?, y_frac?}}.")
            else:
                for ev_i, ev in enumerate(events, 1):
                    if not isinstance(ev, Mapping) or set(ev) - ECELL_EVENT_KEYS:
                        errors.append(f"electrochemical_cell.{side}.events[{ev_i}] allows only {sorted(ECELL_EVENT_KEYS)}.")
                        continue
                    if not ev.get("from") and not ev.get("to"):
                        errors.append(f"electrochemical_cell.{side}.events[{ev_i}] needs 'from' or 'to'.")
                    yf = ev.get("y_frac")
                    if yf is not None and not (isinstance(yf, (int, float)) and not isinstance(yf, bool) and 0.0 <= float(yf) <= 1.0):
                        errors.append(f"electrochemical_cell.{side}.events[{ev_i}].y_frac must be in [0.0, 1.0].")
    legend = cell.get("legend")
    if legend is not None:
        if not isinstance(legend, Mapping) or not isinstance(legend.get("text"), str) or not legend["text"].strip():
            errors.append("electrochemical_cell.legend must be {text, fill?, color?, border?}.")
        else:
            bad_l = sorted(set(legend) - ECELL_LEGEND_KEYS)
            if bad_l:
                errors.append(f"electrochemical_cell.legend: unknown keys {bad_l}.")
            for ck in ("fill", "color", "border"):
                if legend.get(ck) is not None and _bad_hex(legend[ck]):
                    errors.append(f"electrochemical_cell.legend.{ck} must be a hex colour.")
    return errors


def panel_errors(brief: Mapping) -> list[str]:
    """Problems with the title, panel label, captions and boxes of a brief."""
    errors: list[str] = []
    if "title" in brief and brief["title"] is not None:
        errors += condition_line_errors(brief["title"], "title")
    label = brief.get("panel_label")
    if label is not None and not (isinstance(label, str) and label.strip()):
        errors.append("panel_label must be a short text such as \"a\" or \"(b)\".")
    for sp in brief.get("species") or []:
        if not isinstance(sp, Mapping):
            continue
        ident = sp.get("id")
        if sp.get("caption") is not None:
            errors += condition_line_errors(sp["caption"], f"Species {ident} caption")
        box = sp.get("box")
        if box is None or box is False:
            continue
        if box is True:
            continue
        if not isinstance(box, Mapping):
            errors.append(f"Species {ident}: box must be true or an object {{color, fill, style, rounded}}.")
            continue
        unknown = sorted(set(box) - BOX_KEYS)
        if unknown:
            errors.append(f"Species {ident}: unknown box keys {unknown}.")
        for key in ("color", "fill"):
            value = box.get(key)
            if value is not None and not (isinstance(value, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", value)):
                errors.append(f"Species {ident}: box {key} must be a hex colour.")
        if box.get("style", "solid") not in BOX_STYLES:
            errors.append(f"Species {ident}: box style must be one of {list(BOX_STYLES)}.")
        if box.get("shape", "rect") not in BOX_SHAPES:
            errors.append(f"Species {ident}: box shape must be one of {list(BOX_SHAPES)}.")
        if box.get("line_width") is not None and not (
            isinstance(box["line_width"], (int, float)) and not isinstance(box["line_width"], bool)
            and box["line_width"] > 0
        ):
            errors.append(f"Species {ident}: box.line_width must be a positive number.")
    return errors


def condition_pill_errors(brief: Mapping) -> list[str]:
    """Validate optional top-level ``condition_pill`` and per-step ``steps[].pill`` specs."""
    errors: list[str] = []

    def _check_pill(pill: Any, where: str) -> None:
        if pill is None or pill is False:
            return
        if not isinstance(pill, Mapping):
            errors.append(f"{where} must be an object {{fill, text_color?, border?, rounded?, min_width?}}.")
            return
        extra = sorted(set(pill) - PILL_KEYS)
        if extra:
            errors.append(f"{where}: unknown keys {extra}.")
        for ckey in ("fill", "text_color", "border"):
            val = pill.get(ckey)
            if val is not None and not (isinstance(val, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", val)):
                errors.append(f"{where}.{ckey} must be a hex colour like #7B82B8.")
        if pill.get("fill") is None:
            errors.append(f"{where} needs a hex fill colour.")
        if "rounded" in pill and not isinstance(pill["rounded"], bool):
            errors.append(f"{where}.rounded must be a boolean.")
        if "target" in pill and pill["target"] not in ("above", "below", "both"):
            errors.append(f"{where}.target must be 'above', 'below', or 'both'.")
        if "on_arc" in pill and not isinstance(pill["on_arc"], bool):
            errors.append(f"{where}.on_arc must be a boolean.")
        if pill.get("min_width") is not None and not (
            isinstance(pill["min_width"], (int, float)) and not isinstance(pill["min_width"], bool)
            and pill["min_width"] > 0
        ):
            errors.append(f"{where}.min_width must be a positive number.")

    _check_pill(brief.get("condition_pill"), "condition_pill")
    for idx, step in enumerate(brief.get("steps") or [], 1):
        if isinstance(step, Mapping) and "pill" in step:
            _check_pill(step["pill"], f"Step {idx} pill")
    return errors


def _new_ids(root: ET.Element):
    used = [int(v) for el in root.iter() for v in [el.get("id")] if v and v.isdigit()]
    return renderer._IDGen(max(used, default=1000) + 1)


def _wrap(root: ET.Element, cdxml: Any) -> Any:
    text = '<?xml version="1.0" encoding="UTF-8" ?>\n' + ET.tostring(root, encoding="unicode")
    wrapped = renderer._ValidatedCDXML(text)
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped


def _content_box(page: ET.Element) -> tuple[float, float, float, float]:
    xs: list[float] = []
    ys: list[float] = []
    for el in page.iter():
        box = el.get("BoundingBox")
        if box and el.tag in ("t", "graphic", "arrow"):
            x1, y1, x2, y2 = (float(v) for v in box.split()[:4])
            xs += [x1, x2]
            ys += [y1, y2]
        elif el.tag == "n" and el.get("p"):
            x, y = _point(el)
            xs.append(x)
            ys.append(y)
    return min(xs), min(ys), max(xs), max(ys)


def _text_element(line: Any, x: float, y: float, ids, colors: "_Colors", justification: str = "Center",
                  bold_prefix: str | None = None) -> ET.Element:
    plain = condition_text(line)
    if bold_prefix:
        plain = f"{bold_prefix}  {plain}" if plain else bold_prefix
    xml, _ = renderer._build_text_element([plain], x, y, ids, justification=justification)
    t = ET.fromstring(xml)
    done: set = set()
    if bold_prefix:
        _style_text_span(t, {"text": bold_prefix, "bold": True}, colors, done)
    runs = line if isinstance(line, list) else [line]
    for run in runs:
        if isinstance(run, Mapping) and (run.get("color") or run.get("bold") or run.get("italic")):
            _style_text_span(t, run, colors, done)
    return t


def apply_captions_and_title(cdxml: Any, brief: Mapping, grounded: list[dict]) -> tuple[Any, list[str], list[str]]:
    """Captions under species, then the panel label and title above the whole figure."""
    species = {str(sp.get("id")): sp for sp in brief.get("species") or [] if isinstance(sp, Mapping)}
    captions = {i: sp["caption"] for i, sp in species.items() if sp.get("caption") not in (None, "", [])}
    title = brief.get("title")
    label = brief.get("panel_label")
    if not (captions or title or label):
        return cdxml, [], []
    applied: list[str] = []
    warnings: list[str] = []
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    colors = _Colors(root)
    ids = _new_ids(root)
    if captions:
        labels = {g["id"]: (str(g["label"]) if g.get("label") else None) for g in grounded}
        placed: set[str] = set()
        for sp_id, frag_el, _ in _species_fragments(root, str(cdxml), grounded):
            if sp_id not in captions or sp_id in placed:
                continue
            x1, y1, x2, y2 = _frag_box(frag_el)
            below = [t for t in page.findall("t") if x1 - 8 <= _point(t)[0] <= x2 + 8
                     and y2 < _point(t)[1] < y2 + 72 and t not in frag_el.iter("t")]
            y = max([_point(t)[1] for t in below], default=y2 + 6.0) + renderer._LINE_ADVANCE
            label_t = _label_of(page, frag_el, labels.get(sp_id))
            x = _point(label_t)[0] if label_t is not None else (x1 + x2) / 2.0
            page.append(_text_element(captions[sp_id], x, y, ids, colors))
            placed.add(sp_id)
        for sp_id in sorted(set(captions) - placed):
            warnings.append(f"Species {sp_id}: not drawn as a structure, so its caption was not placed.")
        if placed:
            applied.append(f"captions ({len(placed)})")
    if title or label:
        x1, y1, _, _ = _content_box(page)
        t = _text_element(title or "", x1, y1 - 14.0, ids, colors, justification="Left",
                          bold_prefix=str(label).strip() if label else None)
        page.append(t)
        applied.append("title" if title and not label else "panel label and title" if title else "panel label")
    return _wrap(root, cdxml), applied, warnings


BOX_PAD_X = 12.0
BOX_PAD_Y = 9.0


def apply_species_boxes(cdxml: Any, brief: Mapping, grounded: list[dict]) -> tuple[Any, list[str]]:
    """A frame (solid, dashed or rounded) and/or a fill behind each species that asks for one."""
    species = {str(sp.get("id")): sp for sp in brief.get("species") or [] if isinstance(sp, Mapping)}
    boxed = {i: ({} if sp["box"] is True else sp["box"]) for i, sp in species.items() if sp.get("box")}
    if not boxed:
        return cdxml, []
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    colors = _Colors(root)
    ids = _new_ids(root)
    labels = {g["id"]: (str(g["label"]) if g.get("label") else None) for g in grounded}
    count = 0
    done: set[str] = set()
    for sp_id, frag_el, _ in _species_fragments(root, str(cdxml), grounded):
        if sp_id not in boxed or sp_id in done:
            continue
        done.add(sp_id)
        box = boxed[sp_id]
        vx1, vy1, vx2, vy2 = _visible_frag_box(frag_el)
        x1, y1, x2, y2 = vx1 - BOX_PAD_X, vy1 - BOX_PAD_Y, vx2 + BOX_PAD_X, vy2 + BOX_PAD_Y
        label_t = _label_of(page, frag_el, labels.get(sp_id))
        if label_t is not None:
            # Center the compound label horizontally inside the visible box frame
            box_cx = (x1 + x2) / 2.0
            lp = label_t.get("p")
            if lp:
                _, ly = (float(v) for v in lp.split()[:2])
                label_t.set("p", f"{box_cx:.2f} {ly:.2f}")
                label_t.set("Justification", "Center")
                w = max(6.0, _label_width(_text_of(label_t).strip()))
                label_t.set("BoundingBox", f"{box_cx - w / 2.0:.2f} {ly - 8.0:.2f} {box_cx + w / 2.0:.2f} {ly + 2.0:.2f}")
            if label_t.get("BoundingBox"):
                bx1, by1, bx2, by2 = (float(v) for v in label_t.get("BoundingBox").split()[:4])
                x1 = min(x1, bx1 - BOX_PAD_X)
                x2 = max(x2, bx2 + BOX_PAD_X)
                y2 = max(y2, by2 + BOX_PAD_Y - 2.0)
        if box.get("shape") == "circle":
            # Circular backdrop disc (native ChemDraw OvalType="Circle Filled") framing structure + label
            pts_c = [_point(n) for n in frag_el.findall("n") if n.get("p")]
            tx1, ty1, tx2, ty2 = vx1, vy1, vx2, vy2
            if label_t is not None and label_t.get("BoundingBox"):
                lbx1, lby1, lbx2, lby2 = (float(v) for v in label_t.get("BoundingBox").split()[:4])
                tx1, ty1, tx2, ty2 = min(tx1, lbx1), min(ty1, lby1), max(tx2, lbx2), max(ty2, lby2)
                pts_c.extend([(lbx1, lby2), (lbx2, lby2)])
            bcx, bcy = (tx1 + tx2) / 2.0, (ty1 + ty2) / 2.0
            r = max((math.hypot(px - bcx, py - bcy) for px, py in pts_c), default=36.0) + 5.5
            cbbox = f"{bcx - r:.2f} {bcy - r:.2f} {bcx + r:.2f} {bcy + r:.2f}"
            cgeom = {
                "Center3D": f"{bcx:.2f} {bcy:.2f} 0",
                "MajorAxisEnd3D": f"{bcx + r:.2f} {bcy:.2f} 0",
                "MinorAxisEnd3D": f"{bcx:.2f} {bcy + r:.2f} 0",
            }
            if box.get("fill"):
                fill = ET.Element("graphic", {"id": str(ids.next()), "GraphicType": "Oval",
                                              "OvalType": "Circle Filled", "FillType": "Solid",
                                              "BoundingBox": cbbox, "color": colors.index(box["fill"]),
                                              "Z": "1", **cgeom})
                page.insert(0, fill)
            if box.get("color") or not box.get("fill"):
                ring = ET.Element("graphic", {"id": str(ids.next()), "GraphicType": "Oval",
                                              "OvalType": "Circle", "FillType": "None",
                                              "BoundingBox": cbbox, "color": colors.index(box.get("color") or "#000000"),
                                              **cgeom})
                if box.get("style") == "dashed":
                    ring.set("LineType", "Dashed")
                if box.get("line_width") is not None:
                    ring.set("LineWidth", f"{float(box['line_width']):g}")
                page.append(ring)
            count += 1
            continue
        bbox = f"{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}"
        bcx, bcy = (x1 + x2) / 2.0, (y1 + y2) / 2.0
        geom = {
            "Center3D": f"{bcx:.2f} {bcy:.2f} 0",
            "MajorAxisEnd3D": f"{x2:.2f} {bcy:.2f} 0",
            "MinorAxisEnd3D": f"{bcx:.2f} {y2:.2f} 0",
        }
        if box.get("fill"):
            fill = ET.Element("graphic", {"id": str(ids.next()), "GraphicType": "Rectangle",
                                          "RectangleType": "RoundEdge Filled" if box.get("rounded") else "Filled",
                                          "BoundingBox": bbox, "color": colors.index(box["fill"]),
                                          "FillType": "Solid", "Z": "1", **geom})
            page.insert(0, fill)
        if box.get("color") or not box.get("fill"):
            frame = ET.Element("graphic", {"id": str(ids.next()), "GraphicType": "Rectangle",
                                           "RectangleType": "RoundEdge" if box.get("rounded") else "Plain",
                                           "FillType": "None",
                                           "BoundingBox": bbox, "color": colors.index(box.get("color") or "#000000"),
                                           **geom})
            if box.get("style") == "dashed":
                frame.set("LineType", "Dashed")
            if box.get("line_width") is not None:
                frame.set("LineWidth", f"{float(box['line_width']):g}")
            page.append(frame)
        count += 1
    return _wrap(root, cdxml), [f"species boxes ({count})"] if count else []


def apply_condition_pills(cdxml: Any, brief: Mapping) -> tuple[Any, list[str]]:
    """Draw native ChemDraw filled rounded pills behind reaction-step condition text blocks."""
    default_pill = brief.get("condition_pill")
    steps = brief.get("steps") or []
    step_pills: list[tuple[dict, Mapping]] = []
    for step in steps:
        if not isinstance(step, Mapping):
            continue
        pill = step.get("pill")
        if pill is False:
            continue
        effective = pill if isinstance(pill, Mapping) else (default_pill if isinstance(default_pill, Mapping) else None)
        if effective is not None:
            step_pills.append((step, effective))
    if not step_pills:
        return cdxml, []

    from ..text_formatting import normalize_condition_text

    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    if page is None:
        return cdxml, []
    colors = _Colors(root)
    ids = _new_ids(root)
    page_texts = list(page.findall("t"))
    used_t: set[int] = set()
    drawn_count = 0

    for step, pill in step_pills:
        lines: list[str] = []
        target_side = str(pill.get("target") or "both")
        sides = ("above",) if target_side == "above" else (("below",) if target_side == "below" else ("above", "below"))
        for side in sides:
            for item in _as_list(step.get(side)):
                txt = normalize_condition_text(condition_text(item)).strip()
                if txt:
                    lines.append(txt)
        if not lines:
            continue
        want_norm = " ".join(" ".join(lines).split())
        target_t = None
        for t in page_texts:
            if id(t) in used_t:
                continue
            got = " ".join(_text_of(t).split())
            if got == want_norm or all(line in got for line in lines):
                target_t = t
                break
        if target_t is None:
            continue
        used_t.add(id(target_t))
        fill_hex = str(pill["fill"])
        text_hex = str(pill.get("text_color") or ("#FFFFFF" if _is_dark_hex(fill_hex) else "#000000"))
        rounded = pill.get("rounded", True) is not False
        min_w = float(pill.get("min_width") or 58.0)

        # Compute exact multi-line text box around target_t
        px, py = _point(target_t)
        raw_lines = [ln.strip() for ln in _text_of(target_t).splitlines() if ln.strip()] or lines
        est_w = max((renderer._estimate_text_width([ln]) for ln in raw_lines), default=24.0)
        on_arc = bool(pill.get("on_arc"))
        if on_arc:
            # Sleek, tight editorial badge (Nature/JACS style) with exact glyph centering
            from ..publication.layout import style_settings, text_width
            exact_w = max((text_width(ln, style_settings({}), bold=True) for ln in raw_lines), default=est_w)
            pill_w = max(min(min_w, 25.0), exact_w + 6.5)
            pad_y = 2.0
        else:
            exact_w = est_w
            pill_w = max(min_w, est_w + (12.0 if min_w <= 40.0 else 22.0))
            pad_y = 3.0 if min_w <= 40.0 else 6.0
        n_lines = max(1, len(raw_lines))
        # First baseline is at py; cap top ~ py - 7.5, last line bottom ~ py + (n_lines - 1) * 12.0 + 2.5
        text_top = py - 7.5
        text_bot = py + (n_lines - 1) * renderer._LINE_ADVANCE + 2.5
        y1, y2 = text_top - pad_y, text_bot + pad_y
        just = (target_t.get("Justification") or target_t.get("CaptionJustification") or "Center").lower()
        # Keep bottom of pill clear of any horizontal reaction arrow directly underneath it
        pill_x1 = px - pill_w / 2.0 if just == "center" else (px - pill_w + 10.0 if just == "right" else px - 10.0)
        pill_x2 = pill_x1 + pill_w
        for a in page.findall("arrow"):
            if a.get("AngularSize") or not a.get("Tail3D") or not a.get("Head3D"):
                continue
            tx_a, ty_a = (float(v) for v in a.get("Tail3D").split()[:2])
            hx_a, hy_a = (float(v) for v in a.get("Head3D").split()[:2])
            if abs(ty_a - hy_a) <= 2.0:
                ax_lo, ax_hi = min(tx_a, hx_a), max(tx_a, hx_a)
                ay = (ty_a + hy_a) / 2.0
                if ax_hi >= pill_x1 and ax_lo <= pill_x2 and text_top <= ay <= y2 + 1.0:
                    y2 = min(y2, ay - 2.5)
                    if y2 - y1 < 13.0:
                        shift_up = (13.0 - (y2 - y1))
                        y1 -= shift_up
                        # Lift the text baseline slightly to stay centered inside the pill
                        target_t.set("p", f"{px:.2f} {py - shift_up / 2.0:.2f}")
        if just == "left":
            cx = px + est_w / 2.0
        elif just == "right":
            cx = px - est_w / 2.0
        else:
            cx = px
        x1, x2 = cx - pill_w / 2.0, cx + pill_w / 2.0
        cy = (y1 + y2) / 2.0
        bbox = f"{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}"
        geom = {
            "Center3D": f"{cx:.2f} {cy:.2f} 0",
            "MajorAxisEnd3D": f"{x2:.2f} {cy:.2f} 0",
            "MinorAxisEnd3D": f"{cx:.2f} {y2:.2f} 0",
        }
        on_arc = bool(pill.get("on_arc"))
        rot_deg: float | None = None
        if on_arc:
            # Find the underlying cycle arc passing nearest (cx, cy) and align pill along its tangent
            best_d_arc = 1e9
            for a_el in page.findall("arrow"):
                if not (a_el.get("AngularSize") and a_el.get("Center3D") and a_el.get("MajorAxisEnd3D")):
                    continue
                c_vals = [float(v) for v in a_el.get("Center3D").split()[:2]]
                m_vals = [float(v) for v in a_el.get("MajorAxisEnd3D").split()[:2]]
                r_a = abs(m_vals[0] - c_vals[0])
                if r_a < 40.0:
                    continue
                d_to_ring = abs(math.hypot(cx - c_vals[0], cy - c_vals[1]) - r_a)
                if d_to_ring < best_d_arc:
                    best_d_arc = d_to_ring
                    # Tangent of circle at (cx, cy) is perpendicular to radial vector (cx - c0, cy - c1)
                    rx_a, ry_a = cx - c_vals[0], cy - c_vals[1]
                    tx_a, ty_a = -ry_a, rx_a
                    ang = math.degrees(math.atan2(ty_a, tx_a))
                    # Keep text always upright and left-to-right readable in (-80, +80] deg
                    while ang > 80.0:
                        ang -= 180.0
                    while ang <= -80.0:
                        ang += 180.0
                    rot_deg = ang
            max_z = max(
                (int(float(el.get("Z"))) for el in page.iter() if el.get("Z") and re.fullmatch(r"-?\d+(?:\.\d+)?", el.get("Z"))),
                default=1000,
            )
            pill_z = str(max_z + 10)
            target_t.set("Z", str(max_z + 11))
        else:
            pill_z = "1"

        if on_arc and rot_deg is not None and abs(rot_deg) >= 8.0:
            # Build ChemDraw-verified rotated micro-rounded editorial <curve> + exact RotationAngle (deg * 65536)
            hw_p, hh_p = pill_w / 2.0, (y2 - y1) / 2.0
            rc_p = min(1.0, hw_p * 0.35, hh_p * 0.35) if rounded else 0.3
            k_p = rc_p * 0.5523
            rad_p = math.radians(rot_deg)
            ca_p, sa_p = math.cos(rad_p), math.sin(rad_p)

            def _xf_p(lx: float, ly: float) -> tuple[float, float]:
                return (cx + lx * ca_p - ly * sa_p, cy + lx * sa_p + ly * ca_p)

            pts_loc = [
                ((-hw_p + rc_p - k_p, -hh_p), (-hw_p + rc_p, -hh_p), (-hw_p + rc_p + 1.0, -hh_p)),
                ((hw_p - rc_p - 1.0, -hh_p), (hw_p - rc_p, -hh_p), (hw_p - rc_p + k_p, -hh_p)),
                ((hw_p, -hh_p + rc_p - k_p), (hw_p, -hh_p + rc_p), (hw_p, -hh_p + rc_p + 1.0)),
                ((hw_p, hh_p - rc_p - 1.0), (hw_p, hh_p - rc_p), (hw_p, hh_p - rc_p + k_p)),
                ((hw_p - rc_p + k_p, hh_p), (hw_p - rc_p, hh_p), (hw_p - rc_p - 1.0, hh_p)),
                ((-hw_p + rc_p + 1.0, hh_p), (-hw_p + rc_p, hh_p), (-hw_p + rc_p - k_p, hh_p)),
                ((-hw_p, hh_p - rc_p + k_p), (-hw_p, hh_p - rc_p), (-hw_p, hh_p - rc_p - 1.0)),
                ((-hw_p, -hh_p + rc_p + 1.0), (-hw_p, -hh_p + rc_p), (-hw_p, -hh_p + rc_p - k_p)),
            ]
            flat_p = [_xf_p(x, y) for trip in pts_loc for (x, y) in trip]
            xs_p, ys_p = [q[0] for q in flat_p], [q[1] for q in flat_p]
            pill_el = ET.Element("curve", {
                "id": str(ids.next()),
                "Closed": "yes",
                "FillType": "Solid",
                "LineType": "None",
                "CurveType": "129",
                "color": colors.index(fill_hex),
                "Z": pill_z,
                "BoundingBox": f"{min(xs_p):.2f} {min(ys_p):.2f} {max(xs_p):.2f} {max(ys_p):.2f}",
                "CurvePoints": " ".join(f"{x:.2f} {y:.2f}" for x, y in flat_p),
            })
            # Anchor rotated text via exact bold glyph width (verified pixel-centered in ChemDraw 16)
            tx_r, ty_r = _xf_p(-exact_w / 2.0, 3.4)
            target_t.set("p", f"{tx_r:.2f} {ty_r:.2f}")
            target_t.set("Justification", "Left")
            target_t.set("CaptionJustification", "Left")
            target_t.set("RotationAngle", str(int(round((rot_deg % 360.0) * 65536))))
            target_t.set("BoundingBox", f"{min(xs_p):.2f} {min(ys_p):.2f} {max(xs_p):.2f} {max(ys_p):.2f}")
        else:
            pill_el = ET.Element("graphic", {
                "id": str(ids.next()),
                "Z": pill_z,
                "color": colors.index(fill_hex),
                "GraphicType": "Rectangle",
                "RectangleType": "RoundEdge Filled" if rounded else "Filled",
                "FillType": "Solid",
                "BoundingBox": bbox,
                **geom,
            })
        if on_arc:
            # Place pill AFTER all cycle arcs so it masks the arc behind white bold text, with target_t on top.
            page.append(pill_el)
            page.remove(target_t)
            page.append(target_t)
        else:
            page.insert(0, pill_el)
        if pill.get("border"):
            b_el = ET.Element("graphic", {
                "id": str(ids.next()),
                "Z": "2",
                "color": colors.index(str(pill["border"])),
                "GraphicType": "Rectangle",
                "RectangleType": "RoundEdge" if rounded else "Plain",
                "FillType": "None",
                "BoundingBox": bbox,
                **geom,
            })
            page.insert(1, b_el)
        txt_cidx = colors.index(text_hex)
        for s in target_t.iter("s"):
            s.set("color", txt_cidx)
        drawn_count += 1
    if not drawn_count:
        return cdxml, []
    return _wrap(root, cdxml), [f"condition_pills ({drawn_count})"]


def apply_electrochemical_cell(cdxml: Any, brief: Mapping) -> tuple[Any, list[str]]:
    """Wrap a laid-out mechanism/scheme in an electrochemical cell (anode/battery/cathode + redox arcs + legend)."""
    cell = brief.get("electrochemical_cell")
    if not isinstance(cell, Mapping):
        return cdxml, []
    from . import figure_mechanism as FM
    from ..text_formatting import normalize_condition_text

    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    if page is None:
        return cdxml, []

    # Measure all laid-out chemical content (fragments, boxes, arrows, labels) excluding any title text.
    title_str = brief.get("title") if isinstance(brief.get("title"), str) else None
    title_el = None
    if title_str:
        for t in page.findall("t"):
            if _text_of(t).strip() == title_str.strip():
                title_el = t
                break

    frags = page.findall("fragment")
    if not frags:
        return cdxml, []

    frag_boxes = [_visible_frag_box(f) for f in frags]
    first_idx = min(range(len(frags)), key=lambda i: (round(frag_boxes[i][1] / 35.0), frag_boxes[i][0]))
    first_frag = frags[first_idx]
    first_box = frag_boxes[first_idx]
    # Use the median y of the first fragment's direct atoms (the main chain midline) for anodic I2 + alignment
    first_ys = sorted(_point(n)[1] for n in first_frag.findall("n") if n.get("p"))
    row0_y = first_ys[len(first_ys) // 2] if first_ys else (first_box[1] + first_box[3]) / 2.0

    xs: list[float] = []
    ys: list[float] = []
    for el in page:
        if el is title_el:
            continue
        if el.tag == "fragment":
            x1, y1, x2, y2 = _visible_frag_box(el)
            xs.extend([x1, x2]); ys.extend([y1, y2])
        elif el.get("BoundingBox"):
            parts = [float(v) for v in el.get("BoundingBox").split()[:4]]
            if len(parts) == 4:
                xs.extend([parts[0], parts[2]]); ys.extend([parts[1], parts[3]])
    if not xs or not ys:
        return cdxml, []

    cx1, cy1, cx2, cy2 = min(xs), min(ys), max(xs), max(ys)
    colors = _Colors(root)
    ids = _new_ids(root)
    doc_lw = root.get("LineWidth") or "0.60"
    base_size = float(root.get("LabelSize") or ACS_LABEL_SIZE)
    heading_size = base_size + 1.0

    anode = cell.get("anode") if isinstance(cell.get("anode"), Mapping) else {}
    cathode = cell.get("cathode") if isinstance(cell.get("cathode"), Mapping) else {}
    legend = cell.get("legend") if isinstance(cell.get("legend"), Mapping) else None
    divided = cell.get("divided")
    source_label = cell.get("source_label")
    electron_flow = bool(cell.get("electron_flow", False))

    def _side_events(spec: Mapping) -> list[dict]:
        if isinstance(spec.get("events"), list) and spec["events"]:
            return [dict(ev) for ev in spec["events"]]
        if spec.get("from") or spec.get("to"):
            return [{
                "from": spec.get("from"),
                "to": spec.get("to"),
                "join_first": bool(spec.get("join_first", False)),
            }]
        return []

    anode_events = _side_events(anode)
    cathode_events = _side_events(cathode)

    bar_w = 6.5
    wire_y = cy1 - (58.0 if legend else 38.0)
    bar_top = wire_y + 13.0
    anode_full = anode.get("full_height", True)
    cathode_full = cathode.get("full_height", False)
    ev_pitch = 52.0
    ev_half = 13.5
    anode_min_h = max(52.0, len(anode_events) * ev_pitch + 16.0) if anode_events else 52.0
    cathode_min_h = max(52.0, len(cathode_events) * ev_pitch + 16.0) if cathode_events else 52.0
    anode_bot = max((cy2 + 6.0) if anode_full else max(row0_y + 16.0, bar_top + 52.0), bar_top + anode_min_h)
    cathode_bot = max((cy2 + 6.0) if cathode_full else max(row0_y + 6.0, bar_top + 52.0), bar_top + cathode_min_h)

    # Dynamic electrode clearance: keep compact 62 / 52 pt defaults for short labels,
    # and widen cleanly when long redox labels share the vertical band of any fragment.
    anode_x = cx1 - 62.0
    cathode_x = cx2 + 52.0
    for ev_i, ev in enumerate(anode_events):
        lbls = []
        if ev.get("from"):
            lbls.append(normalize_condition_text(str(ev["from"])))
        if ev.get("to"):
            t_str = normalize_condition_text(str(ev["to"]))
            lbls.append(f"{t_str}  +" if ev.get("join_first") else t_str)
        max_w = max((renderer._estimate_text_width([s]) * 1.15 for s in lbls), default=0.0)
        if len(anode_events) == 1:
            y_hi, y_lo = row0_y - 42.0, row0_y + 10.0
        else:
            band_y = bar_top + 24.0 + ev_i * max(ev_pitch, (anode_bot - bar_top - 48.0) / max(len(anode_events) - 1, 1))
            y_hi, y_lo = band_y - ev_half - 10.0, band_y + ev_half + 10.0
        left_in_band = min((fb[0] for fb in frag_boxes if fb[3] >= y_hi and fb[1] <= y_lo), default=cx1)
        need_x = left_in_band - 16.0 - (bar_w / 2.0 + 18.0 + 4.5 + max_w)
        anode_x = min(anode_x, need_x)

    for ev_i, ev in enumerate(cathode_events):
        lbls = [normalize_condition_text(str(ev[k])) for k in ("from", "to") if ev.get(k)]
        max_w = max((renderer._estimate_text_width([s]) * 1.15 for s in lbls), default=0.0)
        if len(cathode_events) == 1:
            cy_mid = (bar_top + cathode_bot) / 2.0 - 3.0
            y_hi, y_lo = cy_mid - 22.0, cy_mid + 22.0
        else:
            band_y = bar_top + 24.0 + ev_i * max(ev_pitch, (cathode_bot - bar_top - 48.0) / max(len(cathode_events) - 1, 1))
            y_hi, y_lo = band_y - ev_half - 10.0, band_y + ev_half + 10.0
        right_in_band = max((fb[2] for fb in frag_boxes if fb[3] >= y_hi and fb[1] <= y_lo), default=None)
        if right_in_band is not None:
            need_x = right_in_band + 16.0 + (bar_w / 2.0 + 17.0 + 4.5 + max_w)
            cathode_x = max(cathode_x, need_x)

    bat_x = (anode_x + cathode_x) / 2.0
    wire_cidx = colors.index(str(cell.get("wire_color") or "#000000"))

    def _add_line(x1: float, y1: float, x2: float, y2: float, lw: str = doc_lw,
                  *, dashed: bool = False, color_idx: str | None = None, head: str | None = None,
                  behind: bool = False) -> None:
        # Use <arrow> with no arrowheads (exact ChemDraw wire/battery convention in native files).
        attrs = {
            "id": str(ids.next()),
            "BoundingBox": f"{min(x1, x2):.2f} {min(y1, y2):.2f} {max(x1, x2):.2f} {max(y1, y2):.2f}",
            "Z": "0" if behind else str(ids.next()),
            "FillType": "None",
            "LineWidth": lw,
            "color": color_idx or wire_cidx,
            "Head3D": f"{x2:.2f} {y2:.2f} 0",
            "Tail3D": f"{x1:.2f} {y1:.2f} 0",
        }
        if dashed:
            attrs["LineType"] = "Dashed"
        if head:
            attrs["ArrowheadType"] = "Solid"
            attrs["ArrowheadHead"] = head
            attrs["HeadSize"] = "750"
            attrs["ArrowheadCenterSize"] = "650"
            attrs["ArrowheadWidth"] = "220"
        el = ET.Element("arrow", attrs)
        if behind:
            page.insert(0, el)
        else:
            page.append(el)

    # Top circuit wires + DC battery symbol (tall + plate left, short thick - plate right, 4.8 pt gap)
    _add_line(anode_x, bar_top, anode_x, wire_y)
    _add_line(anode_x, wire_y, bat_x - 2.4, wire_y)
    _add_line(bat_x - 2.4, wire_y - 12.0, bat_x - 2.4, wire_y + 12.0, lw="1.50")
    _add_line(bat_x + 2.4, wire_y - 6.0, bat_x + 2.4, wire_y + 6.0, lw="2.20")
    _add_line(bat_x + 2.4, wire_y, cathode_x, wire_y)
    _add_line(cathode_x, wire_y, cathode_x, bar_top)

    # Optional power-source / cell-mode label above battery + electron flow cue on wire
    top_cell_y = wire_y - 12.0
    if source_label:
        src_txt = normalize_condition_text(str(source_label))
        xml, _ = renderer._build_text_element([src_txt], bat_x, wire_y - 16.0, ids,
                                              justification="Center", use_formatting=True, font_size=base_size)
        page.append(ET.fromstring(xml))
        top_cell_y = min(top_cell_y, wire_y - 26.0)
    if electron_flow:
        ef_x = (anode_x + bat_x) / 2.0
        _add_line(ef_x - 10.0, wire_y - 4.0, ef_x + 10.0, wire_y - 4.0, head="Full")
        xml, _ = renderer._build_text_element(["e-"], ef_x, wire_y - 9.0, ids,
                                              justification="Center", use_formatting=True, font_size=max(base_size - 1.5, 7.5))
        page.append(ET.fromstring(xml))
        top_cell_y = min(top_cell_y, wire_y - 19.0)

    def _add_bar(bx: float, y1: float, y2: float, hex_color: str) -> None:
        x1, x2 = bx - bar_w / 2.0, bx + bar_w / 2.0
        cy_bar = (y1 + y2) / 2.0
        ET.SubElement(page, "graphic", {
            "id": str(ids.next()),
            "Z": str(ids.next()),
            "color": colors.index(hex_color),
            "GraphicType": "Rectangle",
            "RectangleType": "Shaded",
            "BoundingBox": f"{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}",
            "Center3D": f"{bx:.2f} {cy_bar:.2f} 0",
            "MajorAxisEnd3D": f"{x2:.2f} {cy_bar:.2f} 0",
            "MinorAxisEnd3D": f"{bx:.2f} {y2:.2f} 0",
        })

    _add_bar(anode_x, bar_top, anode_bot, str(anode.get("color") or "#336699"))
    _add_bar(cathode_x, bar_top, cathode_bot, str(cathode.get("color") or "#336699"))

    # Optional divided-cell membrane / frit separator (auto-placed in clear gap between fragments)
    if divided:
        div_cfg = divided if isinstance(divided, Mapping) else {}
        if div_cfg.get("x_frac") is not None:
            div_x = anode_x + (cathode_x - anode_x) * float(div_cfg["x_frac"])
        else:
            target_x = (anode_x + cathode_x) / 2.0
            # Find horizontal gaps between merged fragment x-intervals so membrane never slices a molecule
            intervals = sorted((fb[0] - 4.0, fb[2] + 4.0) for fb in frag_boxes)
            merged: list[list[float]] = []
            for lo, hi in intervals:
                if merged and lo <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], hi)
                else:
                    merged.append([lo, hi])
            gaps = [(merged[i][1], merged[i + 1][0]) for i in range(len(merged) - 1) if merged[i + 1][0] > merged[i][1] + 6.0]
            if gaps:
                best_gap = min(gaps, key=lambda g: abs((g[0] + g[1]) / 2.0 - target_x))
                div_x = (best_gap[0] + best_gap[1]) / 2.0
            else:
                div_x = target_x
        div_top = (wire_y + 44.0) if legend else (bar_top + 4.0)
        div_bot = max(anode_bot, cathode_bot, cy2 + 12.0)
        div_cidx = colors.index(str(div_cfg.get("color") or "#666666"))
        div_style = str(div_cfg.get("style") or "dashed")
        if div_style == "double":
            _add_line(div_x - 1.5, div_top, div_x - 1.5, div_bot, lw="0.70", dashed=True, color_idx=div_cidx, behind=True)
            _add_line(div_x + 1.5, div_top, div_x + 1.5, div_bot, lw="0.70", dashed=True, color_idx=div_cidx, behind=True)
        else:
            _add_line(div_x, div_top, div_x, div_bot, lw="0.80", dashed=True, color_idx=div_cidx, behind=True)
        if div_cfg.get("label"):
            dlbl = str(div_cfg["label"]).strip()
            xml, _ = renderer._build_text_element([dlbl], div_x, div_bot + 11.0, ids,
                                                  justification="Center", use_formatting=False, font_size=max(base_size - 1.5, 8.0))
            t_div = ET.fromstring(xml)
            for s in t_div.iter("s"):
                s.set("color", div_cidx)
            page.append(t_div)

    # Electrode labels ("anode" / "cathode") above the top wire (heading_size = base + 1 pt)
    if anode.get("label"):
        xml, _ = renderer._build_text_element([str(anode["label"])], anode_x + 1.0, wire_y - 5.5, ids,
                                              justification="Left", use_formatting=False, font_size=heading_size)
        page.append(ET.fromstring(xml))
    if cathode.get("label"):
        xml, _ = renderer._build_text_element([str(cathode["label"])], cathode_x - 1.0, wire_y - 5.5, ids,
                                              justification="Right", use_formatting=False, font_size=heading_size)
        page.append(ET.fromstring(xml))

    # Anodic redox arc(s) bouncing off the right edge of the anode bar
    if anode_events:
        ax_end = anode_x + bar_w / 2.0 + 18.0
        n_a = len(anode_events)
        for ev_i, ev in enumerate(anode_events):
            if n_a == 1 and ev.get("y_frac") is None:
                y_top = row0_y - 34.0
                y_bot = row0_y
            else:
                if ev.get("y_frac") is not None:
                    ymid = bar_top + 24.0 + float(ev["y_frac"]) * max(ev_pitch, (anode_bot - bar_top - 48.0))
                else:
                    span_a = max(ev_pitch * (n_a - 1), anode_bot - bar_top - 48.0)
                    ymid = bar_top + 24.0 + (ev_i * span_a / max(n_a - 1, 1))
                y_top, y_bot = ymid - ev_half, ymid + ev_half
            arc = FM._arc((ax_end, y_top), 0.0, (ax_end, y_bot), 0.0, 1.0, 1.05)
            page.append(ET.fromstring(FM._arc_xml({"arc": arc, "electrons": 2, "pts": arc["pts"]}, ids.next)))
            if ev.get("from"):
                txt = normalize_condition_text(str(ev["from"]))
                xml, _ = renderer._build_text_element([txt], ax_end + 4.5, y_top + 3.0, ids, justification="Left")
                page.append(ET.fromstring(xml))
            if ev.get("to"):
                txt = normalize_condition_text(str(ev["to"]))
                if ev.get("join_first"):
                    txt = f"{txt}  +"
                xml, _ = renderer._build_text_element([txt], ax_end + 4.5, y_bot + 3.0, ids, justification="Left")
                page.append(ET.fromstring(xml))

    # Cathodic redox arc(s) bouncing off the left edge of the cathode bar
    if cathode_events:
        cx_end = cathode_x - bar_w / 2.0 - 17.0
        n_c = len(cathode_events)
        for ev_i, ev in enumerate(cathode_events):
            if n_c == 1 and ev.get("y_frac") is None:
                cy_mid = (bar_top + cathode_bot) / 2.0 - 3.0
                y_bot = cy_mid + 16.0
                y_top = cy_mid - 16.0
            else:
                if ev.get("y_frac") is not None:
                    ymid = bar_top + 24.0 + float(ev["y_frac"]) * max(ev_pitch, (cathode_bot - bar_top - 48.0))
                else:
                    span_c = max(ev_pitch * (n_c - 1), cathode_bot - bar_top - 48.0)
                    ymid = bar_top + 24.0 + (ev_i * span_c / max(n_c - 1, 1))
                y_top, y_bot = ymid - ev_half, ymid + ev_half
            arc = FM._arc((cx_end, y_bot), 0.0, (cx_end, y_top), 0.0, 1.0, 1.05)
            page.append(ET.fromstring(FM._arc_xml({"arc": arc, "electrons": 2, "pts": arc["pts"]}, ids.next)))
            if ev.get("from"):
                txt = normalize_condition_text(str(ev["from"]))
                xml, _ = renderer._build_text_element([txt], cx_end - 4.5, y_bot + 3.0, ids, justification="Right")
                page.append(ET.fromstring(xml))
            if ev.get("to"):
                txt = normalize_condition_text(str(ev["to"]))
                xml, _ = renderer._build_text_element([txt], cx_end - 4.5, y_top + 3.0, ids, justification="Right")
                page.append(ET.fromstring(xml))

    # Optional pastel legend pill centered below the battery wire (native ChemDraw RectangleType="Filled")
    if legend:
        ltxt = normalize_condition_text(str(legend["text"]))
        lw_est = renderer._estimate_text_width([ltxt]) + 18.0
        lh = 20.0
        ly = wire_y + 29.0
        lx1, ly1, lx2, ly2 = bat_x - lw_est / 2.0, ly - lh / 2.0, bat_x + lw_est / 2.0, ly + lh / 2.0
        fill_hex = str(legend.get("fill") or "#E5F3F1")
        pill = ET.Element("graphic", {
            "id": str(ids.next()),
            "Z": "1",
            "color": colors.index(fill_hex),
            "GraphicType": "Rectangle",
            "RectangleType": "Filled",
            "BoundingBox": f"{lx1:.2f} {ly1:.2f} {lx2:.2f} {ly2:.2f}",
            "Center3D": f"{bat_x:.2f} {ly:.2f} 0",
            "MajorAxisEnd3D": f"{lx2:.2f} {ly:.2f} 0",
            "MinorAxisEnd3D": f"{bat_x:.2f} {ly2:.2f} 0",
        })
        page.insert(0, pill)
        if legend.get("border"):
            b_el = ET.Element("graphic", {
                "id": str(ids.next()),
                "Z": "2",
                "color": colors.index(str(legend["border"])),
                "GraphicType": "Rectangle",
                "RectangleType": "Plain",
                "FillType": "None",
                "BoundingBox": f"{lx1:.2f} {ly1:.2f} {lx2:.2f} {ly2:.2f}",
                "Center3D": f"{bat_x:.2f} {ly:.2f} 0",
                "MajorAxisEnd3D": f"{lx2:.2f} {ly:.2f} 0",
                "MinorAxisEnd3D": f"{bat_x:.2f} {ly2:.2f} 0",
            })
            page.insert(1, b_el)
        xml, _ = renderer._build_text_element([ltxt], bat_x, ly + 3.5, ids, justification="Center")
        t_leg = ET.fromstring(xml)
        if legend.get("color"):
            leg_cidx = colors.index(str(legend["color"]))
            for s in t_leg.iter("s"):
                s.set("color", leg_cidx)
        page.append(t_leg)

    # Reposition inline title cleanly above the entire electrochemical cell frame (heading_size bold)
    if title_el is not None:
        ty_new = min(wire_y - 29.0, top_cell_y - 12.0)
        tx_new = anode_x - bar_w / 2.0
        title_el.set("p", f"{tx_new:.2f} {ty_new:.2f}")
        title_el.set("BoundingBox", f"{tx_new:.2f} {ty_new - 10.5:.2f} {tx_new + len(title_str or '') * 6.4:.2f} {ty_new + 2.0:.2f}")
        for s in title_el.iter("s"):
            s.set("face", _with_weight(s.get("face"), True))
            s.set("size", f"{heading_size:g}")

    return _wrap(root, cdxml), ["electrochemical_cell"]


OVERLAY_SHAPES = ("circle", "outline")
OVERLAY_KEYS = {"fragment", "species", "shape"}


CHARGE_GAP = 3.0       # P1: a charge symbol from every text, bond and other symbol (P42)
CHARGE_TARGET = 3.5    # what a moved symbol is set at: the P1 gap with 0.5 pt to spare
CHARGE_MOVE = 12.0     # how far beyond its first spot a symbol may be pushed to get there


def _written_box(t: ET.Element):
    try:
        return tuple(float(v) for v in t.get("BoundingBox").split()[:4]) if t.get("BoundingBox") else None
    except ValueError:
        return None


def _union(a, b):
    return a if b is None else (min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]))


def _charge_obstacles(root: ET.Element):
    """Text boxes, bond segments and charge symbols of a page, by the label model ChemDraw
    follows. Nodes inside an abbreviation's hidden fragment are not drawn and are left out."""
    from ..label_geometry import label_box, text_box
    hidden = {id(inner) for n in root.iter("n") for frag in n.findall("fragment") for inner in frag.iter()}
    nodes = {n.get("id"): n for n in root.iter("n") if id(n) not in hidden and n.get("p")}
    at = {k: tuple(map(float, n.get("p").split()[:2])) for k, n in nodes.items()}
    boxes = []   # (owner node id or None, box)
    def size_of(t):
        run = t.find("s")
        try:
            return float(run.get("size")) if run is not None and run.get("size") else 10.0
        except ValueError:
            return 10.0
    for k, n in nodes.items():
        t = n.find("t")
        if t is not None:
            text = "".join(t.itertext()).strip()
            # The model's box and the one written in the file, whichever is larger: a symbol
            # clears both however the page is measured.
            boxes.append((k, _union(label_box(text, *at[k], t.get("LabelJustification") or "Left", size_of(t)),
                                    _written_box(t))))
    in_nodes = {id(t) for n in root.iter("n") for t in n.iter("t")}
    for t in root.iter("t"):
        if id(t) in in_nodes or not t.get("p"):
            continue
        px, py = map(float, t.get("p").split()[:2])
        text = "\n".join(line for line in "".join(t.itertext()).split("\n")).strip("\n")
        boxes.append((None, _union(text_box(text, px, py, t.get("Justification") or t.get("CaptionJustification")
                                            or "Left", size_of(t)), _written_box(t))))
    segments = [(at[b.get("B")], at[b.get("E")]) for b in root.iter("b") if b.get("B") in at and b.get("E") in at]
    # Also sample curved electron-pushing <arrow AngularSize="..."> arcs so formal charges never sit on curved arrows
    for arrow in root.iter("arrow"):
        ang_s = arrow.get("AngularSize")
        c3d = arrow.get("Center3D")
        t3d = arrow.get("Tail3D")
        if not (ang_s and c3d and t3d):
            continue
        try:
            sweep = math.radians(float(ang_s))
            cx, cy = (float(v) for v in c3d.split()[:2])
            tx, ty = (float(v) for v in t3d.split()[:2])
        except ValueError:
            continue
        rad = math.hypot(tx - cx, ty - cy)
        if rad < 1.0 or abs(sweep) < 1e-3:
            continue
        a0 = math.atan2(-(ty - cy), tx - cx)
        n_seg = 12
        pts = [(cx + rad * math.cos(a0 + sweep * k / n_seg), cy - rad * math.sin(a0 + sweep * k / n_seg))
               for k in range(n_seg + 1)]
        segments.extend(zip(pts, pts[1:]))
    for curve in root.iter("curve"):
        if curve.get("Closed") == "yes" or curve.get("FillType") == "Solid":
            continue
        cp = curve.get("CurvePoints")
        if not cp:
            continue
        try:
            nums = [float(v) for v in cp.split()]
        except ValueError:
            continue
        if len(nums) >= 4:
            segments.append(((nums[0], nums[1]), (nums[-2], nums[-1])))
    for g in root.iter("graphic"):
        if g.get("GraphicType") == "Symbol" and g.get("SymbolType") == "LonePair" and g.get("BoundingBox"):
            try:
                gx1, gy1, gx2, gy2 = (float(v) for v in g.get("BoundingBox").split()[:4])
            except ValueError:
                continue
            boxes.append((None, (min(gx1, gx2) - 1.5, min(gy1, gy2) - 1.5, max(gx1, gx2) + 1.5, max(gy1, gy2) + 1.5)))
    symbols = [g for g in root.iter("graphic") if g.get("GraphicType") == "Symbol"
               and g.get("SymbolType") in ("CirclePlus", "CircleMinus")
               and g.find("represent") is not None
               and g.find("represent").get("attribute") == "Charge"
               and g.get("BoundingBox")]
    return at, boxes, segments, symbols


def _box_gap(px: float, py: float, box) -> float:
    x1, y1, x2, y2 = box
    return math.hypot(max(x1 - px, 0.0, px - x2), max(y1 - py, 0.0, py - y2))


def _segment_gap(px: float, py: float, a, b) -> float:
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = max(0.0, min(1.0, ((px - a[0]) * dx + (py - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
    return math.hypot(px - a[0] - t * dx, py - a[1] - t * dy)


def _room(cx, cy, radius, boxes, segments, others):
    return min([_box_gap(cx, cy, box) - radius for _, box in boxes]
               + [_segment_gap(cx, cy, a, b) - radius for a, b in segments]
               + [math.hypot(cx - ox, cy - oy) - radius - orr for ox, oy, orr in others] or [99.0])


CHARGE_SYMBOL_RADIUS = 3.5   # ChemDraw renders SymbolType="CirclePlus|CircleMinus" centered at BoundingBox (x1, y1) with ~3.4 pt visual radius


def _charge_symbol_pos(g: ET.Element) -> tuple[float, float, float]:
    """Visual (cx, cy, radius) of a ChemDraw CirclePlus/CircleMinus graphic.

    ChemDraw draws Symbol graphics centered at the first coordinate pair (x1, y1) of
    BoundingBox="x1 y1 x2 y2" (with (x2, y2) as the owner/reference point), not at the
    midpoint of the four numbers.
    """
    x1, y1, _, _ = map(float, g.get("BoundingBox").split()[:4])
    return x1, y1, CHARGE_SYMBOL_RADIUS


def charge_symbol_clearance(root: ET.Element) -> list[tuple[str, float]]:
    """(symbol id, its clearance in pt) for every charge symbol of a page: the least distance
    from its circle to any text box (its own atom's label included), bond or other symbol."""
    _, boxes, segments, symbols = _charge_obstacles(root)
    out = []
    for g in symbols:
        cx, cy, rad = _charge_symbol_pos(g)
        others = [_charge_symbol_pos(o) for o in symbols if o is not g]
        out.append((g.get("id"), _room(cx, cy, rad, boxes, segments, others)))
    return out


CHARGE_MAX_REACH = 11.25
CHARGE_MAX_RATIO = 0.68


def clear_charge_symbols(cdxml: Any, *, enforce_ownership: bool = False) -> tuple[Any, int, list[str]]:
    """Move every charge symbol that sits under 3 pt from a text, bond or other symbol to the
    nearest spot round its atom that clears them all, at most CHARGE_MOVE beyond where it was.
    When ``enforce_ownership`` is True, also tighten symbols that drifted past ``CHARGE_MAX_REACH``
    or sit ambiguously close to a neighbor atom (ownership ratio > ``CHARGE_MAX_RATIO``).
    Returns (page, how many moved, ids of symbols that could not be cleared)."""
    text = str(cdxml)
    root = ET.fromstring(text.split("?>", 1)[-1])
    at, boxes, segments, symbols = _charge_obstacles(root)
    moved, crowded = 0, []
    for g in symbols:
        cx, cy, radius = _charge_symbol_pos(g)
        others = [_charge_symbol_pos(o) for o in symbols if o is not g]
        cur_room = _room(cx, cy, radius, boxes, segments, others)
        owner_id = g.find("represent").get("object")
        owner = at.get(owner_id)
        if owner is None:
            if cur_room < CHARGE_TARGET - 1e-6:
                crowded.append(g.get("id"))
            continue
        other_atoms = [pt for nid, pt in at.items() if nid != owner_id]
        cur_d = math.hypot(cx - owner[0], cy - owner[1])
        cur_other = min((math.hypot(cx - ox, cy - oy) for ox, oy in other_atoms), default=99.0)
        cur_ratio = cur_d / max(cur_other, 1e-6)
        if not enforce_ownership:
            if cur_room >= CHARGE_TARGET - 1e-6:
                continue
        else:
            if (cur_room >= CHARGE_TARGET - 1e-6
                    and cur_d <= CHARGE_MAX_REACH + 1e-6
                    and cur_ratio <= CHARGE_MAX_RATIO + 1e-6):
                continue
        start = cur_d
        best = None
        if enforce_ownership:
            # Search from tightest reach (6.0 pt) up to CHARGE_MAX_REACH in 0.25 pt steps across 72 angles,
            # preferring clean clearance (>= CHARGE_TARGET / CHARGE_GAP) with tight ownership ratio (<= CHARGE_MAX_RATIO).
            radii = [6.0 + 0.25 * s for s in range(int((CHARGE_MAX_REACH - 6.0) * 4) + 1)]
            # Fallback outward radii only if nothing clears CHARGE_GAP within CHARGE_MAX_REACH
            ext_radii = [CHARGE_MAX_REACH + 0.5 * s for s in range(1, int(CHARGE_MOVE * 2) + 1)]
            found_target_owned = False
            for r_list in (radii, ext_radii):
                for reach in r_list:
                    for k in range(72):
                        angle = math.radians(k * 5)
                        px, py = owner[0] + reach * math.cos(angle), owner[1] + reach * math.sin(angle)
                        room = _room(px, py, radius, boxes, segments, others)
                        d_other = min((math.hypot(px - ox, py - oy) for ox, oy in other_atoms), default=99.0)
                        ratio = reach / max(d_other, 1e-6)
                        target_ok = room >= CHARGE_TARGET - 1e-6
                        gap_ok = room >= CHARGE_GAP - 1e-6
                        owned_ok = ratio <= CHARGE_MAX_RATIO + 1e-6 and reach <= CHARGE_MAX_REACH + 1e-6
                        # Lexicographic priority:
                        # 0: clears CHARGE_TARGET (3.5 pt) AND tightly owned -> minimize (reach, ratio)
                        # 1: clears CHARGE_GAP (3.0 pt) AND tightly owned -> minimize (reach, ratio, -room)
                        # 2: clears CHARGE_GAP (3.0 pt) -> minimize (ratio, reach)
                        # 3: fallback -> maximize room, minimize ratio
                        if target_ok and owned_ok:
                            key = (0, round(reach, 3), round(ratio, 3), -room)
                            found_target_owned = True
                        elif gap_ok and owned_ok:
                            key = (1, round(reach, 3), round(ratio, 3), -room)
                        elif gap_ok:
                            key = (2, round(ratio, 3), round(reach, 3), -room)
                        else:
                            key = (3, -round(room, 3), round(ratio, 3), round(reach, 3))
                        if best is None or key < best[0]:
                            best = (key, room, px, py)
                    if found_target_owned:
                        break
                if best is not None and best[0][0] <= 1:
                    break
            _, room, px, py = best
        else:
            for step in range(0, int(CHARGE_MOVE * 2) + 1):
                reach = start + step * 0.5
                for k in range(24):
                    angle = math.radians(k * 15)
                    px, py = owner[0] + reach * math.cos(angle), owner[1] + reach * math.sin(angle)
                    room = _room(px, py, radius, boxes, segments, others)
                    shift = math.hypot(px - cx, py - cy)
                    if room >= CHARGE_TARGET - 1e-6 and (best is None or best[0] < CHARGE_TARGET or shift < best[1]):
                        best = (room, shift, px, py)
                    elif best is None or (best[0] < CHARGE_TARGET and room > best[0]):
                        best = (room, shift, px, py)
                if best and best[0] >= CHARGE_TARGET - 1e-6:
                    break
            room, _, px, py = best
        if room < CHARGE_GAP - 1e-6:
            crowded.append(g.get("id"))
        # Constant (+8, +8) offset keeps every CirclePlus/CircleMinus at uniform ACS 1996 size
        # regardless of whether d_own is 7 pt (carbon) or 11 pt (oxygen).
        g.set("BoundingBox", f"{px:.2f} {py:.2f} {px + 8.0:.2f} {py + 8.0:.2f}")
        moved += 1
    if not moved:
        return cdxml, 0, crowded
    out = text.split("?>", 1)[0] + "?>\n" + ET.tostring(root, encoding="unicode") if "?>" in text else ET.tostring(root, encoding="unicode")
    if hasattr(cdxml, "chemistry_validation"):
        out = type(cdxml)(out)
        out.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return out, moved, crowded


# Keys every kind of brief may carry without drawing anything: where its structures come from.
RECORD_KEYS = {"provenance"}


def record_errors(brief: dict) -> list[str]:
    """provenance is free text (the article, its SI, how the structures were checked)."""
    value = brief.get("provenance")
    if value is not None and not (isinstance(value, str) and value.strip()):
        return ["provenance must be text: where the structures come from and how they were checked."]
    return []


def overlay_errors(brief: Mapping, species_ids: set[str]) -> list[str]:
    """Problems with the brief's overlays, for the brief check."""
    overlays = brief.get("overlays")
    if overlays is None:
        return []
    if not isinstance(overlays, list):
        return ["overlays must be a list of {fragment, species?, shape?}."]
    errors: list[str] = []
    for number, item in enumerate(overlays, 1):
        where = f"overlays[{number}]"
        if not isinstance(item, Mapping):
            errors.append(f"{where} must be an object.")
            continue
        unknown = sorted(set(item) - OVERLAY_KEYS)
        if unknown:
            errors.append(f"{where} has unknown keys {unknown}; use {sorted(OVERLAY_KEYS)}.")
        if not isinstance(item.get("fragment"), str) or not item["fragment"].strip():
            errors.append(f"{where} needs a fragment: the SMILES or SMARTS of the part to mark.")
        if item.get("shape", "circle") not in OVERLAY_SHAPES:
            errors.append(f"{where}: shape must be one of {list(OVERLAY_SHAPES)}.")
        names = item.get("species")
        if names is not None:
            if not isinstance(names, list) or not names:
                errors.append(f"{where}: species must be a list of species ids.")
            else:
                for name in names:
                    if str(name) not in species_ids:
                        errors.append(f"{where} names {name!r}, which is not in species.")
    return errors


def overlay_matches(brief: Mapping, grounded: list[dict]) -> tuple[dict[str, list[dict]], list[str]]:
    """The atoms each overlay marks, by species: {id: [{atoms, shape, fragment}]}, and warnings.

    ``atoms`` are 0-based indices into the species' SMILES, the first match of the fragment
    (SMILES, or SMARTS when it is not a SMILES). A species the overlay names must contain it;
    without names, every species that does is marked, and at least one must.
    """
    smiles = {g["id"]: g.get("smiles") for g in grounded}
    marks: dict[str, list[dict]] = {}
    warnings: list[str] = []
    for item in brief.get("overlays") or []:
        text = str(item["fragment"]).strip()
        pattern = Chem.MolFromSmiles(text) or Chem.MolFromSmarts(text)
        if pattern is None:
            raise ValueError(f"overlay fragment {text!r} is neither a SMILES nor a SMARTS")
        named = [str(s) for s in item.get("species") or []]
        marked = 0
        for sp_id in named or list(smiles):
            src = Chem.MolFromSmiles(smiles.get(sp_id) or "") if smiles.get(sp_id) else None
            matches = src.GetSubstructMatches(pattern) if src is not None else ()
            if not matches:
                if named:
                    raise ValueError(f"species {sp_id!r} does not contain the overlay fragment {text!r}")
                continue
            if len(matches) > 1:
                warnings.append(f"Species {sp_id}: the overlay fragment {text!r} occurs {len(matches)} "
                                "times; the first match is marked.")
            marks.setdefault(sp_id, []).append({"atoms": list(matches[0]), "shape": item.get("shape", "circle"),
                                                "fragment": text})
            marked += 1
        if not marked:
            raise ValueError(f"overlay fragment {text!r} is in none of the drawn structures")
    return marks, warnings


def apply_fragment_overlays(cdxml: Any, brief: Mapping, grounded: list[dict]) -> tuple[Any, list[str], list[str]]:
    """A dashed outline around one fragment in every structure that carries it.

    The atoms come from ``overlay_matches``; the outline is drawn from the drawn atom
    positions, so it sits on the fragment wherever the structure was placed. A dashed closed
    outline is a <curve CurveType="3" Closed="yes" LineType="Dashed"> with no FillType whose
    points end on the first anchor again: ChemDraw's own CurveType="2" curve is drawn open,
    and a dashed oval loses its dash on import.
    """
    if not brief.get("overlays"):
        return cdxml, [], []
    marks, warnings = overlay_matches(brief, grounded)
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    ids = _new_ids(root)
    smiles = {g["id"]: g.get("smiles") for g in grounded}
    z = max([int(v) for el in root.iter() for v in [el.get("Z")] if v and v.lstrip("-").isdigit()], default=0)
    drawn: set[str] = set()
    count = 0
    for sp_id, frag_el, frag_mol in _species_fragments(root, str(cdxml), grounded):
        if sp_id not in marks:
            continue  # every drawing of the species is marked (a product drawn again as a substrate)
        src = Chem.MolFromSmiles(smiles[sp_id] or "")
        nodes = _atom_nodes(frag_el, frag_mol, src)
        if nodes is None:
            raise ValueError(f"species {sp_id!r}: the drawn structure could not be matched to its "
                             "SMILES, so the overlay cannot be placed")
        for mark in marks[sp_id]:
            points = list(dict.fromkeys(_point(nodes[i]) for i in mark["atoms"]))
            curve_points = overlay_curve_points(points, shape=mark["shape"])
            v = [float(x) for x in curve_points.split()]
            z += 1
            page.append(ET.Element("curve", {
                "id": str(ids.next()), "Z": str(z), **CLOSED_DASHED_CURVE,
                "BoundingBox": f"{min(v[0::2]):.2f} {min(v[1::2]):.2f} {max(v[0::2]):.2f} {max(v[1::2]):.2f}",
                "CurvePoints": curve_points}))
            count += 1
        drawn.add(sp_id)
    missing = sorted(set(marks) - drawn)
    named = {str(s) for item in brief.get("overlays") or [] for s in item.get("species") or []}
    if set(missing) & named:
        raise ValueError(f"overlay: species {sorted(set(missing) & named)} are not drawn as structures")
    return _wrap(root, cdxml), [f"fragment overlays ({count})"] if count else [], warnings


GENERIC_RING_KEYS = {"atoms", "members"}
# How far a generic ring's arc stops short of a labelled atom (X, N): clear of the letter.
GENERIC_RING_LABEL_CLEAR = 5.0


def generic_ring_errors(entry: Mapping) -> list[str]:
    """Problems with a species' generic rings, for the brief check."""
    value = entry.get("generic_rings")
    if value is None:
        return []
    ident = entry.get("id")
    if not isinstance(value, list):
        return [f"Species {ident}: generic_rings must be a list of {{atoms: [i, j], members?}}."]
    errors = []
    for number, item in enumerate(value, 1):
        where = f"Species {ident}: generic_rings[{number}]"
        if not isinstance(item, Mapping):
            errors.append(f"{where} must be an object.")
            continue
        unknown = sorted(set(item) - GENERIC_RING_KEYS)
        if unknown:
            errors.append(f"{where} has unknown keys {unknown}; use {sorted(GENERIC_RING_KEYS)}.")
        atoms = item.get("atoms")
        if not (isinstance(atoms, list) and len(atoms) == 2 and len(set(atoms)) == 2
                and all(isinstance(a, int) and not isinstance(a, bool) and a >= 0 for a in atoms)):
            errors.append(f"{where} needs two atoms, the bonded pair the ring is fused at: "
                          "atoms [i, j], numbered from 0 in SMILES order.")
        members = item.get("members", 6)
        if not (isinstance(members, int) and not isinstance(members, bool) and 3 <= members <= 12):
            errors.append(f"{where}: members must be a whole number from 3 to 12 (the ring size it suggests).")
    return errors


def _clear_label_of_arc(page: ET.Element, frag_el: ET.Element, label: str | None,
                       box: tuple[float, float, float, float]) -> None:
    """Move a compound number that the arc of a generic ring would enclose to just under it."""
    t = _label_of(page, frag_el, label)
    if t is None:
        return
    x, y = _point(t)
    if not (box[0] - 4 <= x <= box[2] + 4 and box[1] - 4 <= y <= box[3] + 10):
        return
    dy = box[3] + 12.0 - y
    t.set("p", f"{x:.2f} {y + dy:.2f}")
    if t.get("BoundingBox"):
        b = [float(v) for v in t.get("BoundingBox").split()]
        t.set("BoundingBox", f"{b[0]:.2f} {b[1] + dy:.2f} {b[2]:.2f} {b[3] + dy:.2f}")


def generic_ring_marks(entry: Mapping, smiles: str) -> list[dict]:
    """[{atoms, shape "ring", away, members}] for a species' generic rings, checked against its
    SMILES: both atoms exist and are bonded. ``away`` are the atoms beside them, which the
    ring is drawn away from."""
    marks = []
    mol = Chem.MolFromSmiles(smiles or "")
    for item in entry.get("generic_rings") or []:
        i, j = item["atoms"]
        if mol is None or max(i, j) >= mol.GetNumAtoms():
            raise ValueError(f"species {entry.get('id')!r}: generic ring atoms {[i, j]} are not in its SMILES")
        if mol.GetBondBetweenAtoms(i, j) is None:
            raise ValueError(f"species {entry.get('id')!r}: generic ring atoms {i} and {j} are not bonded; "
                             "give the bond the ring is fused at")
        away = sorted({n.GetIdx() for k in (i, j) for n in mol.GetAtomWithIdx(k).GetNeighbors()} - {i, j})
        if not away:
            away = [k for k in range(mol.GetNumAtoms()) if k not in (i, j)]
        marks.append({"atoms": [i, j], "shape": "ring", "away": away, "members": item.get("members", 6)})
    return marks


def apply_generic_rings(cdxml: Any, brief: Mapping, grounded: list[dict]) -> tuple[Any, list[str], list[str]]:
    """Draw each species' generic rings: a dashed open arc through two bonded atoms that stands
    for an unspecified ring fused there (BJOC 22-125 scheme 4), on every drawing of it."""
    entries = {str(e["id"]): e for e in brief.get("species") or []
               if isinstance(e, Mapping) and e.get("generic_rings")}
    if not entries:
        return cdxml, [], []
    smiles = {g["id"]: g.get("smiles") for g in grounded}
    labels = {g["id"]: (str(g["label"]) if g.get("label") else None) for g in grounded}
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    ids = _new_ids(root)
    z = max([int(v) for el in root.iter() for v in [el.get("Z")] if v and v.lstrip("-").isdigit()], default=0)
    # Every drawn bond on the page: an arc must keep clear of them (its own structure's above all).
    bonds = []
    for frag in page.iter("fragment"):
        where = {n.get("id"): _point(n) for n in frag.iter("n") if n.get("p")}
        bonds += [(where[b.get("B")], where[b.get("E")]) for b in frag.iter("b")
                  if b.get("B") in where and b.get("E") in where]
    count = 0
    warnings: list[str] = []
    for sp_id, frag_el, frag_mol in _species_fragments(root, str(cdxml), grounded):
        if sp_id not in entries:
            continue
        src = Chem.MolFromSmiles(smiles[sp_id] or "")
        nodes = _atom_nodes(frag_el, frag_mol, src)
        if nodes is None:
            raise ValueError(f"species {sp_id!r}: the drawn structure could not be matched to its SMILES, "
                             "so its generic ring cannot be placed")
        for mark in generic_ring_marks(entries[sp_id], smiles[sp_id]):
            (i, j), rest = mark["atoms"], [_point(nodes[k]) for k in mark["away"]]
            away = (sum(p[0] for p in rest) / len(rest), sum(p[1] for p in rest) / len(rest)) if rest else None
            clear = [GENERIC_RING_LABEL_CLEAR if nodes[k].find("t") is not None else 0.0 for k in (i, j)]
            points, room, size = choose_generic_ring(_point(nodes[i]), _point(nodes[j]), away, mark["members"],
                                                     bonds, *clear)
            if room < GENERIC_RING_CLEARANCE:
                warnings.append(f"Species {sp_id}: the generic ring on atoms {i}-{j} comes {room:.1f} pt from a bond "
                                "on either side; give the structure more room or another bond.")
            elif size != mark["members"]:
                warnings.append(f"Species {sp_id}: the generic ring on atoms {i}-{j} is drawn as a {size}-ring "
                                f"to keep clear of the structure.")
            v = [float(x) for x in points.split()]
            _clear_label_of_arc(page, frag_el, labels.get(sp_id), (min(v[0::2]), min(v[1::2]), max(v[0::2]), max(v[1::2])))
            z += 1
            page.append(ET.Element("curve", {
                "id": str(ids.next()), "Z": str(z), "LineType": "Dashed", "CurveType": "2",
                "BoundingBox": f"{min(v[0::2]):.2f} {min(v[1::2]):.2f} {max(v[0::2]):.2f} {max(v[1::2]):.2f}",
                "CurvePoints": points}))
            count += 1
    return _wrap(root, cdxml), [f"generic rings ({count})"] if count else [], warnings


def merge_duplicate_fonts(page_text: str) -> tuple[str, int]:
    """Point document defaults and runs at one declaration per face.

    Two drawing paths in the toolkit each declare the font they use, which leaves a page with two
    identical Arial entries. ChemDraw keeps both; the file is cleaner with one.
    """
    import xml.etree.ElementTree as ET

    root = ET.fromstring(page_text)
    font_table = root.find("fonttable")
    if font_table is None:
        return page_text, 0
    canonical: dict[tuple, str] = {}
    dropped: dict[str, str] = {}
    for font in list(font_table.findall("font")):
        key = (font.get("name"), font.get("charset"))
        first = canonical.get(key)
        if first is None:
            canonical[key] = font.get("id")
            continue
        dropped[font.get("id")] = first
        font_table.remove(font)
    if not dropped:
        return page_text, 0
    for attr in ("LabelFont", "CaptionFont"):
        replacement = dropped.get(root.get(attr))
        if replacement:
            root.set(attr, replacement)
    for run in root.iter("s"):
        replacement = dropped.get(run.get("font"))
        if replacement:
            run.set("font", replacement)
    return ET.tostring(root, encoding="unicode"), len(dropped)


def paint_header_marks(cdxml: Any, color: str) -> tuple[Any, int]:
    """Colour the R marks of a scope's general reaction like what varies in the grid below
    (BJOC 22-127 scheme 2: R¹ and R² in red over red substituents). Marks are generic nodes
    outside every compound group; the R and its raised number are both painted. Returns the
    page and how many marks were painted."""
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    if page is None:
        return cdxml, 0
    in_cells = {id(n) for g in page.iter("group") for n in g.iter("n")}
    marks = [n for n in page.iter("n") if n.get("NodeType") == "GenericNickname" and id(n) not in in_cells]
    if not marks:
        return cdxml, 0
    index = _Colors(root).index(color)
    for node in marks:
        _paint(node, index)
    return _wrap(root, cdxml), len(marks)


def apply_scope_conventions(cdxml: Any, brief: Mapping, grounded: list[dict], house: HouseStyle | None,
                            slug: str) -> tuple[Any, list[str], list[str], list[str]]:
    """A scope page already in its preset: compound-number face and colour, the brief's species
    colours and abbreviations (the card's abbreviate_groups too), then the measured geometry."""
    applied: list[str] = []
    skipped: list[str] = []
    warnings: list[str] = []
    if house is not None:
        root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
        page = root.find("page")
        colors = _Colors(root)
        from ..publication.layout import caption_runs
        # As the page reads them: a footnote mark "12^b" reads "12b".
        labels = {g["id"]: (caption_runs(str(g["label"]), bold=True)[0] if g.get("label") else None)
                  for g in grounded}
        # A scope page keeps each structure, its number and its values in one <group>.
        group_of = {id(f): g for g in page.iter("group") for f in g.findall("fragment")}
        label_els = []
        for sp_id, el, _ in _species_fragments(root, str(cdxml), grounded):
            group = group_of.get(id(el))
            found = [t for t in group.findall("t") if _text_of(t) == labels.get(sp_id)] if group is not None else []
            label_t = found[0] if found else _label_of(page, el, labels.get(sp_id))
            if label_t is not None:
                label_els.append(label_t)
        face = house.convention("compound_label_face")
        if face in ("bold", "plain") and label_els:
            for t in label_els:
                for s in t.iter("s"):
                    if not int(s.get("face") or 0) & 64:  # a footnote mark stays a superscript
                        s.set("face", _with_weight(s.get("face"), face == "bold"))
            applied.append(f"compound_label_face={face}")
        label_color = house.convention("compound_label_color")
        if label_color and label_color.upper() != "#000000" and label_els:
            index = colors.index(label_color)
            for t in label_els:
                _paint(t, index)
            applied.append("compound_label_color")
        cdxml = _wrap(root, cdxml)
        skipped.append("the reaction-scheme conventions (yield placement, arrows, conditions) apply to schemes only")
        section = (house.figure_types or {}).get("substrate_scope") or {}
        for key, value in (section.get("conventions") or {}).items():
            if value is not None:
                skipped.append(f"substrate_scope.{key}: guidance for finishing the panel, not drawn by the tool")
    cdxml, more, warned = apply_species_styling(cdxml, brief, grounded, house)
    applied += more
    warnings += warned
    if house is not None:
        stroke_overrides = {
            k: brief.get(k) for k in ("line_width", "bold_width", "hash_spacing")
            if brief.get(k) is not None
        }
        cdxml, more, _ = apply_measured_geometry(cdxml, house, slug, overrides=stroke_overrides)
        applied += [a for a in more if not a.startswith("measured.arrow_length")]
    # Ensure abbreviated groups (Me/OMe/CF3) and R-group nicknames (R1/R2) match the fragment's
    # actual sibling atom-label size so cap height is uniform across every structure in the figure.
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    fallback_size = root.get("LabelSize")
    changed_abbr_size = False
    for frag in root.iter("fragment"):
        sibling_sizes = [
            s.get("size")
            for n in frag.findall("n")
            if n.get("NodeType") not in ("Fragment", "GenericNickname")
            for t in n.findall("t")
            for s in t.iter("s")
            if s.get("size")
        ]
        target_size = max(set(sibling_sizes), key=sibling_sizes.count) if sibling_sizes else fallback_size
        if not target_size:
            continue
        for n in frag.findall("n"):
            if n.get("NodeType") in ("Fragment", "GenericNickname"):
                for t in n.findall("t"):
                    for s in t.iter("s"):
                        if s.get("size") != target_size:
                            s.set("size", target_size)
                            changed_abbr_size = True
    if changed_abbr_size:
        cdxml = _wrap(root, cdxml)
    return cdxml, applied, skipped, warnings


def _resize_text_box(t: ET.Element) -> None:
    x, y = _point(t)
    w = len(_text_of(t)) * renderer._CHAR_WIDTH
    box = (t.get("BoundingBox") or f"{x} {y} {x} {y}").split()
    t.set("BoundingBox", f"{x - w / 2:.2f} {box[1]} {x + w / 2:.2f} {box[3]}")


def _color_new_bonds(brief: Mapping, smiles: dict, first: dict, index: str, warnings: list[str]) -> int:
    from .report_tools import map_reaction_atoms

    coloured = 0
    for number, step in enumerate(brief["steps"], 1):
        subs = [smiles[s] for s in _as_list(step.get("substrates"))]
        prods = _as_list(step.get("products"))
        try:
            result = map_reaction_atoms(".".join(subs) + ">>" + ".".join(smiles[p] for p in prods),
                                        {"method": "mcs"})
        except Exception as exc:
            warnings.append(f"Step {number}: the atom mapping failed ({exc}); new bonds are left black.")
            continue
        if result.get("status") != "complete" or result.get("ambiguous"):
            warnings.append(f"Step {number}: the atom mapping is {result.get('status')}"
                            f"{' with ambiguous atoms' if result.get('ambiguous') else ''}; new bonds are left black.")
            continue
        by_map = {entry["map"]: entry["product"] for entry in result["map"] if entry.get("product")}
        for change in result.get("bond_changes", []):
            if change.get("type") != "formed":
                continue
            ends = []
            for atom in change["atoms"]:
                number_text = str(atom).split(":")[-1]
                ends.append(by_map.get(int(number_text)) if number_text.isdigit() else None)
            if None in ends or ends[0]["species"] != ends[1]["species"]:
                continue
            for pid in prods:
                if smiles[pid] != ends[0]["species"] or pid not in first:
                    continue
                frag_el, frag_mol = first[pid]
                nodes = _atom_nodes(frag_el, frag_mol, Chem.MolFromSmiles(smiles[pid] or ""))
                if nodes is None:
                    warnings.append(f"Step {number}: product {pid} could not be matched; new bonds are left black.")
                    break
                key = frozenset((nodes[ends[0]["atom_index"]].get("id"), nodes[ends[1]["atom_index"]].get("id")))
                bond = _bond_elements(frag_el).get(key)
                if bond is not None:
                    bond.set("color", index)
                    coloured += 1
                break
    return coloured


def _pick_abbreviated_group_color(
    group_nodes: list[ET.Element],
    head_node: ET.Element,
    colors: _Colors | None,
) -> str | None:
    """Choose the inherited CDXML color index for a contracted substituent deterministically.

    Rule:
    1. Tally each atom's effective uppercase #RRGGBB color before contraction.
    2. If all atoms are #000000, return None (keep black).
    3. Otherwise tally non-black colors only; a unique maximum wins.
    4. On a tie among top non-black colors: pick ``head_node``'s color if it is in the tied
       candidate set, else pick the lexicographically smallest #RRGGBB among the tied set.
    """
    if colors is None:
        return head_node.get("color")
    from collections import Counter

    non_black = [
        c for c in (colors.hex_of(n.get("color")) for n in group_nodes)
        if c != "#000000"
    ]
    if not non_black:
        return None
    tally = Counter(non_black)
    max_votes = max(tally.values())
    tied = sorted(col for col, cnt in tally.items() if cnt == max_votes)
    if len(tied) == 1:
        chosen = tied[0]
    else:
        head_hex = colors.hex_of(head_node.get("color"))
        chosen = head_hex if head_hex in tied else tied[0]
    return colors.index(chosen)


def move_protected_atoms(brief: Mapping) -> tuple[dict[str, set[int]], dict[str, set[int]]]:
    """Return ``(atom_endpoints, bond_atoms)`` per species from ``steps[].moves``.

    An explicit ``atom`` endpoint must stay visibly drawn (never absorbed into an abbreviation like
    ``OTs``); a ``bond`` endpoint only protects the non-head interior atoms of a contracted group so
    an external bond to an abbreviated substituent (like ``C-PMP``) can still contract ``PMP``.
    """
    atom_ends: dict[str, set[int]] = {}
    bond_ends: dict[str, set[int]] = {}
    for step in brief.get("steps") or []:
        if not isinstance(step, Mapping):
            continue
        for mv in step.get("moves") or []:
            if not isinstance(mv, Mapping):
                continue
            for side in ("from", "to"):
                end = mv.get(side)
                if not isinstance(end, Mapping) or not end.get("species"):
                    continue
                sp = str(end["species"])
                if isinstance(end.get("atom"), int) and not isinstance(end.get("atom"), bool):
                    atom_ends.setdefault(sp, set()).add(end["atom"])
                elif isinstance(end.get("bond"), (list, tuple)) and len(end["bond"]) == 2:
                    i, j = end["bond"]
                    if isinstance(i, int) and isinstance(j, int):
                        bond_ends.setdefault(sp, set()).update((i, j))
    return atom_ends, bond_ends


def _abbreviate(
    frag_el: ET.Element,
    src: Any,
    nodes: list[ET.Element],
    groups: list[str],
    ids,
    colors: _Colors | None = None,
    paint_attaching_bond: bool = True,
    protected_atoms: set[int] | None = None,
    protected_bond_atoms: set[int] | None = None,
) -> int:
    used: set[int] = set()
    prot_a = protected_atoms or set()
    prot_b = protected_bond_atoms or set()
    # Protect any ring/atom carrying an attached Markush hydrogen marker (e.g. G = H) from contraction.
    frag_nodes_by_id = {n.get("id"): n for n in frag_el.findall("n")}
    node_id_to_idx = {n.get("id"): idx for idx, n in enumerate(nodes)}
    for b in frag_el.findall("b"):
        u_id, v_id = b.get("B"), b.get("E")
        for site_id, marker_id in ((u_id, v_id), (v_id, u_id)):
            marker = frag_nodes_by_id.get(marker_id)
            if site_id in node_id_to_idx and marker is not None and marker.get("NodeType") == "Fragment":
                inner_n = [n for n in marker.findall("./fragment/n")
                           if n.get("NodeType") != "ExternalConnectionPoint"]
                if len(inner_n) == 1 and inner_n[0].get("Element") == "1":
                    site_idx = node_id_to_idx[site_id]
                    used.add(site_idx)
                    for ring in src.GetRingInfo().AtomRings():
                        if site_idx in ring:
                            used.update(ring)
    count = 0
    resolved: dict[str, tuple[str, str, str, str]] = {}
    for raw in groups:
        key = group_name(raw)
        if key in resolved:
            continue
        spec = resolve_abbreviation(raw)
        if spec is not None:
            resolved[key] = spec
    order = sorted(resolved, key=lambda g: -Chem.MolFromSmarts(resolved[g][0]).GetNumAtoms())
    fallback_subgroups: list[str] = []
    for name in order:
        smarts, expansion, left_label, right_label = resolved[name]
        for match in src.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            group = set(match)
            if group & used or any(nodes[i].get("NodeType") == "Fragment" for i in match):
                continue
            if (group & prot_a) or (set(match[1:]) & prot_b):
                if match[0] in prot_a and name.startswith("O") and len(name) > 1:
                    sub = name[1:]
                    if sub not in resolved and resolve_abbreviation(sub) is not None and sub not in fallback_subgroups:
                        fallback_subgroups.append(sub)
                continue
            external = [(a, nb.GetIdx()) for a in match for nb in src.GetAtomWithIdx(a).GetNeighbors()
                        if nb.GetIdx() not in group]
            if not external or any(a != match[0] for a, _ in external):
                continue
            head_atom = src.GetAtomWithIdx(match[0])
            if len(external) == 1:
                used |= group
                _contract(frag_el, nodes, match, external[0][1], expansion,
                          left_label, right_label, ids, colors=colors,
                          paint_attaching_bond=paint_attaching_bond,
                          head_radical=(head_atom.GetNumRadicalElectrons() == 1))
                count += 1
            elif len(external) == 2 and head_atom.GetAtomicNum() == 7 and expansion.startswith("N"):
                used |= group
                _contract_divalent(frag_el, nodes, match, [external[0][1], external[1][1]], expansion,
                                   left_label, right_label, ids, colors=colors)
                count += 1
    for sub in fallback_subgroups:
        spec = resolve_abbreviation(sub)
        if spec is None:
            continue
        smarts, expansion, left_label, right_label = spec
        for match in src.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
            group = set(match)
            if group & used or any(nodes[i].get("NodeType") == "Fragment" for i in match):
                continue
            if (group & prot_a) or (set(match[1:]) & prot_b):
                continue
            external = [(a, nb.GetIdx()) for a in match for nb in src.GetAtomWithIdx(a).GetNeighbors()
                        if nb.GetIdx() not in group]
            if len(external) != 1 or any(a != match[0] for a, _ in external):
                continue
            head_atom = src.GetAtomWithIdx(match[0])
            used |= group
            _contract(frag_el, nodes, match, external[0][1], expansion,
                      left_label, right_label, ids, colors=colors,
                      paint_attaching_bond=paint_attaching_bond,
                      head_radical=(head_atom.GetNumRadicalElectrons() == 1))
            count += 1
    return count


def _contract(frag_el: ET.Element, nodes: list[ET.Element], match: tuple, outside: int,
              expansion: str, left_label: str, right_label: str, ids,
              colors: _Colors | None = None,
              paint_attaching_bond: bool = True,
              head_radical: bool = False) -> None:
    head = nodes[match[0]]
    ax, ay = _point(head)
    nx, ny = _point(nodes[outside])
    group_nodes = [nodes[i] for i in match]
    color = _pick_abbreviated_group_color(group_nodes, head, colors)
    group_ids = {nodes[i].get("id") for i in match}
    head_id = head.get("id")
    outside_id = nodes[outside].get("id")
    for b in list(frag_el.findall("b")):
        if b.get("B") in group_ids and b.get("E") in group_ids:
            frag_el.remove(b)
        elif color and paint_attaching_bond and {b.get("B"), b.get("E")} == {head_id, outside_id}:
            b.set("color", color)
    for i in match[1:]:
        if nodes[i] in list(frag_el):
            frag_el.remove(nodes[i])
    if color:
        head.set("color", color)
    else:
        head.attrib.pop("color", None)
    for attr in ("Element", "NumHydrogens", "NeedsClean", "Charge", "Isotope", "Radical"):
        head.attrib.pop(attr, None)
    for child in list(head):
        head.remove(child)
    head.set("NodeType", "Fragment")
    head.append(ET.fromstring(_inner_fragment(expansion, (ax, ay), (nx, ny), ids, head_radical=head_radical)))
    blen_here = math.hypot(ax - nx, ay - ny) or 14.4
    # On upward bonds (-125°..-55°), check both left and right text corridors so labels flow
    # into the open side (e.g. OSiMe3 rightward away from a left aryl ring in 3bg/3gg, or Me3SiO
    # leftward away from a right carbonyl C=O in 3ai/3aj/3ak).
    if ay < ny and abs(ax - nx) <= 0.65 * blen_here:
        outside_nbs = {
            (b.get("E") if b.get("B") == outside_id else b.get("B"))
            for b in frag_el.findall("b")
            if outside_id in (b.get("B"), b.get("E"))
        }
        left_blocked = False
        right_blocked = False
        for other in frag_el.findall("n"):
            oid = other.get("id")
            if other is head or oid == outside_id or oid in group_ids:
                continue
            if not other.get("p"):
                continue
            ox, oy = _point(other)
            if abs(oy - ay) <= 0.65 * blen_here:
                # Only non-hub-adjacent atoms (e.g. ortho/meta carbons of a multi-atom left aryl ring)
                # block the leftward corridor; a sibling 1-bond stub (like C3-Ph) sits below the label.
                if ox < ax - 0.35 * blen_here and oid not in outside_nbs:
                    left_blocked = True
                elif ox > ax + 0.35 * blen_here:
                    right_blocked = True
        if left_blocked:
            rest_on_left = True
        elif right_blocked:
            rest_on_left = False
        else:
            rest_on_left = (ax >= nx - 0.15 * blen_here)
    elif ay > ny and abs(ax - nx) <= 0.25 * blen_here and left_label != right_label:
        # On vertical downward bonds (e.g. 1,3-syn protecting groups like OMOM beside OH/OPiv),
        # flip to Right-justified (MOMO) if the rightward corridor is blocked while the left is clear.
        left_blocked = False
        right_blocked = False
        for other in frag_el.findall("n"):
            oid = other.get("id")
            if other is head or oid == outside_id or oid in group_ids or not other.get("p"):
                continue
            ox, oy = _point(other)
            if abs(oy - ay) <= 0.65 * blen_here:
                if ax - 3.0 * blen_here <= ox < ax - 0.35 * blen_here:
                    left_blocked = True
                elif ax + 0.35 * blen_here < ox <= ax + 3.0 * blen_here:
                    right_blocked = True
        rest_on_left = False if (right_blocked and not left_blocked) else (nx <= ax)
    else:
        rest_on_left = (nx <= ax)
    text = left_label if rest_on_left else right_label
    sibling_sizes = [
        float(s.get("size"))
        for n in frag_el.findall("n")
        if n is not head and n.get("NodeType") != "Fragment"
        for t_el in n.findall("t")
        for s in t_el.iter("s")
        if s.get("size")
    ]
    lbl_size = max(set(sibling_sizes), key=sibling_sizes.count) if sibling_sizes else float(ACS_LABEL_SIZE)
    scale_f = lbl_size / 10.0
    width = _label_width(text) * scale_f
    if rest_on_left:
        if ax < nx:
            # Explicit LabelDisplay="Left" prevents desktop ChemDraw from auto-reversing
            # left-to-right labels (e.g. OSiMe3) on slightly left-leaning upward bonds (-120°..-91°).
            head.set("LabelDisplay", "Left")
        else:
            head.attrib.pop("LabelDisplay", None)
        tx = ax - _char_width(text[0]) * scale_f / 2
        t = ET.SubElement(head, "t", {
            "id": str(ids.next()), "p": f"{tx:.2f} {ay + 3.52 * scale_f:.2f}",
            "BoundingBox": f"{tx:.2f} {ay - 7.52 * scale_f:.2f} {tx + width:.2f} {ay:.2f}",
            "LabelJustification": "Left", "LabelAlignment": "Left",
        })
    else:
        # Left-flowing abbreviations (e.g. F3C, MeO, MeO2C) carry LabelDisplay="Right" on
        # the node and anchor <t> at the node's own x so desktop ChemDraw preserves the
        # reversed spelling and attaches the bond cleanly to the rightmost attachment atom.
        head.set("LabelDisplay", "Right")
        bx = ax + _char_width(text[-1]) * scale_f / 2 - width
        t = ET.SubElement(head, "t", {
            "id": str(ids.next()), "p": f"{ax:.2f} {ay + 3.52 * scale_f:.2f}",
            "BoundingBox": f"{bx:.2f} {ay - 7.52 * scale_f:.2f} {bx + width:.2f} {ay:.2f}",
            "LabelJustification": "Right", "LabelAlignment": "Right",
        })
    s = ET.SubElement(t, "s", {"font": ACS_LABEL_FONT, "size": f"{lbl_size:g}", "color": color or "0",
                               "face": ACS_LABEL_FACE})
    s.text = text


# Arial 10 pt advance widths (pt) for the characters abbreviations use.
_WIDE = {"M": 8.3, "W": 9.4, "O": 7.8, "C": 7.2, "N": 7.2, "B": 6.7, "S": 6.7, "T": 6.1, "P": 6.7, "H": 7.2,
         "A": 6.7, "E": 6.7, "F": 6.1, "Z": 6.1, "m": 8.3, "w": 7.2}


def _char_width(ch: str) -> float:
    if ch.isdigit():
        return 3.9  # subscript size
    if ch in _WIDE:
        return _WIDE[ch]
    return 6.7 if ch.isupper() else 5.6


def _label_width(text: str) -> float:
    return sum(_char_width(ch) for ch in text)


def _contract_divalent(
    frag_el: ET.Element,
    nodes: list[ET.Element],
    match: tuple,
    outsides: list[int],
    expansion: str,
    left_label: str,
    right_label: str,
    ids,
    colors: _Colors | None = None,
) -> None:
    """Contract a divalent condensed nitrogen group (e.g. -N(I)Ts or ring TsN) into one native Fragment node."""
    head = nodes[match[0]]
    ax, ay = _point(head)
    out_pts = [_point(nodes[o]) for o in outsides]
    group_nodes = [nodes[i] for i in match]
    color = _pick_abbreviated_group_color(group_nodes, head, colors)
    group_ids = {nodes[i].get("id") for i in match}
    head_id = head.get("id")
    out_ids = [nodes[o].get("id") for o in outsides]
    bond_ids: list[str] = []
    for oid in out_ids:
        for b in frag_el.findall("b"):
            if {b.get("B"), b.get("E")} == {head_id, oid} and b.get("id"):
                bond_ids.append(b.get("id"))
                break
    for b in list(frag_el.findall("b")):
        if b.get("B") in group_ids and b.get("E") in group_ids:
            frag_el.remove(b)
    for i in match[1:]:
        if nodes[i] in list(frag_el):
            frag_el.remove(nodes[i])
    if color:
        head.set("color", color)
    else:
        head.attrib.pop("color", None)
    for attr in ("Element", "NumHydrogens", "NeedsClean", "Charge", "Isotope", "Radical"):
        head.attrib.pop(attr, None)
    for child in list(head):
        head.remove(child)
    head.set("NodeType", "Fragment")
    if len(bond_ids) == 2:
        head.set("BondOrdering", f"{bond_ids[0]} {bond_ids[1]}")
    head.append(ET.fromstring(_inner_fragment_divalent(expansion, (ax, ay), out_pts, ids)))
    mean_nx = (out_pts[0][0] + out_pts[1][0]) / 2.0
    rest_on_left = (mean_nx <= ax)
    text = left_label if rest_on_left else right_label
    sibling_sizes = [
        float(s.get("size"))
        for n in frag_el.findall("n")
        if n is not head and n.get("NodeType") != "Fragment"
        for t_el in n.findall("t")
        for s in t_el.iter("s")
        if s.get("size")
    ]
    lbl_size = max(set(sibling_sizes), key=sibling_sizes.count) if sibling_sizes else float(ACS_LABEL_SIZE)
    scale_f = lbl_size / 10.0
    width = _label_width(text) * scale_f
    if rest_on_left:
        head.set("LabelDisplay", "Left")
        tx = ax - _char_width(text[0]) * scale_f / 2
        t = ET.SubElement(head, "t", {
            "id": str(ids.next()), "p": f"{tx:.2f} {ay + 3.52 * scale_f:.2f}",
            "BoundingBox": f"{tx:.2f} {ay - 7.52 * scale_f:.2f} {tx + width:.2f} {ay:.2f}",
            "LabelJustification": "Left", "LabelAlignment": "Left",
        })
    else:
        head.set("LabelDisplay", "Right")
        bx = ax + _char_width(text[-1]) * scale_f / 2 - width
        t = ET.SubElement(head, "t", {
            "id": str(ids.next()), "p": f"{ax:.2f} {ay + 3.52 * scale_f:.2f}",
            "BoundingBox": f"{bx:.2f} {ay - 7.52 * scale_f:.2f} {bx + width:.2f} {ay:.2f}",
            "LabelJustification": "Right", "LabelAlignment": "Right",
        })
    s = ET.SubElement(t, "s", {"font": ACS_LABEL_FONT, "size": f"{lbl_size:g}", "color": color or "0",
                               "face": ACS_LABEL_FACE})
    s.text = text


def _inner_fragment_divalent(
    expansion: str,
    at: tuple[float, float],
    outs: list[tuple[float, float]],
    ids,
) -> str:
    """Two-attachment inner <fragment> for divalent condensed nitrogen groups (e.g. NTs, TsN, NBoc)."""
    mol = Chem.MolFromSmiles("*N(*)" + expansion[1:])
    Chem.Kekulize(mol, clearAromaticFlags=True)
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    n0 = conf.GetAtomPosition(1)
    # Place dummy 0 at outs[0], dummy 2 at outs[1], N (1) at ``at``, and scale the substituent at 14.4 pt/bond.
    scale = 14.4 / max(math.hypot(conf.GetAtomPosition(3).x - n0.x, conf.GetAtomPosition(3).y - n0.y), 1e-6)
    node_ids = {a.GetIdx(): ids.next() for a in mol.GetAtoms()}
    ecp1, ecp2 = node_ids[0], node_ids[2]
    parts = [f'<fragment id="{ids.next()}" ConnectionOrder="{ecp1} {ecp2}">']
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if idx == 0:
            parts.append(f'<n id="{ecp1}" p="{outs[0][0]:.2f} {outs[0][1]:.2f}" '
                         f'NodeType="ExternalConnectionPoint" ExternalConnectionNum="1"/>')
            continue
        if idx == 2:
            parts.append(f'<n id="{ecp2}" p="{outs[1][0]:.2f} {outs[1][1]:.2f}" '
                         f'NodeType="ExternalConnectionPoint" ExternalConnectionNum="2"/>')
            continue
        p = conf.GetAtomPosition(idx)
        x = at[0] + (p.x - n0.x) * scale
        y = at[1] - (p.y - n0.y) * scale
        extra = ""
        if atom.GetAtomicNum() != 6:
            extra += f' Element="{atom.GetAtomicNum()}" NumHydrogens="{atom.GetTotalNumHs()}"'
        if atom.GetFormalCharge():
            extra += f' Charge="{atom.GetFormalCharge()}"'
        parts.append(f'<n id="{node_ids[idx]}" p="{x:.2f} {y:.2f}"{extra}/>')
    for bond in mol.GetBonds():
        order = {Chem.BondType.DOUBLE: ' Order="2"',
                 Chem.BondType.TRIPLE: ' Order="3"'}.get(bond.GetBondType(), "")
        parts.append(f'<b id="{ids.next()}" B="{node_ids[bond.GetBeginAtomIdx()]}" '
                     f'E="{node_ids[bond.GetEndAtomIdx()]}"{order}/>')
    parts.append("</fragment>")
    return "".join(parts)


def _inner_fragment(
    expansion: str,
    at: tuple[float, float],
    outside: tuple[float, float],
    ids,
    *,
    head_radical: bool = False,
) -> str:
    """The abbreviation's expansion, its attachment atom at ``at`` and the connection point at ``outside``."""
    mol = Chem.MolFromSmiles("*" + expansion)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    d0, a0 = conf.GetAtomPosition(0), conf.GetAtomPosition(1)
    # Similarity transform taking the dummy to ``outside`` and the attachment atom to ``at``.
    src_angle = math.atan2(a0.y - d0.y, a0.x - d0.x)
    dst_angle = math.atan2(-(at[1] - outside[1]), at[0] - outside[0])
    scale = math.hypot(at[0] - outside[0], at[1] - outside[1]) / max(math.hypot(a0.x - d0.x, a0.y - d0.y), 1e-6)
    rot = dst_angle - src_angle

    def place(i: int) -> tuple[float, float]:
        p = conf.GetAtomPosition(i)
        dx, dy = p.x - d0.x, p.y - d0.y
        rx = (dx * math.cos(rot) - dy * math.sin(rot)) * scale
        ry = (dx * math.sin(rot) + dy * math.cos(rot)) * scale
        return outside[0] + rx, outside[1] - ry

    node_ids = {a.GetIdx(): ids.next() for a in mol.GetAtoms()}
    parts = [f'<fragment id="{ids.next()}">']
    for atom in mol.GetAtoms():
        x, y = place(atom.GetIdx())
        if atom.GetIdx() == 0:
            parts.append(f'<n id="{node_ids[0]}" p="{x:.2f} {y:.2f}" NodeType="ExternalConnectionPoint"/>')
            continue
        extra = ""
        if atom.GetAtomicNum() != 6:
            nh = 0 if (head_radical and atom.GetIdx() == 1) else atom.GetTotalNumHs()
            extra += f' Element="{atom.GetAtomicNum()}" NumHydrogens="{nh}"'
        if head_radical and atom.GetIdx() == 1:
            extra += ' Radical="Doublet"'
        if atom.GetFormalCharge():
            extra += f' Charge="{atom.GetFormalCharge()}"'
        parts.append(f'<n id="{node_ids[atom.GetIdx()]}" p="{x:.2f} {y:.2f}"{extra}/>')
    for bond in mol.GetBonds():
        order = {Chem.BondType.DOUBLE: ' Order="2"',
                 Chem.BondType.TRIPLE: ' Order="3"'}.get(bond.GetBondType(), "")
        parts.append(f'<b id="{ids.next()}" B="{node_ids[bond.GetBeginAtomIdx()]}" '
                     f'E="{node_ids[bond.GetEndAtomIdx()]}"{order}/>')
    parts.append("</fragment>")
    return "".join(parts)
