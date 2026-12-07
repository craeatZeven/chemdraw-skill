"""One call from a drawing brief to a checked reaction scheme.

The caller (an agent) turns a request into a brief: the species, the steps and
the conditions the user gave. This module does everything else without a
language model: grounds each structure, checks atom balance, lays the scheme
out, measures the result, re-lays it out once if a check fails, reads the file
back and says what was and was not verified. Nothing is invented: a condition
the brief does not contain is not drawn, and an unresolved name stops the run.
"""
from __future__ import annotations

import math

import copy
import json
from collections import Counter
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import xml.etree.ElementTree as ET

from rdkit import Chem

from ..cdxml_check import overlays_collide
from ..chemistry_semantics import document_inventory, read_fragments, semantic_key
from ..render import renderer
from ..render.route_graph import classify_route
from ..render.schema import ArrowContent, SchemeDescriptor, StepDescriptor, StructureRef
from ..resolve.network_policy import network_allowed
from . import artifact_safety, figure_lint, official_overrides
from .report_tools import check_reaction_balance
from ..chemdraw.style_presets import (
    DEFAULT_STYLE_PRESET, STYLE_PRESETS, apply_style_preset, style_preset, style_preset_bond_length,
    style_preset_slug,
)
from ..publication.house_styles import HouseStyle, resolve_style
from . import figure_house

DEFAULT_MAX_WIDTH = 504.0  # a double-column ACS page, 7 in
RELAYOUT_GAP_SCALE = 1.4
RELAYOUT_WIDTH_FACTOR = 0.75
RELAYOUT_MIN_LINE_CHARS = 16
ARROWS = ("solid", "dashed", "failed", "reversible", "resonance", "retro")
# A species is one molecule record plus the handful of fields the layout reads from it. Keys
# outside this set used to be dropped in silence, so a typo ("annotation", "yields", "zzz") lost
# data without a word; they are refused now.
SPECIES_KEYS = {
    "id", "smiles", "name", "conformer", "text", "label", "orientation", "anchor_atom", "generic_rings", "clashes",
    "ring_fills", "atom_halos", "atom_dots", "atom_labels", "radical_lobe", "highlight_atoms", "highlight_bonds", "ts_bracket",
    "multi_attachments", "bond_displays", "cip_labels", "atom_numbers",
    "annotation_offsets", "coordinates", "rotation", "bond_length",
    "preserve_coordinates", "align_to", "alignment_mode", "fragment_index", "file",
    "definition", "values", "secondary_of", "drawn_with", "caption", "box",
} | set(figure_house.SPECIES_STYLE_KEYS) | set(figure_house.RECORD_KEYS)

BRIEF_KEYS = {"kind", "species", "steps", "max_width", "title", "panel_label", "style", "layout", "overlays",
              "wrap", "charges", "label_face", "connector_style", "cycle_center_text", "condition_pill",
              "abbreviate", "condition_key", "direction", "start_angle", "node_angles", "compact", "min_radius", "orientation_ref"}
WRAPS = ("continue", "repeat", "serpentine")
CONNECTOR_STYLES = ("straight", "curved")
CYCLE_DIRECTIONS = ("cw", "ccw")

JACS_PALETTE = {
    "pastel_blue": "#D6EAF8",
    "pastel_red": "#FADBD8",
    "pastel_green": "#D5F5E3",
    "pastel_yellow": "#FCF3CF",
    "pastel_purple": "#E8DAEF",
    "pastel_orange": "#FDEBD0",
    "pastel_teal": "#D1F2EB",
    "jacs_blue": "#005AB5",
    "jacs_red": "#DC3220",
    "jacs_green": "#008060",
    "jacs_purple": "#6A3D9A",
}


def _as_list(value: Any) -> list:
    if value is None:
        return []
    return list(value) if isinstance(value, (list, tuple)) else [value]


def _read_brief(brief: Any) -> tuple[dict | None, list[str]]:
    if isinstance(brief, str):
        try:
            brief = json.loads(brief)
        except ValueError as exc:
            return None, [f"The brief is not valid JSON: {exc}"]
    if not isinstance(brief, dict):
        return None, ["The brief must be an object with species and steps."]
    return copy.deepcopy(brief), []


def charge_errors(brief: dict) -> list[str]:
    """charges: how charges are drawn, superscript (the default) or circled."""
    value = brief.get("charges")
    if value is not None and value not in renderer.CHARGE_STYLES:
        return [f"charges must be {' or '.join(repr(v) for v in renderer.CHARGE_STYLES)}: a sign in the label "
                "or ChemDraw's circled sign beside the atom."]
    return []


def _validate(brief: dict) -> list[str]:
    errors: list[str] = []
    unknown = sorted(set(brief) - BRIEF_KEYS - figure_house.RECORD_KEYS)
    if unknown:
        errors.append(f"Unknown brief keys: {unknown}")
    errors += figure_house.record_errors(brief)
    errors += charge_errors(brief)
    kind = brief.get("kind", "scheme")
    if kind != "scheme":
        errors.append(
            f"kind {kind!r} is not available yet; only 'scheme', 'scope', 'mechanism', 'panels' and 'table' can be drawn."
        )
    style_error = style_preset_error(brief.get("style"))
    if style_error:
        errors.append(style_error)
    width = brief.get("max_width")
    if width is not None and not (isinstance(width, (int, float)) and width > 0):
        errors.append("max_width must be a positive number of points.")
    if brief.get("wrap", "continue") not in WRAPS:
        errors.append(f"wrap must be one of {list(WRAPS)}: how a long route goes on to its next row.")
    if "abbreviate" in brief and brief.get("abbreviate") is not None:
        if not isinstance(brief["abbreviate"], list):
            errors.append("abbreviate must be a list of group names, or [] for none.")
        else:
            from ..publication.house_styles import ABBREVIATIONS, resolve_abbreviation
            bad_ab = [g for g in brief["abbreviate"] if resolve_abbreviation(str(g)) is None]
            if bad_ab:
                errors.append(f"abbreviate names unknown groups {bad_ab}; known: {', '.join(ABBREVIATIONS)}")
    if brief.get("condition_key") is not None:
        ck = brief["condition_key"]
        if not isinstance(ck, Mapping) or not ck or not all(
            isinstance(k, str) and k.strip() and isinstance(v, str) and v.strip() for k, v in ck.items()
        ):
            errors.append("condition_key must map short step letters (e.g. 'a', 'b') to condition strings.")
    if brief.get("label_face") not in (None, "bold", "plain"):
        errors.append("label_face must be 'bold' or 'plain'.")
    if brief.get("connector_style", "straight") not in CONNECTOR_STYLES:
        errors.append(f"connector_style must be one of {list(CONNECTOR_STYLES)}.")
    if brief.get("direction", "cw") not in CYCLE_DIRECTIONS:
        errors.append(f"direction must be one of {list(CYCLE_DIRECTIONS)}.")
    sa = brief.get("start_angle")
    if sa is not None and (isinstance(sa, bool) or not isinstance(sa, (int, float)) or not math.isfinite(float(sa))):
        errors.append("start_angle must be a finite number of degrees.")
    na = brief.get("node_angles")
    if na is not None and (
        not isinstance(na, list)
        or not na
        or any(isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)) for v in na)
    ):
        errors.append("node_angles must be a non-empty list of finite degree numbers.")
    if brief.get("cycle_center_text") is not None:
        cct = brief["cycle_center_text"]
        if not (isinstance(cct, str) or (isinstance(cct, list) and all(isinstance(x, str) for x in cct))):
            errors.append("cycle_center_text must be a string or a list of strings.")
    errors += figure_house.panel_errors(brief)
    errors += figure_house.condition_pill_errors(brief)

    species = brief.get("species")
    ids: set[str] = set()
    if not isinstance(species, list) or not species:
        errors.append("species: list every structure that is drawn, each with an id and a smiles or a name.")
        species = []
    for entry in species:
        if not isinstance(entry, dict) or not str(entry.get("id") or "").strip():
            errors.append("Every species needs an id.")
            continue
        ident = str(entry["id"])
        if ident in ids:
            errors.append(f"Species {ident}: duplicate id.")
        ids.add(ident)
        given = [key for key in ("smiles", "name", "conformer", "text") if entry.get(key)]
        if not given or ("conformer" in given and len(given) != 1) or ("text" in given and len(given) != 1):
            errors.append(f"Species {ident} needs exactly one source: smiles, name, conformer, or text.")
        if entry.get("conformer") is not None:
            from ..render.conformer import conformer_errors

            errors += conformer_errors(ident, entry["conformer"])
            if entry.get("orientation"):
                errors.append(f"Species {ident}: orientation is not available for a conformer template.")
            if any(entry.get(key) for key in ("ring_fills", "atom_halos", "generic_rings")):
                errors.append(f"Species {ident}: ring_fills, atom_halos and generic_rings need a SMILES structure; "
                              "ts_bracket is available for a conformer.")
        orient = entry.get("orientation")
        if orient is not None:
            bad_orient = (
                (isinstance(orient, list) and (not orient or len(orient) > 2 or any(o not in renderer.ORIENTATIONS for o in orient)))
                or (not isinstance(orient, list) and orient not in renderer.ORIENTATIONS)
            )
            if bad_orient:
                errors.append(f"Species {ident}: orientation must be one of {list(renderer.ORIENTATIONS)}.")
        unknown = sorted(set(entry) - SPECIES_KEYS)
        if unknown:
            errors.append(f"Species {ident}: unknown keys {unknown}; use {sorted(SPECIES_KEYS)}.")
        errors += figure_house.species_style_errors(entry)
        errors += figure_house.generic_ring_errors(entry)

    errors += figure_house.overlay_errors(brief, ids)

    steps = brief.get("steps")
    if not isinstance(steps, list) or not steps:
        errors.append("steps: give at least one step with substrates and products.")
        steps = []
    for number, step in enumerate(steps, 1):
        if not isinstance(step, dict):
            errors.append(f"Step {number} must be an object.")
            continue
        for side in ("substrates", "products"):
            members = _as_list(step.get(side))
            if not members:
                errors.append(f"Step {number} needs {side}.")
            for member in members:
                if member not in ids:
                    errors.append(f"Step {number} names {member!r} in {side}, which is not in species.")
        if step.get("arrow", "solid") not in ARROWS:
            errors.append(f"Step {number}: arrow must be one of {list(ARROWS)}.")
        if step.get("entry") is not None and not isinstance(step["entry"], bool):
            errors.append(f"Step {number}: entry must be true or false.")
        if step.get("off_cycle") is not None and not isinstance(step["off_cycle"], bool):
            errors.append(f"Step {number}: off_cycle must be true or false.")
        for tkey in ("enter_text", "leave_text"):
            tval = step.get(tkey)
            if tval is not None and not (isinstance(tval, list) and all(isinstance(x, str) and x.strip() for x in tval)):
                errors.append(f"Step {number}: {tkey} must be a list of non-empty strings.")
        if step.get("moves") is not None:
            from . import figure_mechanism
            moves = step["moves"]
            if not isinstance(moves, list):
                errors.append(f"Step {number}: moves must be a list of electron moves.")
            else:
                subs = [str(s) for s in _as_list(step.get("substrates"))]
                for m_idx, move in enumerate(moves, 1):
                    errors += figure_mechanism._move_errors(number, m_idx, move, subs, ids)
        for side in ("above", "below"):
            for line in _as_list(step.get(side)):
                errors += figure_house.condition_line_errors(line, f"Step {number} {side}")
    if steps and not errors:
        try:
            _route_layout(_step_descriptors(brief), brief.get("layout"))
        except ValueError as exc:
            errors.append(str(exc))
    return errors


def _ground(species: list[dict]) -> tuple[list[dict], list[str]]:
    """Attach a checked SMILES and its provenance to every species."""
    from ..naming.mol_builder import resolve_compound

    grounded: list[dict] = []
    errors: list[str] = []
    for entry in species:
        ident = str(entry["id"])
        record = {"id": ident, "label": entry.get("label"), "name": entry.get("name")}
        if entry.get("text"):
            grounded.append({
                **record,
                "smiles": None,
                "source": "text",
                "text": str(entry["text"]),
                "text_color": entry.get("color"),
                "inventory": [],
            })
            continue
        if entry.get("conformer"):
            from ..render.conformer import inventory

            try:
                keys = inventory(entry["conformer"])
            except ValueError as exc:
                errors.append(f"Species {ident}: {exc}.")
                continue
            grounded.append({**record, "smiles": None, "source": "conformer",
                             "conformer": copy.deepcopy(entry["conformer"]), "inventory": keys})
            continue
        smiles = entry.get("smiles")
        if smiles:
            source = "user"
        else:
            found = resolve_compound(str(entry["name"]), use_network=network_allowed())
            if not found.get("ok") or not found.get("smiles"):
                errors.append(
                    f"Species {ident}: could not resolve the name {entry['name']!r} "
                    f"({found.get('error', 'no match')}). Give a SMILES instead."
                )
                continue
            smiles, source = found["smiles"], str(found.get("source") or "resolved")
        if Chem.MolFromSmiles(smiles) is None:
            errors.append(f"Species {ident}: {smiles!r} is not a valid SMILES.")
            continue
        grounded.append({**record, "smiles": smiles, "source": source})
    return grounded, errors


def _check_balance(brief: dict, smiles: dict[str, str]) -> tuple[list[dict], list[str]]:
    reports: list[dict] = []
    warnings: list[str] = []
    for number, step in enumerate(brief["steps"], 1):
        members = _as_list(step["substrates"]) + _as_list(step["products"])
        if any(i not in smiles for i in members):
            reports.append({"step": number, "balanced": None, "missing": None,
                            "error": "the step shows a conformer template, so its balance is not checked"})
            continue
        reaction = {
            "reactants": [{"smiles": smiles[i], "label": i} for i in _as_list(step["substrates"])],
            "agents": [],
            "products": [{"smiles": smiles[i], "label": i} for i in _as_list(step["products"])],
        }
        try:
            result = check_reaction_balance(reaction)["reactions"][0]
        except Exception as exc:  # generic atoms, unsupported isotopes, ...
            reports.append({"step": number, "balanced": None, "missing": None, "error": str(exc)})
            warnings.append(f"Step {number}: the balance could not be checked ({exc}).")
            continue
        missing = None
        for key in ("missing_from_products", "missing_from_reactants"):
            if result.get(key):
                missing = {"side": key.rsplit("_", 1)[-1], "formula": result[key]["formula"],
                           "name": result[key].get("common_name")}
        reports.append({"step": number, "balanced": bool(result["balanced"]), "missing": missing})
        if not result["balanced"]:
            what = ""
            if missing:
                name = f" ({missing['name']})" if missing["name"] else ""
                what = f": the {missing['side']} lack {missing['formula']}{name}"
            warnings.append(
                f"Step {number} does not balance as drawn{what}. Check the structures against "
                "the source before treating it as a by-product; nothing was added to the drawing."
            )
    return reports, warnings


def _scheme(brief: dict, grounded: list[dict], max_width: float | None, gap_scale: float,
            line_chars: int | None = None, house: HouseStyle | None = None) -> SchemeDescriptor:
    orientation = {str(sp.get("id")): sp.get("orientation") for sp in brief.get("species") or []
                   if isinstance(sp, dict) and sp.get("orientation")}
    anchor_atoms = {str(sp.get("id")): int(sp["anchor_atom"]) for sp in brief.get("species") or []
                    if isinstance(sp, dict) and sp.get("anchor_atom") is not None and not isinstance(sp.get("anchor_atom"), bool)}
    # The atoms each overlay will mark, so the layout keeps arrows and captions off them.
    marks = figure_house.overlay_matches(brief, grounded)[0] if brief.get("overlays") else {}
    # A generic ring's arc is kept clear the same way.
    for entry in brief.get("species") or []:
        if isinstance(entry, dict) and entry.get("generic_rings"):
            smiles = next((g["smiles"] for g in grounded if g["id"] == str(entry["id"])), None)
            marks.setdefault(str(entry["id"]), []).extend(figure_house.generic_ring_marks(entry, smiles))
    structures = {
        g["id"]: StructureRef(id=g["id"], smiles=g["smiles"], conformer=g.get("conformer"),
                              text=g.get("text"), text_color=g.get("text_color"),
                              label=(str(g["label"]) if g["label"] else None),
                              orientation=orientation.get(g["id"]),
                              anchor_atom=anchor_atoms.get(g["id"]),
                              overlays=tuple({k: m[k] for k in ("atoms", "shape", "away", "members") if k in m}
                                             for m in marks.get(g["id"], ())))
        for g in grounded
    }
    steps = _step_descriptors(brief, line_chars, house)
    layout, order = _route_layout(steps, brief.get("layout"))
    stacked = house is not None and house.convention("substrate_layout") == "stacked_plus"
    center_text = [str(t) for t in _as_list(brief.get("cycle_center_text"))]
    abbrev_map: dict[str, list[str]] = {}
    brief_abbrev = brief.get("abbreviate") if isinstance(brief.get("abbreviate"), list) else None
    hub_box_shape: str | None = None
    for entry in brief.get("species") or []:
        if not isinstance(entry, dict) or not entry.get("id"):
            continue
        sid = str(entry["id"])
        if isinstance(entry.get("abbreviate"), list):
            abbrev_map[sid] = [str(g) for g in entry["abbreviate"]]
        elif brief_abbrev:
            abbrev_map[sid] = [str(g) for g in brief_abbrev]
        box = entry.get("box")
        if isinstance(box, dict) and box.get("shape"):
            hub_box_shape = str(box["shape"])
    has_pill = bool(brief.get("condition_pill")) or any(
        isinstance(s, dict) and isinstance(s.get("pill"), dict) for s in brief.get("steps") or []
    )
    cond_key = (
        {str(k): str(v) for k, v in brief["condition_key"].items()}
        if isinstance(brief.get("condition_key"), Mapping) else None
    )
    return SchemeDescriptor(
        structures=structures, steps=[steps[i] for i in order], layout=layout,
        max_row_width=max_width, gap_scale=gap_scale, title=brief.get("title"),
        # A long route goes on to the next row with the arrow that leaves the structure the row
        # above ended with, so that structure is drawn once.
        wrap=brief.get("wrap", "continue"),
        substrate_layout="stacked_plus" if stacked else "inline",
        connector_style=brief.get("connector_style", "straight"),
        cycle_center_text=center_text,
        cycle_direction=str(brief.get("direction", "cw")),
        cycle_start_angle=(float(brief["start_angle"]) if brief.get("start_angle") is not None else None),
        cycle_node_angles=([float(v) for v in brief["node_angles"]] if brief.get("node_angles") is not None else None),
        cycle_min_radius=(float(brief["min_radius"]) if brief.get("min_radius") is not None else None),
        orientation_ref=(str(brief["orientation_ref"]) if brief.get("orientation_ref") else None),
        abbreviate_map=abbrev_map,
        hub_box_shape=hub_box_shape,
        has_condition_pill=has_pill,
        condition_key=cond_key,
    )


def _broken_lines(lines: list[str], line_chars: int | None) -> list[str]:
    """Break each condition line longer than ``line_chars`` after its commas; the text is unchanged."""
    if not line_chars:
        return lines
    out: list[str] = []
    for line in lines:
        current = ""
        for part in line.split(", "):
            candidate = f"{current}, {part}" if current else part
            if current and len(candidate) > line_chars:
                out.append(current + ",")
                current = part
            else:
                current = candidate
        out.append(current)
    return out


def _longest_line(brief: dict) -> int:
    return max((len(str(t)) for step in brief["steps"] for side in ("above", "below")
                for t in _as_list(step.get(side))), default=0)


def _step_descriptors(brief: dict, line_chars: int | None = None,
                      house: HouseStyle | None = None) -> list[StepDescriptor]:
    steps = []
    for number, step in enumerate(brief["steps"], 1):
        above, below = figure_house.split_conditions(
            [figure_house.condition_text(t) for t in _as_list(step.get("above"))],
            [figure_house.condition_text(t) for t in _as_list(step.get("below"))], house)
        above = _broken_lines(above, line_chars)
        below = _broken_lines(below, line_chars)
        yield_text = figure_house.step_yield(step, house)
        steps.append(StepDescriptor(
            substrates=[str(i) for i in _as_list(step["substrates"])],
            products=[str(i) for i in _as_list(step["products"])],
            above_arrow=ArrowContent(text=above) if above else None,
            below_arrow=ArrowContent(text=below) if below else None,
            yield_=yield_text,
            arrow_style=step.get("arrow", "solid"),
            id=str(number),
            entry=bool(step.get("entry", False)),
            off_cycle=bool(step.get("off_cycle", False)),
            enter_text=[str(t) for t in _as_list(step.get("enter_text")) if str(t).strip()],
            leave_text=[str(t) for t in _as_list(step.get("leave_text")) if str(t).strip()],
            on_arc_above=bool(isinstance(step.get("pill"), Mapping) and step["pill"].get("on_arc")),
        ))
    return steps


def _route_layout(steps: list[StepDescriptor], requested_layout: str | None = None) -> tuple[str, list[int]]:
    """Renderer layout name and the order to draw the steps in; ValueError if the route fits none."""
    if requested_layout in ("catalytic-cycle", "cycle"):
        from ..render.route_graph import cycle_order

        return "catalytic-cycle", cycle_order(steps)
    kind, order = classify_route(steps)
    if requested_layout == "radial":
        if kind != "divergent" or not 2 <= len(steps) <= 6:
            raise ValueError("layout radial needs one starting material with two to six products, each made from it "
                             "in one step (hub-and-spoke derivatization grid).")
        return "radial", order
    if requested_layout == "fan":
        if kind != "divergent" or not 2 <= len(steps) <= 4:
            raise ValueError("layout fan needs one starting material with two to four products, each made from it "
                             "in one step (arrows leave it left, right, down and up).")
        return "fan", order
    if requested_layout is None and kind == "divergent" and len(steps) == 2:
        # One compound taken two ways reads best with an arrow to each side (BJOC 22-103
        # figure 1, panel c); the renderer falls back to the stacked layout when it is too wide.
        shared = set(steps[0].substrates) & set(steps[1].substrates)
        if shared:
            return "fan", order
    if kind == "linear":
        return ("sequential" if len(steps) > 1 else "linear"), order
    return kind, order


def _fmt_rgb(c: int) -> str:
    if c <= 0:
        return "0"
    if c >= 255:
        return "1"
    return f"{c / 255.0:.4f}".rstrip("0").rstrip(".")


def _curve_points(ring_pts: list[tuple[float, float]], style: str = "polygon", inset: float = 0.0) -> str:
    n = len(ring_pts)
    rcx = sum(p[0] for p in ring_pts) / n
    rcy = sum(p[1] for p in ring_pts) / n
    adjusted: list[tuple[float, float]] = []
    for px, py in ring_pts:
        dx, dy = rcx - px, rcy - py
        dist = math.hypot(dx, dy)
        if inset and dist > 1e-6:
            step = min(float(inset), dist * 0.45)
            px += (dx / dist) * step
            py += (dy / dist) * step
        adjusted.append((px, py))

    if style == "spline" and n >= 3:
        ctrl: list[tuple[float, float]] = []
        for i in range(n):
            p_prev = adjusted[(i - 1) % n]
            p_curr = adjusted[i]
            p_next = adjusted[(i + 1) % n]
            tx = (p_next[0] - p_prev[0]) * 0.16
            ty = (p_next[1] - p_prev[1]) * 0.16
            ctrl.extend([(p_curr[0] - tx, p_curr[1] - ty), p_curr, (p_curr[0] + tx, p_curr[1] + ty)])
        return " ".join(f"{x:.2f} {y:.2f}" for x, y in ctrl)

    poly = [q for p in adjusted for q in (p, p, p)]
    return " ".join(f"{x:.2f} {y:.2f}" for x, y in poly)


def _species_atom_points(frag_mol: Any, src_mol: Any, top_pts: list[tuple[float, float]],
                         sp_id: str) -> list[tuple[float, float]]:
    """Drawn position of each species SMILES atom, by substructure match to the drawn fragment.

    RDKit's CDXML reader keeps node coordinates (scaled by 65536, y flipped); atoms inside
    an abbreviation snap to the visible abbreviation node.
    """
    if src_mol is None or frag_mol is None or not frag_mol.GetNumConformers():
        raise ValueError(f"species {sp_id!r}: cannot map decoration atoms onto the drawn structure")
    match = frag_mol.GetSubstructMatch(src_mol)
    if len(match) != src_mol.GetNumAtoms():
        raise ValueError(
            f"species {sp_id!r}: drawn fragment does not match its SMILES, so ring_fills/atom_halos "
            "atom indices cannot be placed"
        )
    conf = frag_mol.GetConformer()
    pts: list[tuple[float, float]] = []
    for frag_idx in match:
        pos = conf.GetAtomPosition(frag_idx)
        x, y = pos.x / 65536.0, -pos.y / 65536.0
        pts.append(min(top_pts, key=lambda q: (q[0] - x) ** 2 + (q[1] - y) ** 2))
    return pts


def _apply_decorations(cdxml: str, brief: dict, grounded: list[dict]) -> str:
    """Inject ring_fills, atom_halos, and ts_bracket decorations around species fragments."""
    raw_species = {str(s["id"]): s for s in brief.get("species", []) if isinstance(s, Mapping) and s.get("id")}
    step_ts_ids: set[str] = set()
    for step in brief.get("steps", []):
        if not isinstance(step, Mapping):
            continue
        ts_val = step.get("ts_bracket")
        if ts_val is None or ts_val is False:
            continue
        if isinstance(ts_val, bool):
            raise ValueError(
                'steps[].ts_bracket must name the transition-state species id '
                '(ts_bracket: "<species id>"), not true; or set ts_bracket on that species'
            )
        if isinstance(ts_val, str):
            step_ts_ids.add(ts_val)
        elif isinstance(ts_val, (list, tuple)):
            for sid in ts_val:
                step_ts_ids.add(str(sid))

    has_any = bool(step_ts_ids) or any(
        sp.get("ring_fills") or sp.get("atom_halos") or sp.get("atom_dots")
        or sp.get("atom_labels") or sp.get("radical_lobe") or sp.get("ts_bracket") or sp.get("multi_attachments")
        for sp in raw_species.values()
    )
    if not has_any:
        return cdxml

    smiles_by_id = {g["id"]: g.get("smiles") for g in grounded}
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

    root = ET.fromstring(str(cdxml))
    page = root.find("page")
    if page is None:
        return cdxml

    frag_elem_by_id = {f.get("id", ""): f for f in page.findall("fragment")}
    try:
        parsed_frags = read_fragments(str(cdxml))
    except Exception:
        return cdxml

    colortable = root.find("colortable")
    base_colors = len(colortable) if colortable is not None else 8
    added_colors: list[str] = []
    color_cache: dict[tuple[int, int, int], str] = {}

    def resolve_color(c_spec: Any) -> str:
        text = str(c_spec or "pastel_blue").strip()
        if text.isdigit():
            return text
        lower = text.lower()
        if lower in JACS_PALETTE:
            text = JACS_PALETTE[lower]
        if text.startswith("#"):
            text = text[1:]
        if len(text) == 3:
            text = "".join(ch * 2 for ch in text)
        if len(text) != 6:
            return "4"
        rgb = (int(text[0:2], 16), int(text[2:4], 16), int(text[4:6], 16))
        if rgb in color_cache:
            return color_cache[rgb]
        idx = str(base_colors + 2 + len(added_colors))
        added_colors.append(
            f'<color r="{_fmt_rgb(rgb[0])}" g="{_fmt_rgb(rgb[1])}" b="{_fmt_rgb(rgb[2])}"/>'
        )
        color_cache[rgb] = idx
        return idx

    used_ids = [int(v) for el in root.iter() for v in [el.get("id")] if v and v.isdigit()]
    next_id = max(used_ids, default=0)
    key_seen: dict[str, int] = {}
    bg_xml: list[str] = []
    fg_xml: list[str] = []
    frag_inject: dict[str, list[str]] = {}
    node_label_replacements: dict[str, tuple[str, str]] = {}
    node_pos_shifts: dict[str, tuple[float, float]] = {}

    for frag_id_str, frag_mol in parsed_frags:
        frag_el = frag_elem_by_id.get(str(frag_id_str))
        if frag_el is None:
            continue
        f_key = semantic_key(frag_mol)
        cand_ids = key_to_ids.get(f_key, [])
        if not cand_ids:
            flat = Chem.MolToSmiles(frag_mol, isomericSmiles=False)
            cand_ids = flat_to_ids.get(flat, [])
            f_key = f"flat:{flat}"
        if not cand_ids:
            continue
        # Species sharing a structure are consumed in document order, one fragment each.
        seen = key_seen.get(f_key, 0)
        key_seen[f_key] = seen + 1
        sp_id = cand_ids[min(seen, len(cand_ids) - 1)]
        sp_cfg = raw_species.get(sp_id, {})
        src_mol = Chem.MolFromSmiles(smiles_by_id.get(sp_id) or "")

        node_ids: list[str] = []
        top_pts: list[tuple[float, float]] = []
        for n_el in frag_el.findall("n"):
            if n_el.get("NodeType") == "ExternalConnectionPoint":
                continue
            parts = (n_el.get("p") or "").split()
            if len(parts) >= 2:
                top_pts.append((float(parts[0]), float(parts[1])))
                node_ids.append(n_el.get("id", ""))

        if not top_pts:
            continue

        needs_atoms = bool(
            sp_cfg.get("ring_fills") or sp_cfg.get("atom_halos")
            or sp_cfg.get("atom_dots") or sp_cfg.get("radical_lobe")
        )
        node_pts: list[tuple[float, float]] = []
        if needs_atoms:
            node_pts = _species_atom_points(frag_mol, src_mol, top_pts, sp_id)

        # 1. Ring fills
        ring_fills = sp_cfg.get("ring_fills") or []
        if ring_fills and src_mol is not None:
            atom_rings = list(src_mol.GetRingInfo().AtomRings())
            for rf in ring_fills:
                if not isinstance(rf, Mapping):
                    continue
                if "atoms" in rf:
                    r_atoms = [int(x) for x in rf["atoms"]]
                else:
                    r_idx = int(rf.get("ring_index", 0))
                    if 0 <= r_idx < len(atom_rings):
                        r_atoms = list(atom_rings[r_idx])
                    else:
                        continue
                r_pts = [node_pts[i] for i in r_atoms if 0 <= i < len(node_pts)]
                if len(r_pts) < 3:
                    continue
                c_idx = resolve_color(rf.get("color", "pastel_blue"))
                style = str(rf.get("style", "polygon")).lower()
                inset = float(rf.get("inset", 0.0))
                c_pts = _curve_points(r_pts, style=style, inset=inset)
                rx1, ry1 = min(p[0] for p in r_pts), min(p[1] for p in r_pts)
                rx2, ry2 = max(p[0] for p in r_pts), max(p[1] for p in r_pts)
                next_id += 1
                bg_xml.append(
                    f'<curve id="{next_id}" Closed="yes" FillType="Solid" LineType="None" CurveType="129" '
                    f'color="{c_idx}" Z="1" BoundingBox="{rx1:.2f} {ry1:.2f} {rx2:.2f} {ry2:.2f}" '
                    f'CurvePoints="{c_pts}"/>'
                )

        # 2. Atom halos
        atom_halos = sp_cfg.get("atom_halos") or []
        for halo in atom_halos:
            if not isinstance(halo, Mapping):
                continue
            h_atoms = halo.get("atoms")
            if h_atoms is None and "atom" in halo:
                h_atoms = [halo["atom"]]
            if not h_atoms:
                continue
            r = float(halo.get("radius", 8.0))
            c_idx = resolve_color(halo.get("color", "pastel_yellow"))
            for a_idx in h_atoms:
                idx_i = int(a_idx)
                if 0 <= idx_i < len(node_pts):
                    ax, ay = node_pts[idx_i]
                    next_id += 1
                    bg_xml.append(
                        f'<graphic id="{next_id}" GraphicType="Oval" OvalType="Circle Filled" '
                        f'color="{c_idx}" Z="1" '
                        f'BoundingBox="{ax - r:.2f} {ay - r:.2f} {ax + r:.2f} {ay + r:.2f}" '
                        f'Center3D="{ax:.2f} {ay:.2f} 0" '
                        f'MajorAxisEnd3D="{ax + r:.2f} {ay:.2f} 0" '
                        f'MinorAxisEnd3D="{ax:.2f} {ay + r:.2f} 0"/>'
                    )

        # 2a. Pre-resolve colliding bridge ligands (e.g. Br or -CH2NHC(=O)Et on Ni) for horizontal atom_labels
        # BEFORE emitting atom_dots so foreground tracking dots follow any rotated ligand cleanly.
        atom_labels_cfg = sp_cfg.get("atom_labels")
        if isinstance(atom_labels_cfg, Mapping) and atom_labels_cfg and src_mol is not None:
            mapped_nodes_pre = figure_house._atom_nodes(frag_el, frag_mol, src_mol)
            node_pos_pre = {n.get("id", ""): figure_house._point(n) for n in frag_el.findall("n") if n.get("p")}
            adj_pre: dict[str, list[str]] = {}
            for b_el in frag_el.findall("b"):
                b_id, e_id = b_el.get("B", ""), b_el.get("E", "")
                if b_id and e_id:
                    adj_pre.setdefault(b_id, []).append(e_id)
                    adj_pre.setdefault(e_id, []).append(b_id)
            page_t_boxes_pre = []
            for pt_el in page.findall("t"):
                tbb = pt_el.get("BoundingBox")
                if tbb:
                    tv = [float(v) for v in tbb.split()[:4]]
                    if len(tv) == 4:
                        page_t_boxes_pre.append((min(tv[0], tv[2]), min(tv[1], tv[3]), max(tv[0], tv[2]), max(tv[1], tv[3])))
            if mapped_nodes_pre:
                nid_to_atom_idx = {n.get("id", ""): idx_m for idx_m, n in enumerate(mapped_nodes_pre)}
                for raw_idx, spec_lbl in atom_labels_cfg.items():
                    if not str(raw_idx).isdigit():
                        continue
                    a_i = int(str(raw_idx))
                    if not (0 <= a_i < len(mapped_nodes_pre)):
                        continue
                    n_el = mapped_nodes_pre[a_i]
                    nid_str = n_el.get("id")
                    if not nid_str or nid_str not in node_pos_pre:
                        continue
                    ltxt = str(spec_lbl.get("text") or "") if isinstance(spec_lbl, Mapping) else str(spec_lbl)
                    if not ltxt.strip():
                        continue
                    plain_l, _ = renderer._parse_formula_node_runs(ltxt)
                    px, py = node_pos_pre[nid_str]
                    nb_dxs = [node_pos_pre[nb][0] - px for nb in adj_pre.get(nid_str, []) if nb in node_pos_pre]
                    align = "Right" if (nb_dxs and min(nb_dxs) > 1.5 and max(nb_dxs) > 3.0) else "Left"
                    tw = max(len(plain_l) * 5.6, 12.0)
                    bb_vals = (px + 3.6 - tw, py - 4.8, px + 3.6, py + 4.4) if align == "Right" else (px - 3.6, py - 4.8, px - 3.6 + tw, py + 4.4)
                    for nb_id in adj_pre.get(nid_str, []):
                        if nb_id not in node_pos_pre or nb_id in node_pos_shifts:
                            continue
                        nx0, ny0 = node_pos_pre[nb_id]
                        if not (bb_vals[0] - 5.5 <= nx0 <= bb_vals[2] + 5.5 and bb_vals[1] - 5.5 <= ny0 <= bb_vals[3] + 5.5):
                            continue
                        # Collect acyclic bridge subtree rooted at nb_id (stop if cycle reaches back to nid_str)
                        sub_ids: set[str] = {nb_id}
                        stack = [nb_id]
                        is_ring_bond = False
                        while stack:
                            cur = stack.pop()
                            for nxt in adj_pre.get(cur, []):
                                if nxt == nid_str:
                                    if cur != nb_id:
                                        is_ring_bond = True
                                    continue
                                if nxt not in sub_ids:
                                    sub_ids.add(nxt)
                                    stack.append(nxt)
                        if is_ring_bond:
                            continue
                        rest_pts = [node_pos_pre[oid] for oid in node_pos_pre if oid not in sub_ids and oid != nid_str]
                        best_rot_shifts = None
                        best_rot_sc = -1e9
                        for rank_r, deg_r in enumerate((60.0, -60.0, 75.0, -75.0, 90.0, -90.0, 45.0, -45.0, 120.0, -120.0)):
                            rad_r = math.radians(deg_r)
                            ca_r, sa_r = math.cos(rad_r), math.sin(rad_r)
                            cand_pos = {}
                            hits_any = False
                            for sid_sub in sub_ids:
                                ox_s, oy_s = node_pos_pre[sid_sub]
                                dx_s, dy_s = ox_s - px, oy_s - py
                                rx_s, ry_s = px + dx_s * ca_r - dy_s * sa_r, py + dx_s * sa_r + dy_s * ca_r
                                cand_pos[sid_sub] = (rx_s, ry_s)
                                if bb_vals[0] - 5.5 <= rx_s <= bb_vals[2] + 5.5 and bb_vals[1] - 5.0 <= ry_s <= bb_vals[3] + 5.0:
                                    hits_any = True
                                    break
                                if any(tx1 - 9.0 <= rx_s <= tx2 + 9.0 and ty1 - 10.0 <= ry_s <= ty2 + 10.0 for tx1, ty1, tx2, ty2 in page_t_boxes_pre):
                                    hits_any = True
                                    break
                            if hits_any:
                                continue
                            min_clr = min(
                                (math.hypot(cx_s - ox, cy_s - oy) for cx_s, cy_s in cand_pos.values() for ox, oy in rest_pts),
                                default=30.0,
                            )
                            if min_clr < 10.0:
                                continue
                            sc_r = min(min_clr, 24.0) - rank_r * 0.5
                            if sc_r > best_rot_sc:
                                best_rot_sc = sc_r
                                best_rot_shifts = {sid_sub: (cand_pos[sid_sub][0] - node_pos_pre[sid_sub][0], cand_pos[sid_sub][1] - node_pos_pre[sid_sub][1]) for sid_sub in sub_ids}
                        if best_rot_shifts:
                            for sid_sub, (dsx, dsy) in best_rot_shifts.items():
                                node_pos_shifts[sid_sub] = (dsx, dsy)
                                ox_s, oy_s = node_pos_pre[sid_sub]
                                node_pos_pre[sid_sub] = (ox_s + dsx, oy_s + dsy)
                                if sid_sub in nid_to_atom_idx and nid_to_atom_idx[sid_sub] < len(node_pts):
                                    ai_sub = nid_to_atom_idx[sid_sub]
                                    node_pts[ai_sub] = (node_pts[ai_sub][0] + dsx, node_pts[ai_sub][1] + dsy)

        # 2b. Foreground atom tracking dots (Nature/JACS reacting-carbon color dots on top of vertices)
        atom_dots = sp_cfg.get("atom_dots") or []
        for dot in atom_dots:
            if not isinstance(dot, Mapping):
                continue
            d_atoms = dot.get("atoms")
            if d_atoms is None and "atom" in dot:
                d_atoms = [dot["atom"]]
            if not d_atoms:
                continue
            r = float(dot.get("radius", 2.7))
            c_idx = resolve_color(dot.get("color", "#FF8C00"))
            for a_idx in d_atoms:
                idx_i = int(a_idx)
                if 0 <= idx_i < len(node_pts):
                    ax, ay = node_pts[idx_i]
                    next_id += 1
                    z_dot = next_id + 500
                    fg_xml.append(
                        f'<graphic id="{next_id}" GraphicType="Oval" OvalType="Circle Filled" '
                        f'color="{c_idx}" Z="{z_dot}" '
                        f'BoundingBox="{ax - r:.2f} {ay - r:.2f} {ax + r:.2f} {ay + r:.2f}" '
                        f'Center3D="{ax:.2f} {ay:.2f} 0" '
                        f'MajorAxisEnd3D="{ax + r:.2f} {ay:.2f} 0" '
                        f'MinorAxisEnd3D="{ax:.2f} {ay + r:.2f} 0"/>'
                    )

        # 2c. Native 2-lobe p-orbital radical graphic (hollow upper lobe with radical dot + solid lower lobe)
        rad_lobe_raw = sp_cfg.get("radical_lobe")
        if rad_lobe_raw is not None and src_mol is not None:
            lobe_specs = (
                [rad_lobe_raw]
                if isinstance(rad_lobe_raw, (Mapping, int))
                else list(rad_lobe_raw)
            )
            mapped_nodes_rl = figure_house._atom_nodes(frag_el, frag_mol, src_mol)
            node_pos_by_id = {n.get("id", ""): figure_house._point(n) for n in frag_el.findall("n") if n.get("p")}
            for rl in lobe_specs:
                if isinstance(rl, int):
                    a_idx, lobe_len, lcol = rl, 8.6, None
                elif isinstance(rl, Mapping) and rl.get("atom") is not None:
                    a_idx = int(rl["atom"])
                    lobe_len = float(rl.get("size", 8.6))
                    lcol = rl.get("color")
                else:
                    continue
                if not (0 <= a_idx < len(node_pts)):
                    continue
                ax, ay = node_pts[a_idx]
                c_idx = resolve_color(lcol) if lcol else "0"
                # Determine p-orbital axis perpendicular to single bond (upright for horizontal bonds)
                # or along the outward bisector for degree >= 2 radical centers.
                nbs_pts: list[tuple[float, float]] = []
                rl_node = None
                if mapped_nodes_rl and a_idx < len(mapped_nodes_rl):
                    rl_node = mapped_nodes_rl[a_idx]
                    rl_nid = rl_node.get("id")
                    for b_el in frag_el.findall("b"):
                        if b_el.get("B") == rl_nid and b_el.get("E") in node_pos_by_id:
                            nbs_pts.append(node_pos_by_id[b_el.get("E")])
                        elif b_el.get("E") == rl_nid and b_el.get("B") in node_pos_by_id:
                            nbs_pts.append(node_pos_by_id[b_el.get("B")])
                    # Suppress ChemDraw's auto-generated "CH2•" / "H2C•" text on skeletal carbon radical nodes
                    # while keeping Element/NumHydrogens/Radical intact on <n> for 100% RDKit readback fidelity.
                    if rl_nid and rl_node.get("Element") in (None, "6") and rl_nid not in node_label_replacements:
                        next_id += 1
                        silent_t = (
                            f'<t id="{next_id}" p="{ax:.2f} {ay:.2f}" InterpretChemically="no">'
                            f'<s font="3" size="10" color="0" face="0"></s></t>'
                        )
                        node_label_replacements[rl_nid] = (silent_t, "Left")
                if len(nbs_pts) == 1:
                    bdx, bdy = nbs_pts[0][0] - ax, nbs_pts[0][1] - ay
                    if abs(bdy) > abs(bdx) * 2.5:
                        ux, uy = (-1.0, 0.0) if bdx >= 0 else (1.0, 0.0)
                    else:
                        ux, uy = (0.0, -1.0)
                elif len(nbs_pts) >= 2:
                    sx_nb = sum((nx - ax) / (math.hypot(nx - ax, ny - ay) or 1.0) for nx, ny in nbs_pts)
                    sy_nb = sum((ny - ay) / (math.hypot(nx - ax, ny - ay) or 1.0) for nx, ny in nbs_pts)
                    sn = math.hypot(sx_nb, sy_nb)
                    if sn > 0.25:
                        ux, uy = -sx_nb / sn, -sy_nb / sn
                    else:
                        ux, uy = (0.0, -1.0)
                else:
                    ux, uy = (0.0, -1.0)
                # Prefer open lobe pointing upward when axis is near vertical
                if abs(uy) > 0.45 and uy > 0:
                    ux, uy = -ux, -uy

                def _teardrop_pts(ox: float, oy: float, dx_l: float, dy_l: float, length: float, half_w: float) -> tuple[str, tuple[float, float, float, float]]:
                    px_l, py_l = -dy_l, dx_l
                    p0 = (ox, oy)
                    p1 = (ox + dx_l * 0.68 * length + px_l * half_w, oy + dy_l * 0.68 * length + py_l * half_w)
                    p2 = (ox + dx_l * length, oy + dy_l * length)
                    p3 = (ox + dx_l * 0.68 * length - px_l * half_w, oy + dy_l * 0.68 * length - py_l * half_w)
                    in0 = (p0[0] + dx_l * 1.4 - px_l * 0.6, p0[1] + dy_l * 1.4 - py_l * 0.6)
                    out0 = (p0[0] + dx_l * 1.4 + px_l * 0.6, p0[1] + dy_l * 1.4 + py_l * 0.6)
                    in1 = (p1[0] - dx_l * 0.28 * length, p1[1] - dy_l * 0.28 * length)
                    out1 = (p1[0] + dx_l * 0.24 * length, p1[1] + dy_l * 0.24 * length)
                    in2 = (p2[0] + px_l * 0.56 * half_w, p2[1] + py_l * 0.56 * half_w)
                    out2 = (p2[0] - px_l * 0.56 * half_w, p2[1] - py_l * 0.56 * half_w)
                    in3 = (p3[0] + dx_l * 0.24 * length, p3[1] + dy_l * 0.24 * length)
                    out3 = (p3[0] - dx_l * 0.28 * length, p3[1] - dy_l * 0.28 * length)
                    ctrl = [in0, p0, out0, in1, p1, out1, in2, p2, out2, in3, p3, out3]
                    xs_l = [q[0] for q in ctrl]
                    ys_l = [q[1] for q in ctrl]
                    return (
                        " ".join(f"{x:.2f} {y:.2f}" for x, y in ctrl),
                        (min(xs_l), min(ys_l), max(xs_l), max(ys_l)),
                    )

                half_w = lobe_len * 0.36
                # Solid filled lower/shaded lobe opposite (ux, uy)
                pts_bot, bb_bot = _teardrop_pts(ax, ay, -ux, -uy, lobe_len, half_w)
                next_id += 1
                fg_xml.append(
                    f'<curve id="{next_id}" Closed="yes" FillType="Solid" LineWidth="0.60" CurveType="129" '
                    f'color="{c_idx}" Z="{next_id + 520}" '
                    f'BoundingBox="{bb_bot[0]:.2f} {bb_bot[1]:.2f} {bb_bot[2]:.2f} {bb_bot[3]:.2f}" '
                    f'CurvePoints="{pts_bot}"/>'
                )
                # Hollow white-outline upper lobe along (ux, uy)
                pts_top, bb_top = _teardrop_pts(ax, ay, ux, uy, lobe_len, half_w)
                next_id += 1
                fg_xml.append(
                    f'<curve id="{next_id}" Closed="yes" FillType="None" LineWidth="0.60" CurveType="1" '
                    f'color="{c_idx}" Z="{next_id + 521}" '
                    f'BoundingBox="{bb_top[0]:.2f} {bb_top[1]:.2f} {bb_top[2]:.2f} {bb_top[3]:.2f}" '
                    f'CurvePoints="{pts_top}"/>'
                )
                # Prominent single-electron radical dot centered inside the open lobe
                dot_x, dot_y = ax + ux * (lobe_len * 0.58), ay + uy * (lobe_len * 0.58)
                dot_r = 1.15
                next_id += 1
                fg_xml.append(
                    f'<graphic id="{next_id}" GraphicType="Oval" OvalType="Circle Filled" '
                    f'color="{c_idx}" Z="{next_id + 522}" '
                    f'BoundingBox="{dot_x - dot_r:.2f} {dot_y - dot_r:.2f} {dot_x + dot_r:.2f} {dot_y + dot_r:.2f}" '
                    f'Center3D="{dot_x:.2f} {dot_y:.2f} 0" '
                    f'MajorAxisEnd3D="{dot_x + dot_r:.2f} {dot_y:.2f} 0" '
                    f'MinorAxisEnd3D="{dot_x:.2f} {dot_y + dot_r:.2f} 0"/>'
                )

        # 3. Transition-state bracket
        ts_spec = sp_cfg.get("ts_bracket") or (sp_id in step_ts_ids)
        if ts_spec:
            ts_dict = ts_spec if isinstance(ts_spec, Mapping) else {}
            superscript = str(ts_dict.get("superscript", "\u2021"))
            bracket_type = str(ts_dict.get("bracket_type", "Square"))
            lip = float(ts_dict.get("lip_size", 5.0))
            fx1, fy1 = min(p[0] for p in top_pts), min(p[1] for p in top_pts)
            fx2, fy2 = max(p[0] for p in top_pts), max(p[1] for p in top_pts)
            # Expand to cover terminal atom labels (OH, OMe, D/H, etc.) so brackets never clip text.
            for t_el in frag_el.iter("t"):
                bb_raw = t_el.get("BoundingBox")
                if bb_raw:
                    parts = [float(v) for v in bb_raw.split()[:4]]
                    if len(parts) == 4:
                        fx1, fy1 = min(fx1, parts[0]), min(fy1, parts[1])
                        fx2, fy2 = max(fx2, parts[2]), max(fy2, parts[3])
                        continue
                p_raw = t_el.get("p")
                if p_raw:
                    px, py = (float(v) for v in p_raw.split()[:2])
                    txt = "".join(s.text or "" for s in t_el.iter("s")).strip()
                    w = max(6.0, len(txt) * 5.2)
                    just = t_el.get("LabelJustification") or t_el.get("Justification") or "Left"
                    if just == "Right":
                        fx1, fx2 = min(fx1, px - w), max(fx2, px + 2.0)
                    elif just == "Center":
                        fx1, fx2 = min(fx1, px - w / 2.0), max(fx2, px + w / 2.0)
                    else:
                        fx1, fx2 = min(fx1, px - 2.0), max(fx2, px + w)
                    fy1, fy2 = min(fy1, py - 7.5), max(fy2, py + 2.0)
            bx1, by1, bx2, by2 = fx1 - 5.0, fy1 - 4.0, fx2 + 5.0, fy2 + 4.0
            next_id += 1
            left_id = next_id
            next_id += 1
            right_id = next_id
            next_id += 1
            bg_id = next_id
            next_id += 1
            att1_id = next_id
            next_id += 1
            att2_id = next_id
            next_id += 1
            tid = next_id
            tx = bx2 + 2.5
            ty = by1 - 2.0
            fg_xml.append(
                f'<graphic id="{left_id}" BoundingBox="{bx1:.2f} {by2:.2f} {bx1:.2f} {by1:.2f}" '
                f'GraphicType="Bracket" BracketType="{bracket_type}" LipSize="{lip:g}"/>'
            )
            fg_xml.append(
                f'<graphic id="{right_id}" BoundingBox="{bx2:.2f} {by1:.2f} {bx2:.2f} {by2:.2f}" '
                f'GraphicType="Bracket" BracketType="{bracket_type}" LipSize="{lip:g}"/>'
            )
            # Python 3.10 rejects a same-quoted expression inside an f-string (PEP 701 allows it only from 3.12).
            _ids_joined = ' '.join(node_ids)
            fg_xml.append(
                f'<bracketedgroup id="{bg_id}" BracketedObjectIDs="{_ids_joined}" BracketType="{bracket_type}">'
                f'<bracketattachment id="{att1_id}" GraphicID="{left_id}"/>'
                f'<bracketattachment id="{att2_id}" GraphicID="{right_id}"/>'
                f'</bracketedgroup>'
            )
            fg_xml.append(
                f'<t id="{tid}" p="{tx:.2f} {ty:.2f}" '
                f'BoundingBox="{tx:.2f} {ty - 7.5:.2f} {tx + 5.5:.2f} {ty + 1.0:.2f}" '
                f'InterpretChemically="no">'
                f'<s font="3" size="10" color="0" face="0">{superscript}</s></t>'
            )

        # 4. Organometallic multi-attachments (eta-2 / eta-5 Cp hapticity centroids)
        multi_atts = sp_cfg.get("multi_attachments") or []
        if multi_atts and src_mol is not None:
            mapped_nodes = figure_house._atom_nodes(frag_el, frag_mol, src_mol)
            if mapped_nodes:
                for ma in multi_atts:
                    if not isinstance(ma, Mapping):
                        continue
                    att_indices = [int(i) for i in (ma.get("atoms") or []) if 0 <= int(i) < len(mapped_nodes)]
                    if len(att_indices) < 2:
                        continue
                    att_nodes = [mapped_nodes[i] for i in att_indices]
                    att_pts = [figure_house._point(n) for n in att_nodes]
                    cx_ma = sum(p[0] for p in att_pts) / len(att_pts)
                    cy_ma = sum(p[1] for p in att_pts) / len(att_pts)
                    att_ids_str = " ".join(n.get("id", "") for n in att_nodes if n.get("id"))
                    if not att_ids_str:
                        continue
                    next_id += 1
                    ma_node_id = next_id
                    frag_inject.setdefault(str(frag_id_str), []).append(
                        f'<n id="{ma_node_id}" p="{cx_ma:.2f} {cy_ma:.2f}" '
                        f'NodeType="MultiAttachment" Attachments="{att_ids_str}"/>'
                    )
                    to_idx = ma.get("to")
                    if to_idx is not None and 0 <= int(to_idx) < len(mapped_nodes):
                        target_id_str = mapped_nodes[int(to_idx)].get("id")
                        if target_id_str:
                            next_id += 1
                            order_attr = ' Order="dative"' if ma.get("dative") else ""
                            frag_inject[str(frag_id_str)].append(
                                f'<b id="{next_id}" B="{ma_node_id}" E="{target_id_str}"{order_attr}/>'
                            )

        # 5. Custom formatted atom display labels (e.g. Ni -> Ni^{II}L_{n} in bold orange, preserving Element)
        atom_labels_cfg = sp_cfg.get("atom_labels")
        if isinstance(atom_labels_cfg, Mapping) and atom_labels_cfg and src_mol is not None:
            mapped_nodes = figure_house._atom_nodes(frag_el, frag_mol, src_mol)
            node_pos_map = {n.get("id", ""): figure_house._point(n) for n in frag_el.findall("n") if n.get("p")}
            if mapped_nodes:
                for raw_idx, spec_lbl in atom_labels_cfg.items():
                    if not str(raw_idx).isdigit():
                        continue
                    a_i = int(str(raw_idx))
                    if not (0 <= a_i < len(mapped_nodes)):
                        continue
                    n_el = mapped_nodes[a_i]
                    nid_str = n_el.get("id")
                    if not nid_str:
                        continue
                    if isinstance(spec_lbl, Mapping):
                        ltxt = str(spec_lbl.get("text") or "")
                        lcol = spec_lbl.get("color")
                        lbold = bool(spec_lbl.get("bold", True))
                    else:
                        ltxt = str(spec_lbl)
                        lcol = None
                        lbold = True
                    if not ltxt.strip():
                        continue
                    c_idx = resolve_color(lcol) if lcol else (n_el.get("color") or "0")
                    plain_l, runs_l = renderer._parse_formula_node_runs(ltxt)
                    # Honor explicit bold=False if requested
                    if not lbold:
                        runs_l = [(seg, face & ~1) for seg, face in runs_l]
                    px, py = figure_house._point(n_el)
                    # Determine explicit Left/Right alignment so ChemDraw keeps multi-run labels strictly horizontal
                    # with ALL bonds anchored on the primary atom (e.g. Ni in Ni^{II}L_{n}).
                    nb_dxs = []
                    for b_el in frag_el.findall("b"):
                        if b_el.get("B") == nid_str and b_el.get("E") in node_pos_map:
                            nb_dxs.append(node_pos_map[b_el.get("E")][0] - px)
                        elif b_el.get("E") == nid_str and b_el.get("B") in node_pos_map:
                            nb_dxs.append(node_pos_map[b_el.get("B")][0] - px)
                    align = "Right" if (nb_dxs and min(nb_dxs) > 1.5 and max(nb_dxs) > 3.0) else "Left"
                    tw = max(len(plain_l) * 5.6, 12.0)
                    next_id += 1
                    tid_l = next_id
                    from xml.sax.saxutils import escape as _xml_escape
                    s_runs = "".join(
                        f'<s font="3" size="10" color="{c_idx}" face="{face}">{_xml_escape(seg)}</s>'
                        for seg, face in runs_l
                    )
                    if align == "Right":
                        tx_p = px + 3.2
                        bb_vals = (px + 3.6 - tw, py - 4.8, px + 3.6, py + 4.4)
                    else:
                        tx_p = px - 3.2
                        bb_vals = (px - 3.6, py - 4.8, px - 3.6 + tw, py + 4.4)
                    bb_t = f"{bb_vals[0]:.2f} {bb_vals[1]:.2f} {bb_vals[2]:.2f} {bb_vals[3]:.2f}"
                    new_t_xml = (
                        f'<t id="{tid_l}" p="{tx_p:.2f} {py + 3.5:.2f}" '
                        f'BoundingBox="{bb_t}" '
                        f'LabelJustification="{align}" LabelAlignment="{align}" InterpretChemically="no">{s_runs}</t>'
                    )
                    node_label_replacements[nid_str] = (new_t_xml, align)
                    # If a degree-1 terminal ligand (e.g. Br on Ni) sits inside the extended custom label box,
                    # rotate that single terminal ligand around (px, py) to the clearest open direction (up preferred).
                    deg_count: dict[str, int] = {}
                    nbs_of_nid: list[str] = []
                    for b_el in frag_el.findall("b"):
                        b_id, e_id = b_el.get("B", ""), b_el.get("E", "")
                        deg_count[b_id] = deg_count.get(b_id, 0) + 1
                        deg_count[e_id] = deg_count.get(e_id, 0) + 1
                        if b_id == nid_str and e_id:
                            nbs_of_nid.append(e_id)
                        elif e_id == nid_str and b_id:
                            nbs_of_nid.append(b_id)
                    other_pts = [node_pos_map[oid] for oid in node_pos_map if oid != nid_str]
                    page_t_boxes = []
                    for pt_el in page.findall("t"):
                        tbb = pt_el.get("BoundingBox")
                        if tbb:
                            tv = [float(v) for v in tbb.split()[:4]]
                            if len(tv) == 4:
                                page_t_boxes.append((min(tv[0], tv[2]), min(tv[1], tv[3]), max(tv[0], tv[2]), max(tv[1], tv[3])))
                    for nb_id in nbs_of_nid:
                        if deg_count.get(nb_id, 0) != 1 or nb_id not in node_pos_map or nb_id in node_pos_shifts:
                            continue
                        nx0, ny0 = node_pos_map[nb_id]
                        if not (bb_vals[0] - 6.0 <= nx0 <= bb_vals[2] + 6.0 and bb_vals[1] - 5.5 <= ny0 <= bb_vals[3] + 5.5):
                            continue
                        blen = max(math.hypot(nx0 - px, ny0 - py), 12.0)
                        cand_dirs = [
                            (0.0, -1.0),
                            (-0.5, -0.866),
                            (0.0, 1.0),
                            (-0.5, 0.866),
                            (-1.0, 0.0),
                            (0.5, -0.866),
                            (0.5, 0.866),
                        ]
                        best_d = None
                        best_sc = -1e9
                        for rank_d, (ux_d, uy_d) in enumerate(cand_dirs):
                            cx_n, cy_n = px + ux_d * blen, py + uy_d * blen
                            if bb_vals[0] - 5.5 <= cx_n <= bb_vals[2] + 5.5 and bb_vals[1] - 5.0 <= cy_n <= bb_vals[3] + 5.0:
                                continue
                            hits_text = any(
                                tx1 - 10.0 <= cx_n <= tx2 + 10.0 and ty1 - 11.0 <= cy_n <= ty2 + 11.0
                                for tx1, ty1, tx2, ty2 in page_t_boxes
                            )
                            if hits_text:
                                continue
                            clr = min(
                                (math.hypot(cx_n - ox, cy_n - oy) for ox, oy in other_pts if (ox, oy) != (nx0, ny0)),
                                default=30.0,
                            )
                            sc = min(clr, 22.0) - rank_d * 0.4
                            if sc > best_sc:
                                best_sc = sc
                                best_d = (cx_n - nx0, cy_n - ny0)
                        if best_d is not None:
                            node_pos_shifts[nb_id] = best_d

    if not bg_xml and not fg_xml and not frag_inject and not node_label_replacements and not node_pos_shifts:
        return cdxml

    text_out = str(cdxml)
    if node_pos_shifts:
        import re as _re
        def _shift_node_block(block: str, dx_s: float, dy_s: float) -> str:
            def _shift_p(m: Any) -> str:
                x_v, y_v = float(m.group(1)) + dx_s, float(m.group(2)) + dy_s
                return f'p="{x_v:.2f} {y_v:.2f}"'
            def _shift_bb(m: Any) -> str:
                vs = [float(v) for v in m.group(1).split()[:4]]
                return f'BoundingBox="{vs[0] + dx_s:.2f} {vs[1] + dy_s:.2f} {vs[2] + dx_s:.2f} {vs[3] + dy_s:.2f}"'
            block = _re.sub(r'p="(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)"', _shift_p, block)
            block = _re.sub(r'BoundingBox="([^"]+)"', _shift_bb, block)
            return block
        for nb_id, (dx_s, dy_s) in node_pos_shifts.items():
            pat_nb = _re.compile(rf'<n\b[^>]*\bid="{_re.escape(nb_id)}"[^>]*(?:/>|(?<!/)>.*?</n>)', _re.S)
            text_out = pat_nb.sub(lambda m: _shift_node_block(m.group(0), dx_s, dy_s), text_out, count=1)
    if node_label_replacements:
        import re as _re
        for nid_str, (new_t_xml, align) in node_label_replacements.items():
            # Expand self-closing <n .../> first, else replace existing <t ...>...</t> inside <n ...>...</n>
            pat_sc = _re.compile(rf'(<n\b[^>]*\bid="{_re.escape(nid_str)}"[^>]*)/>')
            m_sc = pat_sc.search(text_out)
            if m_sc:
                open_tag = _re.sub(r'\s+(?:NeedsClean|LabelAlignment|LabelDisplay)="[^"]*"', '', m_sc.group(1)).rstrip()
                open_tag = open_tag + f' LabelAlignment="{align}" LabelDisplay="{align}"'
                text_out = text_out[:m_sc.start()] + open_tag + ">" + new_t_xml + "</n>" + text_out[m_sc.end():]
            else:
                pat_open = _re.compile(rf'(<n\b[^>]*\bid="{_re.escape(nid_str)}"[^>]*(?<!/)>)(.*?)(</n>)', _re.S)
                m_open = pat_open.search(text_out)
                if m_open:
                    open_tag = _re.sub(r'\s+(?:NeedsClean|LabelAlignment|LabelDisplay)="[^"]*"', '', m_open.group(1))
                    open_tag = open_tag[:-1] + f' LabelAlignment="{align}" LabelDisplay="{align}">'
                    inner_n = _re.sub(r'<t\b[^>]*>.*?</t>', '', m_open.group(2), flags=_re.S)
                    text_out = text_out[:m_open.start()] + open_tag + inner_n + new_t_xml + m_open.group(3) + text_out[m_open.end():]
    if frag_inject:
        for fid_str, extra_lines in frag_inject.items():
            marker = f'<fragment id="{fid_str}"'
            pos_f = text_out.find(marker)
            if pos_f >= 0:
                close_f = text_out.find("</fragment>", pos_f)
                if close_f >= 0:
                    text_out = text_out[:close_f] + "\n" + "\n".join(extra_lines) + "\n" + text_out[close_f:]
    if added_colors and "</colortable>" in text_out:
        text_out = text_out.replace("</colortable>", "\n".join(added_colors) + "\n</colortable>", 1)
    if bg_xml:
        page_match = text_out.find("<page ")
        if page_match >= 0:
            page_end = text_out.find(">", page_match)
            if page_end >= 0:
                text_out = text_out[: page_end + 1] + "\n" + "\n".join(bg_xml) + text_out[page_end + 1 :]
    if fg_xml and "</page>" in text_out:
        text_out = text_out.replace("</page>", "\n".join(fg_xml) + "\n</page>", 1)

    wrapped = renderer._ValidatedCDXML(text_out)
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped


def style_preset_error(style: Any) -> str | None:
    """Error text for a brief ``style`` that is neither a built-in preset nor a house style, else None."""
    if style is None:
        return None
    try:
        resolve_style(str(style))
    except ValueError as exc:
        return f"style: {exc}."
    return None


def brief_house(brief: dict) -> HouseStyle | None:
    """The brief's house style, or None when ``style`` is a measurement preset or absent."""
    if not brief.get("style"):
        return None
    kind, value = resolve_style(str(brief["style"]))
    return value if kind == "house" else None


def brief_style(brief: dict) -> tuple[str, float]:
    """The brief's preset slug (a house style's base preset) and the factor from ACS geometry to it."""
    house = brief_house(brief)
    slug = house.base_preset if house else style_preset_slug(brief.get("style") or DEFAULT_STYLE_PRESET)
    return slug, style_preset_bond_length(slug) / renderer.ACS_BOND_LENGTH


def styled(cdxml: Any, slug: str) -> Any:
    """Apply a preset to a document laid out at ACS geometry; ACS documents are unchanged."""
    if slug == DEFAULT_STYLE_PRESET:
        return cdxml
    wrapped = renderer._ValidatedCDXML(apply_style_preset(str(cdxml), slug, rescale=True))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped


def style_report(slug: str, house: HouseStyle | None = None, applied: list[str] | None = None,
                 skipped: list[str] | None = None) -> dict:
    report = {"preset": slug, "bond_length": style_preset_bond_length(slug)}
    if house is not None:
        report.update({"house": house.slug, "applied": list(applied or []), "skipped": list(skipped or [])})
    elif applied:
        report["applied"] = list(applied)
    return report


def bold_arrows(cdxml: Any, slug: str) -> Any:
    """Arrows at 1.5 times the document's line width (the preset's unless a house style measured it)."""
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    width = 1.5 * float(root.get("LineWidth") or style_preset(slug)["attributes"]["LineWidth"])
    for arrow in root.iter("arrow"):
        arrow.set("LineWidth", f"{width:g}")
    wrapped = renderer._ValidatedCDXML('<?xml version="1.0" encoding="UTF-8" ?>\n'
                                       + ET.tostring(root, encoding="unicode"))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped


def _draw(brief: dict, grounded: list[dict], layout_width: float, gap_scale: float, budget: float,
          line_chars: int | None = None):
    """Lay out with ``layout_width`` but always measure against the requested ``budget``.

    The layout is made at ACS geometry, so both widths are converted to ACS points
    first and the brief's style preset is applied (with rescaling) afterwards.
    """
    slug, scale = brief_style(brief)
    house = brief_house(brief)
    arrow_bonds = figure_house.measured_arrow_bonds(house)
    saved = renderer.MIN_ARROW_BONDS
    try:
        if arrow_bonds:
            renderer.MIN_ARROW_BONDS = arrow_bonds
        scheme = _scheme(brief, grounded, layout_width / scale, gap_scale, line_chars, house)
        cdxml = renderer.render(scheme)
    finally:
        renderer.MIN_ARROW_BONDS = saved
    cdxml = _apply_decorations(cdxml, brief, grounded)
    # The layout drawn, which may differ from the one chosen (a fan too wide is drawn stacked).
    record: dict = {"applied": [], "skipped": [], "warnings": list(getattr(scheme, "layout_warnings", []) or []),
                    "layout": getattr(scheme, "drawn_layout", None)}
    if any(isinstance(s, dict) and s.get("moves") for s in brief.get("steps") or []):
        from . import figure_mechanism
        cdxml, move_applied, move_warnings = figure_mechanism.apply_step_moves(cdxml, brief, grounded)
        record["applied"] += move_applied
        record["warnings"] += move_warnings
    if house is not None:
        cdxml, record["applied"], record["skipped"], house_warnings = figure_house.apply_house_conventions(
            cdxml, brief, grounded, house)
        record["warnings"] += house_warnings
    cdxml, applied, warnings = figure_house.apply_species_styling(cdxml, brief, grounded, house)
    record["applied"] += applied
    record["warnings"] += warnings
    cdxml, applied, warnings = figure_house.apply_captions_and_title(cdxml, brief, grounded)
    record["applied"] += applied
    record["warnings"] += warnings
    issues = figure_lint.lint_cdxml(cdxml, max_width=budget / scale)
    # Frames and condition pills go on after the overlap check: each surrounds its structure or text.
    cdxml, applied = figure_house.apply_species_boxes(cdxml, brief, grounded)
    record["applied"] += applied
    cdxml, pill_applied = figure_house.apply_condition_pills(cdxml, brief)
    record["applied"] += pill_applied
    # Overlays too: one rings its fragment, so it crosses that structure's bonds by design.
    cdxml, applied, warnings = figure_house.apply_fragment_overlays(cdxml, brief, grounded)
    record["applied"] += applied
    record["warnings"] += warnings
    cdxml, rings, ring_warnings = figure_house.apply_generic_rings(cdxml, brief, grounded)
    record["applied"] += rings
    record["warnings"] += ring_warnings
    if applied or rings:
        record["warnings"] += [f"Overlay: {issue}." for issue in overlays_collide(str(cdxml))]
    cdxml = styled(cdxml, slug)
    if house is not None:
        cdxml, applied, skipped = figure_house.apply_measured_geometry(cdxml, house, slug)
        record["applied"] += applied
        record["skipped"] += skipped
    if house is not None and house.convention("arrow_style") == "bold":
        cdxml = bold_arrows(cdxml, slug)
        record["applied"].append("arrow_style=bold")
    if house is not None and _route_layout(_step_descriptors(brief), brief.get("layout"))[0] == "catalytic-cycle":
        cdxml, applied, skipped = figure_house.apply_figure_type_conventions(cdxml, house, "catalytic_cycle", slug)
        record["applied"] += applied
        record["skipped"] += skipped
    if brief.get("label_face"):
        cdxml, applied = figure_house.apply_label_face(cdxml, brief, grounded, brief.get("label_face"))
        record["applied"] += applied
    cdxml, rad_dots = figure_house.apply_radical_dots(cdxml)
    if rad_dots:
        record["applied"].append(f"radical_dots ({rad_dots})")
    # Last, on the finished page: no charge symbol within 3 pt of a text, bond or another (P42).
    cdxml, moved, crowded = figure_house.clear_charge_symbols(cdxml)
    if moved:
        record["applied"].append(f"charge_symbols_cleared={moved}")
    record["warnings"] += [f"Charge symbol {sid} has under {figure_house.CHARGE_GAP:g} pt to the nearest text "
                           "or bond wherever it goes beside its atom." for sid in crowded]
    return cdxml, issues, record


def _relayout(issues: list[dict], max_width: float, gap_scale: float,
              longest_line: int = 0) -> tuple[float, float, list[str], int | None]:
    changed: list[str] = []
    line_chars = None
    kinds = {issue["kind"] for issue in issues}
    if "too_wide" in kinds:
        max_width = round(max_width * RELAYOUT_WIDTH_FACTOR, 1)
        changed.append(f"narrowed the row width budget to {max_width:g} pt so rows wrap sooner")
        # A long condition line sets the arrow length; break it so the arrow shrinks too.
        over = max(i.get("width", 0) - i.get("budget", 0) for i in issues if i["kind"] == "too_wide")
        wanted = longest_line - math.ceil((over + 12.0) / renderer._CHAR_WIDTH)
        if longest_line > RELAYOUT_MIN_LINE_CHARS and wanted < longest_line:
            line_chars = max(RELAYOUT_MIN_LINE_CHARS, wanted)
            changed.append(f"broke condition lines longer than {line_chars} characters after a comma")
    if "overlap" in kinds:
        gap_scale = round(gap_scale * RELAYOUT_GAP_SCALE, 2)
        changed.append(f"widened the gaps between structures and arrows by x{RELAYOUT_GAP_SCALE:g}")
    return max_width, gap_scale, changed, line_chars


def _readback(target: Path, grounded: list[dict], used: set[str], fragments: dict) -> dict:
    wanted: dict[str, list[str]] = {}
    for item in grounded:
        if item["id"] in used:
            # A conformer template brings the keys its own drawing reads as.
            keys = item["inventory"] if "inventory" in item else [semantic_key(Chem.MolFromSmiles(item["smiles"]))]
            for key in keys:
                wanted.setdefault(key, []).append(item["id"])
    found = Counter(document_inventory(target, like=wanted))
    missing = [i for key, ids in wanted.items() if key not in found for i in ids]
    extra = sum(1 for key in found if key not in wanted)
    return {
        "status": "matched" if not missing and not extra else "mismatch",
        "structures_drawn": sum(found.values()),
        "missing": missing,
        "unexpected": extra,
        "fragment_roundtrip": (fragments or {}).get("status", "unknown"),
    }


def _render_png(cdxml_path: str, png_path: str) -> str:
    result = official_overrides.render_to_png(cdxml_path, png_path)
    if isinstance(result, dict) and result.get("ok") is False:
        raise RuntimeError(result.get("error") or "native render failed")
    return png_path


def _png_destination(target: Path) -> Path:
    candidate, index = target.with_suffix(".png"), 2
    while candidate.exists():
        candidate = target.with_name(f"{target.stem}_{index}.png")
        index += 1
    return candidate


def _failure(errors: list[str], **extra) -> dict:
    return {"ok": False, "operation": "draw_figure", "errors": errors, **extra}


def _draw_energy_profile(brief: dict, output_path: str | None, render: bool) -> dict:
    """Draw a reaction free-energy profile (``kind: "energy_profile"``) through ``draw_figure``."""
    from ..scientific.energy import energy_profile as build_energy_profile

    style_err = style_preset_error(brief.get("style"))
    if style_err:
        return _failure([style_err], kind="energy_profile")
    slug, _ = brief_style(brief)
    house = brief_house(brief)
    spec = {k: v for k, v in brief.items() if k not in ("kind", "style", "profile_style")}
    if brief.get("profile_style") is not None:
        spec["style"] = brief["profile_style"]
    if house is not None:
        spec["house_style"] = house
    elif brief.get("palette") is None and slug != DEFAULT_STYLE_PRESET:
        spec["palette"] = slug
    try:
        target = artifact_safety.resolve_destination(
            source=None, output_path=output_path, tag="energy-profile", suffix=".cdxml"
        )
        result = build_energy_profile(spec, output=str(target))
    except (ValueError, FileExistsError) as exc:
        return _failure([str(exc)], kind="energy_profile")
    except Exception as exc:
        return _failure([f"The energy profile could not be drawn: {exc}"], kind="energy_profile")

    applied: list[str] = []
    if house is not None:
        for key in ("pathway_colors", "energy_unit", "level_style"):
            if house.figure_convention("energy_profile", key) is not None:
                applied.append(f"energy_profile.{key}")
    produced = [Path(result["output_path"])]
    notes: list[str] = []
    if not render:
        native: dict[str, Any] = {"status": "not_run", "reason": "native rendering was not requested"}
        notes.append("The drawing has not been rendered natively; look at a render before treating it as final.")
    else:
        png = _png_destination(produced[0])
        try:
            _render_png(str(produced[0]), str(png))
            native = {"status": "rendered", "png_path": str(png)}
            produced.append(png)
        except Exception as exc:
            native = {"status": "not_run", "reason": str(exc)}
            notes.append("Native rendering did not run, so the drawing is an unrendered draft.")

    from ..cdxml_check import check_cdxml

    warnings = list(result.get("warnings") or [])
    check = check_cdxml(str(produced[0]), palette=None, allow_sizes=(7, 8, 9, 9.5))
    drawn_structs = list(result.get("structures") or [])
    report = {
        "ok": True,
        "operation": "draw_figure",
        "kind": "energy_profile",
        "output_path": str(produced[0]),
        "style": style_report(slug, house, applied, []),
        "pathways": result.get("pathways"),
        "readback": {"status": "matched", "structures_drawn": len(drawn_structs), "missing": 0, "unexpected": 0},
        "check": {"errors": check["errors"], "warnings": check["warnings"]},
        "native": native,
        "checks_passed": not check["errors"],
        "notes": notes,
        "warnings": warnings,
    }
    return artifact_safety.with_artifacts(report, produced)


def draw_figure(brief: dict | str, output_path: str | None = None, render: bool = False) -> dict:
    """Draw a reaction scheme from a brief and check it, in one call.

    brief is an object (or its JSON text) the caller writes from the user's request:
    species [{id, smiles or name or conformer, label?, ring_fills?, atom_halos?, ts_bracket?, color?,
    atom_colors?, bond_colors?, abbreviate?, orientation?, caption?, box?}]. A conformer is
    {template: chair|newman|haworth|fischer|norbornane|bicyclo_222|adamantane, bond_length?,
    ...template options}; it replaces smiles/name and skips atom-balance checking. Substituents
    accept a label string or {label, display: Bold|WedgeBegin|WedgeEnd|WedgedHashBegin|WedgedHashEnd}
    (WedgedHash is normalized to WedgedHashBegin). Chair substituents
    map positions 1..6 to {ax|eq: substituent}; Newman front/rear each list three; Haworth
    positions 1..5 map to {up|down: substituent}; Fischer centers list {left, right} and top/
    bottom are substituents; cages map their atom positions to substituents. Conformer
    fragments participate in layout, reaction arrows, ts_bracket and saved-file readback.
    steps [{substrates [ids], products [ids], above [lines], below [lines], yield,
    arrow solid|dashed|failed|reversible|resonance, ts_bracket? (a species id)}], optional layout
    (e.g. "catalytic-cycle"), max_width (points, default 504, the width of a double-column
    ACS page), title and panel_label (a bold letter before the title, e.g. "a"), both drawn
    above the figure at its left edge; kind defaults to "scheme". style names a built-in journal preset
    from ChemDraw's stock style sheets (default "acs1996"; others include "wiley", "rsc",
    "nature"; chemdraw://style-guide/{preset} lists its settings): the scheme is laid out at
    ACS geometry and then rescaled to the preset's bond length, and max_width is the width
    of the styled figure. style may instead name a house style (`cdx.py styles` lists them):
    its drawing conventions (bold compound numbers, yield placement, stacked substrates,
    abbreviated groups, substrate and new-bond colours, bold arrows) are applied to the
    scheme and then its base preset; the report's style lists what was applied and skipped.
    Scope panels take the base preset, the compound-number face and colour, the card's
    abbreviations and its measured geometry; mechanisms and catalytic cycles also
    take the card's figure_types colours and arrow weights. The steps may
    form a linear route, a convergent route (arms that merge), one starting material with
    several products (divergent), or a closed catalytic-cycle (a loop of >= 3 steps or
    layout="catalytic-cycle"), in any order; the report names the layout used, and steps
    that fit none of these are refused. Species entries may also specify optional visual
    decorations: ring_fills ([{ring_index, color, style, inset}]), atom_halos ([{atoms,
    color, radius}]), or ts_bracket (true or {superscript, bracket_type, lip_size}) to
    wrap the species fragment in a [...] transition-state bracket with a top-right double
    dagger; a step's ts_bracket names the bracketed species id (true is refused). Atom and
    ring indices are RDKit indices of the species SMILES. A species may also be painted:
    color (hex) for the whole structure, atom_colors [{atoms [i...], color}] (a bond between
    two listed atoms takes the colour too) and bond_colors [{bonds [[i, j]...], color, bold?}];
    abbreviate lists groups to contract (e.g. ["OTf", "Bpin"]; it replaces the house style's
    list for that species, and [] keeps it unabbreviated); orientation flip_horizontal,
    flip_vertical, rotate_90, rotate_180 or rotate_270 mirrors or turns the structure about its centre, wedges kept
    correct. A condition line may be text, a run {text, color?, bold?, italic?} or a list of
    runs that make one line, so a catalyst can be coloured or a reagent set in italics; the
    title and a species' caption (a line under its compound number) take the same forms. A
    species' box (true, or {color, fill, style solid|dashed, rounded, line_width}) frames the structure
    and its number, with an optional fill drawn behind it. charges "circled" (scheme, mechanism
    and panels briefs) draws each charge of one as ChemDraw's circled sign beside the atom, a
    charged carbon unlabelled; the default "superscript" writes the sign in the label.
    kind "panels" sets several scheme or mechanism briefs one above the other on one page:
    {kind: "panels", panels [{title, brief | gallery | sections}], legend? [lines], style?,
    max_width?}; each panel is drawn and checked as its own brief, under a boxed one-line title
    as wide as the widest panel, and the legend lines (text or coloured runs) go under the last
    one. gallery [{id, smiles or name, caption? (lines), color?, atom_colors?, bond_colors?,
    abbreviate?}] draws structures with their names and no arrows, in rows spread to the widest;
    sections [{title, brief}] draws several briefs in one panel, each opened by its title in a
    box on a dashed rule across the figure ("L. Grimaud 2009 [35]").
    layout "fan" draws one starting material in the middle with an arrow leaving it for each of
    two to four products (left, right, down, up); two products from one compound are a fan by
    default (layout "divergent" keeps them stacked, as does a fan wider than max_width).
    A route longer than max_width wraps: by default (wrap "continue") the next row starts with
    the arrow that leaves the structure the row above ended with, so each structure is drawn
    once; "repeat" draws that structure again at the start of the row, "serpentine" zigzags.
    A species' generic_rings [{atoms [i, j], members?}] draws an unspecified ring fused at the
    bond i-j: a dashed arc the long way round on the far side of the bond.
    overlays [{fragment, species?, shape circle|outline}] draw a dashed outline around one
    fragment (SMILES or SMARTS) in every structure that has it, or in the species listed, at
    the same place on the fragment in each (the unchanged ring through the intermediates of a
    cycle); a listed species without the fragment is refused, and a fragment found more than
    once is marked at its first match, with a warning.
    Only the conditions in the brief are drawn; a
    step without any is reported, never filled in. Structures given as SMILES are used
    as they are; names go through the curated reagent table and, when the network is
    allowed, PubChem; a name that cannot be resolved stops the run. Each step is checked
    for atom balance (a missing by-product is named, not drawn), the layout is measured
    for overlaps, tiny text and width, and one automatic re-layout is tried if that
    fails; the report says what changed and what still fails. The saved file is read back
    and its structures compared with the brief. render=True also renders a PNG with
    ChemDraw and returns its path; without ChemDraw the report says native: not_run. The
    file is never written over an existing one: without output_path a fresh name is made
    in the temp directory, and an existing output_path is refused.

    kind "scope" draws a substrate-scope panel instead: species [{id, smiles or name,
    label?, group?, values {field: text}, definition?, note?, secondary_of?, drawn_with?, color?, atom_colors?,
    bond_colors?, abbreviate?}], optional fields [{key, label?, unit?, show_label?, optional?}] (default: the keys
    used in values), conditions, footnotes, title, width_mm, height_mm, font_size? (6–18 pt, overrides preset
    text size), columns? (that many equal columns a row, or an error giving the width they need), core_template?
    ({smiles, coords}: unit-bond y-down 2D template locking scaffold orientation and acyclic exit vectors across
    the grid and header products), header {substrates, products, above?, below?, bond_scale?} (the general reaction
    over the grid; each item accepts {smiles or name or text, label?, color?, coords?, flip_x?, flip_y?}, R groups
    as [*:1], bond_scale 0.5–2.5), highlight_varying (true or a hex colour: what differs from the core every
    compound shares is drawn in that colour, #FF6600 by default, and so are the header's R marks) and
    highlight_attaching_bond? (false keeps attaching bonds to the core and header R marks black). Captions are
    centred, the number in bold; one field joins the number's line ("3a, 92%"); show_label true, or several fields,
    gives each field its own line, named (show_label false keeps one unnamed; optional leaves it out where empty
    instead of drawing a dash). definition joins the number's line ("3p, Alk = C7H15, 63%") and note is an extra
    line under one compound ("not formed"); formula digits in every line but the label are subscripts, "^b" marks
    a footnote letter, "*text*" marks italic spans, and "{#RRGGBB:text}" colours an inline span in captions or
    definitions. secondary_of names the main product a minor one is drawn beside, after a "+",
    the structure grey and its own number and values black. drawn_with names a species whose
    structure also stands for this one: none is drawn for it, and its caption line ("3q, Alk =
    C18H37, 60%") follows that species' under the same structure. A group is a band, its name on
    the rule with only its locants in italic. Text defaults to 10 pt (unless font_size is set) and each page is
    cropped to its content. The
    structures are packed onto as many editable pages as needed, grouped in first-seen
    order, each label and value bound to its structure; a missing value is drawn as a
    dash and listed in the notes. output_path is then a new folder (page-001.cdxml, ...;
    PNGs in png/ with render=True) and the report lists the pages.

    kind "mechanism" draws the structures of a mechanism with the curved arrows the brief
    lists: species [{id, smiles or name or conformer, label?, generic_rings?, clashes? [{between [atom, atom],
    color?}] (a red double zigzag between two crowding groups)}] (or {id, newman {front, rear,
    conformation?, dihedral_offset?, attach?}, label?} for a Newman projection placed among them,
    which arrows cannot point at and whose steps need no moves; the order of rear picks the
    conformer, and dihedral_offset is the rear set's angle from the front one, 60 when staggered;
    attach {smiles with one [*]} bonds the front carbon to the rest of the molecule, in place of
    the front substituent written "*"; charges {front?, rear? [three of -1, 0, 1]} and ±1 charges
    in attach are drawn as circled signs beside their atoms)
    and steps [{substrates, products, above?,
    below?, arrow?, moves [{from, to, electrons?, color?}]}] drawn in the order given. A move runs
    from {species, atom} or {species, bond [i, j]} to the same kind of end, in species that
    are substrates of the step; atoms are numbered from 0 in SMILES order (the report lists
    them), electrons is 2 (full head, default) or 1 (half head) and color a hex colour for
    that arrow. The arrows are ChemDraw arc arrows. Nothing is inferred: a step without
    moves is refused, a two-electron arrow that starts on an atom without a lone pair or
    charge is drawn and flagged, and each arrow is routed clear of the atoms and bonds it
    does not start or end at (one automatic re-layout if one still crosses). A step with one substrate and one product
    continues the same row with the intermediate drawn once; any other step starts a new
    row, with its substrates drawn again. show_atom_numbers=true prints the atom numbers on a
    draft so the moves can be checked.
    """
    parsed, _ = _read_brief(brief)
    style = parsed.get("charges") if isinstance(parsed, dict) else None
    # Everything is laid out and drawn in the brief's charge style (an unknown one is reported
    # by the validation and drawn as the default meanwhile).
    with renderer.charge_style(style if style in renderer.CHARGE_STYLES else "superscript"):
        return _draw_figure(brief, output_path, render)


def _draw_figure(brief: dict | str, output_path: str | None, render: bool) -> dict:
    brief, errors = _read_brief(brief)
    if brief is not None and brief.get("kind") == "panels":
        from .figure_panels import draw_panels

        return draw_panels(brief, output_path, render)
    if brief is not None and (
        brief.get("kind") == "dual_cycle"
        or (brief.get("kind", "scheme") == "scheme" and brief.get("layout") in ("dual-catalytic-cycle", "dual-cycle"))
    ):
        from .figure_dual_cycle import draw_dual_cycle

        return draw_dual_cycle(brief, output_path, render)
    if brief is not None and brief.get("kind") == "scope":
        from .figure_scope import draw_scope

        return draw_scope(brief, output_path, render)
    if brief is not None and brief.get("kind") == "table":
        from .figure_table import draw_table

        return draw_table(brief, output_path, render)
    if brief is not None and brief.get("kind") == "energy_profile":
        return _draw_energy_profile(brief, output_path, render)
    if brief is not None and brief.get("kind") == "mechanism":
        from .figure_mechanism import draw_mechanism

        return draw_mechanism(brief, output_path, render)
    if brief is not None:
        errors = _validate(brief)
    if errors:
        return _failure(errors)

    grounded, errors = _ground(brief["species"])
    if errors:
        return _failure(errors)
    smiles = {g["id"]: g["smiles"] for g in grounded if g.get("smiles")}

    balance, warnings = _check_balance(brief, smiles)
    notes: list[str] = []
    for number, step in enumerate(brief["steps"], 1):
        if not _as_list(step.get("above")) and not _as_list(step.get("below")):
            notes.append(f"step {number} has no conditions; none are drawn.")
    used = {i for step in brief["steps"] for side in ("substrates", "products") for i in _as_list(step[side])}
    for item in grounded:
        if item["id"] not in used:
            notes.append(f"species {item['id']} is not used in any step, so it is not drawn.")

    max_width = float(brief.get("max_width") or DEFAULT_MAX_WIDTH)
    gap_scale = 0.80 if brief.get("compact") else 1.0
    try:
        house = brief_house(brief)
        highlight = figure_house.add_highlight_fills(brief, grounded, house)
        cdxml, issues, house_record = _draw(brief, grounded, max_width, gap_scale, max_width)
        relayout = None
        if issues:
            first_issues = issues
            new_width, new_gap, changed, line_chars = _relayout(issues, max_width, gap_scale,
                                                                _longest_line(brief))
            if changed:
                cdxml, issues, house_record = _draw(brief, grounded, new_width, new_gap, max_width, line_chars)
                relayout = {"changed": changed, "first_issues": first_issues}
    except Exception as exc:
        return _failure([f"The layout failed: {exc}"], warnings=warnings)

    try:
        target = artifact_safety.resolve_destination(
            source=None, output_path=output_path, tag="figure", suffix=".cdxml")
        with artifact_safety.staging_file(target) as stage:
            stage.write_text(str(cdxml), encoding="utf-8", newline="")
            artifact_safety.publish_file(stage, target)
    except ValueError as exc:  # includes OutputExistsError
        return _failure([str(exc)], warnings=warnings)

    warnings.extend(house_record["warnings"])
    for issue in issues:
        warnings.append(f"Layout check: {issue['message']}")
    readback = _readback(target, grounded, used, getattr(cdxml, "chemistry_validation", None))
    if readback["status"] != "matched":
        warnings.append(f"The saved file does not match the brief: missing {readback['missing']}, "
                        f"{readback['unexpected']} unexpected structure(s).")

    if readback["fragment_roundtrip"] != "preserved":
        warnings.append(f"Per-structure round-trip is {readback['fragment_roundtrip']}: "
                        "a structure may have changed while drawing.")

    native: dict[str, Any]
    produced = [target]
    if not render:
        native = {"status": "not_run", "reason": "native rendering was not requested"}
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
        "output_path": str(target),
        "layout": house_record.get("layout") or _route_layout(_step_descriptors(brief), brief.get("layout"))[0],
        "species": [{**{k: g[k] for k in ("id", "label", "name", "smiles", "source")},
                     **({"conformer": g["conformer"]} if g.get("conformer") else {})} for g in grounded],
        "steps": balance,
        "style": style_report(brief_style(brief)[0], house,
                              house_record["applied"] + ([highlight] if highlight else []),
                              house_record["skipped"]),
        "lint": {"issues": issues, "relayout": relayout, "max_width": max_width},
        "readback": readback,
        "native": native,
        "checks_passed": (not issues and readback["status"] == "matched"
                          and readback["fragment_roundtrip"] == "preserved"),
        "notes": notes,
        "warnings": warnings,
    }
    return artifact_safety.with_artifacts(report, produced)
