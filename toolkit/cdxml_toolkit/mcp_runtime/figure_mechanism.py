"""Reaction mechanisms for draw_figure: structures with the curved arrows the brief lists.

The brief names every species, the steps in the order they happen and, for
each step, the electron moves as (from atom or bond, to atom or bond). This
module places the structures, turns each move into a curved arrow from the
drawn 2D coordinates, checks that no arrow runs through another atom or bond (one
automatic re-layout if one does), and reads the saved file back. The arrows are
ChemDraw's own arc arrows (an <arrow> with AngularSize), each in the colour its move
asks for. It never
decides which electrons move: a brief without moves is refused, and a move
that looks wrong is drawn as given and reported.
"""
from __future__ import annotations

import copy
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from typing import Any

from rdkit import Chem

from ..cdxml_check import overlays_collide
from ..constants import (
    ACS_BOND_LENGTH,
    ACS_LINE_WIDTH,
    LAYOUT_BELOW_GAP,
    LAYOUT_FRAG_GAP_BONDS,
    LAYOUT_INTER_GAP_BONDS,
    LAYOUT_PLUS_GAP,
)
from ..label_geometry import label_box as _label_box, text_box as _text_box
from ..render import conformer as conformer_runtime
from ..render import renderer as R
from ..render.schema import StructureRef
from ..text_formatting import normalize_condition_text
from . import artifact_safety, figure_draw, figure_house, figure_lint

MECH_KEYS = {
    "kind", "species", "steps", "max_width", "title", "panel_label", "style",
    "show_atom_numbers", "charges", "abbreviate", "overlays", "label_face", "wrap",
    "electrochemical_cell", "bond_scale", "arrow_head_scale", "lone_pairs", "draw_moves",
    "stereo_style", "condition_pill",
}
STEREO_STYLES = ("minimal", "perspective")
HOVER_SIDES = {
    "top": (-90, -75, -105, -60, -120),
    "top-right": (-45, -60, -30, -75, -20),
    "top-left": (-135, -120, -150, -105, -160),
    "bottom": (90, 75, 105, 60, 120),
    "bottom-right": (45, 60, 30, 75, 20),
    "bottom-left": (135, 120, 150, 105, 160),
    "right": (0, -20, 20, -35, 35),
    "left": (180, -160, 160, -145, 145),
}
SPECIES_KEYS = {
    "id", "smiles", "name", "label", "newman", "conformer", "generic_rings", "clashes",
    "orientation", "align_to", "caption", "box", "ts_bracket", "ring_fills", "atom_halos",
    "explicit_hydrogens", "stretch_bonds", "rotate_bonds", "lone_pairs", "stereo_style",
} | set(figure_house.SPECIES_STYLE_KEYS)
CLASH_KEYS = {"between", "color"}
NEWMAN_KEYS = {"front", "rear", "conformation", "dihedral_offset", "attach", "charges", "bond_length"}
NEWMAN_SPOKE = 1.4 * ACS_BOND_LENGTH   # a projection's spokes, sized beside 14.4 pt bonds
# Closest a rear spoke may come to a front one; ChemDraw-style eclipsed drawings use 14.
NEWMAN_MIN_APART = 10.0
STEP_KEYS = {
    "substrates", "hover_substrates", "products", "above", "below", "yield", "arrow", "moves",
    "ts_bracket", "direction", "above_arc", "side_arc", "cross_eq", "pill",
}
MOVE_KEYS = {"from", "to", "electrons", "color", "side", "bulge", "head_scale"}
MOVE_SIDES = ("auto", "outside", "inside")
END_KEYS = {"species", "atom", "bond"}
MECH_ARROWS = ("solid", "reversible", "resonance")
MECH_WRAPS = ("repeat", "serpentine")
STEP_DIRECTIONS = ("right", "down")
TS_LEFT_PAD = 10.0
TS_RIGHT_PAD = 18.0
TS_VERT_PAD = 6.0
BOX_PAD_X = figure_house.BOX_PAD_X
BOX_PAD_Y = figure_house.BOX_PAD_Y
V_ARROW_MIN_LEN = 30.0

X0 = 100.0                 # left edge of every row
FIRST_ROW_TOP = 120.0      # page y of the top of the first row
ROW_GAP = 14.0
TITLE_ROOM = 18.0
BULGE_MIN, BULGE_MAX = 9.0, 28.0
RELAYOUT_BULGE = 1.35
SAMPLES = 24
CARBON_REACH, LABEL_REACH = 3.5, 6.5   # how close a curve may pass an atom
CARBON_STANDOFF, LABEL_STANDOFF = 3.0, 7.0   # where an arrow starts or stops from an atom
HEIGHT_STEPS = (1.0, 0.72, 0.55, 0.42, 1.35, 1.75)   # arc heights tried, relative to the default
LABEL_OBSTACLE = 8.0
BOX_CLEARANCE = 1.8        # minimum clearance from any non-endpoint printed label box
BOND_CLEARANCE = 2.0       # how close an arrow may pass a bond it does not start or end at
ARROW_CLEARANCE = 3.0      # how close two arrows may run, away from their tails
HEAD_CLEARANCE = 6.0       # how close two arrowheads may come
TAIL_SHARE = 0.2           # the part of an arrow, from its tail, that may meet another's tail


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _end_errors(where: str, end: Any, ids: set[str]) -> list[str]:
    if not isinstance(end, dict):
        return [f"{where}: give the species and exactly one of atom or bond."]
    errors: list[str] = []
    extra = sorted(set(end) - END_KEYS)
    if extra:
        errors.append(f"{where}: unknown keys {extra}.")
    species = end.get("species")
    if species is None:
        errors.append(f"{where}: species is missing.")
    elif species not in ids:
        errors.append(f"{where}: species {species!r} is not in species.")
    given = [key for key in ("atom", "bond") if end.get(key) is not None]
    if len(given) != 1:
        errors.append(f"{where}: give exactly one of atom or bond.")
    elif given[0] == "atom" and not (_is_int(end["atom"]) and end["atom"] >= 0):
        errors.append(f"{where}: atom must be a whole number from 0.")
    elif given[0] == "bond":
        bond = end["bond"]
        if not (isinstance(bond, (list, tuple)) and len(bond) == 2 and all(_is_int(i) and i >= 0 for i in bond)
                and bond[0] != bond[1]):
            errors.append(f"{where}: bond must be two different atom numbers, such as [1, 2].")
    return errors


def _validate(brief: dict) -> list[str]:
    errors: list[str] = []
    unknown = sorted(set(brief) - MECH_KEYS - figure_house.RECORD_KEYS)
    if unknown:
        errors.append(f"Unknown brief keys: {unknown}")
    errors += figure_house.record_errors(brief)
    errors += figure_draw.charge_errors(brief)
    style_error = figure_draw.style_preset_error(brief.get("style"))
    if style_error:
        errors.append(style_error)
    width = brief.get("max_width")
    if width is not None and not (isinstance(width, (int, float)) and not isinstance(width, bool) and width > 0):
        errors.append("max_width must be a positive number of points.")
    if brief.get("show_atom_numbers") is not None and not isinstance(brief["show_atom_numbers"], bool):
        errors.append("show_atom_numbers must be true or false.")
    if brief.get("label_face") not in (None, "bold", "plain"):
        errors.append("label_face must be 'bold' or 'plain'.")
    if brief.get("wrap", "repeat") not in MECH_WRAPS:
        errors.append(f"wrap must be one of {list(MECH_WRAPS)}.")
    if brief.get("bond_scale") is not None:
        bs = brief["bond_scale"]
        if not (isinstance(bs, (int, float)) and not isinstance(bs, bool) and 0.6 <= float(bs) <= 2.0):
            errors.append("bond_scale must be a number between 0.6 and 2.0.")
    if brief.get("arrow_head_scale") is not None:
        ahs = brief["arrow_head_scale"]
        if not (isinstance(ahs, (int, float)) and not isinstance(ahs, bool) and 0.4 <= float(ahs) <= 1.8):
            errors.append("arrow_head_scale must be a number between 0.4 and 1.8.")
    if brief.get("lone_pairs") is not None and not isinstance(brief["lone_pairs"], bool):
        errors.append("lone_pairs must be true or false.")
    if brief.get("draw_moves") is not None and not isinstance(brief["draw_moves"], bool):
        errors.append("draw_moves must be true or false.")
    if brief.get("stereo_style") not in (None, *STEREO_STYLES):
        errors.append(f"stereo_style must be one of {list(STEREO_STYLES)}.")
    if "abbreviate" in brief and brief.get("abbreviate") is not None:
        if not isinstance(brief["abbreviate"], list):
            errors.append("abbreviate must be a list of group names, or [] for none.")
        else:
            from ..publication.house_styles import ABBREVIATIONS, resolve_abbreviation
            bad = [g for g in brief["abbreviate"] if resolve_abbreviation(str(g)) is None]
            if bad:
                errors.append(f"abbreviate names unknown groups {bad}; known: {', '.join(ABBREVIATIONS)}")
    errors += figure_house.panel_errors(brief)
    errors += figure_house.electrochemical_cell_errors(brief)
    errors += figure_house.condition_pill_errors(brief)

    species = brief.get("species")
    ids: set[str] = set()
    projection_ids: set[str] = set()
    newman_ids: set[str] = set()
    ts_ids: set[str] = set()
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
        extra = sorted(set(entry) - SPECIES_KEYS)
        if extra:
            errors.append(f"Species {ident}: unknown keys {extra}.")
        given = [key for key in ("smiles", "name", "newman", "conformer") if entry.get(key)]
        if not given or ({"newman", "conformer"} & set(given) and len(given) != 1):
            errors.append(f"Species {ident} needs exactly one source: smiles or a name, newman or conformer.")
        if "newman" in entry:
            projection_ids.add(ident)
            newman_ids.add(ident)
            errors += _newman_errors(ident, entry["newman"])
            if entry.get("orientation"):
                errors.append(f"Species {ident}: orientation is not available for a Newman projection.")
        elif "conformer" in entry:
            projection_ids.add(ident)
            if isinstance(entry["conformer"], dict) and str(entry["conformer"].get("template") or "").strip().lower() == "newman":
                newman_ids.add(ident)
            errors += conformer_runtime.conformer_errors(ident, entry["conformer"])
            if entry.get("clashes"):
                errors.append(f"Species {ident}: clashes need numbered SMILES atoms or a legacy newman projection.")
            if entry.get("orientation"):
                errors.append(f"Species {ident}: orientation is not available for a conformer template.")
        elif entry.get("orientation") is not None:
            ori = entry["orientation"]
            if not R.is_valid_orientation(ori):
                errors.append(
                    f"Species {ident}: orientation must be one of {list(R.ORIENTATIONS)}, "
                    "{'bond': [i, j], 'angle': deg}, {'rotate': deg}, or a 1-3 step list."
                )
        if entry.get("align_to") is not None and not (isinstance(entry["align_to"], str) and entry["align_to"].strip()):
            errors.append(f"Species {ident}: align_to must name another species id.")
        if entry.get("ts_bracket"):
            ts_ids.add(ident)
        errors += figure_house.species_style_errors(entry)
        if entry.get("caption") is not None:
            errors += figure_house.condition_line_errors(entry["caption"], f"Species {ident} caption")
        if entry.get("box") not in (None, False, True):
            box = entry["box"]
            if not isinstance(box, dict) or set(box) - figure_house.BOX_KEYS:
                errors.append(f"Species {ident}: box must be true or {{color?, fill?, style?, rounded?, line_width?}}.")
            else:
                for ck in ("color", "fill"):
                    if box.get(ck) is not None and not (isinstance(box[ck], str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", box[ck])):
                        errors.append(f"Species {ident}: box.{ck} must be a hex colour like #1F4E9E.")
                if box.get("style") not in (None, "solid", "dashed"):
                    errors.append(f"Species {ident}: box.style must be 'solid' or 'dashed'.")
                if box.get("rounded") is not None and not isinstance(box["rounded"], bool):
                    errors.append(f"Species {ident}: box.rounded must be true or false.")
                if box.get("line_width") is not None and not (
                    isinstance(box["line_width"], (int, float)) and not isinstance(box["line_width"], bool)
                    and box["line_width"] > 0
                ):
                    errors.append(f"Species {ident}: box.line_width must be a positive number.")
        errors += figure_house.generic_ring_errors(entry)
        errors += _clash_errors(ident, entry)
        is_proj = "newman" in entry or "conformer" in entry
        if entry.get("stereo_style") not in (None, *STEREO_STYLES):
            errors.append(f"Species {ident}: stereo_style must be one of {list(STEREO_STYLES)}.")
        for list_key in ("explicit_hydrogens", "lone_pairs"):
            val = entry.get(list_key)
            if val is not None:
                if is_proj:
                    errors.append(f"Species {ident}: {list_key} is not available for a projection/conformer.")
                elif not isinstance(val, list) or not all(_is_int(i) and i >= 0 for i in val):
                    errors.append(f"Species {ident}: {list_key} must be a list of non-negative atom indices.")
        sb = entry.get("stretch_bonds")
        if sb is not None:
            if is_proj:
                errors.append(f"Species {ident}: stretch_bonds is not available for a projection/conformer.")
            elif not isinstance(sb, list):
                errors.append(f"Species {ident}: stretch_bonds must be a list of {{atoms: [i, j], scale?: 1.35}}.")
            else:
                for idx_sb, item_sb in enumerate(sb, 1):
                    if isinstance(item_sb, (list, tuple)):
                        pair_sb, sc_sb = item_sb, 1.35
                    elif isinstance(item_sb, dict) and set(item_sb) <= {"atoms", "scale"} and "atoms" in item_sb:
                        pair_sb, sc_sb = item_sb["atoms"], item_sb.get("scale", 1.35)
                    else:
                        errors.append(f"Species {ident}: stretch_bonds[{idx_sb}] must be {{atoms: [i, j], scale?: 1.35}}.")
                        continue
                    if not (isinstance(pair_sb, (list, tuple)) and len(pair_sb) == 2
                            and all(_is_int(x) and x >= 0 for x in pair_sb) and pair_sb[0] != pair_sb[1]):
                        errors.append(f"Species {ident}: stretch_bonds[{idx_sb}].atoms must be two distinct atom indices.")
                    if not (isinstance(sc_sb, (int, float)) and not isinstance(sc_sb, bool) and 0.5 < float(sc_sb) <= 2.5):
                        errors.append(f"Species {ident}: stretch_bonds[{idx_sb}].scale must be in (0.5, 2.5].")
        rb = entry.get("rotate_bonds")
        if rb is not None:
            if is_proj:
                errors.append(f"Species {ident}: rotate_bonds is not available for a projection/conformer.")
            elif not isinstance(rb, list):
                errors.append(f"Species {ident}: rotate_bonds must be a list of [i, j] bond atom pairs.")
            else:
                for idx_rb, pair_rb in enumerate(rb, 1):
                    if not (isinstance(pair_rb, (list, tuple)) and len(pair_rb) == 2
                            and all(_is_int(x) and x >= 0 for x in pair_rb) and pair_rb[0] != pair_rb[1]):
                        errors.append(f"Species {ident}: rotate_bonds[{idx_rb}] must be two distinct atom indices [i, j].")
    errors += figure_house.overlay_errors(brief, ids)

    steps = brief.get("steps")
    if not isinstance(steps, list) or not steps:
        errors.append("steps: give at least one step with substrates, products and moves.")
        steps = []
    produced: dict[str, int] = {}
    for number, step in enumerate(steps, 1):
        if not isinstance(step, dict):
            errors.append(f"Step {number} must be an object.")
            continue
        extra = sorted(set(step) - STEP_KEYS)
        if extra:
            errors.append(f"Step {number}: unknown keys {extra}.")
        for side_txt in ("above", "below"):
            for line in figure_draw._as_list(step.get(side_txt)):
                errors += figure_house.condition_line_errors(line, f"Step {number} {side_txt}")
        step_ts = step.get("ts_bracket")
        if isinstance(step_ts, bool) and step_ts:
            errors.append(f"Step {number}: ts_bracket must name a species id, not true.")
        elif isinstance(step_ts, str):
            ts_ids.add(step_ts)
        elif isinstance(step_ts, (list, tuple)):
            for sid in step_ts:
                ts_ids.add(str(sid))
        members: dict[str, list] = {}
        for side in ("substrates", "products"):
            members[side] = _as_ids(step.get(side))
            if not members[side]:
                errors.append(f"Step {number} needs {side}.")
            for member in members[side]:
                if member not in ids:
                    errors.append(f"Step {number} names {member!r} in {side}, which is not in species.")
        for product in members["products"]:
            if product in produced:
                errors.append(f"Species {product} is produced by step {produced[product]} and step {number}; "
                              "draw a second copy under another id if both are meant.")
            produced.setdefault(product, number)
        if step.get("arrow", "solid") not in MECH_ARROWS:
            errors.append(f"Step {number}: arrow must be one of {list(MECH_ARROWS)}.")
        if step.get("direction") not in (None, *STEP_DIRECTIONS):
            errors.append(f"Step {number}: direction must be one of {list(STEP_DIRECTIONS)}.")
        if step.get("above_arc") is not None:
            arc_spec = step["above_arc"]
            if not isinstance(arc_spec, dict) or set(arc_spec) - {"from", "to"}:
                errors.append(f"Step {number}: above_arc must be {{from?, to?}} with text labels.")
            elif not any(isinstance(arc_spec.get(k), str) and arc_spec[k].strip() for k in ("from", "to")):
                errors.append(f"Step {number}: above_arc needs at least one non-empty 'from' or 'to' label.")
        if step.get("side_arc") is not None:
            sarc = step["side_arc"]
            if not isinstance(sarc, dict) or set(sarc) - {"text", "kind", "side"}:
                errors.append(f"Step {number}: side_arc must be {{text, kind: 'in'|'out', side?: 'left'|'right'}}.")
            else:
                if not (isinstance(sarc.get("text"), str) and sarc["text"].strip()):
                    errors.append(f"Step {number}: side_arc.text must be a non-empty string.")
                if sarc.get("kind", "out") not in ("in", "out"):
                    errors.append(f"Step {number}: side_arc.kind must be 'in' or 'out'.")
                if sarc.get("side", "left") not in ("left", "right"):
                    errors.append(f"Step {number}: side_arc.side must be 'left' or 'right'.")
        if step.get("hover_substrates") is not None:
            hspecs, herrs = _parse_hover_substrates(step.get("hover_substrates"), f"Step {number}")
            errors += herrs
            hsubs = [h["id"] for h in hspecs]
            for hs in hsubs:
                if hs not in members["substrates"]:
                    errors.append(f"Step {number}: hover_substrates item {hs!r} must also appear in substrates.")
            if hsubs and len(hsubs) >= len(members["substrates"]):
                errors.append(f"Step {number}: hover_substrates must leave at least one main substrate on the row.")
        ceq_species_ids: list[str] = []
        if step.get("cross_eq") is not None:
            ceq = step["cross_eq"]
            allowed_ceq = {"from", "to", "from_species", "to_species"}
            if not isinstance(ceq, dict) or set(ceq) - allowed_ceq:
                errors.append(f"Step {number}: cross_eq must be {{from/from_species, to/to_species}}.")
            else:
                has_from_txt = isinstance(ceq.get("from"), str) and bool(ceq["from"].strip())
                has_to_txt = isinstance(ceq.get("to"), str) and bool(ceq["to"].strip())
                from_sp = _as_ids(ceq.get("from_species")) if ceq.get("from_species") is not None else []
                to_sp = _as_ids(ceq.get("to_species")) if ceq.get("to_species") is not None else []
                if not (has_from_txt or from_sp) or not (has_to_txt or to_sp):
                    errors.append(f"Step {number}: cross_eq needs 'from'/'from_species' and 'to'/'to_species'.")
                for sid in from_sp + to_sp:
                    if sid not in ids:
                        errors.append(f"Step {number}: cross_eq species {sid!r} is not listed in species.")
                    else:
                        ceq_species_ids.append(sid)
        moves = step.get("moves")
        conformers = bool(projection_ids & set(members["substrates"] + members["products"]))
        has_ts = bool(ts_ids & set(members["substrates"] + members["products"]))
        has_reagent_arc = bool(step.get("above_arc") or step.get("side_arc") or step.get("cross_eq")
                               or brief.get("electrochemical_cell"))
        if (conformers or has_ts or has_reagent_arc) and moves in (None, []):
            continue  # a change of conformation, projection step, TS-bracket, or reagent-arc/electrochemical step
        if moves in (None, []) and step.get("arrow") in ("resonance", "reversible"):
            continue  # a relationship arrow (resonance, conformer equilibrium), not an electron flow
        if not isinstance(moves, list) or not moves:
            errors.append(f"Step {number} needs moves: list each electron move as from and to "
                          "(an atom number or a bond). A mechanism is never inferred.")
            continue
        allowed_move_subs = list(members["substrates"]) + ceq_species_ids
        for index, move in enumerate(moves, 1):
            errors += _move_errors(number, index, move, allowed_move_subs, ids)
            for side in ("from", "to"):
                end = move.get(side) if isinstance(move, dict) else None
                if isinstance(end, dict) and str(end.get("species")) in newman_ids:
                    errors.append(f"Step {number} move {index} {side}: a Newman projection has no numbered "
                                  "atoms for an arrow; point it at a structure given by smiles, name, or non-Newman conformer.")
    return errors


_NEWMAN_PLACE = re.compile(r"^(front|rear):([0-2])$|^attach:(\d+)$")


def _clash_errors(ident: str, entry: dict) -> list[str]:
    """clashes: [{between: [atom, atom], color?}]; atoms are SMILES atom numbers, or for a
    Newman projection "front:0".."rear:2" and "attach:<atom of the attach SMILES>"."""
    clashes = entry.get("clashes")
    if clashes is None:
        return []
    where = f"Species {ident}: clashes"
    if not isinstance(clashes, list) or not clashes:
        return [f'{where} must list marks, e.g. [{{"between": [1, 9]}}].']
    newman = "newman" in entry
    errors: list[str] = []
    for number, clash in enumerate(clashes, 1):
        at = f"{where}[{number}]"
        if not isinstance(clash, dict) or set(clash) - CLASH_KEYS or "between" not in clash:
            errors.append(f"{at} must be {{between: [atom, atom], color?}}.")
            continue
        pair = clash["between"]
        if not isinstance(pair, list) or len(pair) != 2 or pair[0] == pair[1]:
            errors.append(f"{at}: between names two different atoms.")
            continue
        for ref in pair:
            if newman:
                found = _NEWMAN_PLACE.match(ref) if isinstance(ref, str) else None
                if found is None:
                    errors.append(f'{at}: on a projection an atom is "front:0".."front:2", "rear:0".."rear:2" '
                                  f'or "attach:<n>", not {ref!r}.')
                elif found.group(3) is not None and not entry["newman"].get("attach"):
                    errors.append(f"{at}: {ref} names an attached group the projection does not have.")
            elif not _is_int(ref) or ref < 0:
                errors.append(f"{at}: atoms are numbered from 0 in the species' SMILES, not {ref!r}.")
        color = clash.get("color")
        if color is not None and not (isinstance(color, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", color)):
            errors.append(f"{at}: color must be a hex colour like #FF0000.")
    return errors


def _clash_atom(frag: Any, ref: Any) -> dict:
    """The drawn atom a clash mark names: an atom number of a structure, or a place on a
    projection (a "*" front place is the attached group's root)."""
    if not getattr(frag, "newman", None):
        return frag.atoms[ref]
    found = _NEWMAN_PLACE.match(ref)
    if found.group(3) is not None:
        local = int(found.group(3)) + 1
        for atom in frag.atoms:
            if atom.get("attach_index") == local:
                return atom
        raise KeyError(ref)
    side, place = found.group(1), int(found.group(2))
    from ..templates.conformers import _substituent

    labels = [_substituent(entry)[0] for entry in frag.newman[side]]
    if labels[place] == "*":
        return next(a for a in frag.atoms if a.get("role") == "attached_root")
    drawn = [a for a in frag.atoms if a.get("role") == f"{side}_substituent"]
    return drawn[place - sum(1 for label in labels[:place] if label == "*")]


def _newman_errors(ident: str, spec: Any) -> list[str]:
    if not isinstance(spec, dict):
        return [f"Species {ident}: newman must be an object with front and rear substituents."]
    if "template" in spec:
        errors = [f"Species {ident}: newman does not accept a template key; use conformer for a unified template."]
    else:
        errors = [error.replace("conformer", "newman")
                  for error in conformer_runtime.conformer_errors(ident, {"template": "newman", **spec})]
    errors += _attach_errors(ident, spec)
    return errors


def _attach_errors(ident: str, spec: dict) -> list[str]:
    """attach bonds the front carbon to the rest of the molecule, in place of the front "*"."""
    from ..templates.conformers import _substituent

    def labels(side):
        values = spec.get(side) if isinstance(spec.get(side), list) else []
        out = []
        for entry in values:
            try:
                out.append(_substituent(entry)[0])
            except (TypeError, ValueError):
                pass
        return out

    front, rear = labels("front"), labels("rear")
    attach = spec.get("attach")
    where = f"Species {ident}: newman attach"
    if attach is None:
        return [f'{where} is missing: a front substituent "*" stands for an attached group '
                '({"smiles": "O=C([*])c1ccccc1"}).'] if "*" in front else []
    errors = []
    if not isinstance(attach, dict) or set(attach) != {"smiles"} or not isinstance(attach.get("smiles"), str):
        errors.append(f'{where} must be {{"smiles": "..."}}, the group with [*] where it meets the front carbon.')
    elif attach["smiles"].count("*") != 1:
        errors.append(f"{where} smiles must hold exactly one [*], where the group meets the front carbon.")
    if front.count("*") != 1:
        errors.append(f'{where} replaces exactly one front substituent, written "*".')
    if "*" in rear:
        errors.append(f'{where} meets the front carbon only; write the rear substituents out.')
    return errors


def _attach_group(smiles: str) -> dict:
    return conformer_runtime.attach_group(smiles)


def _projection(spec: dict, cx: float = 0.0, cy: float = 0.0) -> dict:
    return conformer_runtime.drawing({"template": "newman", **spec}, cx, cy)


def _newman_frag(ident: str, spec: dict, label: str | None) -> Any:
    return conformer_runtime.fragment(ident, {"template": "newman", **spec}, label)


def _newman_receipt(frag: Any, fragment: ET.Element, renumber: dict[str, str]) -> None:
    conformer_runtime._receipt(frag, fragment, renumber)


def _newman_xml(frag: Any, next_id) -> list[str]:
    return conformer_runtime.xml(frag, next_id)


def _newman_inventory(spec: dict) -> list[str]:
    return conformer_runtime.inventory({"template": "newman", **spec})


def _as_ids(value: Any) -> list[str]:
    return [str(i) for i in figure_draw._as_list(value)]


def _parse_hover_substrates(value: Any, where: str = "hover_substrates") -> tuple[list[dict], list[str]]:
    """Parse hover_substrates entries: either bare species-id strings or {id, side?, dist?} dicts."""
    specs: list[dict] = []
    errors: list[str] = []
    items = value if isinstance(value, (list, tuple)) else ([value] if value is not None else [])
    for idx, entry in enumerate(items, 1):
        if isinstance(entry, str) and entry.strip():
            specs.append({"id": entry.strip(), "side": None, "dist": None})
        elif isinstance(entry, dict):
            extra = sorted(set(entry) - {"id", "side", "dist"})
            if extra:
                errors.append(f"{where}: hover_substrates[{idx}] has unknown keys {extra}.")
            sp_id = entry.get("id")
            if not (isinstance(sp_id, str) and sp_id.strip()):
                errors.append(f"{where}: hover_substrates[{idx}] needs a species 'id'.")
                continue
            side = entry.get("side")
            if side is not None and side not in HOVER_SIDES:
                errors.append(f"{where}: hover_substrates[{idx}].side must be one of {sorted(HOVER_SIDES)}.")
                side = None
            dist = entry.get("dist")
            if dist is not None and not (isinstance(dist, (int, float)) and not isinstance(dist, bool) and 1.5 <= float(dist) <= 5.5):
                errors.append(f"{where}: hover_substrates[{idx}].dist must be a bond multiplier in [1.5, 5.5].")
                dist = None
            specs.append({"id": sp_id.strip(), "side": side, "dist": float(dist) if dist is not None else None})
        else:
            errors.append(f"{where}: hover_substrates[{idx}] must be a species id or {{id, side?, dist?}}.")
    return specs, errors


def _move_errors(number: int, index: int, move: Any, substrates: list[str], ids: set[str]) -> list[str]:
    where = f"Step {number} move {index}"
    if not isinstance(move, dict):
        return [f"{where} must be an object with from and to."]
    errors: list[str] = []
    extra = sorted(set(move) - MOVE_KEYS)
    if extra:
        errors.append(f"{where}: unknown keys {extra}.")
    if move.get("electrons", 2) not in (1, 2) or isinstance(move.get("electrons"), bool):
        errors.append(f"{where}: electrons must be 1 or 2.")
    if "color" in move and not (isinstance(move["color"], str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", move["color"])):
        errors.append(f"{where}: color must be a hex colour like #2E7D32.")
    if move.get("side") not in (None, *MOVE_SIDES):
        errors.append(f"{where}: side must be one of {list(MOVE_SIDES)}.")
    if "bulge" in move:
        bv = move["bulge"]
        if isinstance(bv, bool) or not isinstance(bv, (int, float)) or not (0.2 <= float(bv) <= 2.5):
            errors.append(f"{where}: bulge must be a number between 0.2 and 2.5.")
    if "head_scale" in move:
        hv = move["head_scale"]
        if isinstance(hv, bool) or not isinstance(hv, (int, float)) or not (0.4 <= float(hv) <= 2.0):
            errors.append(f"{where}: head_scale must be a number between 0.4 and 2.0.")
    for side in ("from", "to"):
        errors += _end_errors(f"{where} {side}", move.get(side), ids)
        end = move.get(side)
        if isinstance(end, dict) and end.get("species") in ids and end["species"] not in substrates:
            errors.append(f"{where} {side}: species {end['species']!r} is not one of the step's substrates; "
                          "electrons move within the species that react.")
    if not errors and _end_key(move["from"]) == _end_key(move["to"]):
        errors.append(f"{where}: the arrow starts and ends on the same atom or bond.")
    return errors


def _end_key(end: dict) -> tuple:
    if end.get("atom") is not None:
        return (end["species"], "atom", end["atom"])
    return (end["species"], "bond", tuple(sorted(end["bond"])))


def _index_errors(
    brief: dict,
    mols: dict[str, Any],
    conformers: dict[str, dict[str, Any]] | None = None,
) -> list[str]:
    """Atom and bond numbers must exist in the grounded structures."""
    conformers = conformers or {}
    errors: list[str] = []
    for entry in brief["species"]:
        ident = str(entry["id"])
        if ident in mols:
            mol_sp = mols[ident]
            n_atoms = mol_sp.GetNumAtoms()
            for list_key in ("explicit_hydrogens", "lone_pairs"):
                for idx_a in entry.get(list_key) or []:
                    if idx_a >= n_atoms:
                        errors.append(f"Species {ident}: {list_key} atom {idx_a} does not exist ({n_atoms} atoms, numbered from 0).")
            for idx_sb, item_sb in enumerate(entry.get("stretch_bonds") or [], 1):
                pair_sb = item_sb if isinstance(item_sb, (list, tuple)) else item_sb["atoms"]
                i_sb, j_sb = pair_sb
                if max(i_sb, j_sb) >= n_atoms or mol_sp.GetBondBetweenAtoms(i_sb, j_sb) is None:
                    errors.append(f"Species {ident}: stretch_bonds[{idx_sb}] bond {[i_sb, j_sb]} does not exist.")
            for idx_rb, pair_rb in enumerate(entry.get("rotate_bonds") or [], 1):
                i_rb, j_rb = pair_rb
                if max(i_rb, j_rb) >= n_atoms or mol_sp.GetBondBetweenAtoms(i_rb, j_rb) is None:
                    errors.append(f"Species {ident}: rotate_bonds[{idx_rb}] bond {[i_rb, j_rb]} does not exist.")
        for number, clash in enumerate(entry.get("clashes") or [], 1):
            for ref in clash["between"]:
                where = f"Species {entry['id']}: clashes[{number}]"
                if "newman" not in entry:
                    count = mols[str(entry["id"])].GetNumAtoms()
                    if ref >= count:
                        errors.append(f"{where}: atom {ref} does not exist ({count} atoms, numbered from 0).")
                elif ref.startswith("attach:"):
                    group = _attach_group(entry["newman"]["attach"]["smiles"])
                    if int(ref.split(":")[1]) + 1 not in {a["index"] for a in group["atoms"]}:
                        errors.append(f"{where}: {ref} is not an atom of the attached group "
                                      "(its [*] is the front carbon).")
    for number, step in enumerate(brief["steps"], 1):
        for index, move in enumerate(step.get("moves") or [], 1):
            for side in ("from", "to"):
                end = move[side]
                sp_id = end["species"]
                where = f"Step {number} move {index} {side}"
                if sp_id in mols:
                    mol = mols[sp_id]
                    if end.get("atom") is not None:
                        if end["atom"] >= mol.GetNumAtoms():
                            errors.append(f"{where}: atom {end['atom']} does not exist in {sp_id} "
                                          f"({mol.GetNumAtoms()} atoms, numbered from 0).")
                    else:
                        i, j = end["bond"]
                        if max(i, j) >= mol.GetNumAtoms() or mol.GetBondBetweenAtoms(i, j) is None:
                            errors.append(f"{where}: bond {[i, j]} does not exist in {sp_id}.")
                elif sp_id in conformers:
                    drawn = conformers[sp_id]
                    atoms_c = drawn["atoms"]
                    idx_map = {int(a["index"]): k for k, a in enumerate(atoms_c)}
                    bond_pairs = {
                        tuple(sorted((idx_map[int(b["atom1"])], idx_map[int(b["atom2"])])))
                        for b in drawn["bonds"]
                        if int(b["atom1"]) in idx_map and int(b["atom2"]) in idx_map
                    }
                    if end.get("atom") is not None:
                        if end["atom"] >= len(atoms_c):
                            errors.append(f"{where}: atom {end['atom']} does not exist in conformer {sp_id} "
                                          f"({len(atoms_c)} atoms, numbered from 0).")
                    else:
                        i, j = end["bond"]
                        if max(i, j) >= len(atoms_c) or tuple(sorted((i, j))) not in bond_pairs:
                            errors.append(f"{where}: bond {[i, j]} does not exist in conformer {sp_id}.")
    return errors


# ---------------------------------------------------------------------------
# Move checks (reported, never blocking)
# ---------------------------------------------------------------------------

def _describe(end: dict, mol: Any, conformer: dict[str, Any] | None = None) -> str:
    if end.get("atom") is not None:
        if mol is not None:
            sym = mol.GetAtomWithIdx(end["atom"]).GetSymbol()
        elif conformer is not None:
            sym = str(conformer["atoms"][end["atom"]].get("symbol", "C"))
        else:
            sym = "?"
        return f"{end['species']} atom {end['atom']} ({sym})"
    i, j = end["bond"]
    return f"{end['species']} bond {i}-{j}"


def _lone_pairs(atom) -> int:
    outer = Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum())
    nonbonding = outer - atom.GetFormalCharge() - atom.GetTotalValence() - atom.GetNumRadicalElectrons()
    return max(nonbonding // 2, 0)


def _move_checks(move: dict, mol: Any) -> list[str]:
    checks: list[str] = []
    if mol is None:
        return checks
    source = move["from"]
    if source.get("atom") is None:
        return checks
    atom = mol.GetAtomWithIdx(source["atom"])
    name = _describe(source, mol)
    if move.get("electrons", 2) == 2:
        if atom.GetFormalCharge() >= 0 and _lone_pairs(atom) == 0:
            checks.append(f"{name} has no lone pair or negative charge to donate; "
                          "start the arrow on a bond or on an atom that has one.")
    elif atom.GetNumRadicalElectrons() == 0 and atom.GetFormalCharge() >= 0 and _lone_pairs(atom) == 0:
        checks.append(f"{name} has no unpaired electron or lone pair for a one-electron arrow.")
    return checks


# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------

@dataclass
class _Inst:
    uid: int
    species: str
    frag: Any
    row: int = 0


@dataclass
class _Drawing:
    cdxml: Any
    lint_cdxml: Any
    rows: list
    curves: list
    atoms: list
    bonds: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    marks: list = field(default_factory=list)
    text_boxes: list = field(default_factory=list)


def _reach(atom: dict) -> float:
    plain = atom.get("symbol", "C") == "C" and not atom.get("charge") and not atom.get("isotope")
    return CARBON_REACH if plain else LABEL_REACH


def _recompute_bbox(frag: Any) -> tuple[float, float, float, float]:
    """Compute fragment bounding box using post-abbreviation visible atoms + label extents when known."""
    vis_atoms = getattr(frag, "_vis_atoms", None)
    if vis_atoms:
        vis_labels = getattr(frag, "_vis_labels", {})
        xs: list[float] = []
        ys: list[float] = []
        for idx in vis_atoms:
            a = frag.atoms[idx]
            ax, ay = a["x"], a["y"]
            dx_l, dx_r, dy_u, dy_d = vis_labels.get(idx, (0.0, 0.0, 0.0, 0.0))
            xs.extend([ax - dx_l, ax + dx_r])
            ys.extend([ay - dy_u, ay + dy_d])
        if xs and ys:
            frag.bbox = (min(xs), min(ys), max(xs), max(ys))
            frag.cx, frag.cy = R._bbox_center(frag.bbox)
            return frag.bbox
    frag.bbox = R._fragment_bbox(frag.atoms)
    frag.cx, frag.cy = R._bbox_center(frag.bbox)
    return frag.bbox


def _snap_visible_hex_grid(frag: Any, vis_set: set[int], mol: Any = None, *, skip_snap: bool = False) -> None:
    """Snap slightly tilted hexagonal-grid molecules (alkane chains or fused aryl rings tilted by
    RDKit PCA) back onto ChemDraw's exact ±30°/±90° or 0°/±60°/±120° hexagonal grid via a small
    rigid-body rotation. Skipped when the species pinned an explicit angle or aligned to a reference."""
    if skip_snap or not getattr(frag, "atoms", None) or not getattr(frag, "bonds", None):
        return
    idx_by_atom = {a["index"]: k for k, a in enumerate(frag.atoms)}

    def _fit_pairs(pairs: list[tuple[int, int]], max_deg: float, *, allow_zero_grid: bool = True) -> float | None:
        sum_c = sum_s = 0.0
        count = 0
        for i, j in pairs:
            dx = frag.atoms[j]["x"] - frag.atoms[i]["x"]
            dy = frag.atoms[j]["y"] - frag.atoms[i]["y"]
            if math.hypot(dx, dy) < 1e-3:
                continue
            theta = math.atan2(dy, dx)
            sum_c += math.cos(6.0 * theta)
            sum_s += math.sin(6.0 * theta)
            count += 1
        if count < 2:
            return None
        if math.hypot(sum_c, sum_s) / count < 0.85:
            return None
        phi = math.atan2(sum_s, sum_c)
        # Standard ChemDraw ±30°/±90° hexagonal grid satisfies 6 * theta ≡ pi (mod 2*pi);
        # horizontal sawhorse 0°/±60°/±120° grid satisfies 6 * theta ≡ 0 (mod 2*pi).
        d_phi_30 = (math.pi - phi + math.pi) % (2.0 * math.pi) - math.pi
        if allow_zero_grid:
            d_phi_0 = (-phi + math.pi) % (2.0 * math.pi) - math.pi
            d_phi = d_phi_0 if abs(d_phi_0) < abs(d_phi_30) else d_phi_30
        else:
            d_phi = d_phi_30
        d_theta = d_phi / 6.0
        if math.radians(0.4) < abs(d_theta) <= math.radians(max_deg):
            return d_theta
        return None

    all_vis_pairs = [
        (i, j)
        for b in frag.bonds
        for i, j in ((idx_by_atom.get(b.get("atom1")), idx_by_atom.get(b.get("atom2"))),)
        if i is not None and j is not None and i in vis_set and j in vis_set
    ]
    d_theta = _fit_pairs(all_vis_pairs, 15.0, allow_zero_grid=True)
    if d_theta is None and mol is not None:
        # Fallback for polycyclic scaffolds (e.g. norbornane-fused benzo-heterocycles): snap any
        # visible 6-membered aromatic ring onto the standard upright ChemDraw benzene orientation.
        arom_pairs: list[tuple[int, int]] = []
        for ring in mol.GetRingInfo().AtomRings():
            if len(ring) == 6 and all(idx in vis_set and mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
                for k in range(6):
                    arom_pairs.append((ring[k], ring[(k + 1) % 6]))
        if arom_pairs:
            d_theta = _fit_pairs(arom_pairs, 20.0, allow_zero_grid=False)
    if d_theta is None:
        return
    cx, cy = frag.cx, frag.cy
    cos_a, sin_a = math.cos(d_theta), math.sin(d_theta)
    for a in frag.atoms:
        dx, dy = a["x"] - cx, a["y"] - cy
        a["x"] = cx + dx * cos_a - dy * sin_a
        a["y"] = cy + dx * sin_a + dy * cos_a


def _regularize_fused_bicyclo221(frag: Any, mol: Any) -> None:
    """Replace RDKit's pinched 36-deg bridged bicyclo[2.2.1]heptane depiction on a fused ring
    with ChemDraw's crisp hexagonal-grid perspective norbornane geometry."""
    if mol is None or not getattr(frag, "atoms", None):
        return
    ri = mol.GetRingInfo()
    rings5 = [set(r) for r in ri.AtomRings() if len(r) == 5]
    all_rings = [set(r) for r in ri.AtomRings()]
    if len(rings5) < 2:
        return
    seen: set[frozenset[int]] = set()
    for i in range(len(rings5)):
        for j in range(i + 1, len(rings5)):
            shared = rings5[i] & rings5[j]
            if len(shared) != 3:
                continue
            union = rings5[i] | rings5[j]
            if len(union) != 7 or frozenset(union) in seen:
                continue
            # Identify the 1-atom methano bridge (degree 2 inside union) and 2 bridgeheads (degree 3 inside union)
            c7_cands = [a for a in shared if sum(1 for nb in mol.GetAtomWithIdx(a).GetNeighbors() if nb.GetIdx() in union) == 2]
            bhs = [a for a in shared if a not in c7_cands]
            if len(c7_cands) != 1 or len(bhs) != 2:
                continue
            c7 = c7_cands[0]
            # The two 2-atom bridges are rings5[i] - shared and rings5[j] - shared
            br_a = list(rings5[i] - shared)
            br_b = list(rings5[j] - shared)
            if len(br_a) != 2 or len(br_b) != 2:
                continue
            # Check which 2-atom bridge is fused to an external ring (not contained in union)
            ext_rings = [r for r in all_rings if not (r <= union)]
            a_fused = any(set(br_a) <= r for r in ext_rings)
            b_fused = any(set(br_b) <= r for r in ext_rings)
            if a_fused == b_fused:
                continue  # need exactly one fused 2-atom bridge and one free 2-atom bridge
            fused_br = br_a if a_fused else br_b
            free_br = br_b if a_fused else br_a
            # Order (f1, f2), (bh1, bh2), (b1, b2) so bh1 connects to f1 & b1, bh2 connects to f2 & b2
            f1, f2 = fused_br[0], fused_br[1]
            f1_nbs = {nb.GetIdx() for nb in mol.GetAtomWithIdx(f1).GetNeighbors()}
            bh1 = bhs[0] if bhs[0] in f1_nbs else bhs[1]
            bh2 = bhs[1] if bh1 == bhs[0] else bhs[0]
            bh1_nbs = {nb.GetIdx() for nb in mol.GetAtomWithIdx(bh1).GetNeighbors()}
            b1 = free_br[0] if free_br[0] in bh1_nbs else free_br[1]
            b2 = free_br[1] if b1 == free_br[0] else free_br[0]
            # Verify no external substituents on bh1, bh2, b1, b2, c7
            if any(nb.GetIdx() not in union for a in (bh1, bh2, b1, b2, c7) for nb in mol.GetAtomWithIdx(a).GetNeighbors()):
                continue
            seen.add(frozenset(union))

            x1, y1 = frag.atoms[f1]["x"], frag.atoms[f1]["y"]
            x2, y2 = frag.atoms[f2]["x"], frag.atoms[f2]["y"]
            dx, dy = x2 - x1, y2 - y1
            blen = math.hypot(dx, dy)
            if blen < 1e-3:
                continue
            ux, uy = dx / blen, dy / blen
            # Outward normal pointing toward existing cage centroid
            nx, ny = -uy, ux
            cage_cx = sum(frag.atoms[a]["x"] for a in (bh1, bh2, b1, b2, c7)) / 5.0
            cage_cy = sum(frag.atoms[a]["y"] for a in (bh1, bh2, b1, b2, c7)) / 5.0
            mid_x, mid_y = (x1 + x2) / 2.0, (y1 + y2) / 2.0
            if (cage_cx - mid_x) * nx + (cage_cy - mid_y) * ny < 0:
                nx, ny = -nx, -ny

            def _put(idx: int, s_u: float, s_n: float) -> None:
                frag.atoms[idx]["x"] = x1 + (s_u * ux + s_n * nx) * blen
                frag.atoms[idx]["y"] = y1 + (s_u * uy + s_n * ny) * blen

            # Exact hexagonal-grid 2-carbon bridge (every outer bond = 1.000 * blen) + textbook ~126° perspective C7 roof
            _put(bh1, -0.500, 0.866)
            _put(bh2, 1.500, 0.866)
            _put(b1, 0.000, 1.732)
            _put(b2, 1.000, 1.732)
            _put(c7, 0.500, 1.380)


def _apply_rotate_bonds(frag: Any, rotate_specs: list) -> None:
    """Perform an exact 180-degree 3D dihedral rotation of the j-side half around each acyclic bond [i, j].

    Geometrically reflects the j-side connected component across the 2D axis i -> j and swaps
    wedge <-> hash stereo display (and Left <-> Right double_pos) on j-side bonds so every
    stereocenter preserves its exact CIP (R/S) configuration.
    """
    if not rotate_specs or not getattr(frag, "atoms", None) or not getattr(frag, "bonds", None):
        return
    idx_map = {a["index"]: k for k, a in enumerate(frag.atoms)}
    swap_cfg = {1: 6, 6: 1}
    swap_side = {"Left": "Right", "Right": "Left"}
    for pair in rotate_specs:
        i, j = int(pair[0]), int(pair[1])
        if not (0 <= i < len(frag.atoms) and 0 <= j < len(frag.atoms)):
            continue
        adj: dict[int, list[int]] = {k: [] for k in range(len(frag.atoms))}
        for b in frag.bonds:
            u = idx_map.get(b.get("atom1"))
            v = idx_map.get(b.get("atom2"))
            if u is None or v is None or (u == i and v == j) or (u == j and v == i):
                continue
            adj[u].append(v)
            adj[v].append(u)
        side_j: set[int] = {j}
        stack = [j]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb not in side_j:
                    side_j.add(nb)
                    stack.append(nb)
        if i in side_j:
            # Ring bond: never reflect a ring
            continue
        xi, yi = frag.atoms[i]["x"], frag.atoms[i]["y"]
        xj, yj = frag.atoms[j]["x"], frag.atoms[j]["y"]
        dx, dy = xj - xi, yj - yi
        l2 = dx * dx + dy * dy
        if l2 < 1e-9:
            continue
        ux, uy = dx / math.sqrt(l2), dy / math.sqrt(l2)
        for k in side_j:
            if k == j:
                continue
            rx, ry = frag.atoms[k]["x"] - xi, frag.atoms[k]["y"] - yi
            proj = rx * ux + ry * uy
            px, py = xi + proj * ux, yi + proj * uy
            frag.atoms[k]["x"] = 2.0 * px - frag.atoms[k]["x"]
            frag.atoms[k]["y"] = 2.0 * py - frag.atoms[k]["y"]
        for b in frag.bonds:
            u = idx_map.get(b.get("atom1"))
            v = idx_map.get(b.get("atom2"))
            if u in side_j and v in side_j:
                b["cfg"] = swap_cfg.get(b.get("cfg"), b.get("cfg"))
                if b.get("double_pos") in swap_side:
                    b["double_pos"] = swap_side[b["double_pos"]]


def _apply_stretch_bonds(frag: Any, stretch_specs: list) -> None:
    """Elongate acyclic core bond(s) by translating the two disconnected halves along i -> j."""
    if not stretch_specs or not getattr(frag, "atoms", None) or not getattr(frag, "bonds", None):
        return
    idx_map = {a["index"]: k for k, a in enumerate(frag.atoms)}
    for spec in stretch_specs:
        pair = spec if isinstance(spec, (list, tuple)) else spec["atoms"]
        scale = 1.35 if isinstance(spec, (list, tuple)) else float(spec.get("scale", 1.35))
        i, j = int(pair[0]), int(pair[1])
        if not (0 <= i < len(frag.atoms) and 0 <= j < len(frag.atoms)) or abs(scale - 1.0) < 1e-6:
            continue
        adj: dict[int, list[int]] = {k: [] for k in range(len(frag.atoms))}
        for b in frag.bonds:
            u = idx_map.get(b.get("atom1"))
            v = idx_map.get(b.get("atom2"))
            if u is None or v is None:
                continue
            if (u == i and v == j) or (u == j and v == i):
                continue
            adj[u].append(v)
            adj[v].append(u)
        side_j: set[int] = {j}
        stack = [j]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb not in side_j:
                    side_j.add(nb)
                    stack.append(nb)
        if i in side_j:
            # Ring bond: never distort ring geometry
            continue
        dx = frag.atoms[j]["x"] - frag.atoms[i]["x"]
        dy = frag.atoms[j]["y"] - frag.atoms[i]["y"]
        half_shift = (scale - 1.0) * 0.5
        sx, sy = dx * half_shift, dy * half_shift
        for k, a in enumerate(frag.atoms):
            if k in side_j:
                a["x"] += sx
                a["y"] += sy
            else:
                a["x"] -= sx
                a["y"] -= sy


def _reposition_explicit_hs(frag: Any, explicit_hs: tuple[int, ...]) -> None:
    """After post-abbreviation footprint, bond rotation, and stretching, place each single explicit H
    on a multi-gap stereocenter into the cleanest visible open gap (avoiding visible non-neighbor
    atoms, printed abbreviation boxes, and visible bonds) while preserving exact wedge/hash stereo."""
    if not explicit_hs or not getattr(frag, "atoms", None) or not getattr(frag, "bonds", None):
        return
    vis = _vis_atom_set(frag)
    vis_labels = getattr(frag, "_vis_labels", None) or {}
    idx_map = {a["index"]: k for k, a in enumerate(frag.atoms)}
    adj: dict[int, list[int]] = {k: [] for k in range(len(frag.atoms))}
    vis_bonds: list[tuple[int, int]] = []
    for b in frag.bonds:
        u = idx_map.get(b.get("atom1"))
        v = idx_map.get(b.get("atom2"))
        if u is None or v is None:
            continue
        adj[u].append(v)
        adj[v].append(u)
        if u in vis and v in vis:
            vis_bonds.append((u, v))
    vis_heavy = [i for i in vis if frag.atoms[i].get("symbol") != "H"]
    if not vis_heavy:
        return
    mol_cx = sum(frag.atoms[i]["x"] for i in vis_heavy) / len(vis_heavy)
    mol_cy = sum(frag.atoms[i]["y"] for i in vis_heavy) / len(vis_heavy)

    for p_idx in explicit_hs:
        if p_idx not in vis or not (0 <= p_idx < len(frag.atoms)):
            continue
        h_nbs = [nb for nb in adj[p_idx] if nb in vis and frag.atoms[nb].get("symbol") == "H"]
        heavy_nbs = [nb for nb in adj[p_idx] if nb in vis and frag.atoms[nb].get("symbol") != "H"]
        if len(h_nbs) != 1 or len(heavy_nbs) < 3:
            continue
        h_idx = h_nbs[0]
        px, py = frag.atoms[p_idx]["x"], frag.atoms[p_idx]["y"]
        blen = math.hypot(frag.atoms[h_idx]["x"] - px, frag.atoms[h_idx]["y"] - py)
        if blen < 2.0:
            continue
        angs = sorted(math.atan2(frag.atoms[nb]["y"] - py, frag.atoms[nb]["x"] - px) for nb in heavy_nbs)
        gaps = []
        for k in range(len(angs)):
            a0 = angs[k]
            a1 = angs[(k + 1) % len(angs)] + (2.0 * math.pi if k + 1 == len(angs) else 0.0)
            gaps.append((a0, a1 - a0))
        max_gap = max(g[1] for g in gaps)
        cand_gaps = [g for g in gaps if g[1] >= max_gap * 0.85]
        if len(cand_gaps) < 2:
            continue

        skip_atoms = {p_idx, h_idx} | set(heavy_nbs)
        best_ang = None
        best_score = -1e9
        for g_start, g_span in cand_gaps:
            ang = g_start + g_span * 0.5
            hx, hy = px + blen * math.cos(ang), py + blen * math.sin(ang)
            min_atom_d = 999.0
            repulsion = 0.0
            for oi in vis:
                if oi in skip_atoms:
                    continue
                ox, oy = frag.atoms[oi]["x"], frag.atoms[oi]["y"]
                dl, dr, du, dd = vis_labels.get(oi, (0.0, 0.0, 0.0, 0.0))
                d_box = _pt_box_dist(hx, hy, (ox - dl, oy - du, ox + dr, oy + dd))
                if d_box < min_atom_d:
                    min_atom_d = d_box
                repulsion += 1.0 / (max(d_box, 2.0) ** 2)
            min_bond_d = 999.0
            for u, v in vis_bonds:
                if u in (p_idx, h_idx) or v in (p_idx, h_idx):
                    continue
                d_b = _segment_distance((px, py), (hx, hy),
                                        (frag.atoms[u]["x"], frag.atoms[u]["y"]),
                                        (frag.atoms[v]["x"], frag.atoms[v]["y"]))
                if d_b < min_bond_d:
                    min_bond_d = d_b
            outward = math.hypot(hx - mol_cx, hy - mol_cy) * 0.08
            score = min(min_atom_d, 28.0) + min(min_bond_d, 20.0) * 0.8 - 180.0 * repulsion + outward
            if score > best_score:
                best_score = score
                best_ang = ang
        if best_ang is not None:
            frag.atoms[h_idx]["x"] = px + blen * math.cos(best_ang)
            frag.atoms[h_idx]["y"] = py + blen * math.sin(best_ang)


def _cip_from_frag(frag: Any) -> dict[int, str] | None:
    """Compute exact RDKit 2D CIP codes (atom_idx -> 'R'|'S') directly from ``frag.atoms`` and
    ``frag.bonds`` (2D coordinates + wedge/hash cfg) so perspective dual-wedge upgrades never invert
    or blur any stereocenter."""
    atoms = getattr(frag, "atoms", None) or []
    bonds = getattr(frag, "bonds", None) or []
    if not atoms or not bonds:
        return None
    from rdkit.Geometry import Point3D
    rw = Chem.RWMol()
    idx_map = {a["index"]: k for k, a in enumerate(atoms)}
    pt = Chem.GetPeriodicTable()
    for a in atoms:
        sym = str(a.get("symbol") or "C")
        try:
            anum = pt.GetAtomicNumber(sym)
        except Exception:
            return None
        ra = Chem.Atom(anum)
        if a.get("charge"):
            ra.SetFormalCharge(int(a["charge"]))
        if a.get("radical"):
            ra.SetNumRadicalElectrons(int(a["radical"]))
        rw.AddAtom(ra)
    bt_map = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    for b in bonds:
        u = idx_map.get(b.get("atom1"))
        v = idx_map.get(b.get("atom2"))
        if u is None or v is None or u == v:
            continue
        rw.AddBond(u, v, bt_map.get(int(b.get("order", 1)), Chem.BondType.SINGLE))
        rb = rw.GetBondBetweenAtoms(u, v)
        cfg = b.get("cfg", 0)
        if cfg == 1:
            rb.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif cfg == 6:
            rb.SetBondDir(Chem.BondDir.BEGINDASH)
    try:
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
        conf = Chem.Conformer(mol.GetNumAtoms())
        for k, a in enumerate(atoms):
            conf.SetAtomPosition(k, Point3D(float(a["x"]), -float(a["y"]), 0.0))
        mol.AddConformer(conf, assignId=True)
        Chem.AssignChiralTypesFromBondDirs(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        return {a.GetIdx(): a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}
    except Exception:
        return None


def _apply_perspective_stereo(frag: Any, moving_bonds: set[tuple[int, int]] | None = None) -> None:
    """Upgrade each sp3 stereocenter carrying a single wedge/hash bond to a journal-style
    side-on perspective dual-wedge pair (WedgeBegin + WedgedHashBegin), keeping ring bonds,
    chiral-backbone bonds, and electron-moving bonds in-plane, and verifying every upgrade with
    RDKit 2D CIP perception so stereochemistry and roundtrip readback stay 100% identical."""
    base_cip = _cip_from_frag(frag)
    if not base_cip:
        return
    atoms = frag.atoms
    bonds = frag.bonds
    vis = _vis_atom_set(frag)
    idx_map = {a["index"]: k for k, a in enumerate(atoms)}
    ring_bonds = set(_frag_ring_sides(frag).keys())
    chiral_set = set(base_cip.keys())
    moving = {(min(i, j), max(i, j)) for i, j in (moving_bonds or set())}
    moving_atoms = {i for pair in moving for i in pair}

    # Pre-index visible bonds by atom
    inc: dict[int, list[dict]] = {k: [] for k in range(len(atoms))}
    for b in bonds:
        u = idx_map.get(b.get("atom1"))
        v = idx_map.get(b.get("atom2"))
        if u is None or v is None or u not in vis or v not in vis:
            continue
        inc[u].append(b)
        inc[v].append(b)

    for p_idx in sorted(chiral_set):
        if p_idx not in vis:
            continue
        p_bonds = inc.get(p_idx) or []
        stereo_bs = [b for b in p_bonds if b.get("cfg") in (1, 6)]
        planar_bs = [b for b in p_bonds if b.get("cfg") not in (1, 6)]
        if len(stereo_bs) != 1 or len(planar_bs) < 2:
            continue
        b_st = stereo_bs[0]
        cfg_st = int(b_st["cfg"])
        opp_cfg = 6 if cfg_st == 1 else 1
        st_u = idx_map[b_st["atom1"]]
        st_v = idx_map[b_st["atom2"]]
        st_nb = st_v if st_u == p_idx else st_u
        px, py = atoms[p_idx]["x"], atoms[p_idx]["y"]
        ang_st = math.atan2(atoms[st_nb]["y"] - py, atoms[st_nb]["x"] - px)

        # Rank candidate partner bonds: never touch ring, chiral-chiral backbone, double, or moving bonds.
        # Prefer carbon substituents (PhCO, PMP) over heteroatom reacting groups (I, OTs), and prefer
        # substituents angularly adjacent to the existing wedge/hash bond (true front/back pair).
        cands: list[tuple[tuple, dict, int]] = []
        for b in planar_bs:
            if int(b.get("order", 1)) != 1:
                continue
            u, v = idx_map[b["atom1"]], idx_map[b["atom2"]]
            nb = v if u == p_idx else u
            pair = (min(u, v), max(u, v))
            if pair in ring_bonds or pair in moving or nb in chiral_set:
                continue
            ang_nb = math.atan2(atoms[nb]["y"] - py, atoms[nb]["x"] - px)
            da = abs((ang_nb - ang_st + math.pi) % (2.0 * math.pi) - math.pi)
            is_non_carbon = 0 if atoms[nb].get("symbol", "C") == "C" else 1
            nb_active = 1 if (nb in moving_atoms or any(int(ob.get("order", 1)) >= 2 for ob in inc.get(nb, []))) else 0
            cands.append(((nb_active, is_non_carbon, da), b, nb))
        cands.sort(key=lambda item: item[0])

        placed_pair = False
        for _, b_p, nb in cands:
            saved = (b_p["atom1"], b_p["atom2"], b_p.get("cfg"))
            b_p["atom1"] = atoms[p_idx]["index"]
            b_p["atom2"] = atoms[nb]["index"]
            b_p["cfg"] = opp_cfg
            if _cip_from_frag(frag) == base_cip:
                placed_pair = True
                break
            b_p["atom1"], b_p["atom2"], old_cfg = saved
            if old_cfg is None:
                b_p.pop("cfg", None)
            else:
                b_p["cfg"] = old_cfg

        # If the existing single explicit H sits across the in-plane V (opposite the partner bond,
        # where opposite Wedge+Hash is a non-tetrahedral projection), relocate that terminal H into
        # an adjacent open gap beside the partner bond and pick the CIP-preserving Wedge/Hash pair.
        if not placed_pair and atoms[st_nb].get("symbol") == "H" and cands:
            h_orig_xy = (atoms[st_nb]["x"], atoms[st_nb]["y"])
            h_blen = math.hypot(h_orig_xy[0] - px, h_orig_xy[1] - py)
            st_saved = (b_st["atom1"], b_st["atom2"], b_st.get("cfg"))
            heavy_angs = sorted(
                math.atan2(atoms[v if idx_map[b["atom1"]] == p_idx else idx_map[b["atom1"]]]["y"] - py,
                           atoms[v if idx_map[b["atom1"]] == p_idx else idx_map[b["atom1"]]]["x"] - px)
                for b in planar_bs
                for v in (idx_map[b["atom2"]],)
            )
            gap_mids = []
            for k in range(len(heavy_angs)):
                a0 = heavy_angs[k]
                a1 = heavy_angs[(k + 1) % len(heavy_angs)] + (2.0 * math.pi if k + 1 == len(heavy_angs) else 0.0)
                gap_mids.append(a0 + (a1 - a0) * 0.5)
            for _, b_p, nb in cands:
                ang_nb = math.atan2(atoms[nb]["y"] - py, atoms[nb]["x"] - px)
                adj_gaps = sorted(gap_mids, key=lambda g: abs((g - ang_nb + math.pi) % (2.0 * math.pi) - math.pi))
                p_saved = (b_p["atom1"], b_p["atom2"], b_p.get("cfg"))
                for g_ang in adj_gaps:
                    atoms[st_nb]["x"] = px + h_blen * math.cos(g_ang)
                    atoms[st_nb]["y"] = py + h_blen * math.sin(g_ang)
                    for h_cfg, p_cfg in ((1, 6), (6, 1)):
                        b_st["atom1"], b_st["atom2"], b_st["cfg"] = atoms[p_idx]["index"], atoms[st_nb]["index"], h_cfg
                        b_p["atom1"], b_p["atom2"], b_p["cfg"] = atoms[p_idx]["index"], atoms[nb]["index"], p_cfg
                        if _cip_from_frag(frag) == base_cip:
                            placed_pair = True
                            break
                    if placed_pair:
                        break
                if placed_pair:
                    break
                atoms[st_nb]["x"], atoms[st_nb]["y"] = h_orig_xy
                b_st["atom1"], b_st["atom2"], b_st["cfg"] = st_saved
                b_p["atom1"], b_p["atom2"], old_cfg = p_saved
                if old_cfg is None:
                    b_p.pop("cfg", None)
                else:
                    b_p["cfg"] = old_cfg


def _init_visible_footprint(
    frag: Any,
    smiles: str | None,
    groups: list[str] | None,
    *,
    protected_atoms: set[int] | None = None,
    protected_bond_atoms: set[int] | None = None,
    skip_hex_snap: bool = False,
) -> None:
    """Pre-compute which atoms survive abbreviation and their exact visible label boxes for layout."""
    if not smiles or not getattr(frag, "atoms", None):
        return
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or len(frag.atoms) < mol.GetNumAtoms():
        return
    prot_a = protected_atoms or set()
    prot_b = protected_bond_atoms or set()
    hidden: set[int] = set()
    label_pads: dict[int, tuple[float, float, float, float]] = {}
    label_texts: dict[int, str] = {}

    def _record_abbrev_label(head_idx: int, external: list[tuple[int, int]], left_label: str, right_label: str) -> None:
        ax = frag.atoms[head_idx]["x"]
        mean_nx = sum(frag.atoms[o]["x"] for _, o in external) / len(external)
        rest_on_left = (mean_nx <= ax)
        txt = left_label if rest_on_left else right_label
        just = "Left" if rest_on_left else "Right"
        x1, y1, x2, y2 = _label_box(txt, 0.0, 0.0, just, 10.0)
        label_pads[head_idx] = (max(0.0, -x1), max(0.0, x2), max(0.0, -y1), max(0.0, y2))
        label_texts[head_idx] = txt

    if groups:
        resolved: dict[str, tuple[str, str, str, str]] = {}
        for raw in groups:
            key = figure_house.group_name(str(raw))
            if key in resolved:
                continue
            spec = figure_house.resolve_abbreviation(str(raw))
            if spec is not None:
                resolved[key] = spec
        order = sorted(resolved, key=lambda g: -Chem.MolFromSmarts(resolved[g][0]).GetNumAtoms())
        used: set[int] = set()
        fallback_subgroups: list[str] = []
        for name in order:
            smarts, _exp, left_label, right_label = resolved[name]
            for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
                group = set(match)
                if group & used:
                    continue
                if (group & prot_a) or (set(match[1:]) & prot_b):
                    if match[0] in prot_a and name.startswith("O") and len(name) > 1:
                        sub = name[1:]
                        if sub not in resolved and figure_house.resolve_abbreviation(sub) is not None and sub not in fallback_subgroups:
                            fallback_subgroups.append(sub)
                    continue
                external = [
                    (a, nb.GetIdx())
                    for a in match
                    for nb in mol.GetAtomWithIdx(a).GetNeighbors()
                    if nb.GetIdx() not in group
                ]
                if not external or any(a != match[0] for a, _ in external):
                    continue
                head_atom = mol.GetAtomWithIdx(match[0])
                if len(external) == 2 and not (head_atom.GetAtomicNum() == 7 and _exp.startswith("N")):
                    continue
                if len(external) > 2:
                    continue
                used |= group
                head_idx = match[0]
                hidden.update(match[1:])
                _record_abbrev_label(head_idx, external, left_label, right_label)
        for sub in fallback_subgroups:
            spec = figure_house.resolve_abbreviation(sub)
            if spec is None:
                continue
            smarts, _exp, left_label, right_label = spec
            for match in mol.GetSubstructMatches(Chem.MolFromSmarts(smarts)):
                group = set(match)
                if group & used:
                    continue
                if (group & prot_a) or (set(match[1:]) & prot_b):
                    continue
                external = [
                    (a, nb.GetIdx())
                    for a in match
                    for nb in mol.GetAtomWithIdx(a).GetNeighbors()
                    if nb.GetIdx() not in group
                ]
                if len(external) != 1 or any(a != match[0] for a, _ in external):
                    continue
                used |= group
                head_idx = match[0]
                hidden.update(match[1:])
                _record_abbrev_label(head_idx, external, left_label, right_label)

    vis = [i for i in range(len(frag.atoms)) if i not in hidden]
    for i in vis:
        if i in label_pads:
            continue
        atom = frag.atoms[i]
        sym = atom.get("symbol", "C")
        charge = int(atom.get("charge") or 0)
        circled = (R._CHARGE_STYLE.get() == "circled" and abs(charge) == 1)
        if sym != "C" or (charge and not circled) or atom.get("isotope"):
            nh = int(atom.get("num_hydrogens") or 0)
            h_str = "" if nh <= 0 else ("H" if nh == 1 else f"H{nh}")
            shown = f"{sym}{h_str}"
            x1, y1, x2, y2 = _label_box(shown, 0.0, 0.0, "Left", 10.0)
            label_pads[i] = (max(0.0, -x1), max(0.0, x2), max(0.0, -y1), max(0.0, y2))
            label_texts[i] = shown
    frag._vis_labels = label_pads
    frag._vis_label_texts = label_texts
    if hidden:
        frag._vis_atoms = vis
    _recompute_bbox(frag)
    _snap_visible_hex_grid(frag, set(vis), mol, skip_snap=skip_hex_snap)
    _regularize_fused_bicyclo221(frag, mol)
    _recompute_bbox(frag)


def _place(inst: _Inst, left: float, row: int) -> float:
    """Put the structure's left edge at ``left`` and its centre on the arrow line; return its right edge."""
    frag = inst.frag
    R._shift_atoms(frag.atoms, left + R._bbox_width(frag.bbox) / 2.0 - frag.cx, -frag.cy)
    _recompute_bbox(frag)
    inst.row = row
    return frag.bbox[2]


def _place_right(inst: _Inst, right: float, row: int) -> float:
    """Put the structure's right edge at ``right`` and its centre on the arrow line; return its left edge."""
    frag = inst.frag
    R._shift_atoms(frag.atoms, right - R._bbox_width(frag.bbox) / 2.0 - frag.cx, -frag.cy)
    _recompute_bbox(frag)
    inst.row = row
    return frag.bbox[0]


def _place_center(inst: _Inst, cx: float, row: int) -> tuple[float, float]:
    """Center the structure horizontally at ``cx`` on the arrow line; return (left_edge, right_edge)."""
    frag = inst.frag
    R._shift_atoms(frag.atoms, cx - frag.cx, -frag.cy)
    _recompute_bbox(frag)
    inst.row = row
    return frag.bbox[0], frag.bbox[2]


def _text_lines(step: dict) -> tuple[list[str], list[str]]:
    above = [normalize_condition_text(figure_house.condition_text(t)) for t in figure_draw._as_list(step.get("above"))]
    below = [normalize_condition_text(figure_house.condition_text(t)) for t in figure_draw._as_list(step.get("below"))]
    if step.get("yield") not in (None, ""):
        below.append(str(step["yield"]))
    return above, below


def _ts_species_ids(brief: dict) -> set[str]:
    ts: set[str] = {str(e["id"]) for e in brief.get("species") or [] if isinstance(e, dict) and e.get("ts_bracket")}
    for step in brief.get("steps") or []:
        if not isinstance(step, dict):
            continue
        val = step.get("ts_bracket")
        if isinstance(val, str):
            ts.add(val)
        elif isinstance(val, (list, tuple)):
            ts.update(str(s) for s in val)
    return ts


def _species_pads(species_id: str, raw_species: dict[str, dict], ts_ids: set[str]) -> tuple[float, float, float, float]:
    """Extra (left, right, top, bottom) padding needed around a species for TS brackets or boxes."""
    left = right = top = bottom = 0.0
    if species_id in ts_ids:
        left = max(left, TS_LEFT_PAD)
        right = max(right, TS_RIGHT_PAD)
        top = max(top, TS_VERT_PAD)
        bottom = max(bottom, TS_VERT_PAD)
    if (raw_species.get(species_id) or {}).get("box"):
        left = max(left, BOX_PAD_X)
        right = max(right, BOX_PAD_X)
        top = max(top, BOX_PAD_Y)
        bottom = max(bottom, BOX_PAD_Y)
    return left, right, top, bottom


def _snap_serpentine_grid(
    rows: list[list[dict]],
    row_dirs: list[int],
    v_arrows: list[dict],
    bond: float,
) -> None:
    """Two-pass column grid alignment for serpentine rows: shared column centerlines and unified arrow x-bounds."""
    if len(rows) < 2:
        return
    # Abort grid snap if any row contains a multi-species '+' group (keep freeform spacing there).
    if any(item["t"] == "plus" for row in rows for item in row):
        return
    # Map each inst uid -> (row_idx, col_idx) by walking rows + vertical arrows.
    inst_col: dict[int, int] = {}
    v_by_to: dict[int, int] = {va["to_inst"].uid: va["from_inst"].uid for va in v_arrows}
    row_slots: list[list[tuple[int, dict]]] = []
    arrow_spans: list[tuple[int, int, dict]] = []  # (min_col, max_col, arrow_item)

    for r_idx, row in enumerate(rows):
        cur_dir = row_dirs[r_idx]
        frags_in_row = [it for it in row if it["t"] == "frag" and not it.get("hover_host") and not it.get("cross_eq_item")]
        arrows_in_row = [it for it in row if it["t"] == "arrow"]
        if not frags_in_row:
            row_slots.append([])
            continue
        first_uid = frags_in_row[0]["inst"].uid
        if first_uid in v_by_to and v_by_to[first_uid] in inst_col:
            start_col = inst_col[v_by_to[first_uid]]
        else:
            start_col = 0
        cols_here: list[tuple[int, dict]] = []
        col = start_col
        for k, f_it in enumerate(frags_in_row):
            if k > 0:
                col += cur_dir
            inst_col[f_it["inst"].uid] = col
            cols_here.append((col, f_it))
        row_slots.append(cols_here)
        if len(arrows_in_row) == len(cols_here) - 1:
            for k, a_it in enumerate(arrows_in_row):
                c0, c1 = cols_here[k][0], cols_here[k + 1][0]
                if abs(c1 - c0) == 1:
                    arrow_spans.append((min(c0, c1), max(c0, c1), a_it))
                else:
                    return
        elif arrows_in_row:
            return

    if not inst_col:
        return
    min_c = min(inst_col.values())
    max_c = max(inst_col.values())
    n_cols = max_c - min_c + 1
    if n_cols < 2:
        return

    # Collect per-column max visible width (with pads) and per-gap max arrow length
    col_w = [0.0] * n_cols
    for cols_here in row_slots:
        for col, f_it in cols_here:
            c = col - min_c
            lpad, rpad, _, _ = f_it.get("pads", (0.0, 0.0, 0.0, 0.0))
            w = R._bbox_width(f_it["inst"].frag.bbox) + lpad + rpad
            if w > col_w[c]:
                col_w[c] = w

    spread_row0 = (
        len(row_slots) >= 2
        and len(row_slots[0]) >= 2
        and len(row_slots[0]) < n_cols
        and row_dirs[0] == 1
        and (row_slots[0][0][0] - min_c) > 0
        and (row_slots[0][-1][0] - min_c) == n_cols - 1
    )
    row0_arrows = [it for it in rows[0] if it["t"] == "arrow"] if spread_row0 else []
    row0_arrow_ids = {id(a) for a in row0_arrows}

    gap_len = [2.6 * bond] * (n_cols - 1)
    for c_lo, c_hi, a_it in arrow_spans:
        if id(a_it) in row0_arrow_ids:
            continue
        g = c_lo - min_c
        gap_len[g] = max(gap_len[g], abs(a_it["head"] - a_it["tail"]))

    arrow_margin = 0.45 * bond
    col_left = [0.0] * n_cols
    col_cx = [0.0] * n_cols
    arrow_x: list[tuple[float, float]] = []
    cursor = X0
    for c in range(n_cols):
        col_left[c] = cursor
        col_cx[c] = cursor + col_w[c] / 2.0
        if c < n_cols - 1:
            a_left = cursor + col_w[c] + arrow_margin
            a_right = a_left + gap_len[c]
            arrow_x.append((a_left, a_right))
            cursor = a_right + arrow_margin

    # Pass 2: center every species in its column and snap every horizontal arrow to shared [a_left, a_right].
    # If Row 0 has fewer columns than n_cols (e.g., 3 species turning into a 4-species Row 1), keep Row 0's
    # turn species plumb above Row 1's start (col n_cols-1) and spread Row 0 evenly from col 0 to n_cols-1
    # so there is no empty left column.
    hover_by_host: dict[int, list[dict]] = {}
    for row in rows:
        for it in row:
            host = it.get("hover_host")
            if it["t"] == "frag" and host is not None:
                hover_by_host.setdefault(host.uid, []).append(it)

    if spread_row0:
        n_r0 = len(row_slots[0])
        x_start, x_end = col_cx[0], col_cx[n_cols - 1]
        if len(row0_arrows) == n_r0 - 1 and n_r0 >= 3:
            # Distribute intermediate Row-0 species proportionally to each Row-0 arrow's required width,
            # capped to a gentle 1.45:1 ratio so text-heavy arrows keep room without shoving siblings to extremes.
            raw_w = [max(abs(a["head"] - a["tail"]), 2.6 * bond) for a in row0_arrows]
            min_w = min(raw_w) or (2.6 * bond)
            weights = [min(w, 1.45 * min_w) for w in raw_w]
            total_w = sum(weights) or 1.0
            r0_cxs = [x_start]
            acc = 0.0
            for w_k in weights[:-1]:
                acc += w_k
                r0_cxs.append(x_start + (x_end - x_start) * (acc / total_w))
            r0_cxs.append(x_end)
        else:
            r0_cxs = [x_start + (x_end - x_start) * k / (n_r0 - 1) for k in range(n_r0)]
        for k, (_, f_it) in enumerate(row_slots[0]):
            frag = f_it["inst"].frag
            dx = r0_cxs[k] - frag.cx
            if abs(dx) > 1e-6:
                R._shift_atoms(frag.atoms, dx, 0.0)
                _recompute_bbox(frag)
                for h_it in hover_by_host.get(f_it["inst"].uid, ()):
                    h_frag = h_it["inst"].frag
                    R._shift_atoms(h_frag.atoms, dx, 0.0)
                    _recompute_bbox(h_frag)
        if len(row0_arrows) == n_r0 - 1:
            for k, a_it in enumerate(row0_arrows):
                f_left = row_slots[0][k][1]
                f_right = row_slots[0][k + 1][1]
                rpad_l = f_left.get("pads", (0.0, 0.0, 0.0, 0.0))[1]
                lpad_r = f_right.get("pads", (0.0, 0.0, 0.0, 0.0))[0]
                a_it["tail"] = f_left["inst"].frag.bbox[2] + rpad_l + arrow_margin
                a_it["head"] = f_right["inst"].frag.bbox[0] - lpad_r - arrow_margin

    for r_idx, cols_here in enumerate(row_slots):
        if r_idx == 0 and spread_row0:
            continue
        for col, f_it in cols_here:
            c = col - min_c
            frag = f_it["inst"].frag
            dx = col_cx[c] - frag.cx
            if abs(dx) > 1e-6:
                R._shift_atoms(frag.atoms, dx, 0.0)
                _recompute_bbox(frag)
                for h_it in hover_by_host.get(f_it["inst"].uid, ()):
                    h_frag = h_it["inst"].frag
                    R._shift_atoms(h_frag.atoms, dx, 0.0)
                    _recompute_bbox(h_frag)
    for c_lo, c_hi, a_it in arrow_spans:
        if id(a_it) in row0_arrow_ids:
            continue
        g = c_lo - min_c
        a_left, a_right = arrow_x[g]
        if a_it["head"] >= a_it["tail"]:
            a_it["tail"], a_it["head"] = a_left, a_right
        else:
            a_it["tail"], a_it["head"] = a_right, a_left


def _arrange(brief: dict, grounded: list[dict], width: float, gap_scale: float):
    """Place every structure and step arrow in rows; returns (rows, step_insts, notes, v_arrows)."""
    bond_scale = float(brief.get("bond_scale") or 1.0)
    bond = ACS_BOND_LENGTH * bond_scale
    frag_gap = bond * min(LAYOUT_FRAG_GAP_BONDS, 0.75) * gap_scale
    inter_gap = max(bond * LAYOUT_INTER_GAP_BONDS, LAYOUT_PLUS_GAP) * gap_scale
    limit = X0 + width
    wrap_mode = brief.get("wrap", "repeat")
    by_id = {g["id"]: g for g in grounded}
    raw_species = {str(e["id"]): e for e in brief.get("species") or [] if isinstance(e, dict) and e.get("id")}
    ts_ids = _ts_species_ids(brief)
    prot_atoms, prot_bonds = figure_house.move_protected_atoms(brief)
    insts: list[_Inst] = []
    notes: list[str] = []
    resolved_refs: dict[str, Any] = {}

    def _ref_mol_from_frag(smiles: str | None, frag: Any) -> Any | None:
        if not smiles or not getattr(frag, "atoms", None):
            return None
        try:
            from rdkit.Geometry import Point3D
            m = Chem.MolFromSmiles(smiles)
            if m is None or len(frag.atoms) < m.GetNumAtoms():
                return None
            conf = Chem.Conformer(m.GetNumAtoms())
            inv_scale = 1.0 / (9.6 * bond_scale)
            for idx, a in enumerate(frag.atoms[:m.GetNumAtoms()]):
                # Convert CDXML (+y down, 14.4*bond_scale pt/bond) back to RDKit 2D (+y up, 1.5/bond)
                conf.SetAtomPosition(idx, Point3D(a["x"] * inv_scale, -a["y"] * inv_scale, 0.0))
            m.AddConformer(conf, assignId=True)
            return m
        except Exception:
            return None

    def _species_groups(species: str) -> list[str] | None:
        sp_cfg = raw_species.get(species) or {}
        return sp_cfg["abbreviate"] if ("abbreviate" in sp_cfg and sp_cfg["abbreviate"] is not None) else brief.get("abbreviate")

    step_moving_bonds: dict[str, set[tuple[int, int]]] = {}
    for st in brief.get("steps") or []:
        for mv in st.get("moves") or []:
            for side_k in ("from", "to"):
                end_m = mv.get(side_k) or {}
                if end_m.get("species") and isinstance(end_m.get("bond"), list) and len(end_m["bond"]) == 2:
                    bi, bj = int(end_m["bond"][0]), int(end_m["bond"][1])
                    step_moving_bonds.setdefault(str(end_m["species"]), set()).add((min(bi, bj), max(bi, bj)))

    def structure(species: str, label: str | None = None) -> Any:
        item = by_id[species]
        if item.get("newman"):
            return _newman_frag(species, item["newman"], label)
        if item.get("conformer"):
            return conformer_runtime.fragment(species, item["conformer"], label)
        sp_cfg = raw_species.get(species) or {}
        orient = sp_cfg.get("orientation")
        align_target = sp_cfg.get("align_to")
        explicit_hs = tuple(int(i) for i in (sp_cfg.get("explicit_hydrogens") or ()))
        ref_mol = resolved_refs.get(align_target) if align_target else None
        if align_target and ref_mol is None and align_target in by_id:
            # Lazily resolve the referenced species first so its oriented coordinates anchor this species
            structure(align_target)
            ref_mol = resolved_refs.get(align_target)
        frag = R._resolve_structure(
            StructureRef(
                id=species, smiles=item["smiles"], label=label, orientation=orient,
                explicit_hydrogens=explicit_hs,
            ),
            reference_mol=ref_mol,
        )
        groups = _species_groups(species)
        skip_snap = bool(align_target) or R.has_explicit_angle_orientation(orient)
        _init_visible_footprint(
            frag, item.get("smiles"), groups,
            protected_atoms=prot_atoms.get(species),
            protected_bond_atoms=prot_bonds.get(species),
            skip_hex_snap=skip_snap,
        )
        if abs(bond_scale - 1.0) > 1e-6:
            cx, cy = frag.cx, frag.cy
            for a in frag.atoms:
                a["x"] = cx + (a["x"] - cx) * bond_scale
                a["y"] = cy + (a["y"] - cy) * bond_scale
            _recompute_bbox(frag)
        if species not in resolved_refs:
            rm = _ref_mol_from_frag(item.get("smiles"), frag)
            if rm is not None:
                resolved_refs[species] = rm
        if sp_cfg.get("rotate_bonds"):
            _apply_rotate_bonds(frag, sp_cfg["rotate_bonds"])
            _recompute_bbox(frag)
        if sp_cfg.get("stretch_bonds"):
            _apply_stretch_bonds(frag, sp_cfg["stretch_bonds"])
            _recompute_bbox(frag)
        if explicit_hs:
            _reposition_explicit_hs(frag, explicit_hs)
            _recompute_bbox(frag)
        sp_stereo = sp_cfg.get("stereo_style") or brief.get("stereo_style") or "minimal"
        if sp_stereo == "perspective":
            _apply_perspective_stereo(frag, moving_bonds=step_moving_bonds.get(species))
        return frag

    def new(species: str) -> _Inst:
        item = by_id[species]
        label = str(item["label"]) if item["label"] else None
        inst = _Inst(len(insts), species, structure(species, label))
        insts.append(inst)
        return inst

    def place_group(row_items: list, ids: list[str], cursor: float, row: int, direction: int = 1) -> tuple[list[_Inst], float]:
        placed: list[_Inst] = []
        for position, species in enumerate(ids):
            if position:
                px = cursor - inter_gap / 2.0 if direction == 1 else cursor + inter_gap / 2.0
                row_items.append({"t": "plus", "x": px})
            lpad, rpad, tpad, bpad = _species_pads(species, raw_species, ts_ids)
            inst = new(species)
            if direction == 1:
                cursor = _place(inst, cursor + lpad, row) + rpad + inter_gap
            else:
                # A single-atom species (e.g. H2O, OH-) prints its label rightward from its node.
                single_extra = 12.0 if len(inst.frag.atoms) == 1 else 0.0
                cursor = _place_right(inst, cursor - rpad - single_extra, row) - lpad - inter_gap
            row_items.append({"t": "frag", "inst": inst, "pads": (lpad, rpad, tpad, bpad)})
            placed.append(inst)
        return placed, cursor

    def place_vertical_target(parent: _Inst, products: list[str], above: list[str], below: list[str],
                              style: str, new_dir: int, *, insert_after_parent: bool = False,
                              side_arc: dict | None = None, cross_eq: dict | None = None) -> list[_Inst]:
        if insert_after_parent and parent.row + 1 < len(rows):
            row_idx = parent.row + 1
            rows.insert(row_idx, [])
            row_dirs.insert(row_idx, new_dir)
            for existing in insts:
                if existing.row >= row_idx:
                    existing.row += 1
        else:
            rows.append([])
            row_dirs.append(new_dir)
            row_idx = len(rows) - 1
        row_items = rows[row_idx]
        primary = new(products[0])
        lpad, rpad, tpad, bpad = _species_pads(products[0], raw_species, ts_ids)
        left_edge, right_edge = _place_center(primary, parent.frag.cx, row_idx)
        row_items.append({"t": "frag", "inst": primary, "pads": (lpad, rpad, tpad, bpad)})
        placed = [primary]
        if len(products) > 1:
            if new_dir == 1:
                cursor = right_edge + rpad + inter_gap
                row_items.append({"t": "plus", "x": cursor - inter_gap / 2.0})
            else:
                cursor = left_edge - lpad - inter_gap
                row_items.append({"t": "plus", "x": cursor + inter_gap / 2.0})
            extra, _ = place_group(row_items, products[1:], cursor, row_idx, direction=new_dir)
            placed.extend(extra)
        v_from_insts = [new(sid) for sid in _as_ids(cross_eq.get("from_species"))] if isinstance(cross_eq, dict) and cross_eq.get("from_species") else []
        v_to_insts = [new(sid) for sid in _as_ids(cross_eq.get("to_species"))] if isinstance(cross_eq, dict) and cross_eq.get("to_species") else []
        v_arrows.append({
            "from_inst": parent,
            "from_pads": _species_pads(parent.species, raw_species, ts_ids),
            "from_has_caption": bool((raw_species.get(parent.species) or {}).get("caption")),
            "to_inst": primary,
            "to_pads": (lpad, rpad, tpad, bpad),
            "above": above,
            "below": below,
            "style": style,
            "side_arc": side_arc,
            "cross_eq": cross_eq,
            "cross_eq_from_insts": v_from_insts,
            "cross_eq_to_insts": v_to_insts,
        })
        return placed

    def place_hover_reagents(row_items: list, host_inst: _Inst, hover_specs: list[dict],
                             step_moves: list[dict], direction: int) -> dict[str, _Inst]:
        placed_h: dict[str, _Inst] = {}
        host_frag = host_inst.frag
        row_idx = host_inst.row
        host_vis = _vis_atom_set(host_frag)
        host_labels = getattr(host_frag, "_vis_labels", {}) or {}
        host_idx_map = {a["index"]: k for k, a in enumerate(host_frag.atoms)}
        host_bonds = [
            (i, j, (host_frag.atoms[i]["x"], host_frag.atoms[i]["y"]),
             (host_frag.atoms[j]["x"], host_frag.atoms[j]["y"]))
            for b in host_frag.bonds
            for i, j in ((host_idx_map.get(b.get("atom1")), host_idx_map.get(b.get("atom2"))),)
            if i is not None and j is not None and i in host_vis and j in host_vis
        ]
        host_boxes: list[tuple[int | None, tuple[float, float, float, float]]] = []
        for idx in host_vis:
            ax, ay = host_frag.atoms[idx]["x"], host_frag.atoms[idx]["y"]
            dl, dr, du, dd = host_labels.get(idx, (3.0, 3.0, 3.0, 3.0))
            host_boxes.append((idx, (ax - dl, ay - du, ax + dr, ay + dd)))
        placed_boxes: list[tuple[float, float, float, float]] = [
            tb["box"] for tb in _row_text_boxes([it for it in row_items if it["t"] == "arrow"], y_offset=0.0)
        ]
        host_charge_spots = _row_charge_spots([{"t": "frag", "inst": host_inst}]) if brief.get("charges") == "circled" else []
        # Reserve the outgoing horizontal reaction-arrow shaft corridor beside the host so a hover
        # reagent never sits across the upcoming reaction arrow tail.
        if direction == 1:
            placed_boxes.append((host_frag.bbox[2] + 4.0, -9.0, host_frag.bbox[2] + 110.0, 9.0))
        else:
            placed_boxes.append((host_frag.bbox[0] - 110.0, -9.0, host_frag.bbox[0] - 4.0, 9.0))

        def _boxes_overlap(a: tuple[float, float, float, float], b: tuple[float, float, float, float], pad: float = 0.0) -> bool:
            return not (a[2] + pad < b[0] or b[2] + pad < a[0] or a[3] + pad < b[1] or b[3] + pad < a[1])

        def _pt_box_d(px: float, py: float, b: tuple[float, float, float, float]) -> float:
            return math.hypot(max(b[0] - px, 0.0, px - b[2]), max(b[1] - py, 0.0, py - b[3]))

        for h_spec in hover_specs:
            h_sp = h_spec["id"]
            h_side = h_spec.get("side")
            h_dist_hint = h_spec.get("dist")
            h_inst = new(h_sp)
            h_inst.row = row_idx
            h_frag = h_inst.frag
            h_smiles = by_id[h_sp].get("smiles")
            h_groups = _species_groups(h_sp)
            target_pt = (host_frag.cx, host_frag.cy)
            target_atoms: set[int] = set()
            self_atom_idx: int | None = None
            for mv in step_moves:
                f_end, t_end = mv.get("from") or {}, mv.get("to") or {}
                other_end, self_end = None, None
                if f_end.get("species") == h_sp and t_end.get("species") == host_inst.species:
                    self_end, other_end = f_end, t_end
                elif t_end.get("species") == h_sp and f_end.get("species") == host_inst.species:
                    self_end, other_end = t_end, f_end
                if other_end is not None:
                    if isinstance(self_end.get("atom"), int) and self_end["atom"] < len(h_frag.atoms):
                        self_atom_idx = self_end["atom"]
                    if isinstance(other_end.get("atom"), int) and other_end["atom"] < len(host_frag.atoms):
                        a_idx = other_end["atom"]
                        target_pt = (host_frag.atoms[a_idx]["x"], host_frag.atoms[a_idx]["y"])
                        target_atoms = {a_idx}
                        break
                    if isinstance(other_end.get("bond"), list) and len(other_end["bond"]) == 2:
                        i0, i1 = other_end["bond"]
                        if i0 < len(host_frag.atoms) and i1 < len(host_frag.atoms):
                            target_pt = ((host_frag.atoms[i0]["x"] + host_frag.atoms[i1]["x"]) / 2.0,
                                         (host_frag.atoms[i0]["y"] + host_frag.atoms[i1]["y"]) / 2.0)
                            target_atoms = {i0, i1}
                            break

            # Precompute 4 dihedral candidates for the hover reagent so its reactive atom can face the target
            ori_candidates: list[Any] = []
            for ori in (None, "flip_horizontal", "flip_vertical", "rotate_180"):
                cand = copy.deepcopy(h_frag)
                if ori is not None:
                    R._orient_fragment(cand, ori)
                    _init_visible_footprint(
                        cand, h_smiles, h_groups,
                        protected_atoms=prot_atoms.get(h_sp),
                        protected_bond_atoms=prot_bonds.get(h_sp),
                        skip_hex_snap=True,
                    )
                ori_candidates.append(cand)

            # Search open angular sectors around target_pt (screen +y-down degrees: -90 straight up, +90 down)
            angles_deg = HOVER_SIDES[h_side] if h_side else (-90, -60, -120, -45, -135, 90, 60, 120, 45, 135, -30, -150, 30, 150, 0, 180)
            dists = (
                (h_dist_hint * bond, (h_dist_hint + 0.4) * bond)
                if h_dist_hint is not None else (2.5 * bond, 3.0 * bond, 3.5 * bond, 4.0 * bond)
            )
            best_score: float | None = None
            best_frag = None
            col_lo = host_frag.bbox[0] - 6.0
            col_hi = host_frag.bbox[2] + 6.0

            for cand_base in ori_candidates:
                c_vis = _vis_atom_set(cand_base)
                c_labels = getattr(cand_base, "_vis_labels", {}) or {}
                c_charges_base = (
                    _row_charge_spots([{"t": "frag", "inst": _Inst(-1, h_sp, cand_base)}])
                    if brief.get("charges") == "circled" else []
                )
                if self_atom_idx is not None:
                    rx0, ry0 = cand_base.atoms[self_atom_idx]["x"], cand_base.atoms[self_atom_idx]["y"]
                else:
                    rx0, ry0 = cand_base.cx, cand_base.cy
                # Vector from reactive atom to hover reagent's visible centroid (bulky tail direction)
                tail_vx = cand_base.cx - rx0
                tail_vy = cand_base.cy - ry0
                tail_len = math.hypot(tail_vx, tail_vy)

                for dist in dists:
                    for ang_deg in angles_deg:
                        rad_a = math.radians(ang_deg)
                        ux, uy = math.cos(rad_a), math.sin(rad_a)
                        px = target_pt[0] + dist * ux
                        py = target_pt[1] + dist * uy
                        dx, dy = px - rx0, py - ry0
                        c_bbox = (cand_base.bbox[0] + dx, cand_base.bbox[1] + dy,
                                  cand_base.bbox[2] + dx, cand_base.bbox[3] + dy)
                        all_charge_spots = host_charge_spots + [(cx0 + dx, cy0 + dy) for cx0, cy0 in c_charges_base]

                        score = 0.0
                        # 1. Hard collision check against host label boxes, bonds, and arrow/hover boxes
                        for h_idx_b, hbox in host_boxes:
                            if _boxes_overlap(c_bbox, hbox, pad=7.5):
                                score += 5000.0
                        for pbox in placed_boxes:
                            if _boxes_overlap(c_bbox, pbox, pad=14.0):
                                score += 5000.0
                        for cx_s, cy_s in host_charge_spots:
                            if _pt_box_d(cx_s, cy_s, c_bbox) < 8.0:
                                score += 600.0
                        for idx_c in c_vis:
                            ax_c = cand_base.atoms[idx_c]["x"] + dx
                            ay_c = cand_base.atoms[idx_c]["y"] + dy
                            dl, dr, du, dd = c_labels.get(idx_c, (3.0, 3.0, 3.0, 3.0))
                            abox = (ax_c - dl, ay_c - du, ax_c + dr, ay_c + dd)
                            for _, _, ba, bb in host_bonds:
                                # Check bond endpoints and midpoint against reagent's visible atom box
                                for t_u in (0.0, 0.25, 0.5, 0.75, 1.0):
                                    bx_s = ba[0] + t_u * (bb[0] - ba[0])
                                    by_s = ba[1] + t_u * (bb[1] - ba[1])
                                    if _pt_box_d(bx_s, by_s, abox) < 8.5:
                                        score += 500.0
                                        break

                        # 2. Soft line-of-sight tie-breaker + hard curved-arc clearance from reactive atom to target_pt
                        for s_i in range(2, 11):
                            u_s = s_i / 12.0
                            lx = px + u_s * (target_pt[0] - px)
                            ly = py + u_s * (target_pt[1] - py)
                            for h_idx_b, hbox in host_boxes:
                                if h_idx_b in target_atoms:
                                    continue
                                if _pt_box_d(lx, ly, hbox) < 4.5:
                                    score += 20.0
                            for bi, bj, ba, bb in host_bonds:
                                if bi in target_atoms or bj in target_atoms:
                                    continue
                                if _segment_distance((lx, ly), (lx, ly), ba, bb) < 4.0:
                                    score += 18.0
                        # Ensure at least one curved-arc bulge side clears every host box, charge spot, and non-target bond
                        arc_penalties = []
                        for a_side in (-1.0, 1.0):
                            for a_scale in (1.0, 0.72, 0.55):
                                test_arc = _arc((px, py), 5.0, target_pt, 3.0, a_side, a_scale)
                                ap = 0.0
                                for ax_p, ay_p in test_arc["pts"][2:-2]:
                                    for h_idx_b, hbox in host_boxes:
                                        if h_idx_b in target_atoms:
                                            continue
                                        if _pt_box_d(ax_p, ay_p, hbox) < 2.5:
                                            ap += 550.0
                                            break
                                    for bi, bj, ba, bb in host_bonds:
                                        if bi in target_atoms or bj in target_atoms:
                                            continue
                                        if _segment_distance((ax_p, ay_p), (ax_p, ay_p), ba, bb) < 2.5:
                                            ap += 350.0
                                            break
                                    for cx_s, cy_s in all_charge_spots:
                                        if math.hypot(ax_p - cx_s, ay_p - cy_s) < 6.8:
                                            ap += 280.0
                                            break
                                arc_penalties.append(ap)
                        score += min(arc_penalties)

                        # 3. Prefer reactive atom facing target_pt (bulky tail pointing outward along (ux, uy))
                        if tail_len > 1.0:
                            dot = (tail_vx * ux + tail_vy * uy) / tail_len
                            score += (1.0 - dot) * 35.0

                        # 4. Keep hover reagent within host column (tight on the incoming-arrow side so it never
                        # crowds the previous step's cross_eq/conditions, slightly open on the outgoing upper side;
                        # relax overhang softly when an explicit side hint asks for that upper flank).
                        hint_right = h_side in ("top-right", "right", "bottom-right")
                        hint_left = h_side in ("top-left", "left", "bottom-left")
                        eff_col_lo = col_lo - (52.0 if (uy < -0.15 and hint_left) else (22.0 if (uy < -0.15 and direction == -1) else 0.0))
                        eff_col_hi = col_hi + (52.0 if (uy < -0.15 and hint_right) else (22.0 if (uy < -0.15 and direction == 1) else 0.0))
                        if c_bbox[0] < eff_col_lo:
                            score += (40.0 if hint_left else 220.0) + (eff_col_lo - c_bbox[0]) * (1.8 if hint_left else 6.0)
                        if c_bbox[2] > eff_col_hi:
                            score += (40.0 if hint_right else 220.0) + (c_bbox[2] - eff_col_hi) * (1.8 if hint_right else 6.0)

                        # 5. Prefer close direct attack in the upper hemisphere (away from compound label below host)
                        score += (dist / bond) * 8.0
                        if uy > 0.15:
                            score += 95.0

                        if best_score is None or score < best_score:
                            best_score = score
                            best_frag = (cand_base, dx, dy, c_bbox)

            chosen_base, dx_shift, dy_shift, chosen_bbox = best_frag
            h_frag = copy.deepcopy(chosen_base)
            R._shift_atoms(h_frag.atoms, dx_shift, dy_shift)
            _recompute_bbox(h_frag)
            h_inst.frag = h_frag
            placed_boxes.append(chosen_bbox)
            lpad, rpad, tpad, bpad = _species_pads(h_sp, raw_species, ts_ids)
            row_items.append({"t": "frag", "inst": h_inst, "pads": (lpad, rpad, tpad, bpad),
                              "hover_host": host_inst})
            placed_h[h_sp] = h_inst
        return placed_h

    rows: list[list[dict]] = []
    row_dirs: list[int] = []
    v_arrows: list[dict] = []
    step_insts: list[dict] = []
    drawn: set[str] = set()
    drawn_inst: dict[str, _Inst] = {}
    previous_products: list[str] = []
    last_product: _Inst | None = None

    for number, step in enumerate(brief["steps"], 1):
        substrates, products = _as_ids(step["substrates"]), _as_ids(step["products"])
        hover_specs, _ = _parse_hover_substrates(step.get("hover_substrates")) if step.get("hover_substrates") else ([], [])
        hover_ids = [h["id"] for h in hover_specs]
        hover_set = set(hover_ids)
        main_subs = [s for s in substrates if s not in hover_set]
        above, below = _text_lines(step)
        above_arc = step.get("above_arc")
        cross_eq = step.get("cross_eq")
        arc_text_w = 0.0
        if isinstance(above_arc, dict):
            from_t = normalize_condition_text(str(above_arc.get("from") or ""))
            to_t = normalize_condition_text(str(above_arc.get("to") or ""))
            arc_text_w = R._estimate_text_width([from_t] if from_t else []) + R._estimate_text_width([to_t] if to_t else []) + 28.0
        if isinstance(cross_eq, dict):
            from_t = normalize_condition_text(str(cross_eq.get("from") or ""))
            to_t = normalize_condition_text(str(cross_eq.get("to") or ""))
            arc_text_w = max(arc_text_w, R._estimate_text_width([from_t]), R._estimate_text_width([to_t]))
            for sp_key in ("from_species", "to_species"):
                sids = _as_ids(cross_eq.get(sp_key)) if cross_eq.get(sp_key) else []
                if sids:
                    grp_w = sum(R._bbox_width(structure(s).bbox) for s in sids) + 12.0 * (len(sids) - 1)
                    arc_text_w = max(arc_text_w, grp_w + 16.0)
        step_dir = step.get("direction")
        arrow_len = max(max(R._estimate_text_width(above), R._estimate_text_width(below), arc_text_w) + 8.0, 2.6 * bond)
        product_widths = []
        for species in products:
            probe = structure(species)
            lpad, rpad, _, _ = _species_pads(species, raw_species, ts_ids)
            product_widths.append(R._bbox_width(probe.bbox) + lpad + rpad)
        after_arrow = 0.3 * frag_gap + arrow_len + frag_gap + sum(product_widths) + inter_gap * (len(products) - 1)

        # Case 1: explicit downward branch or serpentine turn from an already-drawn single main substrate
        if step_dir == "down" and len(main_subs) == 1 and main_subs[0] in drawn_inst:
            parent = drawn_inst[main_subs[0]]
            new_dir = -row_dirs[parent.row] if (wrap_mode == "serpentine" and parent is last_product) else 1
            hover_map = place_hover_reagents(rows[parent.row], parent, hover_specs, step.get("moves") or [], row_dirs[parent.row]) if hover_specs else {}
            prod_insts = place_vertical_target(
                parent, products, above, below, step.get("arrow", "solid"), new_dir,
                insert_after_parent=(parent is not last_product),
                side_arc=step.get("side_arc"),
                cross_eq=cross_eq,
            )
            for sp, inst in zip(products, prod_insts):
                drawn_inst.setdefault(sp, inst)
            drawn.update(products)
            step_insts.append({"subs": {main_subs[0]: parent, **hover_map}, "prods": dict(zip(products, prod_insts))})
            previous_products = products
            last_product = prod_insts[0] if len(prod_insts) == 1 else None
            continue

        chained = number > 1 and main_subs == previous_products and len(previous_products) == 1 and last_product
        # In serpentine mode, a bimolecular step whose first substrate is last_product can stay inline on the row.
        inline_extra = (
            wrap_mode == "serpentine" and not chained and number > 1 and last_product is not None
            and len(previous_products) == 1 and len(main_subs) >= 2 and main_subs[0] == last_product.species
        )

        sub_insts: list[_Inst]
        cur_dir = row_dirs[-1] if row_dirs else 1
        if chained:
            row_items = rows[-1]
            prev_lpad, prev_rpad, _, _ = _species_pads(last_product.species, raw_species, ts_ids)
            cursor = (last_product.frag.bbox[2] + prev_rpad + inter_gap if cur_dir == 1
                      else last_product.frag.bbox[0] - prev_lpad - inter_gap)
            row_right = max((it["inst"].frag.bbox[2] for it in row_items if it["t"] == "frag"), default=cursor)
            overflows = ((cursor + after_arrow > limit) if cur_dir == 1 else (row_right - (cursor - after_arrow) > width))
            if overflows and any(i["t"] == "arrow" for i in row_items):
                if wrap_mode == "serpentine":
                    hover_map = place_hover_reagents(row_items, last_product, hover_specs, step.get("moves") or [], cur_dir) if hover_specs else {}
                    prod_insts = place_vertical_target(
                        last_product, products, above, below, step.get("arrow", "solid"), -cur_dir,
                        side_arc=step.get("side_arc"),
                        cross_eq=cross_eq,
                    )
                    for sp, inst in zip(products, prod_insts):
                        drawn_inst.setdefault(sp, inst)
                    drawn.update(products)
                    step_insts.append({"subs": {main_subs[0]: last_product, **hover_map}, "prods": dict(zip(products, prod_insts))})
                    previous_products = products
                    last_product = prod_insts[0] if len(prod_insts) == 1 else None
                    continue
                rows.append([])
                row_dirs.append(1)
                cur_dir = 1
                row_items = rows[-1]
                sub_insts, cursor = place_group(row_items, main_subs, X0, len(rows) - 1, direction=1)
                notes.append(f"species {main_subs[0]} is drawn again at the start of row {len(rows)} "
                             "because the route does not fit on one row.")
            else:
                sub_insts = [last_product]
        elif inline_extra:
            row_items = rows[-1]
            prev_lpad, prev_rpad, _, _ = _species_pads(last_product.species, raw_species, ts_ids)
            cursor = (last_product.frag.bbox[2] + prev_rpad + inter_gap if cur_dir == 1
                      else last_product.frag.bbox[0] - prev_lpad - inter_gap)
            px = cursor - inter_gap / 2.0 if cur_dir == 1 else cursor + inter_gap / 2.0
            row_items.append({"t": "plus", "x": px})
            extra_insts, cursor = place_group(row_items, main_subs[1:], cursor, len(rows) - 1, direction=cur_dir)
            sub_insts = [last_product] + extra_insts
        else:
            rows.append([])
            row_dirs.append(1)
            cur_dir = 1
            row_items = rows[-1]
            for species in main_subs:
                if species in drawn:
                    notes.append(f"species {species} is drawn again in step {number} (row {len(rows)}) because "
                                 "that step has more than one substrate or does not directly follow the previous one.")
            sub_insts, cursor = place_group(row_items, main_subs, X0, len(rows) - 1, direction=1)
        hover_map = place_hover_reagents(row_items, sub_insts[0], hover_specs, step.get("moves") or [], cur_dir) if hover_specs else {}
        for sp, inst in zip(main_subs, sub_insts):
            drawn_inst.setdefault(sp, inst)
        for sp, inst in hover_map.items():
            drawn_inst.setdefault(sp, inst)
        drawn.update(substrates)

        if cur_dir == 1:
            tail = cursor + 0.3 * frag_gap
            head = tail + arrow_len
            prod_start = head + frag_gap
        else:
            tail = cursor - 0.3 * frag_gap
            head = tail - arrow_len
            prod_start = head - frag_gap
        arrow_item = {"t": "arrow", "tail": tail, "head": head, "above": above, "below": below,
                      "style": step.get("arrow", "solid"), "above_arc": above_arc, "cross_eq": cross_eq}
        row_items.append(arrow_item)
        ceq_inst_map: dict[str, _Inst] = {}
        if isinstance(cross_eq, dict) and (cross_eq.get("from_species") or cross_eq.get("to_species")):
            mid_x = (tail + head) / 2.0
            row_idx_here = len(rows) - 1
            ceq_groups: dict[str, list[_Inst]] = {}
            for side_k, sp_key in (("to", "to_species"), ("from", "from_species")):
                sids = _as_ids(cross_eq.get(sp_key)) if cross_eq.get(sp_key) else []
                if not sids:
                    continue
                grp = [new(s) for s in sids]
                ion_gap = 12.0
                total_w = sum(R._bbox_width(g.frag.bbox) for g in grp) + ion_gap * (len(grp) - 1)
                cur_x = mid_x - total_w / 2.0
                for g in grp:
                    frag = g.frag
                    gw = R._bbox_width(frag.bbox)
                    dx = cur_x - frag.bbox[0]
                    if side_k == "to":
                        dy = -24.0 - frag.bbox[3]
                    else:
                        dy = 24.0 - frag.bbox[1]
                    R._shift_atoms(frag.atoms, dx, dy)
                    _recompute_bbox(frag)
                    g.row = row_idx_here
                    cur_x += gw + ion_gap
                    row_items.append({
                        "t": "frag", "inst": g, "pads": (0.0, 0.0, 0.0, 0.0),
                        "cross_eq_item": True, "cross_eq_arrow": arrow_item, "cross_eq_side": side_k,
                    })
                    ceq_inst_map.setdefault(g.species, g)
                ceq_groups[side_k] = grp
            arrow_item["cross_eq_groups"] = ceq_groups
        prod_insts, cursor = place_group(row_items, products, prod_start, len(rows) - 1, direction=cur_dir)
        for sp, inst in zip(products, prod_insts):
            drawn_inst.setdefault(sp, inst)
        drawn.update(products)
        subs_dict = dict(zip(main_subs, sub_insts))
        subs_dict.update(hover_map)
        subs_dict.update(ceq_inst_map)
        step_insts.append({"subs": subs_dict, "prods": dict(zip(products, prod_insts))})
        previous_products = products
        last_product = prod_insts[0] if len(prod_insts) == 1 else None

    if wrap_mode == "serpentine":
        _snap_serpentine_grid(rows, row_dirs, v_arrows, bond)
        # Re-center horizontal-arrow structural cross_eq groups onto their snapped arrow midpoints.
        for row in rows:
            for item in row:
                if item["t"] == "arrow" and item.get("cross_eq_groups"):
                    mid_x = (item["tail"] + item["head"]) / 2.0
                    for grp in item["cross_eq_groups"].values():
                        if not grp:
                            continue
                        gx0 = min(g.frag.bbox[0] for g in grp)
                        gx1 = max(g.frag.bbox[2] for g in grp)
                        dx = mid_x - (gx0 + gx1) / 2.0
                        if abs(dx) > 1e-4:
                            for g in grp:
                                R._shift_atoms(g.frag.atoms, dx, 0.0)
                                _recompute_bbox(g.frag)

    # Normalize left margin if any right-to-left serpentine row extended left of X0.
    min_x = X0
    for row in rows:
        for item in row:
            if item["t"] == "frag":
                lpad = item.get("pads", (0.0, 0.0, 0.0, 0.0))[0]
                min_x = min(min_x, item["inst"].frag.bbox[0] - lpad)
            elif item["t"] == "arrow":
                min_x = min(min_x, item["tail"], item["head"])
    if min_x < X0:
        shift_x = X0 - min_x
        for row in rows:
            for item in row:
                if item["t"] == "frag":
                    frag = item["inst"].frag
                    R._shift_atoms(frag.atoms, shift_x, 0.0)
                    _recompute_bbox(frag)
                elif item["t"] == "plus":
                    item["x"] += shift_x
                elif item["t"] == "arrow":
                    item["tail"] += shift_x
                    item["head"] += shift_x

    return rows, step_insts, notes, v_arrows


def _frag_label_drop(frag: Any, circled_charges: bool) -> float:
    """Vertical offset below ``frag.bbox[3]`` for the species label; adds 7 pt when a bottom-edge
    visible atom carries a circled formal charge so the charge symbol never collides with the label."""
    if circled_charges and getattr(frag, "atoms", None):
        vis = _vis_atom_set(frag)
        if any(
            abs(int(frag.atoms[i].get("charge") or 0)) == 1
            and frag.atoms[i]["y"] >= frag.bbox[3] - 8.5
            for i in vis
        ):
            return 24.0
    return 14.0


def _host_bottom_y(row: list[dict], host_inst: _Inst) -> float:
    """Bottom y of a host fragment including any hover reagent placed beneath it."""
    bottom = host_inst.frag.bbox[3]
    for it in row:
        if it["t"] == "frag" and it.get("hover_host") is host_inst:
            bottom = max(bottom, it["inst"].frag.bbox[3] + 4.0)
    return bottom


def _row_extent(row: list[dict], circled_charges: bool = False) -> tuple[float, float]:
    top = bottom = 0.0
    for item in row:
        if item["t"] == "frag":
            frag = item["inst"].frag
            _, _, tpad, bpad = item.get("pads", (0.0, 0.0, 0.0, 0.0))
            top = min(top, frag.bbox[1] - tpad)
            eff_b = _host_bottom_y(row, item["inst"]) if not item.get("hover_host") else frag.bbox[3]
            lbl_extra = (_frag_label_drop(frag, circled_charges) + 6.0) if frag.ref.label else 0.0
            bottom = max(bottom, eff_b + bpad + lbl_extra)
        elif item["t"] == "arrow":
            if item.get("above_arc"):
                top = min(top, -36.0)
            if item.get("cross_eq"):
                top = min(top, -36.0)
                bottom = max(bottom, 36.0)
            if item["above"]:
                lines = len(item["above"])
                top = min(top, -LAYOUT_BELOW_GAP - ((lines - 1) * R._LINE_ADVANCE + R._DESCENT) - R._CAP_HEIGHT)
            if item["below"]:
                lines = len(item["below"])
                bottom = max(bottom, LAYOUT_BELOW_GAP + R._CAP_HEIGHT + (lines - 1) * R._LINE_ADVANCE + R._DESCENT)
    return top, bottom


# ---------------------------------------------------------------------------
# Curved arrows
# ---------------------------------------------------------------------------

def _anchor(inst: _Inst, end: dict) -> tuple[tuple[float, float], float, set]:
    """Page position, how far an arrow stays off the atom, and the atoms the endpoint belongs to."""
    by_index = dict(enumerate(inst.frag.atoms))  # the renderer numbers atoms from 1; moves count from 0
    if end.get("atom") is not None:
        atom = by_index[end["atom"]]
        return (atom["x"], atom["y"]), (LABEL_STANDOFF if _reach(atom) == LABEL_REACH else CARBON_STANDOFF),             {(inst.uid, end["atom"])}
    i, j = end["bond"]
    a, b = by_index[i], by_index[j]
    return ((a["x"] + b["x"]) / 2.0, (a["y"] + b["y"]) / 2.0), 0.0, {(inst.uid, i), (inst.uid, j)}


def _unit(dx: float, dy: float) -> tuple[float, float]:
    length = math.hypot(dx, dy) or 1.0
    return dx / length, dy / length


def _up_angle(point, centre) -> float:
    """Angle of ``point`` about ``centre`` with y up: anticlockwise as seen on the page."""
    return math.atan2(-(point[1] - centre[1]), point[0] - centre[0])


def _frag_ring_sides(frag: Any) -> dict[tuple[int, int], float]:
    """For each ring bond ``(u, v)`` (0-based atom indices, ``u < v``) in a 3..8-membered ring,
    return ``+1.0`` if the ring interior lies on the Left normal ``(uy, -ux)`` of ``u -> v``
    (screen +y down), or ``-1.0`` if on the Right normal."""
    atoms = getattr(frag, "atoms", None) or []
    bonds = getattr(frag, "bonds", None) or []
    if len(atoms) < 3 or len(bonds) < 3:
        return {}
    idx_map = {a["index"]: k for k, a in enumerate(atoms)}
    adj: dict[int, list[int]] = {k: [] for k in range(len(atoms))}
    edges: list[tuple[int, int]] = []
    for b in bonds:
        u, v = idx_map.get(b.get("atom1")), idx_map.get(b.get("atom2"))
        if u is None or v is None or u == v:
            continue
        adj[u].append(v)
        adj[v].append(u)
        edges.append((min(u, v), max(u, v)))
    sides: dict[tuple[int, int], float] = {}
    for u, v in edges:
        # Shortest path from u to v avoiding edge (u, v) gives the smallest ring containing (u, v)
        q: list[tuple[int, list[int]]] = [(u, [u])]
        seen = {u}
        ring: list[int] | None = None
        while q:
            cur, path = q.pop(0)
            if len(path) >= 8:
                continue
            for nb in adj[cur]:
                if cur == u and nb == v:
                    continue
                if nb == v:
                    ring = path + [v]
                    break
                if nb not in seen:
                    seen.add(nb)
                    q.append((nb, path + [nb]))
            if ring is not None:
                break
        if ring is None or len(ring) < 3:
            continue
        rcx = sum(atoms[k]["x"] for k in ring) / len(ring)
        rcy = sum(atoms[k]["y"] for k in ring) / len(ring)
        ax, ay = atoms[u]["x"], atoms[u]["y"]
        bx, by = atoms[v]["x"], atoms[v]["y"]
        ux, uy = _unit(bx - ax, by - ay)
        nlx, nly = uy, -ux
        mx, my = (ax + bx) / 2.0, (ay + by) / 2.0
        dot = (rcx - mx) * nlx + (rcy - my) * nly
        if abs(dot) > 1e-4:
            sides[(u, v)] = 1.0 if dot > 0.0 else -1.0
    return sides


def _bond_stroke_profile(
    pa: tuple[float, float],
    pb: tuple[float, float],
    order: int,
    double_pos: str | None = None,
    in_ring_side: float | None = None,
) -> dict:
    """Exact ChemDraw ACS 1996 multi-stroke geometry for bond ``pa -> pb`` (screen +y down).

    Defines ``u = unit(pb - pa)`` and ``n_left = (uy, -ux)`` (left of ``pa -> pb`` on screen).
    ``d = max(0.18 * blen, 2.4)`` matches ChemDraw's 18% BondSpacing.
    Returns ``n_left``, ``left_ext``, ``right_ext``, ``d``, and ``rails`` (offset pi-stroke segments).
    """
    blen = max(math.dist(pa, pb), 4.0)
    ux, uy = _unit(pb[0] - pa[0], pb[1] - pa[1])
    nlx, nly = uy, -ux
    d = max(0.18 * blen, 2.4)
    trim = min(0.15 * blen, 2.6)
    qa = (pa[0] + ux * trim, pa[1] + uy * trim)
    qb = (pb[0] - ux * trim, pb[1] - uy * trim)

    def _rail(off: float) -> tuple[tuple[float, float], tuple[float, float]]:
        return (
            (qa[0] + nlx * off, qa[1] + nly * off),
            (qb[0] + nlx * off, qb[1] + nly * off),
        )

    if order <= 1:
        return {"n_left": (nlx, nly), "left_ext": 0.0, "right_ext": 0.0, "d": d, "order": order, "rails": []}
    if order >= 3:
        return {
            "n_left": (nlx, nly), "left_ext": d, "right_ext": d, "d": d, "order": order,
            "rails": [_rail(-d), _rail(d)],
        }
    # order == 2
    if double_pos == "Center":
        return {
            "n_left": (nlx, nly), "left_ext": 0.5 * d, "right_ext": 0.5 * d, "d": d, "order": 2,
            "rails": [_rail(-0.5 * d), _rail(0.5 * d)],
        }
    # CDXML DoublePosition is defined in y-up math coordinates: in y-down screen space,
    # "Right" draws the second bond along +n_left (screen-left) and "Left" along -n_left.
    if double_pos == "Right":
        return {
            "n_left": (nlx, nly), "left_ext": d, "right_ext": 0.0, "d": d, "order": 2,
            "rails": [_rail(d)],
        }
    if double_pos == "Left":
        return {
            "n_left": (nlx, nly), "left_ext": 0.0, "right_ext": d, "d": d, "order": 2,
            "rails": [_rail(-d)],
        }
    if in_ring_side in (-1.0, 1.0):
        return {
            "n_left": (nlx, nly),
            "left_ext": d if in_ring_side > 0 else 0.0,
            "right_ext": d if in_ring_side < 0 else 0.0,
            "d": d,
            "order": 2,
            "rails": [_rail(in_ring_side * d)],
        }
    # Acyclic double bond with ChemDraw automatic DoublePosition (Center +/-0.5d or single-side +/-d):
    # use full 1.0*d outer stroke extent so curved arrows never touch or skim a side-offset pi stroke.
    return {
        "n_left": (nlx, nly),
        "left_ext": d,
        "right_ext": d,
        "d": d,
        "order": 2,
        "rails": [_rail(-0.55 * d), _rail(0.55 * d)],
    }


def _offset_point_from_bond(
    pt: tuple[float, float],
    other_pt: tuple[float, float],
    chord_normal: tuple[float, float],
    profile: dict | None,
    clearance: float,
    *,
    use_chord_normal: bool = False,
) -> tuple[float, float]:
    """Offset a bond-midpoint endpoint along the bond's OWN normal outside its outermost rendered
    stroke on the side facing ``other_pt`` (or along ``chord_normal`` when ``use_chord_normal`` is
    True, enabling clean outer-face departure/arrival around acute vertices or interior pi rails)."""
    if profile is None:
        return (pt[0] + chord_normal[0] * clearance, pt[1] + chord_normal[1] * clearance)
    nlx, nly = profile["n_left"]
    if use_chord_normal:
        dot_cn = chord_normal[0] * nlx + chord_normal[1] * nly
        if abs(dot_cn) > 0.15:
            s_dir = 1.0 if dot_cn >= 0.0 else -1.0
        else:
            vx, vy = other_pt[0] - pt[0], other_pt[1] - pt[1]
            vlen = math.hypot(vx, vy) or 1.0
            s_dir = 1.0 if ((vx * nlx + vy * nly) / vlen) >= 0.0 else -1.0
    else:
        vx, vy = other_pt[0] - pt[0], other_pt[1] - pt[1]
        vlen = math.hypot(vx, vy) or 1.0
        dot_other = (vx * nlx + vy * nly) / vlen
        if abs(dot_other) > 0.22:
            s_dir = 1.0 if dot_other > 0.0 else -1.0
        else:
            dot_cn = chord_normal[0] * nlx + chord_normal[1] * nly
            s_dir = 1.0 if dot_cn >= 0.0 else -1.0
    ext = profile["left_ext"] if s_dir > 0.0 else profile["right_ext"]
    off = ext + clearance
    return (pt[0] + s_dir * nlx * off, pt[1] + s_dir * nly * off)


def _arc(
    src,
    src_r: float,
    dst,
    dst_r: float,
    side: float,
    scale: float,
    *,
    from_bond_offset: bool = False,
    to_bond_offset: bool = False,
    from_bond_profile: dict | None = None,
    to_bond_profile: dict | None = None,
    use_chord_normal: bool = False,
) -> dict:
    """A circular arc from ``src`` to ``dst`` that bulges to ``side`` of the chord.

    The bulge (the sagitta) is 0.45 of the chord, kept between BULGE_MIN and BULGE_MAX and
    multiplied by ``scale``, capped so the subtended sweep never exceeds 188 deg; ``side`` +1
    or -1 picks the normal (-uy, ux) or its opposite. Bond-midpoint endpoints are offset along
    the bond's own normal outside its outermost parallel stroke (Rule 1 & Rule 2).
    """
    ux0, uy0 = _unit(dst[0] - src[0], dst[1] - src[1])
    nx, ny = -uy0 * side, ux0 * side
    src_clear = 2.20 if (from_bond_profile and from_bond_profile.get("order", 1) >= 2) else 1.55
    dst_clear = 2.20 if (to_bond_profile and to_bond_profile.get("order", 1) >= 2) else 1.60
    eff_src = (
        _offset_point_from_bond(src, dst, (nx, ny), from_bond_profile, src_clear, use_chord_normal=use_chord_normal)
        if from_bond_offset else src
    )
    eff_dst = (
        _offset_point_from_bond(dst, src, (nx, ny), to_bond_profile, dst_clear, use_chord_normal=use_chord_normal)
        if to_bond_offset else dst
    )
    chord = max(math.dist(eff_src, eff_dst), 1.0)
    ux, uy = _unit(eff_dst[0] - eff_src[0], eff_dst[1] - eff_src[1])
    nx, ny = -uy * side, ux * side
    height = min(max(0.45 * chord, BULGE_MIN), BULGE_MAX) * scale
    if chord < 15.0:
        height = min(height, min(0.36 * chord * scale, 0.42 * chord))
    # Hard cap: never exceed 188 deg total subtended angle (prevents giant 248 deg balloon loops).
    max_height = 0.5 * chord * math.tan(math.radians(188.0) / 4.0)
    height = max(min(height, max_height), 1.0)
    radius = chord * chord / (8.0 * height) + height / 2.0
    mx, my = (eff_src[0] + eff_dst[0]) / 2.0, (eff_src[1] + eff_dst[1]) / 2.0
    centre = (mx - nx * (radius - height), my - ny * (radius - height))
    total = 4.0 * math.atan(2.0 * height / chord)          # the angle the whole arc subtends
    begin = _up_angle(eff_src, centre)
    apex = (mx + nx * height, my + ny * height)

    def at(angle):
        return centre[0] + radius * math.cos(angle), centre[1] - radius * math.sin(angle)
    # Turn the way that passes the apex half-way: anticlockwise (+1) or clockwise (-1) on the page.
    turn = 1.0 if math.dist(at(begin + total / 2.0), apex) <= math.dist(at(begin - total / 2.0), apex) else -1.0
    eff_src_r = min(src_r, 0.45 * chord) if chord < 15.0 else src_r
    eff_dst_r = min(dst_r, 0.45 * chord) if chord < 15.0 else dst_r
    trim_src = 2.0 * math.asin(min(1.0, eff_src_r / (2.0 * radius)))
    trim_dst = 2.0 * math.asin(min(1.0, eff_dst_r / (2.0 * radius)))
    sweep = max(total - trim_src - trim_dst, 0.15 * total)
    first = begin + turn * trim_src
    pts = [at(first + turn * sweep * k / SAMPLES) for k in range(SAMPLES + 1)]
    return {"centre": centre, "radius": radius, "sweep": turn * sweep, "pts": pts}


def _short_hook_arc(
    other_pt: tuple[float, float],
    atom_pt: tuple[float, float],
    is_bond_to_atom: bool,
    atom_pad: tuple[float, float, float, float],
    side: float,
    scale: float,
    *,
    tucked: bool = False,
    from_lone_pair: bool = False,
    end_cap: bool = False,
    bond_profile: dict | None = None,
) -> dict:
    """Dedicated ChemDraw-style short-hook arc for bond <-> endpoint-atom moves (heterolysis,
    lone-pair push into adjacent bond, carbonyl pi-cleavage). Guarantees radius >= 5.8 pt
    (>= 0.40 BL), 95-145 deg sweep, multi-stroke-aware bond standoff (Rule 3), and landing
    outside the target atom's printed label box. When ``tucked`` is True (for spiro/ring-junction
    carbons), the tip lands beside the atom before the junction rather than overshooting into
    ring bonds. When ``end_cap`` is True (for wide multi-letter labels like OH/OTs), the tip
    lands cleanly past the outer end of the heteroatom instead of swinging wide past trailing text."""
    blen = max(math.dist(other_pt, atom_pt), 8.0)
    ux, uy = _unit(atom_pt[0] - other_pt[0], atom_pt[1] - other_pt[1])
    nx, ny = -uy * side, ux * side
    dl, dr, du, dd = atom_pad
    lp_extra = 3.2 if (from_lone_pair and not is_bond_to_atom) else 0.0
    if dl == 0.0 and dr == 0.0 and du == 0.0 and dd == 0.0:
        if tucked:
            ex, ey = _unit(0.95 * nx - 0.18 * ux, 0.95 * ny - 0.18 * uy)
            edge_r = 4.0 + lp_extra + max(scale - 1.0, 0.0) * 1.0
        else:
            ex, ey = _unit(0.86 * nx + 0.36 * ux, 0.86 * ny + 0.36 * uy)
            edge_r = 4.0 + lp_extra + max(scale - 1.0, 0.0) * 1.4
    else:
        if end_cap:
            ex, ey = _unit(0.45 * nx + 0.89 * ux, 0.45 * ny + 0.89 * uy)
        elif tucked:
            ex, ey = _unit(0.95 * nx - 0.28 * ux, 0.95 * ny - 0.28 * uy)
        elif is_bond_to_atom:
            # Aim beside the heteroatom's flank so the curved tip visibly hooks inward into the atom label
            ex, ey = _unit(0.96 * nx - 0.12 * ux, 0.96 * ny - 0.12 * uy)
        else:
            ex, ey = _unit(0.88 * nx + 0.32 * ux, 0.88 * ny + 0.32 * uy)
        # Exact ray-exit distance from atom center to its printed label rectangle [-dl, dr] x [-du, dd],
        # never clamped below the actual label width (so multi-letter labels like "OH" are never pierced).
        ray_x = (dr / ex) if ex > 1e-4 else ((-dl / ex) if ex < -1e-4 else 99.0)
        ray_y = (dd / ey) if ey > 1e-4 else ((-du / ey) if ey < -1e-4 else 99.0)
        pad_r = 2.4 if (is_bond_to_atom and not end_cap) else 2.8
        edge_r = max(min(ray_x, ray_y) + pad_r + lp_extra + max(scale - 1.0, 0.0) * 0.9, 5.2 + lp_extra)
    stroke_ext = 0.0
    hook_clear = 1.55
    if bond_profile is not None:
        nlx, nly = bond_profile["n_left"]
        stroke_ext = bond_profile["left_ext"] if (nx * nlx + ny * nly) >= 0.0 else bond_profile["right_ext"]
        if bond_profile.get("order", 1) >= 2:
            # Terminal C=O / C=N double bonds render Center (+/-0.5d); keep a crisp 2.0 pt air gap outside the stroke
            stroke_ext = min(stroke_ext, 0.65 * bond_profile["d"])
            hook_clear = 2.00
    bond_off = stroke_ext + hook_clear + max(scale - 1.0, 0.0) * 0.55
    bond_frac = 0.50 if not is_bond_to_atom else (0.26 if tucked else (0.46 if end_cap else 0.44))
    p_bond = (other_pt[0] + bond_frac * blen * ux + bond_off * nx,
              other_pt[1] + bond_frac * blen * uy + bond_off * ny)
    p_atom = (atom_pt[0] + edge_r * ex, atom_pt[1] + edge_r * ey)
    p0, p1 = (p_bond, p_atom) if is_bond_to_atom else (p_atom, p_bond)
    chord = max(math.dist(p0, p1), 8.0)
    cux, cuy = _unit(p1[0] - p0[0], p1[1] - p0[1])
    cnx, cny = -cuy, cux
    hook_side = 1.0 if (cnx * nx + cny * ny) >= 0.0 else -1.0
    hnx, hny = cnx * hook_side, cny * hook_side
    if tucked:
        height = min(0.24 * chord + 0.6 * max(scale - 1.0, 0.0), 0.32 * chord)
    elif is_bond_to_atom and not end_cap and (dl > 0 or dr > 0 or du > 0 or dd > 0):
        # Fuller textbook ChemDraw hook (~135-145 deg) so the tip turns visibly inward into the heteroatom
        height = min(0.38 * chord + 0.75 * max(scale - 1.0, 0.0), 0.46 * chord)
    else:
        height = min(0.28 * chord + 0.75 * max(scale - 1.0, 0.0), 0.36 * chord)
    radius = chord * chord / (8.0 * height) + height / 2.0
    mx, my = (p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0
    centre = (mx - hnx * (radius - height), my - hny * (radius - height))
    sweep = 4.0 * math.atan(2.0 * height / chord)
    begin = _up_angle(p0, centre)
    apex = (mx + hnx * height, my + hny * height)

    def at(angle):
        return centre[0] + radius * math.cos(angle), centre[1] - radius * math.sin(angle)

    turn = 1.0 if math.dist(at(begin + sweep / 2.0), apex) <= math.dist(at(begin - sweep / 2.0), apex) else -1.0
    pts = [at(begin + turn * sweep * k / SAMPLES) for k in range(SAMPLES + 1)]
    return {"centre": centre, "radius": radius, "sweep": turn * sweep, "pts": pts}


def _shift_arc(arc: dict, dy: float) -> dict:
    return {**arc, "centre": (arc["centre"][0], arc["centre"][1] + dy),
            "pts": [(x, y + dy) for x, y in arc["pts"]]}


def _pt_box_dist(px: float, py: float, box: tuple[float, float, float, float]) -> float:
    x1, y1, x2, y2 = box
    return math.hypot(max(x1 - px, 0.0, px - x2), max(y1 - py, 0.0, py - y2))


def _box_hits(points, text_boxes: list[dict], endpoint_atom_keys: set, bond_atom_keys: set | None = None) -> list[dict]:
    """Printed atom, abbreviation, compound-label or condition text boxes an arrow slices or grazes."""
    if not text_boxes:
        return []
    b_atoms = bond_atom_keys or set()
    found: dict[Any, dict] = {}
    for tb in text_boxes:
        if tb["key"] in endpoint_atom_keys:
            continue
        box = tb["box"]
        # For atoms terminating a moved bond (e.g. O in O-C or PMP in C-PMP), check the interior body
        # points[3:-3] so starting/landing at the bond midpoint does not false-flag the adjacent label.
        samples = points[3:-3] if (tb["key"] in b_atoms and len(points) > 6) else points[1:-1]
        if any(_pt_box_dist(x, y, box) < BOX_CLEARANCE for x, y in samples):
            found[tb["key"]] = tb
    return list(found.values())


def _hits(points, atoms: list[dict], skip: set) -> list[dict]:
    found: dict[Any, dict] = {}
    samples = points[1:-1]
    for atom in atoms:
        if atom["key"] in skip:
            continue
        if any(math.hypot(x - atom["x"], y - atom["y"]) < atom["reach"] for x, y in samples):
            found[atom["key"]] = atom
    return list(found.values())


def _segment_distance(p, q, a, b) -> float:
    """Shortest distance between the segments p-q and a-b."""
    def point(c, s, t):
        dx, dy = t[0] - s[0], t[1] - s[1]
        length = dx * dx + dy * dy
        u = 0.0 if not length else max(0.0, min(1.0, ((c[0] - s[0]) * dx + (c[1] - s[1]) * dy) / length))
        return math.hypot(c[0] - s[0] - u * dx, c[1] - s[1] - u * dy)

    def side(o, s, t):
        return (t[0] - s[0]) * (o[1] - s[1]) - (t[1] - s[1]) * (o[0] - s[0])
    if side(a, p, q) * side(b, p, q) < 0 and side(p, a, b) * side(q, a, b) < 0:
        return 0.0
    return min(point(p, a, b), point(q, a, b), point(a, p, q), point(b, p, q))


def _bond_hits(
    points,
    bonds: list[dict],
    skip: set,
    *,
    moved_bonds: set | None = None,
    endpoint_pts: list[tuple[float, float]] | None = None,
    incident_crossing_only: bool = False,
) -> list[dict]:
    """Bonds an arrow cuts or grazes.

    When ``moved_bonds`` is provided, only the exact bond(s) participating in the electron move
    are wholly exempt; other bonds incident to ``src`` or ``dst`` flag grazing/crossings during
    routing (and actual geometric crossings during hard self-check) outside a 4.5 pt grace zone.
    """
    found = []
    for bond in bonds:
        if moved_bonds is not None:
            if bond["key"] in moved_bonds:
                continue
            is_incident = bool(bond["atoms"] & skip)
            thresh = 1e-6 if (is_incident and incident_crossing_only) else BOND_CLEARANCE
            hit = False
            for p, q in zip(points, points[1:]):
                if is_incident and endpoint_pts:
                    mx, my = (p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0
                    if any(math.hypot(mx - ep[0], my - ep[1]) < 4.5 for ep in endpoint_pts):
                        continue
                if _segment_distance(p, q, bond["a"], bond["b"]) < thresh:
                    hit = True
                    break
            if hit:
                found.append(bond)
        else:
            if bond["atoms"] & skip:
                continue
            if any(_segment_distance(p, q, bond["a"], bond["b"]) < BOND_CLEARANCE for p, q in zip(points, points[1:])):
                found.append(bond)
    return found


def _tangent_penalties(points, bonds: list[dict], endpoint_atom_keys: set, moved_bonds: set) -> int:
    """Count departure/arrival tangents that leave or land nearly collinear with a non-moved incident bond."""
    if not endpoint_atom_keys or len(points) < 3:
        return 0
    bad = 0
    v_start = _unit(points[1][0] - points[0][0], points[1][1] - points[0][1])
    v_end = _unit(points[-2][0] - points[-1][0], points[-2][1] - points[-1][1])
    for bond in bonds:
        if bond["key"] in moved_bonds:
            continue
        shared = bond["atoms"] & endpoint_atom_keys
        if not shared:
            continue
        pa, pb = bond["a"], bond["b"]
        for end_pt, v_tan in ((points[0], v_start), (points[-1], v_end)):
            da, db = math.dist(end_pt, pa), math.dist(end_pt, pb)
            if min(da, db) > 9.5:
                continue
            root_pt, far_pt = (pa, pb) if da <= db else (pb, pa)
            b_dir = _unit(far_pt[0] - root_pt[0], far_pt[1] - root_pt[1])
            if v_tan[0] * b_dir[0] + v_tan[1] * b_dir[1] > 0.85:  # within ~32 deg of bond ray
                bad += 1
    return bad


def _arrows_clash(first, second, *, shared_fishhook_head: bool = False) -> bool:
    """Whether two arrows (sampled source to target) run into each other.

    Their heads may not come within HEAD_CLEARANCE, nor their bodies within ARROW_CLEARANCE;
    the first TAIL_SHARE of each is left out, as two arrows may leave the same atom.
    When two 1e- fishhook arrows deliberately meet at the same target (radical bond formation
    or beta-scission), their tips may converge without flagging a head clash.
    """
    if not shared_fishhook_head and math.dist(first[-1], second[-1]) < HEAD_CLEARANCE:
        return True
    s_idx = int(len(first) * TAIL_SHARE)
    head_share = 0.30
    e_a = max(s_idx + 1, len(first) - int(len(first) * head_share)) if shared_fishhook_head else len(first)
    e_b = max(s_idx + 1, len(second) - int(len(second) * head_share)) if shared_fishhook_head else len(second)
    a, b = first[s_idx:e_a], second[s_idx:e_b]
    return any(_segment_distance(p, q, r, t) < ARROW_CLEARANCE for p, q in zip(a, a[1:]) for r, t in zip(b, b[1:]))


def _row_charge_spots(row: list[dict]) -> list[tuple[float, float]]:
    """Estimated open-bisector positions of circled formal charges on a row, used as soft
    obstacles so curved arrows avoid stealing a charged atom's only open charge sector."""
    spots: list[tuple[float, float]] = []
    for item in row:
        if item["t"] != "frag":
            continue
        frag = item["inst"].frag
        vis = _vis_atom_set(frag)
        idx_map = {a["index"]: k for k, a in enumerate(frag.atoms)}
        nbs: dict[int, list[float]] = {i: [] for i in vis}
        for b in frag.bonds:
            i, j = idx_map.get(b.get("atom1")), idx_map.get(b.get("atom2"))
            if i is None or j is None or i not in vis or j not in vis:
                continue
            ai, aj = frag.atoms[i], frag.atoms[j]
            nbs[i].append(math.atan2(aj["y"] - ai["y"], aj["x"] - ai["x"]))
            nbs[j].append(math.atan2(ai["y"] - aj["y"], ai["x"] - aj["x"]))
        for i in vis:
            a = frag.atoms[i]
            if abs(int(a.get("charge") or 0)) != 1:
                continue
            angs = sorted(nbs.get(i) or [])
            if not angs:
                bis = -math.pi / 4.0
            elif len(angs) == 1:
                bis = angs[0] + math.pi
            else:
                best_gap, bis = -1.0, -math.pi / 2.0
                for k in range(len(angs)):
                    a0 = angs[k]
                    a1 = angs[(k + 1) % len(angs)] + (2.0 * math.pi if k + 1 == len(angs) else 0.0)
                    gap = a1 - a0
                    if gap > best_gap:
                        best_gap = gap
                        bis = a0 + gap / 2.0
            reach = 8.0 if a.get("symbol", "C") == "C" else 11.2
            spots.append((a["x"] + reach * math.cos(bis), a["y"] + reach * math.sin(bis)))
    return spots


def _own_box_hits(points, text_boxes: list[dict], endpoint_atom_keys: set) -> int:
    """Count if an arrow's tail, arrowhead tip, or interior body cuts into its own endpoint's printed label box."""
    if not text_boxes or not endpoint_atom_keys or len(points) < 2:
        return 0
    hits = 0
    for tb in text_boxes:
        if tb["key"] not in endpoint_atom_keys:
            continue
        box = tb["box"]
        if (
            _pt_box_dist(points[0][0], points[0][1], box) < 1.4
            or _pt_box_dist(points[-1][0], points[-1][1], box) < 1.4
            or any(_pt_box_dist(x, y, box) < 0.8 for x, y in points[1:-1])
        ):
            hits += 1
    return hits


def _endpoint_bond_hits(points, bonds: list[dict], moved_bonds: set) -> int:
    """Count if an arrow's arrowhead tip or tail sits within 2.5 pt of any non-moved bond stroke
    (including bonds incident to the target atom such as O-Ts, C-I, or spiro ring bonds)."""
    if len(points) < 2:
        return 0
    hits = 0
    p0, p1 = points[0], points[-1]
    for bond in bonds:
        if bond["key"] in moved_bonds:
            continue
        if _segment_distance(p1, p1, bond["a"], bond["b"]) < 2.2 or _segment_distance(p0, p0, bond["a"], bond["b"]) < 2.2:
            hits += 1
    return hits


def _moved_bond_self_crossings(points, bonds: list[dict], moved_bonds: set) -> int:
    """Count if an arrow's interior body slices back across its own source/target bond or pi-rail."""
    if not moved_bonds or len(points) < 5:
        return 0
    hits = 0
    interior = points[2:-2]
    for bond in bonds:
        if bond["key"] not in moved_bonds:
            continue
        if any(_segment_distance(p, q, bond["a"], bond["b"]) < 0.85 for p, q in zip(interior, interior[1:])):
            hits += 1
    return hits


def _choose_arc(
    src,
    src_r: float,
    dst,
    dst_r: float,
    *,
    atoms: list[dict],
    bonds: list[dict],
    skip: set,
    placed: list,
    bulge: float,
    centre,
    electrons: int = 2,
    dst_keys: set | None = None,
    text_boxes: list[dict] = (),
    moved_bonds: set | None = None,
    endpoint_atom_keys: set | None = None,
    from_is_bond: bool = False,
    to_is_bond: bool = False,
    from_bond_profile: dict | None = None,
    to_bond_profile: dict | None = None,
    short_hook: tuple | None = None,
    short_hook_other_key: tuple[int, int] | None = None,
    charge_spots: list[tuple[float, float]] = (),
    from_lone_pair: bool = False,
    move_side: str | None = None,
) -> dict:
    """Select the cleanest curved arrow using a weighted cost over text boxes, bonds, atoms,
    other arrows, endpoint tangents, radial arrival alignment, endpoint-bond/own-label clearance,
    reserved charge bisectors, arc sweep/radius quality, opposite-side carbonyl synergy, and
    outside-of-molecule preference."""
    best = None
    ep_atoms = endpoint_atom_keys if endpoint_atom_keys is not None else skip
    m_bonds = moved_bonds if moved_bonds is not None else set()
    ep_pts = [src, dst]
    eff_src_r = src_r + (2.8 if (from_lone_pair and not from_is_bond) else 0.0)
    hook_profile = from_bond_profile if (short_hook is not None and short_hook[2]) else to_bond_profile
    for height, scale in enumerate(HEIGHT_STEPS):
        for side in (-1.0, 1.0):
            synergy_pen = 0.0
            if short_hook is not None:
                if scale < 1.0:
                    continue
                other_pt, atom_pt, is_b2a, atom_pad = short_hook
                # Rule 3 synergy: if an earlier nucleophile arrow attacked the other end of this
                # double bond (e.g. Nu- -> C=O) from side S, prefer putting C=O -> O on the opposite side.
                if is_b2a and short_hook_other_key is not None:
                    hux, huy = _unit(atom_pt[0] - other_pt[0], atom_pt[1] - other_pt[1])
                    hnx, hny = -huy * side, hux * side
                    for prev_c in placed:
                        if isinstance(prev_c, dict) and short_hook_other_key in (prev_c.get("dst_keys") or set()):
                            p_pts = prev_c.get("pts") or []
                            if p_pts:
                                p_mid = p_pts[len(p_pts) // 2]
                                signed = (p_mid[0] - other_pt[0]) * hnx + (p_mid[1] - other_pt[1]) * hny
                                if signed > 1.5:
                                    synergy_pen += 55.0
                cand_arcs = [
                    (_short_hook_arc(other_pt, atom_pt, is_b2a, atom_pad, side, scale * bulge, tucked=False, from_lone_pair=from_lone_pair, bond_profile=hook_profile), synergy_pen),
                    (_short_hook_arc(other_pt, atom_pt, is_b2a, atom_pad, side, scale * bulge, tucked=True, from_lone_pair=from_lone_pair, bond_profile=hook_profile), 6.0 + synergy_pen),
                ]
                if is_b2a and max(atom_pad[0], atom_pad[1]) > 6.5:
                    cand_arcs.append((
                        _short_hook_arc(other_pt, atom_pt, is_b2a, atom_pad, side, scale * bulge, from_lone_pair=from_lone_pair, end_cap=True, bond_profile=hook_profile),
                        5.0 + synergy_pen,
                    ))
            else:
                cand_arcs = [(_arc(
                    src, eff_src_r, dst, dst_r, side, scale * bulge,
                    from_bond_offset=from_is_bond, to_bond_offset=to_is_bond,
                    from_bond_profile=from_bond_profile, to_bond_profile=to_bond_profile,
                ), 0.0)]
                if from_is_bond or to_is_bond:
                    cand_arcs.append((_arc(
                        src, eff_src_r, dst, dst_r, side, scale * bulge,
                        from_bond_offset=from_is_bond, to_bond_offset=to_is_bond,
                        from_bond_profile=from_bond_profile, to_bond_profile=to_bond_profile,
                        use_chord_normal=True,
                    ), 2.0))
                if not to_is_bond and dst_r == CARBON_STANDOFF:
                    cand_arcs.append((_arc(
                        src, eff_src_r, dst, dst_r + 1.8, side, scale * bulge,
                        from_bond_offset=from_is_bond, to_bond_offset=to_is_bond,
                        from_bond_profile=from_bond_profile, to_bond_profile=to_bond_profile,
                    ), 4.0))
            for arc, extra_pen in cand_arcs:
                points = arc["pts"]
                arrow_hits = 0
                for other in placed:
                    if isinstance(other, dict):
                        other_pts = other["pts"]
                        shared = (electrons == 1 and other.get("electrons") == 1
                                  and bool(dst_keys) and bool(dst_keys & other.get("dst_keys", set())))
                    else:
                        other_pts = other
                        shared = False
                    if _arrows_clash(points, other_pts, shared_fishhook_head=shared):
                        arrow_hits += 1
                chem_bonds = [b for b in bonds if not b.get("is_rarrow")]
                rarrow_bonds = [b for b in bonds if b.get("is_rarrow")]
                n_box = len(_box_hits(points, list(text_boxes), ep_atoms, skip - ep_atoms))
                n_own_box = _own_box_hits(points, list(text_boxes), ep_atoms)
                n_bond_cross = len(_bond_hits(
                    points, chem_bonds, skip, moved_bonds=moved_bonds, endpoint_pts=ep_pts,
                    incident_crossing_only=True,
                ))
                n_self_cross = _moved_bond_self_crossings(points, chem_bonds, m_bonds) if short_hook is None else 0
                n_bond_all = len(_bond_hits(points, chem_bonds, skip, moved_bonds=moved_bonds, endpoint_pts=ep_pts))
                n_bond_graze = max(0, n_bond_all - n_bond_cross)
                n_rarrow_cross = len(_bond_hits(
                    points, rarrow_bonds, skip, moved_bonds=moved_bonds, endpoint_pts=ep_pts,
                    incident_crossing_only=True,
                )) if rarrow_bonds else 0
                n_ep_bond = _endpoint_bond_hits(points, chem_bonds, m_bonds) if moved_bonds is not None else 0
                n_atom = len(_hits(points, atoms, skip))
                n_tan = _tangent_penalties(points, chem_bonds, ep_atoms, m_bonds) if moved_bonds is not None else 0
                n_chg = sum(
                    1 for cx_s, cy_s in charge_spots
                    if any(math.hypot(x - cx_s, y - cy_s) < 6.8 for x, y in points)
                )
                arrival_cost = 0.0
                if short_hook is None and len(points) >= 2 and math.dist(points[-1], dst) >= 1.5:
                    v_arr = _unit(points[-1][0] - points[-2][0], points[-1][1] - points[-2][1])
                    v_tgt = _unit(dst[0] - points[-1][0], dst[1] - points[-1][1])
                    cos_arr = v_arr[0] * v_tgt[0] + v_arr[1] * v_tgt[1]
                    arrival_cost = (1.0 - max(cos_arr, -1.0)) * 16.0 + (24.0 if cos_arr < 0.25 else 0.0)
                # Rule 1 & 2: discourage shallow (< 35 deg) skimming departure/arrival along a double/triple bond
                db_angle_pen = 0.0
                if short_hook is None and len(points) >= 2:
                    if from_is_bond and from_bond_profile and from_bond_profile.get("order", 1) >= 2:
                        nlx_b, nly_b = from_bond_profile["n_left"]
                        v_dep = _unit(points[1][0] - points[0][0], points[1][1] - points[0][1])
                        if abs(v_dep[0] * (-nly_b) + v_dep[1] * nlx_b) > 0.819:  # cos(35 deg)
                            db_angle_pen += 95.0
                    if to_is_bond and to_bond_profile and to_bond_profile.get("order", 1) >= 2:
                        nlx_b, nly_b = to_bond_profile["n_left"]
                        v_in = _unit(points[-1][0] - points[-2][0], points[-1][1] - points[-2][1])
                        if abs(v_in[0] * (-nly_b) + v_in[1] * nlx_b) > 0.819:
                            db_angle_pen += 65.0
                sweep_deg = abs(math.degrees(arc["sweep"]))
                arc_len = arc["radius"] * abs(arc["sweep"])
                eff_chord = math.dist(points[0], points[-1]) if len(points) >= 2 else 0.0
                cramped_pen = 0.0
                if short_hook is None and eff_chord < 7.0:
                    cramped_pen += 90.0 * (7.0 - eff_chord) / 7.0 + (60.0 if eff_chord < 5.5 else 0.0)
                mid = points[SAMPLES // 2]
                side_pen = 0.0
                if centre is not None:
                    d_mid = math.hypot(mid[0] - centre[0], mid[1] - centre[1])
                    pref = -d_mid
                    if move_side in ("outside", "inside"):
                        chord_mid = ((src[0] + dst[0]) / 2.0, (src[1] + dst[1]) / 2.0)
                        d_chord = math.hypot(chord_mid[0] - centre[0], chord_mid[1] - centre[1])
                        if move_side == "outside" and d_mid <= d_chord + 0.5:
                            side_pen = 180.0
                        elif move_side == "inside" and d_mid >= d_chord - 0.5:
                            side_pen = 180.0
                else:
                    pref = mid[1]
                cost = (
                    240.0 * n_bond_cross
                    + 240.0 * n_self_cross
                    + 190.0 * n_box
                    + 180.0 * arrow_hits
                    + 140.0 * n_own_box
                    + 85.0 * n_rarrow_cross
                    + 65.0 * n_ep_bond
                    + 70.0 * n_chg
                    + 45.0 * n_bond_graze
                    + 35.0 * n_atom
                    + 20.0 * n_tan
                    + arrival_cost
                    + db_angle_pen
                    + cramped_pen
                    + side_pen
                    + extra_pen
                    + (0.55 * max(0.0, sweep_deg - 130.0) if short_hook is None else 0.0)
                    + (60.0 if sweep_deg > 175.0 else 0.0)
                    + (250.0 if sweep_deg > 195.0 else 0.0)
                    + (100.0 if arc["radius"] < 5.6 else 0.0)
                    + 4.0 * height
                    + 0.08 * arc_len
                    + 0.02 * pref
                )
                if best is None or cost < best[0]:
                    best = (cost, arc)
    return best[1]


def _vis_atom_set(frag: Any) -> set[int]:
    vis = getattr(frag, "_vis_atoms", None)
    return set(vis) if vis is not None else set(range(len(frag.atoms)))


def _row_bonds(row: list[dict], y_arrow: float = 0.0) -> list[dict]:
    """The drawn (visible, non-abbreviated) bonds and straight reaction-arrow shafts of a row."""
    found = []
    for item in row:
        if item["t"] == "arrow":
            found.append({
                "key": ("rarrow", id(item)),
                "label": "a reaction arrow",
                "a": (item["tail"], y_arrow),
                "b": (item["head"], y_arrow),
                "atoms": set(),
                "is_rarrow": True,
            })
            continue
        if item["t"] != "frag":
            continue
        frag = item["inst"].frag
        atoms = frag.atoms
        vis = _vis_atom_set(frag)
        number = {a["index"]: k for k, a in enumerate(atoms)}
        ring_sides = _frag_ring_sides(frag)
        for bond in frag.bonds:
            i, j = number.get(bond.get("atom1")), number.get(bond.get("atom2"))
            if i is None or j is None or i not in vis or j not in vis:
                continue
            pa = (atoms[i]["x"], atoms[i]["y"])
            pb = (atoms[j]["x"], atoms[j]["y"])
            u_b, v_b = min(i, j), max(i, j)
            bkey = ("bond", item["inst"].uid, u_b, v_b)
            blbl = f"the {item['inst'].species} bond {u_b}-{v_b}"
            batoms = {(item["inst"].uid, i), (item["inst"].uid, j)}
            found.append({"key": bkey, "label": blbl, "a": pa, "b": pb, "atoms": batoms})
            order = int(bond.get("order", 1))
            if order >= 2:
                rs = ring_sides.get((u_b, v_b))
                if rs is not None and i > j:
                    rs = -rs
                prof = _bond_stroke_profile(
                    pa, pb, order, bond.get("double_pos") or bond.get("double_position"), in_ring_side=rs
                )
                for ra, rb in prof["rails"]:
                    found.append({
                        "key": bkey,
                        "label": blbl,
                        "a": ra,
                        "b": rb,
                        "atoms": batoms,
                        "pi_rail": True,
                    })
    return found


def _label_obstacles(row: list[dict]) -> list[dict]:
    """The compound numbers under the structures, so an arrow does not run through them."""
    found = []
    for item in row:
        if item["t"] == "frag" and item["inst"].frag.ref.label:
            frag = item["inst"].frag
            eff_b = _host_bottom_y(row, item["inst"]) if not item.get("hover_host") else frag.bbox[3]
            found.append({"key": ("label", item["inst"].uid), "label": f"the label {frag.ref.label}",
                          "x": (frag.bbox[0] + frag.bbox[2]) / 2.0, "y": eff_b + 11.0,
                          "reach": LABEL_OBSTACLE})
    return found


def _row_text_boxes(row: list[dict], y_offset: float = 0.0, circled_charges: bool = False) -> list[dict]:
    """Exact printed text rectangles for visible atom/abbreviation labels, compound labels,
    and reaction-arrow conditions on a row."""
    found: list[dict] = []
    for item in row:
        if item["t"] == "frag":
            inst = item["inst"]
            frag = inst.frag
            vis = _vis_atom_set(frag)
            vis_labels = getattr(frag, "_vis_labels", None) or {}
            vis_texts = getattr(frag, "_vis_label_texts", None) or {}
            for idx in vis:
                if idx not in vis_labels:
                    continue
                ax, ay = frag.atoms[idx]["x"], frag.atoms[idx]["y"]
                dl, dr, du, dd = vis_labels[idx]
                txt = vis_texts.get(idx, f"atom {idx}")
                found.append({
                    "key": (inst.uid, idx),
                    "label": f"the {inst.species} label {txt!r}",
                    "box": (ax - dl, ay - du, ax + dr, ay + dd),
                })
            if frag.ref.label:
                drop = _frag_label_drop(frag, circled_charges)
                eff_b = _host_bottom_y(row, inst) if not item.get("hover_host") else frag.bbox[3]
                bx = _text_box(frag.ref.label, frag.cx, eff_b + drop, "Center", 10.0)
                found.append({"key": ("label", inst.uid), "label": f"the label {frag.ref.label}", "box": bx})
        elif item["t"] == "arrow":
            mid = (item["tail"] + item["head"]) / 2.0
            y = y_offset
            if item.get("cross_eq"):
                ceq = item["cross_eq"]
                to_t = normalize_condition_text(str(ceq.get("to") or "")).strip()
                from_t = normalize_condition_text(str(ceq.get("from") or "")).strip()
                if to_t:
                    found.append({"key": ("ceq_to", id(item)), "label": f"the text {to_t!r}",
                                  "box": _text_box(to_t, mid, y - 24.0, "Center", 10.0)})
                if from_t:
                    found.append({"key": ("ceq_from", id(item)), "label": f"the text {from_t!r}",
                                  "box": _text_box(from_t, mid, y + 30.0, "Center", 10.0)})
            if item.get("above"):
                txt = "\n".join(item["above"])
                below_bl = (len(item["above"]) - 1) * R._LINE_ADVANCE + R._DESCENT
                extra_up = 26.0 if isinstance(item.get("above_arc"), dict) else (32.0 if item.get("cross_eq") else 0.0)
                found.append({"key": ("above", id(item)), "label": f"the condition {txt!r}",
                              "box": _text_box(txt, mid, y - LAYOUT_BELOW_GAP - below_bl - extra_up, "Center", 10.0)})
            if item.get("below"):
                txt = "\n".join(item["below"])
                extra_dn = 32.0 if item.get("cross_eq") else 0.0
                found.append({"key": ("below", id(item)), "label": f"the condition {txt!r}",
                              "box": _text_box(txt, mid, y + LAYOUT_BELOW_GAP + R._CAP_HEIGHT + extra_dn, "Center", 10.0)})
    return found


def _lone_pair_species_map(brief: dict, grounded: list[dict]) -> dict[str, set[int]]:
    """Map species_id -> set of heavy-atom indices that should render a native ChemDraw LonePair (..)."""
    lp_map: dict[str, set[int]] = {}
    for entry in brief.get("species") or []:
        if not isinstance(entry, dict) or not entry.get("id"):
            continue
        sp_id = str(entry["id"])
        if entry.get("lone_pairs"):
            lp_map.setdefault(sp_id, set()).update(int(i) for i in entry["lone_pairs"])
    if brief.get("lone_pairs") is True:
        mols_by_id = {g["id"]: Chem.MolFromSmiles(g["smiles"]) for g in grounded if g.get("smiles")}
        for step in brief.get("steps") or []:
            for mv in step.get("moves") or []:
                src = mv.get("from") or {}
                sp_id = src.get("species")
                a_idx = src.get("atom")
                if sp_id in mols_by_id and a_idx is not None and mv.get("electrons", 2) == 2:
                    atom = mols_by_id[sp_id].GetAtomWithIdx(int(a_idx))
                    if atom.GetAtomicNum() != 6 and atom.GetFormalCharge() <= 0 and _lone_pairs(atom) > 0:
                        lp_map.setdefault(sp_id, set()).add(int(a_idx))
    return lp_map


def _row_curves(
    brief: dict,
    step_insts: list[dict],
    rows: list[list[dict]],
    bulge: float,
    lp_map: dict[str, set[int]] | None = None,
) -> dict[int, list[dict]]:
    """Curved arrows in row-local coordinates, keyed by row."""
    lp_by_species = lp_map or {}
    head_scale = float(brief.get("arrow_head_scale") or 1.0)
    bond_scale = float(brief.get("bond_scale") or 1.0)
    arc_lw = f"{float(ACS_LINE_WIDTH) * max(1.0, min(bond_scale, 1.30)):.2f}"
    atoms_by_row: dict[int, list[dict]] = {}
    for row_index, row in enumerate(rows):
        atoms_by_row[row_index] = [
            {"key": (item["inst"].uid, number), "label": f"{item['inst'].species} atom {number}",
             "x": a["x"], "y": a["y"], "reach": _reach(a)}
            for item in row if item["t"] == "frag"
            for vis in (_vis_atom_set(item["inst"].frag),)
            for number, a in enumerate(item["inst"].frag.atoms) if number in vis
        ] + _label_obstacles(row)
    bonds_by_row = {row_index: _row_bonds(row) for row_index, row in enumerate(rows)}
    use_circled = brief.get("charges") == "circled"
    boxes_by_row = {row_index: _row_text_boxes(row, y_offset=0.0, circled_charges=use_circled) for row_index, row in enumerate(rows)}
    charges_by_row = {row_index: (_row_charge_spots(row) if use_circled else []) for row_index, row in enumerate(rows)}
    curves: dict[int, list[dict]] = {i: [] for i in range(len(rows))}
    if brief.get("draw_moves") is False:
        return curves
    for number, step in enumerate(brief["steps"], 1):
        subs = step_insts[number - 1]["subs"]
        for index, move in enumerate(step.get("moves") or [], 1):
            m_from, m_to = move["from"], move["to"]
            src_inst, dst_inst = subs[m_from["species"]], subs[m_to["species"]]
            (sx, sy), src_r, src_keys = _anchor(src_inst, m_from)
            (tx, ty), dst_r, dst_keys = _anchor(dst_inst, m_to)
            row = src_inst.row
            skip = src_keys | dst_keys
            from_is_bond = m_from.get("bond") is not None
            to_is_bond = m_to.get("bond") is not None
            # For two long bonds meeting at a sharp acute vertex (< ~68 deg, e.g. Li-O-C in a chair TS),
            # shifting anchors slightly past the midpoint away from the shared vertex prevents the
            # bond-normal offsets from collapsing the chord to a tiny 4 pt hook.
            if src_inst is dst_inst and from_is_bond and to_is_bond:
                f_pair, t_pair = list(m_from["bond"]), list(m_to["bond"])
                shared_v = set(f_pair) & set(t_pair)
                if len(shared_v) == 1:
                    v_idx = next(iter(shared_v))
                    o1 = f_pair[1] if f_pair[0] == v_idx else f_pair[0]
                    o2 = t_pair[1] if t_pair[0] == v_idx else t_pair[0]
                    atoms_s = src_inst.frag.atoms
                    pv = (atoms_s[v_idx]["x"], atoms_s[v_idx]["y"])
                    p1 = (atoms_s[o1]["x"], atoms_s[o1]["y"])
                    p2 = (atoms_s[o2]["x"], atoms_s[o2]["y"])
                    l1, l2 = math.dist(pv, p1), math.dist(pv, p2)
                    if l1 >= 18.0 and l2 >= 18.0:
                        u1 = ((p1[0] - pv[0]) / l1, (p1[1] - pv[1]) / l1)
                        u2 = ((p2[0] - pv[0]) / l2, (p2[1] - pv[1]) / l2)
                        if u1[0] * u2[0] + u1[1] * u2[1] > 0.375:
                            sx = pv[0] + 0.64 * (p1[0] - pv[0])
                            sy = pv[1] + 0.64 * (p1[1] - pv[1])
                            tx = pv[0] + 0.64 * (p2[0] - pv[0])
                            ty = pv[1] + 0.64 * (p2[1] - pv[1])
            from_lp = (
                not from_is_bond
                and m_from.get("atom") is not None
                and int(m_from["atom"]) in lp_by_species.get(src_inst.species, set())
            )
            def _bond_profile_of(inst_b: _Inst, pair_b: list[int]) -> dict | None:
                atoms_b = inst_b.frag.atoms
                idx_m = {a["index"]: k for k, a in enumerate(atoms_b)}
                u0, v0 = min(pair_b[0], pair_b[1]), max(pair_b[0], pair_b[1])
                rs_map = _frag_ring_sides(inst_b.frag)
                for bd in inst_b.frag.bonds:
                    bu, bv = idx_m.get(bd.get("atom1")), idx_m.get(bd.get("atom2"))
                    if bu is not None and bv is not None and (min(bu, bv), max(bu, bv)) == (u0, v0):
                        rs = rs_map.get((u0, v0))
                        if rs is not None and bu > bv:
                            rs = -rs
                        return _bond_stroke_profile(
                            (atoms_b[bu]["x"], atoms_b[bu]["y"]),
                            (atoms_b[bv]["x"], atoms_b[bv]["y"]),
                            int(bd.get("order", 1)),
                            bd.get("double_pos") or bd.get("double_position"),
                            in_ring_side=rs,
                        )
                return None

            from_bond_profile = _bond_profile_of(src_inst, m_from["bond"]) if from_is_bond else None
            to_bond_profile = _bond_profile_of(dst_inst, m_to["bond"]) if to_is_bond else None
            moved_bonds: set = set()
            if from_is_bond:
                i, j = m_from["bond"]
                moved_bonds.add(("bond", src_inst.uid, min(i, j), max(i, j)))
            if to_is_bond:
                i, j = m_to["bond"]
                moved_bonds.add(("bond", dst_inst.uid, min(i, j), max(i, j)))
            endpoint_atom_keys: set = set()
            if m_from.get("atom") is not None:
                endpoint_atom_keys.add((src_inst.uid, m_from["atom"]))
            if m_to.get("atom") is not None:
                endpoint_atom_keys.add((dst_inst.uid, m_to["atom"]))

            # Detect bond <-> own-endpoint-atom heterolytic / lone-pair push moves for dedicated short-hook geometry
            short_hook = None
            short_hook_other_key = None
            if src_inst is dst_inst:
                atoms_list = src_inst.frag.atoms
                vis_labels = getattr(src_inst.frag, "_vis_labels", None) or {}
                if from_is_bond and m_to.get("atom") is not None and m_to["atom"] in m_from["bond"]:
                    a_idx = m_to["atom"]
                    o_idx = m_from["bond"][1] if m_from["bond"][0] == a_idx else m_from["bond"][0]
                    short_hook = (
                        (atoms_list[o_idx]["x"], atoms_list[o_idx]["y"]),
                        (atoms_list[a_idx]["x"], atoms_list[a_idx]["y"]),
                        True,
                        vis_labels.get(a_idx, (0.0, 0.0, 0.0, 0.0)),
                    )
                    short_hook_other_key = (src_inst.uid, o_idx)
                elif to_is_bond and m_from.get("atom") is not None and m_from["atom"] in m_to["bond"]:
                    a_idx = m_from["atom"]
                    o_idx = m_to["bond"][1] if m_to["bond"][0] == a_idx else m_to["bond"][0]
                    short_hook = (
                        (atoms_list[o_idx]["x"], atoms_list[o_idx]["y"]),
                        (atoms_list[a_idx]["x"], atoms_list[a_idx]["y"]),
                        False,
                        vis_labels.get(a_idx, (0.0, 0.0, 0.0, 0.0)),
                    )
                    short_hook_other_key = (src_inst.uid, o_idx)

            centre = None
            if src_inst is dst_inst:
                vis = _vis_atom_set(src_inst.frag)
                pts = [a for idx_a, a in enumerate(src_inst.frag.atoms) if idx_a in vis] or src_inst.frag.atoms
                centre = (sum(a["x"] for a in pts) / len(pts), sum(a["y"] for a in pts) / len(pts))
            # Arrows are routed in the order given, each around those already drawn in its row.
            elec = move.get("electrons", 2)
            move_bulge = bulge * float(move.get("bulge") or 1.0)
            arc = _choose_arc(
                (sx, sy), src_r, (tx, ty), dst_r,
                atoms=atoms_by_row[row], bonds=bonds_by_row[row],
                skip=skip, placed=curves[row], bulge=move_bulge, centre=centre,
                electrons=elec, dst_keys=dst_keys,
                text_boxes=boxes_by_row[row],
                moved_bonds=moved_bonds,
                endpoint_atom_keys=endpoint_atom_keys,
                from_is_bond=from_is_bond,
                to_is_bond=to_is_bond,
                from_bond_profile=from_bond_profile,
                to_bond_profile=to_bond_profile,
                short_hook=short_hook,
                short_hook_other_key=short_hook_other_key,
                charge_spots=charges_by_row[row],
                from_lone_pair=from_lp,
                move_side=move.get("side"),
            )
            pts_arc = arc["pts"]
            arc_chord = math.dist(pts_arc[0], pts_arc[-1]) if len(pts_arc) >= 2 else 20.0
            if move.get("head_scale") is not None:
                eff_head_scale = float(move["head_scale"])
            elif brief.get("arrow_head_scale") is not None:
                eff_head_scale = head_scale
            elif arc_chord < 18.0:
                eff_head_scale = max(0.66, min(1.0, 0.40 + 0.032 * arc_chord))
            else:
                eff_head_scale = head_scale
            curves[row].append({
                "step": number, "move": index, "electrons": elec, "dst_keys": dst_keys,
                "color": move.get("color"), "arc": arc, "pts": pts_arc, "skip": skip,
                "moved_bonds": moved_bonds, "endpoint_atom_keys": endpoint_atom_keys,
                "endpoint_pts": [(sx, sy), (tx, ty)],
                "head_scale": eff_head_scale,
                "line_width": arc_lw,
                "src_atom_key": (src_inst.uid, int(m_from["atom"])) if (not from_is_bond and m_from.get("atom") is not None) else None,
            })
    return curves


def _crossings(
    curves: list[dict],
    atoms: list[dict],
    bonds: list[dict] = (),
    text_boxes: list[dict] = (),
) -> list[dict]:
    """Atoms, bonds, printed text boxes and other arrows a curved arrow runs into."""
    found = []
    for number, curve in enumerate(curves):
        for atom in _hits(curve["pts"], atoms, curve["skip"]):
            found.append({"step": curve["step"], "move": curve["move"], "with": atom["label"]})
        real_bonds = [b for b in bonds if not b.get("pi_rail")]
        for bond in _bond_hits(
            curve["pts"], real_bonds, curve["skip"],
            moved_bonds=curve.get("moved_bonds"),
            endpoint_pts=curve.get("endpoint_pts"),
            incident_crossing_only=True,
        ):
            found.append({"step": curve["step"], "move": curve["move"], "with": bond["label"]})
        ep_a = curve.get("endpoint_atom_keys", curve["skip"])
        for tb in _box_hits(curve["pts"], list(text_boxes), ep_a, curve["skip"] - ep_a):
            found.append({"step": curve["step"], "move": curve["move"], "with": tb["label"]})
        for other in curves[:number]:
            shared = (curve.get("electrons") == 1 and other.get("electrons") == 1
                      and bool(curve.get("dst_keys")) and bool(curve.get("dst_keys") & other.get("dst_keys", set())))
            if _arrows_clash(curve["pts"], other["pts"], shared_fishhook_head=shared):
                found.append({"step": curve["step"], "move": curve["move"],
                              "with": f"the arrow of step {other['step']} move {other['move']}"})
    return found


def _arc_xml(curve: dict, ids) -> str:
    """The arc as ChemDraw writes a curved arrow (see toolkit/tests/data/native-arc-arrows.cdxml).

    ChemDraw runs an arc from Tail3D anticlockwise on the page through AngularSize degrees to
    Head3D. An arrow that turns that way has its tail at the source and the head on Head3D; one
    that turns clockwise is the same arc from the target, with the head on the tail end.
    """
    arc = curve["arc"]
    (cx, cy), r, pts = arc["centre"], arc["radius"], arc["pts"]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    head = "HalfLeft" if curve["electrons"] == 1 else "Full"
    # A half head is the full head's 1 : 0.875 : 0.25 shape at 0.6 of its size, as ChemDraw writes
    # its own: the thin barb that reads as one electron.
    hs = float(curve.get("head_scale", 1.0))
    b_size, b_center, b_width = (600, 525, 150) if curve["electrons"] == 1 else (1000, 875, 250)
    shape = (f'HeadSize="{round(b_size * hs)}" ArrowheadCenterSize="{round(b_center * hs)}" '
             f'ArrowheadWidth="{round(b_width * hs)}"')
    if arc["sweep"] >= 0:
        tail, tip, ends = pts[0], pts[-1], f'ArrowheadHead="{head}"'
    else:
        tail, tip, ends = pts[-1], pts[0], f'ArrowheadTail="{head}" ArrowheadHead="None"'
    lw = curve.get("line_width", ACS_LINE_WIDTH)
    return (f'<arrow id="{ids()}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
            f'Z="{ids()}" FillType="None" LineWidth="{lw}" {ends} ArrowheadType="Solid" '
            f'{shape} '
            f'AngularSize="{abs(math.degrees(arc["sweep"])):.2f}" '
            f'Head3D="{tip[0]:.2f} {tip[1]:.2f} 0" Tail3D="{tail[0]:.2f} {tail[1]:.2f} 0" '
            f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + r:.2f} {cy:.2f} 0" '
            f'MinorAxisEnd3D="{cx:.2f} {cy - r:.2f} 0"/>')


# ---------------------------------------------------------------------------
# Drawing
# ---------------------------------------------------------------------------

def _compute_lone_pairs(
    rows: list[list[dict]],
    curves: list[dict],
    lp_map: dict[str, set[int]],
) -> list[tuple[float, float, float, float]]:
    """Compute native ChemDraw LonePair BoundingBox=(d1x, d1y, d2x, d2y) dot pairs in page coords.

    ChemDraw places Dot #1 at (x1, y1) and Dot #2 at (x2, y2), scaling dot diameter with their
    separation; 2.8 pt separation renders a crisp ACS-proportioned lone-pair dot pair.
    """
    if not lp_map:
        return []
    curve_by_atom: dict[tuple[int, int], list[tuple[float, float]]] = {}
    for c in curves:
        sk = c.get("src_atom_key")
        if sk is not None and c.get("pts"):
            curve_by_atom.setdefault(sk, c["pts"])
    out: list[tuple[float, float, float, float]] = []
    half_sep = 1.5  # 3.0 pt center-to-center dot separation for crisp ACS lone-pair dots
    for row in rows:
        for item in row:
            if item["t"] != "frag":
                continue
            inst = item["inst"]
            wanted = lp_map.get(inst.species)
            if not wanted:
                continue
            frag = inst.frag
            vis = _vis_atom_set(frag)
            vis_labels = getattr(frag, "_vis_labels", None) or {}
            idx_map = {a["index"]: k for k, a in enumerate(frag.atoms)}
            nbs: dict[int, list[float]] = {i: [] for i in vis}
            for b in frag.bonds:
                i, j = idx_map.get(b.get("atom1")), idx_map.get(b.get("atom2"))
                if i is None or j is None or i not in vis or j not in vis:
                    continue
                ai, aj = frag.atoms[i], frag.atoms[j]
                nbs[i].append(math.atan2(aj["y"] - ai["y"], aj["x"] - ai["x"]))
                nbs[j].append(math.atan2(ai["y"] - aj["y"], ai["x"] - aj["x"]))
            for a_idx in sorted(wanted):
                if a_idx not in vis or a_idx >= len(frag.atoms):
                    continue
                atom = frag.atoms[a_idx]
                ax, ay = atom["x"], atom["y"]
                dl, dr, du, dd = vis_labels.get(a_idx, (3.0, 3.0, 3.0, 3.0))
                c_pts = curve_by_atom.get((inst.uid, a_idx))
                tail_pt = c_pts[0] if c_pts else None
                if tail_pt is not None and math.dist((ax, ay), tail_pt) > 2.0:
                    base_ang = math.atan2(tail_pt[1] - ay, tail_pt[0] - ax)
                    best_pair = None
                    best_score = -1e9
                    for deg_off in (0.0, -10.0, 10.0, -18.0, 18.0, -26.0, 26.0, -34.0, 34.0):
                        ang = base_ang + math.radians(deg_off)
                        ux, uy = math.cos(ang), math.sin(ang)
                        ray_x = (dr / ux) if ux > 1e-4 else ((-dl / ux) if ux < -1e-4 else 99.0)
                        ray_y = (dd / uy) if uy > 1e-4 else ((-du / uy) if uy < -1e-4 else 99.0)
                        ray_exit = min(ray_x, ray_y)
                        t_dist = math.dist((ax, ay), tail_pt)
                        lp_r = max(ray_exit + 1.9, t_dist - 2.4)
                        mx, my = ax + ux * lp_r, ay + uy * lp_r
                        tx, ty = -uy * half_sep, ux * half_sep
                        d1, d2 = (mx - tx, my - ty), (mx + tx, my + ty)
                        body_pts = c_pts[2:] if len(c_pts) > 3 else c_pts[1:]
                        min_body = min(min(math.dist(d1, p), math.dist(d2, p)) for p in body_pts) if body_pts else 9.0
                        tail_d = math.dist((mx, my), tail_pt)
                        # Strongly require >= 2.0 pt clearance from the curved arrow body while staying near tail_pt
                        score = min(min_body, 3.2) * 12.0 - (40.0 if min_body < 1.9 else 0.0) - tail_d * 1.5 - abs(deg_off) * 0.08
                        if score > best_score:
                            best_score = score
                            best_pair = (d1[0], d1[1], d2[0], d2[1])
                    out.append(best_pair)
                    continue
                else:
                    angs = sorted(nbs.get(a_idx) or [])
                    if not angs:
                        bis = -math.pi / 2.0
                    elif len(angs) == 1:
                        bis = angs[0] + math.pi
                    else:
                        best_gap, bis = -1.0, -math.pi / 2.0
                        for k in range(len(angs)):
                            a0 = angs[k]
                            a1 = angs[(k + 1) % len(angs)] + (2.0 * math.pi if k + 1 == len(angs) else 0.0)
                            gap = a1 - a0
                            if gap > best_gap:
                                best_gap = gap
                                bis = a0 + gap / 2.0
                    ux, uy = math.cos(bis), math.sin(bis)
                    ray_x = (dr / ux) if ux > 1e-4 else ((-dl / ux) if ux < -1e-4 else 99.0)
                    ray_y = (dd / uy) if uy > 1e-4 else ((-du / uy) if uy < -1e-4 else 99.0)
                    lp_r = min(ray_x, ray_y) + 2.2
                mx, my = ax + ux * lp_r, ay + uy * lp_r
                tx, ty = -uy * half_sep, ux * half_sep
                out.append((mx - tx, my - ty, mx + tx, my + ty))
    return out


def _draw(brief: dict, grounded: list[dict], width: float, gap_scale: float, bulge: float,
          numbers: bool) -> _Drawing:
    lp_map = _lone_pair_species_map(brief, grounded)
    rows, step_insts, notes, v_arrows = _arrange(brief, grounded, width, gap_scale)
    local_curves = _row_curves(brief, step_insts, rows, bulge, lp_map=lp_map)

    raw_species = {str(e["id"]): e for e in brief.get("species") or [] if isinstance(e, dict) and e.get("id")}
    # Row-local layout -> page coordinates: stack the rows, leaving room for loops and vertical arrows.
    # Plain string title without panel_label is placed directly; rich titles / panel_label are
    # handled by figure_house.apply_captions_and_title.
    inline_title = brief.get("title") if (isinstance(brief.get("title"), str) and not brief.get("panel_label")) else None
    cell_room = 76.0 if brief.get("electrochemical_cell") else 0.0
    cursor = FIRST_ROW_TOP + cell_room + (TITLE_ROOM if (inline_title or brief.get("title") or brief.get("panel_label")) else 0.0)
    use_circled = brief.get("charges") == "circled"
    offsets: list[float] = []
    for row_index, row in enumerate(rows):
        top, bottom = _row_extent(row, circled_charges=use_circled)
        for curve in local_curves[row_index]:
            ys = [y for _, y in curve["pts"]]
            top, bottom = min(top, min(ys)), max(bottom, max(ys))
        offset = cursor - top
        for va in v_arrows:
            if va["to_inst"].row != row_index:
                continue
            from_inst = va["from_inst"]
            from_bpad = va["from_pads"][3]
            to_tpad = va["to_pads"][2]
            from_lbl = (_frag_label_drop(from_inst.frag, use_circled) + 2.0) if from_inst.frag.ref.label else 0.0
            from_bottom = from_inst.frag.bbox[3] + from_lbl + from_bpad + 7.0
            # Reserve extra room if a downward curved arrow sits below the parent row.
            for curve in local_curves[from_inst.row]:
                from_bottom = max(from_bottom, max(y for _, y in curve["pts"]) + 6.0)
            to_top_local = va["to_inst"].frag.bbox[1] - to_tpad
            for curve in local_curves[row_index]:
                to_top_local = min(to_top_local, min(y for _, y in curve["pts"]) - 4.0)
            ceq_extra = 0.0
            if va.get("cross_eq"):
                ceq_insts = list(va.get("cross_eq_from_insts") or []) + list(va.get("cross_eq_to_insts") or [])
                if ceq_insts:
                    max_h = max(R._bbox_height(g.frag.bbox) for g in ceq_insts)
                    ceq_extra = max(24.0, max_h + 18.0)
                else:
                    ceq_extra = 20.0
            extra_v = (22.0 if va.get("from_has_caption") else 0.0) + ceq_extra
            needed_offset = from_bottom + V_ARROW_MIN_LEN + extra_v + 7.0 - to_top_local
            if needed_offset > offset:
                offset = needed_offset
            va["from_label_extra"] = from_lbl
            va["to_curve_top_pad"] = max(0.0, (va["to_inst"].frag.bbox[1] - to_tpad) - to_top_local)
        offsets.append(offset)
        cursor = offset + bottom + ROW_GAP
        for item in row:
            if item["t"] == "frag":
                frag = item["inst"].frag
                # Center boxed+labeled species (structure + label as one visual unit) on the row arrow midline
                box_dy = -7.0 if ((raw_species.get(item["inst"].species) or {}).get("box") and frag.ref.label) else 0.0
                R._shift_atoms(frag.atoms, 0.0, offset + box_dy)
                _recompute_bbox(frag)
        for curve in local_curves[row_index]:
            curve["arc"] = _shift_arc(curve["arc"], offset)
            curve["pts"] = curve["arc"]["pts"]
            if curve.get("endpoint_pts"):
                curve["endpoint_pts"] = [(x, y + offset) for x, y in curve["endpoint_pts"]]

    curves = [c for row_index in range(len(rows)) for c in local_curves[row_index]]
    atoms = [
        {"key": (item["inst"].uid, number), "label": f"{item['inst'].species} atom {number}",
         "x": a["x"], "y": a["y"], "reach": _reach(a)}
        for row in rows for item in row if item["t"] == "frag"
        for vis in (_vis_atom_set(item["inst"].frag),)
        for number, a in enumerate(item["inst"].frag.atoms) if number in vis
    ] + [o for row in rows for o in _label_obstacles(row)]
    bonds = [b for row_index, row in enumerate(rows) for b in _row_bonds(row, y_arrow=offsets[row_index])]
    text_boxes = [tb for row_index, row in enumerate(rows) for tb in _row_text_boxes(row, y_offset=offsets[row_index], circled_charges=use_circled)]
    marks = _clash_marks(brief, rows)
    lone_pairs = _compute_lone_pairs(rows, curves, lp_map)

    # Unify compound-label baselines across each serpentine row so sibling labels align on one horizon.
    unify_labels = brief.get("wrap") == "serpentine"
    row_label_y: dict[int, float] = {}
    if unify_labels:
        for row_index, row in enumerate(rows):
            ys_lbl = [
                _host_bottom_y(row, item["inst"]) + _frag_label_drop(item["inst"].frag, use_circled)
                for item in row
                if item["t"] == "frag" and not item.get("hover_host") and not item.get("cross_eq_item") and item["inst"].frag.ref.label
            ]
            if ys_lbl:
                row_label_y[row_index] = max(ys_lbl)
        # Keep vertical arrow tails clear of unified row baselines
        for va in v_arrows:
            r_from = va["from_inst"].row
            if r_from in row_label_y and va["from_inst"].frag.ref.label:
                va["from_label_extra"] = max(
                    va.get("from_label_extra", 0.0),
                    row_label_y[r_from] - va["from_inst"].frag.bbox[3] + 2.0,
                )

    def build(with_numbers: bool):
        def make(ids) -> str:
            parts: list[str] = []
            if inline_title:
                xml, _ = R._build_text_element([inline_title], X0, FIRST_ROW_TOP - 4.0, ids, justification="Left",
                                               use_formatting=False)
                parts.append(xml)
            for row_index, row in enumerate(rows):
                y = offsets[row_index]
                for item in row:
                    if item["t"] == "frag":
                        frag = item["inst"].frag
                        if getattr(frag, "conformer", None):
                            parts += conformer_runtime.xml(frag, ids.next)
                        else:
                            xml, _, _ = R._build_fragment(frag.atoms, frag.bonds, ids)
                            parts.append(xml)
                        if frag.ref.label:
                            if row_index in row_label_y and not item.get("hover_host"):
                                ly = row_label_y[row_index]
                            else:
                                eff_b = _host_bottom_y(row, item["inst"]) if not item.get("hover_host") else frag.bbox[3]
                                ly = eff_b + _frag_label_drop(frag, use_circled)
                            label, _ = R._build_label_element(frag.ref.label, frag.cx, ly, ids)
                            parts.append(label)
                    elif item["t"] == "plus":
                        xml, _ = R._build_text_element(["+"], item["x"], y + 3.5, ids)
                        parts.append(xml)
                    else:
                        parts += _arrow_xml(item, y, ids)
            for va in v_arrows:
                parts += _v_arrow_xml(va, ids)
            if with_numbers:
                for row in rows:
                    for item in row:
                        if item["t"] == "frag":
                            for number, a in enumerate(item["inst"].frag.atoms):
                                xml, _ = R._build_text_element([str(number)], a["x"] + 4.0, a["y"] - 4.0, ids,
                                                               justification="Left", use_formatting=False,
                                                               font_size=7)
                                parts.append(xml)
            parts += [_arc_xml(c, ids.next) for c in curves]
            for d1x, d1y, d2x, d2y in lone_pairs:
                parts.append(
                    f'<graphic id="{ids.next()}" BoundingBox="{d1x:.2f} {d1y:.2f} {d2x:.2f} {d2y:.2f}" '
                    f'Z="{ids.next()}" GraphicType="Symbol" SymbolType="LonePair"/>'
                )
            for mark in marks:
                for points in mark["points"]:
                    parts.append(f'<curve id="{ids.next()}" Z="{ids.next()}" FillType="None" '
                                 f'LineWidth="{ACS_LINE_WIDTH}" CurvePoints="{points}"/>')
            return "\n".join(parts)
        return make

    # Shifted atoms are final; recompute fragment centres used for labels.
    for row in rows:
        for item in row:
            if item["t"] == "frag":
                frag = item["inst"].frag
                frag.cx, frag.cy = R._bbox_center(frag.bbox)

    cdxml = R.render_with(build(numbers))
    clean = R.render_with(build(False)) if numbers else cdxml
    return _Drawing(cdxml=cdxml, lint_cdxml=clean, rows=rows, curves=curves, atoms=atoms, bonds=bonds, notes=notes,
                    marks=marks, text_boxes=text_boxes)


def _clash_marks(brief: dict, rows: list[list[dict]]) -> list[dict]:
    """Every clash mark of every drawn species, where the layout put it."""
    from ..clash_marks import COLOR, clash_mark, curve_points
    by_id = {str(e["id"]): e for e in brief["species"]}
    marks = []
    for row in rows:
        for item in row:
            if item["t"] != "frag":
                continue
            species = item["inst"].species
            for clash in by_id[species].get("clashes") or []:
                a, b = (_clash_atom(item["inst"].frag, ref) for ref in clash["between"])
                lines, gap = clash_mark((a["x"], a["y"]), (b["x"], b["y"]), _reach(a), _reach(b))
                marks.append({"species": species, "between": clash["between"], "gap": gap,
                              "color": clash.get("color") or COLOR, "points": [curve_points(l) for l in lines]})
    return marks


def _color_marks(cdxml: Any, marks: list[dict]) -> Any:
    """Colour each clash mark's curves; they are found by their points, not by their order."""
    if not marks:
        return cdxml
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    colors = figure_house._Colors(root)
    wanted = {points: mark["color"] for mark in marks for points in mark["points"]}
    for curve in root.iter("curve"):
        if curve.get("CurvePoints") in wanted:
            curve.set("color", colors.index(wanted[curve.get("CurvePoints")]))
    wrapped = R._ValidatedCDXML('<?xml version="1.0" encoding="UTF-8" ?>\n' + ET.tostring(root, encoding="unicode"))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped


def _arrow_xml(item: dict, y: float, ids) -> list[str]:
    parts: list[str] = []
    style = item["style"]
    xml, _ = R._build_arrow(item["tail"], y, item["head"], y, ids, kind=R._arrow_kind(style))
    parts.append(xml)
    middle = (item["tail"] + item["head"]) / 2.0
    above_arc = item.get("above_arc")
    if isinstance(above_arc, dict):
        # Gentle downward-dipping reagent arc above the reaction arrow (e.g., B: ↷ BH+ + I-).
        going_right = item["head"] >= item["tail"]
        x_lo, x_hi = min(item["tail"], item["head"]), max(item["tail"], item["head"])
        arrow_span = x_hi - x_lo
        from_txt = normalize_condition_text(str(above_arc.get("from") or "")).strip()
        to_txt = normalize_condition_text(str(above_arc.get("to") or "")).strip()
        from_w = R._estimate_text_width([from_txt]) if from_txt else 0.0
        to_w = R._estimate_text_width([to_txt]) if to_txt else 0.0
        # Keep labels flush inside [tail, head] so neither side overhangs past the arrow ends
        if going_right:
            arc_x0 = x_lo + min(max(from_w * 0.55, 8.0), arrow_span * 0.28)
            arc_x1 = x_hi - min(max(to_w * 0.52, 8.0), arrow_span * 0.30)
            if arc_x1 - arc_x0 < 28.0:
                arc_x0, arc_x1 = middle - 16.0, middle + 16.0
            p_tail, p_head = (arc_x0, y - 15.0), (arc_x1, y - 15.0)
        else:
            arc_x0 = x_hi - min(max(from_w * 0.55, 8.0), arrow_span * 0.28)
            arc_x1 = x_lo + min(max(to_w * 0.52, 8.0), arrow_span * 0.30)
            if arc_x0 - arc_x1 < 28.0:
                arc_x0, arc_x1 = middle + 16.0, middle - 16.0
            p_tail, p_head = (arc_x0, y - 15.0), (arc_x1, y - 15.0)
        # Side +1 for L->R or -1 for R->L bulges DOWN (+y) gently toward the straight arrow shaft
        side = 1.0 if going_right else -1.0
        arc = _arc(p_tail, 0.0, p_head, 0.0, side, 0.52)
        parts.append(_arc_xml({"arc": arc, "electrons": 2, "pts": arc["pts"]}, ids.next))
        if from_txt:
            fx = x_lo if going_right else x_hi
            fjust = "Left" if going_right else "Right"
            t_xml, _ = R._build_text_element([from_txt], fx, y - 19.0, ids, justification=fjust)
            parts.append(t_xml)
        if to_txt:
            tx = x_hi if going_right else x_lo
            tjust = "Right" if going_right else "Left"
            t_xml, _ = R._build_text_element([to_txt], tx, y - 19.0, ids, justification=tjust)
            parts.append(t_xml)
    if item.get("cross_eq"):
        ceq = item["cross_eq"]
        from_txt = normalize_condition_text(str(ceq.get("from") or "")).strip()
        to_txt = normalize_condition_text(str(ceq.get("to") or "")).strip()
        eq_xml, _ = R._build_arrow(middle, y + 18.0, middle, y - 18.0, ids, kind="reversible")
        parts.append(eq_xml)
        if to_txt:
            t_xml, _ = R._build_text_element([to_txt], middle, y - 24.0, ids, justification="Center")
            parts.append(t_xml)
        if from_txt:
            f_xml, _ = R._build_text_element([from_txt], middle, y + 30.0, ids, justification="Center")
            parts.append(f_xml)
    if item["above"]:
        below_baseline = (len(item["above"]) - 1) * R._LINE_ADVANCE + R._DESCENT
        extra_up = 26.0 if isinstance(above_arc, dict) else (32.0 if item.get("cross_eq") else 0.0)
        xml, _ = R._build_text_element(item["above"], middle, y - LAYOUT_BELOW_GAP - below_baseline - extra_up, ids)
        parts.append(xml)
    if item["below"]:
        extra_dn = 32.0 if item.get("cross_eq") else 0.0
        xml, _ = R._build_text_element(item["below"], middle, y + LAYOUT_BELOW_GAP + R._CAP_HEIGHT + extra_dn, ids)
        parts.append(xml)
    return parts


def _quarter_arc_xml(
    cx: float,
    cy: float,
    r: float,
    p_start: tuple[float, float],
    p_end: tuple[float, float],
    sweep_sign: float,
    with_head: bool,
    ids,
) -> str:
    """Emit an exact 90-degree ChemDraw quarter-circle arc tangent to a vertical arrow shaft."""
    xs = [p_start[0], p_end[0]]
    ys = [p_start[1], p_end[1]]
    if sweep_sign >= 0:
        tail, tip = p_start, p_end
        ends = 'ArrowheadHead="Full"' if with_head else 'ArrowheadHead="None" ArrowheadTail="None"'
    else:
        tail, tip = p_end, p_start
        ends = 'ArrowheadTail="Full" ArrowheadHead="None"' if with_head else 'ArrowheadHead="None" ArrowheadTail="None"'
    shape = 'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250"'
    return (
        f'<arrow id="{ids()}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
        f'Z="{ids()}" FillType="None" LineWidth="{ACS_LINE_WIDTH}" {ends} ArrowheadType="Solid" '
        f'{shape} AngularSize="90.00" '
        f'Head3D="{tip[0]:.2f} {tip[1]:.2f} 0" Tail3D="{tail[0]:.2f} {tail[1]:.2f} 0" '
        f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + r:.2f} {cy:.2f} 0" '
        f'MinorAxisEnd3D="{cx:.2f} {cy - r:.2f} 0"/>'
    )


def _v_arrow_xml(va: dict, ids) -> list[str]:
    """Vertical reaction arrow linking a parent structure down to a serpentine or branched product."""
    parts: list[str] = []
    from_frag = va["from_inst"].frag
    to_frag = va["to_inst"].frag
    from_bpad = va["from_pads"][3]
    to_tpad = va["to_pads"][2]
    x = (from_frag.cx + to_frag.cx) / 2.0
    from_lbl = va.get("from_label_extra", 16.0 if from_frag.ref.label else 0.0)
    y_tail = from_frag.bbox[3] + from_lbl + (20.0 if va.get("from_has_caption") else 0.0) + from_bpad + 7.0
    y_head = to_frag.bbox[1] - to_tpad - va.get("to_curve_top_pad", 0.0) - 7.0
    if y_head - y_tail < 14.0:
        y_head = y_tail + 14.0
    xml, _ = R._build_arrow(x, y_tail, x, y_head, ids, kind=R._arrow_kind(va["style"]))
    parts.append(xml)
    ymid = (y_tail + y_head) / 2.0
    side_arc = va.get("side_arc")
    if isinstance(side_arc, dict):
        s_side = side_arc.get("side", "left")
        s_kind = side_arc.get("kind", "out")
        sign = -1.0 if s_side == "left" else 1.0
        txt = normalize_condition_text(str(side_arc["text"])).strip()
        r = 10.5
        y_join = y_tail + 0.25 * (y_head - y_tail)
        tjust = "Right" if s_side == "left" else "Left"
        if s_kind == "out":
            # Quarter-circle peeling tangentially downward then outward off the vertical shaft
            y_join = y_tail + 0.24 * (y_head - y_tail)
            cx, cy = x + sign * r, y_join
            p_start, p_end = (x, y_join), (x + sign * r, y_join + r)
            parts.append(_quarter_arc_xml(cx, cy, r, p_start, p_end, sign, True, ids.next))
            tx = p_end[0] + sign * 4.0
            t_xml, _ = R._build_text_element([txt], tx, p_end[1] + 3.0, ids, justification=tjust)
            parts.append(t_xml)
        else:
            # Quarter-circle entering horizontally from side_arc.text and curving tangentially down into shaft (~40% height)
            y_join = y_tail + 0.10 * (y_head - y_tail)
            cx, cy = x + sign * r, y_join + r
            p_start, p_end = (x + sign * r, y_join), (x, y_join + r)
            parts.append(_quarter_arc_xml(cx, cy, r, p_start, p_end, sign, False, ids.next))
            tx = p_start[0] + sign * 4.0
            t_xml, _ = R._build_text_element([txt], tx, p_start[1] + 3.0, ids, justification=tjust)
            parts.append(t_xml)
    if va.get("cross_eq"):
        ceq = va["cross_eq"]
        from_txt = normalize_condition_text(str(ceq.get("from") or "")).strip()
        to_txt = normalize_condition_text(str(ceq.get("to") or "")).strip()
        eq_xml, _ = R._build_arrow(x - 18.0, ymid, x + 18.0, ymid, ids, kind="reversible")
        parts.append(eq_xml)
        from_insts = va.get("cross_eq_from_insts") or []
        to_insts = va.get("cross_eq_to_insts") or []
        ion_gap = 12.0
        if from_insts:
            cur_r = x - 24.0
            for g in reversed(from_insts):
                frag = copy.deepcopy(g.frag)
                R._shift_atoms(frag.atoms, cur_r - frag.bbox[2], ymid - frag.cy)
                _recompute_bbox(frag)
                f_xml, _, _ = R._build_fragment(frag.atoms, frag.bonds, ids)
                parts.append(f_xml)
                cur_r = frag.bbox[0] - ion_gap
        elif from_txt:
            f_xml, _ = R._build_text_element([from_txt], x - 23.0, ymid + R._CAP_HEIGHT / 2.0, ids, justification="Right")
            parts.append(f_xml)
        if to_insts:
            cur_l = x + 24.0
            for g in to_insts:
                frag = copy.deepcopy(g.frag)
                R._shift_atoms(frag.atoms, cur_l - frag.bbox[0], ymid - frag.cy)
                _recompute_bbox(frag)
                t_xml, _, _ = R._build_fragment(frag.atoms, frag.bonds, ids)
                parts.append(t_xml)
                cur_l = frag.bbox[2] + ion_gap
        elif to_txt:
            t_xml, _ = R._build_text_element([to_txt], x + 23.0, ymid + R._CAP_HEIGHT / 2.0, ids, justification="Left")
            parts.append(t_xml)
    if va["above"]:
        lines = va["above"]
        block_h = (len(lines) - 1) * R._LINE_ADVANCE
        xml, _ = R._build_text_element(lines, x - 7.0, ymid - block_h / 2.0 + R._CAP_HEIGHT / 2.0,
                                       ids, justification="Right")
        parts.append(xml)
    if va["below"]:
        lines = va["below"]
        block_h = (len(lines) - 1) * R._LINE_ADVANCE
        xml, _ = R._build_text_element(lines, x + 7.0, ymid - block_h / 2.0 + R._CAP_HEIGHT / 2.0,
                                       ids, justification="Left")
        parts.append(xml)
    return parts


def _color_moves(cdxml: Any, curves: list[dict]) -> Any:
    """Give each curved arrow the colour its move names; it wins over a house colour."""
    if not any(c.get("color") for c in curves):
        return cdxml
    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    colors = figure_house._Colors(root)
    arcs = [a for a in root.iter("arrow") if a.get("AngularSize")]
    # Move curved arrows are always emitted after any above_arc / side_arc reaction arcs.
    if len(arcs) > len(curves):
        arcs = arcs[-len(curves):]
    for arrow, curve in zip(arcs, curves):
        if curve.get("color"):
            arrow.set("color", colors.index(curve["color"]))
    wrapped = R._ValidatedCDXML('<?xml version="1.0" encoding="UTF-8" ?>\n' + ET.tostring(root, encoding="unicode"))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped


def _move_report(
    brief: dict,
    mols: dict[str, Any],
    conformers: dict[str, dict[str, Any]] | None = None,
) -> tuple[list[dict], list[str]]:
    conformers = conformers or {}
    report: list[dict] = []
    warnings: list[str] = []
    for number, step in enumerate(brief["steps"], 1):
        for index, move in enumerate(step.get("moves") or [], 1):
            from_id = move["from"]["species"]
            to_id = move["to"]["species"]
            checks = _move_checks(move, mols.get(from_id))
            report.append({
                "step": number, "move": index,
                "from": _describe(move["from"], mols.get(from_id), conformers.get(from_id)),
                "to": _describe(move["to"], mols.get(to_id), conformers.get(to_id)),
                "electrons": move.get("electrons", 2),
                "checks": checks,
            })
            warnings += [f"Step {number} move {index}: {text}" for text in checks]
    return report, warnings


def _check_stereo_continuity(brief: dict, mols: dict[str, Any]) -> list[str]:
    """Flag spectator stereocenters whose RDKit CIP (R/S) configuration inverts across a step
    without being touched by any electron-pushing move."""
    try:
        from rdkit.Chem import rdFMCS
    except ImportError:
        return []
    warnings: list[str] = []
    for number, step in enumerate(brief.get("steps") or [], 1):
        hspecs, _ = _parse_hover_substrates(step.get("hover_substrates")) if step.get("hover_substrates") else ([], [])
        hover_set = {h["id"] for h in hspecs}
        main_subs = [s for s in _as_ids(step.get("substrates")) if s not in hover_set]
        prods = _as_ids(step.get("products"))
        if len(main_subs) != 1 or len(prods) != 1:
            continue
        sub_id, prod_id = main_subs[0], prods[0]
        if sub_id not in mols or prod_id not in mols:
            continue
        sub_m, prod_m = mols[sub_id], mols[prod_id]
        sub_cip = dict(Chem.FindMolChiralCenters(sub_m, includeUnassigned=False))
        prod_cip = dict(Chem.FindMolChiralCenters(prod_m, includeUnassigned=False))
        if not sub_cip or not prod_cip:
            continue
        touched: set[int] = set()
        for mv in step.get("moves") or []:
            for side in ("from", "to"):
                end = mv.get(side) or {}
                if end.get("species") == sub_id:
                    if end.get("atom") is not None:
                        touched.add(int(end["atom"]))
                    elif end.get("bond") is not None:
                        touched.update(int(x) for x in end["bond"])
        try:
            mcs = rdFMCS.FindMCS(
                [sub_m, prod_m],
                timeout=3,
                ringMatchesRingOnly=False,
                completeRingsOnly=False,
                bondCompare=rdFMCS.BondCompare.CompareAny,
            )
        except Exception:
            continue
        if mcs.numAtoms < 3:
            continue
        query = Chem.MolFromSmarts(mcs.smartsString)
        if query is None:
            continue
        sub_match = sub_m.GetSubstructMatch(query)
        prod_match = prod_m.GetSubstructMatch(query)
        if not sub_match or not prod_match:
            continue
        for si, pi in zip(sub_match, prod_match):
            if si not in sub_cip or pi not in prod_cip or si in touched:
                continue
            sub_nbs = sorted(nb.GetAtomicNum() for nb in sub_m.GetAtomWithIdx(si).GetNeighbors())
            prod_nbs = sorted(nb.GetAtomicNum() for nb in prod_m.GetAtomWithIdx(pi).GetNeighbors())
            if sub_nbs == prod_nbs and sub_cip[si] != prod_cip[pi]:
                warnings.append(
                    f"Step {number}: spectator stereocenter {sub_id} atom {si} ({sub_cip[si]}) -> "
                    f"{prod_id} atom {pi} ({prod_cip[pi]}) inverted configuration without being "
                    "modified by moves; verify stereochemistry."
                )
    return warnings


def draw_mechanism(brief: dict, output_path: str | None, render: bool) -> dict:
    """Draw a mechanism; called by draw_figure for ``kind: mechanism``."""
    errors = _validate(brief)
    if errors:
        return figure_draw._failure(errors, kind="mechanism")
    projections = [e for e in brief["species"] if "newman" in e or "conformer" in e]
    grounded, errors = figure_draw._ground(
        [e for e in brief["species"] if "newman" not in e and "conformer" not in e])
    if errors:
        return figure_draw._failure(errors, kind="mechanism")
    for e in projections:
        legacy = "newman" in e
        spec = e["newman"] if legacy else e["conformer"]
        normalized = {"template": "newman", **spec} if legacy else spec
        try:
            keys = conformer_runtime.inventory(normalized)
        except ValueError as error:
            errors.append(f"Species {e['id']}: {error}.")
            continue
        item = {"id": str(e["id"]), "label": e.get("label"), "name": None, "smiles": None,
                "source": "newman" if legacy else "conformer", "conformer": normalized, "inventory": keys}
        if legacy:
            item["newman"] = spec
        grounded.append(item)
    if errors:
        return figure_draw._failure(errors, kind="mechanism")
    mols = {g["id"]: Chem.MolFromSmiles(g["smiles"]) for g in grounded if g.get("smiles")}
    conformers = {
        g["id"]: conformer_runtime.drawing(g["conformer"])
        for g in grounded
        if g.get("conformer") and g["conformer"].get("template") != "newman"
    }
    errors = _index_errors(brief, mols, conformers)
    if errors:
        return figure_draw._failure(errors, kind="mechanism")
    smiles = {g["id"]: g["smiles"] for g in grounded if g.get("smiles")}

    balance, warnings = figure_draw._check_balance(brief, smiles)
    moves, move_warnings = _move_report(brief, mols, conformers)
    warnings += move_warnings
    warnings += _check_stereo_continuity(brief, mols)
    notes: list[str] = []
    used = {i for step in brief["steps"] for side in ("substrates", "products") for i in _as_ids(step[side])}
    for step in brief["steps"]:
        ceq = step.get("cross_eq")
        if isinstance(ceq, dict):
            for sp_key in ("from_species", "to_species"):
                if ceq.get(sp_key):
                    used.update(_as_ids(ceq[sp_key]))
    for item in grounded:
        if item["id"] not in used:
            notes.append(f"species {item['id']} is not used in any step, so it is not drawn.")
    numbers = bool(brief.get("show_atom_numbers"))
    if numbers:
        warnings.append("The atom numbers are drawn so the moves can be checked; "
                        "remove show_atom_numbers for the final figure.")

    requested_width = float(brief.get("max_width") or figure_draw.DEFAULT_MAX_WIDTH)
    # Laid out at ACS geometry; the style preset rescales the saved file afterwards.
    slug, scale = figure_draw.brief_style(brief)
    house = figure_draw.brief_house(brief)
    budget = requested_width / scale
    width, gap_scale, bulge = budget, 1.0, 1.0
    has_abbrev = bool(brief.get("abbreviate")) or any(
        isinstance(e, dict) and e.get("abbreviate") for e in brief.get("species") or []
    )

    def _lint_drawing(doc: Any) -> list[dict]:
        # Lint against the post-abbreviation geometry when species are abbreviated,
        # so contracted groups (Ph, Ts, etc.) are measured by their drawn labels.
        target_doc = doc
        if has_abbrev:
            target_doc, _, _ = figure_house.apply_species_styling(doc, brief, grounded, house)
        return figure_lint.lint_cdxml(target_doc, max_width=budget)

    try:
        drawing = _draw(brief, grounded, width, gap_scale, bulge, numbers)
        issues = _lint_drawing(drawing.lint_cdxml)
        crossings = _crossings(drawing.curves, drawing.atoms, drawing.bonds, drawing.text_boxes)
        relayout = None
        if issues or crossings:
            first = {"issues": issues, "crossings": crossings}
            new_width, new_gap, changed, _ = figure_draw._relayout(issues, width, gap_scale)
            if crossings:
                if new_gap == gap_scale:
                    new_gap = round(gap_scale * figure_draw.RELAYOUT_GAP_SCALE, 2)
                    changed.append(f"widened the gaps between structures by x{figure_draw.RELAYOUT_GAP_SCALE:g}")
                bulge = RELAYOUT_BULGE
                changed.append(f"raised the arrow loops by x{RELAYOUT_BULGE:g}")
            if changed:
                drawing = _draw(brief, grounded, new_width, new_gap, bulge, numbers)
                issues = _lint_drawing(drawing.lint_cdxml)
                crossings = _crossings(drawing.curves, drawing.atoms, drawing.bonds, drawing.text_boxes)
                relayout = {"changed": changed, "first_issues": first["issues"],
                            "first_crossings": first["crossings"]}
    except Exception as exc:
        return figure_draw._failure([f"The layout failed: {exc}"], kind="mechanism", warnings=warnings)

    styled_doc: Any = drawing.cdxml
    house_applied: list[str] = []
    try:
        styled_doc = figure_draw._apply_decorations(styled_doc, brief, grounded)
    except ValueError as exc:
        return figure_draw._failure([f"The layout failed: {exc}"], kind="mechanism", warnings=warnings)
    styled_doc, style_applied, style_warnings = figure_house.apply_species_styling(styled_doc, brief, grounded, house)
    house_applied += style_applied
    warnings += style_warnings
    styled_doc, box_applied = figure_house.apply_species_boxes(styled_doc, brief, grounded)
    house_applied += box_applied
    styled_doc, pill_applied = figure_house.apply_condition_pills(styled_doc, brief)
    house_applied += pill_applied
    styled_doc, cell_applied = figure_house.apply_electrochemical_cell(styled_doc, brief)
    house_applied += cell_applied
    caption_brief = dict(brief)
    if isinstance(brief.get("title"), str) and not brief.get("panel_label"):
        caption_brief.pop("title", None)  # already drawn inline in _draw
    styled_doc, cap_applied, cap_warnings = figure_house.apply_captions_and_title(styled_doc, caption_brief, grounded)
    house_applied += cap_applied
    warnings += cap_warnings
    styled_doc, ov_applied, ov_warnings = figure_house.apply_fragment_overlays(styled_doc, brief, grounded)
    house_applied += ov_applied
    warnings += ov_warnings
    try:
        ringed, ring_applied, ring_warnings = figure_house.apply_generic_rings(styled_doc, brief, grounded)
        warnings += ring_warnings
    except ValueError as exc:
        return figure_draw._failure([f"The layout failed: {exc}"], kind="mechanism", warnings=warnings)
    if ring_applied or ov_applied:
        warnings += [f"Generic ring: {issue}." for issue in overlays_collide(str(ringed))]
    final = figure_draw.styled(ringed, slug)
    house_skipped = ["the reaction-scheme conventions (labels, yields, abbreviations) apply to schemes only"]
    if house is not None:
        final, mg_applied, _ = figure_house.apply_measured_geometry(final, house, slug)
        final, applied, more = figure_house.apply_figure_type_conventions(final, house, "mechanism", slug)
        house_applied += mg_applied + applied
        house_skipped += more
    label_face = brief.get("label_face") or (house.convention("compound_label_face") if house is not None else None)
    if label_face:
        final, lf_applied = figure_house.apply_label_face(final, brief, grounded, label_face)
        house_applied += lf_applied
    final = _color_moves(final, drawing.curves)
    final = _color_marks(final, drawing.marks)
    final, rad_dots = figure_house.apply_radical_dots(final)
    if rad_dots:
        house_applied.append(f"radical_dots ({rad_dots})")
    # Last, on the finished page: no charge symbol within 3 pt of a text, bond or another (P42),
    # and keep every circled charge tightly owned by its atom.
    final, moved, crowded = figure_house.clear_charge_symbols(final, enforce_ownership=True)
    house_applied += ring_applied
    try:
        target = artifact_safety.resolve_destination(
            source=None, output_path=output_path, tag="figure", suffix=".cdxml")
        with artifact_safety.staging_file(target) as stage:
            stage.write_text(str(final), encoding="utf-8", newline="")
            artifact_safety.publish_file(stage, target)
    except ValueError as exc:  # includes OutputExistsError
        return figure_draw._failure([str(exc)], kind="mechanism", warnings=warnings)

    notes += drawing.notes
    for issue in issues:
        warnings.append(f"Layout check: {issue['message']}")
    from ..clash_marks import MIN_GAP
    warnings += [f"Charge symbol {sid} has under {figure_house.CHARGE_GAP:g} pt to the nearest text or bond "
                 "wherever it goes beside its atom." for sid in crowded]
    for mark in drawing.marks:
        if mark["gap"] < MIN_GAP:
            warnings.append(f"Species {mark['species']}: the clash mark between {mark['between'][0]} and "
                            f"{mark['between'][1]} has {max(mark['gap'], 0.0):.1f} pt of the {MIN_GAP:.1f} it needs "
                            "and touches a group; name atoms further apart or drop the mark.")
    for crossing in crossings:
        warnings.append(f"Step {crossing['step']} move {crossing['move']}: the arrow passes through "
                        f"{crossing['with']}; move the species apart or reorder them.")
    readback = figure_draw._readback(target, grounded, used, getattr(drawing.cdxml, "chemistry_validation", None))
    if readback["status"] != "matched":
        warnings.append(f"The saved file does not match the brief: missing {readback['missing']}, "
                        f"{readback['unexpected']} unexpected structure(s).")
    if readback["fragment_roundtrip"] != "preserved":
        warnings.append(f"Per-structure round-trip is {readback['fragment_roundtrip']}: "
                        "a structure may have changed while drawing.")
    validation = getattr(drawing.cdxml, "chemistry_validation", None) or {}
    for receipt in validation.get("fragments", []):
        if receipt.get("status") == "not_checkable":
            warnings.append(f"A projection's {receipt['reason']}: that structure is drawn as written "
                            "and not checked.")
    notes.append("The curved arrows are drawn exactly as listed in moves; the tool checks lone pairs and atom "
                 "balance but does not decide whether the mechanism is chemically right.")

    native: dict[str, Any]
    produced = [target]
    if not render:
        native = {"status": "not_run", "reason": "native rendering was not requested"}
        notes.append("The drawing has not been rendered natively; look at a render before treating it as final.")
    else:
        png = figure_draw._png_destination(target)
        try:
            figure_draw._render_png(str(target), str(png))
            native = {"status": "rendered", "png_path": str(png)}
            produced.append(png)
        except Exception as exc:
            native = {"status": "not_run", "reason": str(exc)}
            notes.append("Native rendering did not run, so the drawing is an unrendered draft.")

    species = []
    for g in grounded:
        entry = {k: g[k] for k in ("id", "label", "name", "smiles", "source")}
        if g["id"] in mols:
            entry["atoms"] = ", ".join(f"{a.GetIdx()} {a.GetSymbol()}" for a in mols[g["id"]].GetAtoms())
        elif g.get("newman"):
            entry["newman"] = g["newman"]
        else:
            entry["conformer"] = g["conformer"]
        species.append(entry)
    report = {
        "ok": True,
        "operation": "draw_figure",
        "kind": "mechanism",
        "output_path": str(target),
        "species": species,
        "steps": balance,
        "moves": moves,
        "arrows": {"count": len(drawing.curves), "crossings": crossings, "relayout": relayout},
        "clash_marks": len(drawing.marks),
        "style": figure_draw.style_report(slug, house, house_applied, house_skipped),
        "lint": {"issues": issues, "relayout": relayout, "max_width": requested_width},
        "readback": readback,
        "native": native,
        # A nicknamed atom ([Rh], [M]) cannot be read back, so its receipt is "unverified" rather
        # than "preserved". That is not the same as a structure that changed: pass the check and
        # say so separately, instead of failing a figure whose only sin is an unreadable label.
        "checks_passed": (not issues and not crossings and readback["status"] == "matched"
                          and readback.get("fragment_roundtrip") in ("preserved", "unverified")),
        "checks_verified": readback.get("fragment_roundtrip") == "preserved",
        "notes": notes,
        "warnings": warnings,
    }
    return artifact_safety.with_artifacts(report, produced)


def apply_step_moves(cdxml: Any, brief: dict, grounded: list[dict]) -> tuple[Any, list[str], list[str]]:
    """Inject ChemDraw curved electron-pushing arrows for ``steps[].moves`` onto a laid-out scheme or catalytic cycle."""
    all_moves = [
        (step_num, idx, move)
        for step_num, step in enumerate(brief.get("steps") or [], 1)
        if isinstance(step, dict)
        for idx, move in enumerate(step.get("moves") or [], 1)
    ]
    if not all_moves:
        return cdxml, [], []

    root = ET.fromstring(str(cdxml).split("?>", 1)[-1])
    page = root.find("page")
    if page is None:
        return cdxml, [], []

    smiles = {g["id"]: g.get("smiles") for g in grounded}
    drawn = figure_house._species_fragments(root, str(cdxml), grounded)
    sp_nodes: dict[str, list[ET.Element]] = {}
    atom_obstacles: list[dict] = []
    bond_obstacles: list[dict] = []

    for sp_id, frag_el, frag_mol in drawn:
        src = Chem.MolFromSmiles(smiles.get(sp_id) or "")
        nodes = figure_house._atom_nodes(frag_el, frag_mol, src)
        if nodes is None:
            continue
        if sp_id not in sp_nodes:
            sp_nodes[sp_id] = nodes
        id_to_idx = {n.get("id"): k for k, n in enumerate(nodes)}
        for k, n in enumerate(nodes):
            ax, ay = figure_house._point(n)
            has_label = n.find("t") is not None or n.get("Charge") not in (None, "", "0")
            atom_obstacles.append({
                "key": (sp_id, k),
                "label": f"{sp_id} atom {k}",
                "x": ax,
                "y": ay,
                "reach": LABEL_REACH if has_label else CARBON_REACH,
            })
        for b in frag_el.findall("b"):
            i = id_to_idx.get(b.get("B"))
            j = id_to_idx.get(b.get("E"))
            if i is None or j is None:
                continue
            bond_obstacles.append({
                "key": ("bond", sp_id, min(i, j), max(i, j)),
                "label": f"the {sp_id} bond {min(i, j)}-{max(i, j)}",
                "a": figure_house._point(nodes[i]),
                "b": figure_house._point(nodes[j]),
                "atoms": {(sp_id, i), (sp_id, j)},
            })

    for t in page.findall("t"):
        if t.get("p"):
            tx, ty = figure_house._point(t)
            atom_obstacles.append({"key": ("text", id(t)), "label": "a label", "x": tx, "y": ty, "reach": LABEL_OBSTACLE})

    used_ids = [int(v) for el in root.iter() for v in [el.get("id")] if v and v.isdigit()]
    ids = R._IDGen(max(used_ids, default=1000) + 1)
    colors = figure_house._Colors(root)

    def _node_anchor(end: dict) -> tuple[tuple[float, float], float, set] | None:
        sp_id = str(end["species"])
        nodes = sp_nodes.get(sp_id)
        if not nodes:
            return None
        if end.get("atom") is not None:
            idx = int(end["atom"])
            if not (0 <= idx < len(nodes)):
                return None
            n = nodes[idx]
            has_label = n.find("t") is not None or n.get("Charge") not in (None, "", "0")
            return figure_house._point(n), (LABEL_STANDOFF if has_label else CARBON_STANDOFF), {(sp_id, idx)}
        i, j = end["bond"]
        if not (0 <= i < len(nodes) and 0 <= j < len(nodes)):
            return None
        ax, ay = figure_house._point(nodes[i])
        bx, by = figure_house._point(nodes[j])
        return ((ax + bx) / 2.0, (ay + by) / 2.0), 0.0, {(sp_id, i), (sp_id, j)}

    placed_pts: list[list[tuple[float, float]]] = []
    warnings: list[str] = []
    emitted = 0
    for step_num, move_idx, move in all_moves:
        src_a = _node_anchor(move["from"])
        dst_a = _node_anchor(move["to"])
        if src_a is None or dst_a is None:
            warnings.append(f"Step {step_num} move {move_idx}: could not locate species atom coordinates on the page.")
            continue
        (sx, sy), src_r, src_keys = src_a
        (tx, ty), dst_r, dst_keys = dst_a
        skip = src_keys | dst_keys
        centre = None
        src_sp = str(move["from"]["species"])
        if src_sp == str(move["to"]["species"]) and src_sp in sp_nodes:
            pts = [figure_house._point(n) for n in sp_nodes[src_sp]]
            centre = (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))
        arc = _choose_arc(
            (sx, sy), src_r, (tx, ty), dst_r,
            atoms=atom_obstacles, bonds=bond_obstacles, skip=skip,
            placed=placed_pts, bulge=1.0, centre=centre,
        )
        curve_rec = {"arc": arc, "electrons": move.get("electrons", 2), "pts": arc["pts"]}
        arc_el = ET.fromstring(_arc_xml(curve_rec, ids.next))
        if move.get("color"):
            arc_el.set("color", colors.index(move["color"]))
        page.append(arc_el)
        placed_pts.append(arc["pts"])
        emitted += 1

    if not emitted:
        return cdxml, [], warnings
    wrapped = R._ValidatedCDXML('<?xml version="1.0" encoding="UTF-8" ?>\n' + ET.tostring(root, encoding="unicode"))
    wrapped.chemistry_validation = getattr(cdxml, "chemistry_validation", None)
    return wrapped, [f"curved_moves ({emitted})"], warnings


__all__ = ["MECH_KEYS", "draw_mechanism", "apply_step_moves"]
