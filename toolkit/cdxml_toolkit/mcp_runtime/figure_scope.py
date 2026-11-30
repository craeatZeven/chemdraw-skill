"""Substrate-scope panels for draw_figure: a list of compounds with labels and values.

The brief carries the compounds and the numbers the user gave. This module
grounds each structure, writes the table the publication layout reads and lets
``publication_figure`` pack, label and check the pages. A value the brief does
not contain is drawn as a dash and named in the notes; nothing is filled in.
"""
from __future__ import annotations

import math

import copy
import csv
import json
import re
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any

from rdkit import Chem

from ..chemistry_semantics import document_inventory, semantic_key
from . import artifact_safety
from . import figure_house
from .figure_draw import (
    _as_list, _failure, _ground, _render_png, brief_house, brief_style, style_preset_error, style_report,
)
from ..chemdraw.style_presets import DEFAULT_STYLE_PRESET, style_preset_as_manifest_style

SCOPE_KEYS = {"kind", "species", "fields", "conditions", "footnotes", "title", "style", "width_mm", "height_mm",
              "highlight_varying", "highlight_attaching_bond", "header", "group_colors", "columns", "row_align",
              "band_style", "band_layout", "border", "fragment_colors", "depiction_rotation", "core_mirror", "rmark_in_ring",
              "abbreviate", "core_template", "font_size", "bond_length", "line_width", "bold_width", "hash_spacing",
              "density", "label_separator", "sub_schemes", "note_position", "note_color", "family_layout",
              "sidebar_group", "band_subtitles", "band_divider"}
HEADER_KEYS = {"substrates", "products", "above", "below", "bond_scale", "placeholder_style"}
SUB_SCHEME_KEYS = {"title", "substrates", "products", "alongside", "above", "below", "bond_scale", "placeholder_style"}
HEADER_ITEM_KEYS = {
    "smiles", "name", "label", "color", "rotation", "coords", "flip_x", "flip_y",
    "atom_labels", "atom_colors", "bond_colors", "abbreviate", "placeholder_style",
}
PLACEHOLDER_STYLES = ("label", "dot")
ROW_ALIGNS = ("left", "center", "justify")
BAND_STYLES = ("rule", "pill", "boxed", "overline")
BAND_LAYOUTS = ("stacked", "tiled")
DENSITIES = ("standard", "compact", "balanced")
NOTE_POSITIONS = ("below", "above")
FAMILY_LAYOUTS = ("below", "beside", "auto")
BAND_DIVIDERS = ("none", "solid", "dashed")
HIGHLIGHT = "#FF6600"  # the house orange, already in the default check palette
SPECIES_STYLE = ("color", "atom_colors", "bond_colors", "abbreviate")
SPECIES_KEYS = {"id", "smiles", "name", "label", "group", "values", "note", "definition", "secondary_of",
                "drawn_with", "family_layout", *SPECIES_STYLE}
NOTE_COLUMN = "note"
# A line naming what a structure stands for ("Alk = C7H15"), drawn under its number.
DEFINITION_COLUMN = "definition"
SECONDARY_COLUMN = "secondary_of"
# A compound listed under another's structure (BJOC 22-127: 3q under 3p's NH-Alk).
DRAWN_WITH_COLUMN = "drawn_with"
MAX_SPECIES = 1000


def _fields(brief: dict) -> tuple[list[dict], list[str]]:
    errors: list[str] = []
    given = brief.get("fields")
    if given is None:
        keys = list(dict.fromkeys(k for e in brief["species"] if isinstance(e, dict) for k in (e.get("values") or {})))
        return [{"key": k, "label": k, "unit": None, "show_label": False, "hide_label": False, "optional": False}
                for k in keys], errors
    if not isinstance(given, list):
        return [], ["fields must be a list of keys or {key, label, unit} objects."]
    fields: list[dict] = []
    for item in given:
        if isinstance(item, str):
            item = {"key": item}
        if not isinstance(item, dict) or not str(item.get("key") or "").strip():
            errors.append("Every field needs a key.")
            continue
        key = str(item["key"])
        if any(f["key"] == key for f in fields):
            errors.append(f"Field {key}: duplicate key.")
            continue
        label = item.get("label", key)
        for flag in ("show_label", "optional"):
            if flag in item and not isinstance(item[flag], bool):
                errors.append(f"Field {key}: {flag} must be true or false.")
        # show_label false keeps a field's line unnamed even beside other fields; optional
        # leaves the line out where the value is empty instead of drawing a dash.
        fields.append({"key": key, "label": "" if label is None else str(label), "unit": item.get("unit") or None,
                       "show_label": item.get("show_label") is True, "hide_label": item.get("show_label") is False,
                       "optional": item.get("optional") is True,
                        "format": item.get("format") or None})
    return fields, errors


def _header_errors(header, *, prefix: str = "header", allowed_keys: set[str] | None = None,
                   optional_sides: tuple[str, ...] = ()) -> list[str]:
    """Problems with a scope's header scheme (or a bottom sub_scheme)."""
    keys = allowed_keys or HEADER_KEYS
    if not isinstance(header, dict):
        return [f"{prefix} must be an object: {{substrates, products, above?, below?}}."]
    errors = []
    unknown = sorted(set(header) - keys)
    if unknown:
        errors.append(f"{prefix} has unknown keys {unknown}; use {sorted(keys)}.")
    if "title" in keys and header.get("title") is not None and not isinstance(header["title"], str):
        errors.append(f"{prefix}.title must be a string.")
    if header.get("placeholder_style") is not None and header.get("placeholder_style") not in PLACEHOLDER_STYLES:
        errors.append(f"{prefix}.placeholder_style must be one of {list(PLACEHOLDER_STYLES)}.")
    for side in ("substrates", "products", *optional_sides):
        items = header.get(side)
        if side in optional_sides and items is None:
            continue
        if not isinstance(items, list) or (side not in optional_sides and not items):
            errors.append(f"{prefix} {side}: list at least one structure, each {{smiles or name, label?, color?}}.")
            continue
        for number, item in enumerate(items, 1):
            if not isinstance(item, dict) or not (item.get("smiles") or item.get("name")):
                if isinstance(item, dict) and item.get('text'):
                    # A reagent written as its abbreviation ("S8") rather than drawn.
                    unknown = sorted(set(item) - {'text', 'label'})
                    if unknown:
                        errors.append(f"{prefix} {side}[{number}] text item has unknown keys {unknown}.")
                    continue
                errors.append(f"{prefix} {side}[{number}] needs a smiles, a name or a text; write R groups as [*:1], [*:2].")
                continue
            if set(item) - HEADER_ITEM_KEYS:
                errors.append(f"{prefix} {side}[{number}] has unknown keys {sorted(set(item) - HEADER_ITEM_KEYS)}.")
            if item.get("placeholder_style") is not None and item.get("placeholder_style") not in PLACEHOLDER_STYLES:
                errors.append(f"{prefix} {side}[{number}]: placeholder_style must be one of {list(PLACEHOLDER_STYLES)}.")
            if item.get("color") is not None and not (
                isinstance(item["color"], str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", item["color"])
            ):
                errors.append(f"{prefix} {side}[{number}]: color must be a hex colour like #0B4F8A.")
            if "abbreviate" in item and item["abbreviate"] is not None:
                if not isinstance(item["abbreviate"], list):
                    errors.append(f"{prefix} {side}[{number}]: abbreviate must be a list of group names, or [] for none.")
                else:
                    bad = [g for g in item["abbreviate"] if figure_house.resolve_abbreviation(str(g)) is None]
                    if bad:
                        errors.append(
                            f"{prefix} {side}[{number}]: abbreviate names unknown groups {bad}."
                        )
            coords = item.get("coords")
            if coords is not None:
                if not (isinstance(item.get("smiles"), str) and item["smiles"].strip()):
                    errors.append(f"{prefix} {side}[{number}]: coords requires smiles (atom order is undefined for name).")
                else:
                    ok_coords = (
                        isinstance(coords, list)
                        and bool(coords)
                        and all(
                            isinstance(pt, (list, tuple))
                            and len(pt) == 2
                            and all(
                                isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v))
                                for v in pt
                            )
                            for pt in coords
                        )
                    )
                    if not ok_coords:
                        errors.append(f"{prefix} {side}[{number}]: coords must be a list of finite [x, y] numeric pairs.")
                    else:
                        hmol = Chem.MolFromSmiles(item["smiles"])
                        if hmol is not None and len(coords) != hmol.GetNumAtoms():
                            errors.append(
                                f"{prefix} {side}[{number}]: coords must hold {hmol.GetNumAtoms()} [x, y] pairs matching smiles."
                            )
            for fk in ("flip_x", "flip_y"):
                if item.get(fk) is not None and not isinstance(item[fk], bool):
                    errors.append(f"{prefix} {side}[{number}]: {fk} must be true or false.")
            atom_labels = item.get("atom_labels")
            if atom_labels is not None:
                if not isinstance(atom_labels, dict) or not all(
                    str(k).isdigit() and isinstance(v, str) and v.strip()
                    for k, v in atom_labels.items()
                ):
                    errors.append(
                        f"{prefix} {side}[{number}]: atom_labels must map 0-based atom index strings to non-empty labels."
                    )
                elif not (isinstance(item.get("smiles"), str) and item["smiles"].strip()):
                    errors.append(f"{prefix} {side}[{number}]: atom_labels requires smiles.")
            if item.get("atom_colors") is not None or item.get("bond_colors") is not None:
                pseudo = {"id": f"{prefix} {side}[{number}]"}
                if item.get("atom_colors") is not None:
                    pseudo["atom_colors"] = item["atom_colors"]
                if item.get("bond_colors") is not None:
                    pseudo["bond_colors"] = item["bond_colors"]
                errors += figure_house.species_style_errors(pseudo)
    bs = header.get("bond_scale")
    if bs is not None and (
        isinstance(bs, bool)
        or not isinstance(bs, (int, float))
        or not math.isfinite(float(bs))
        or not (0.5 <= float(bs) <= 2.5)
    ):
        errors.append(f"{prefix}.bond_scale must be a number from 0.5 to 2.5.")
    for side in ("above", "below"):
        if side in header and not (isinstance(header[side], list) and all(isinstance(t, str) for t in header[side])):
            errors.append(f"{prefix} {side} must be a list of condition lines.")
    return errors


def _sub_schemes_errors(sub_schemes) -> list[str]:
    if not isinstance(sub_schemes, list) or not (1 <= len(sub_schemes) <= 4):
        return ["sub_schemes must be a list of 1 to 4 reaction scheme objects."]
    errors: list[str] = []
    for idx, sub in enumerate(sub_schemes, 1):
        errors += _header_errors(
            sub, prefix=f"sub_schemes[{idx}]", allowed_keys=SUB_SCHEME_KEYS, optional_sides=("alongside",)
        )
    return errors


def _validate(brief: dict) -> list[str]:
    errors: list[str] = []
    unknown = sorted(set(brief) - SCOPE_KEYS - figure_house.RECORD_KEYS)
    if unknown:
        errors.append(f"Unknown brief keys: {unknown}")
    errors += figure_house.record_errors(brief)
    if brief.get("header") is not None:
        errors += _header_errors(brief["header"])
    if brief.get("sub_schemes") is not None:
        errors += _sub_schemes_errors(brief["sub_schemes"])
    if brief.get("label_separator") is not None:
        sep = brief["label_separator"]
        if not isinstance(sep, str) or len(sep) > 6 or "\n" in sep:
            errors.append("label_separator must be a single-line string of at most 6 characters (e.g. ' ' or ', ').")
    if brief.get("core_mirror") is not None and not isinstance(brief["core_mirror"], bool):
        errors.append("core_mirror must be true or false.")
    if brief.get("density") is not None and brief["density"] not in DENSITIES:
        errors.append(f"density must be one of {list(DENSITIES)}.")
    bl = brief.get("bond_length")
    if bl is not None and (
        isinstance(bl, bool)
        or not isinstance(bl, (int, float))
        or not math.isfinite(float(bl))
        or not (8.0 <= float(bl) <= 24.0)
    ):
        errors.append("bond_length must be a number from 8 to 24 points.")
    style_error = style_preset_error(brief.get("style"))
    if style_error:
        errors.append(style_error)
    if "abbreviate" in brief and brief["abbreviate"] is not None:
        groups = brief["abbreviate"]
        if not isinstance(groups, list):
            errors.append("abbreviate must be a list of group names, or [] for none.")
        else:
            bad = [g for g in groups if figure_house.resolve_abbreviation(str(g)) is None]
            if bad:
                errors.append(
                    f"abbreviate names unknown groups {bad}; known: {', '.join(figure_house.ABBREVIATIONS)}"
                )
    for entry in brief.get("species") or []:
        if isinstance(entry, dict):
            errors += figure_house.species_style_errors(entry)
    for key, low, high, unit in (
        ("width_mm", 60, 400, "millimetres"),
        ("height_mm", 60, 650, "millimetres"),
        ("depiction_rotation", -360, 360, "degrees"),
        ("line_width", 0.3, 3.0, "points"),
        ("bold_width", 0.8, 6.0, "points"),
        ("hash_spacing", 0.8, 5.0, "points"),
    ):
        value = brief.get(key)
        if value is not None and (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(float(value))
            or not (low <= float(value) <= high)
        ):
            errors.append(f"{key} must be a number from {low} to {high} {unit}.")
    columns = brief.get("columns")
    maximum_columns = 10 if brief.get("row_align") is not None else 8
    if columns is not None and not (isinstance(columns, int) and not isinstance(columns, bool)
                                    and 1 <= columns <= maximum_columns):
        errors.append(f"columns must be a whole number from 1 to {maximum_columns}.")
    row_align = brief.get("row_align")
    if row_align is not None and row_align not in ROW_ALIGNS:
        errors.append(f"row_align must be one of {list(ROW_ALIGNS)}.")
    band_style = brief.get("band_style")
    if band_style is not None and band_style not in BAND_STYLES:
        errors.append(f"band_style must be one of {list(BAND_STYLES)}.")
    band_layout = brief.get("band_layout")
    if band_layout is not None and band_layout not in BAND_LAYOUTS:
        errors.append(f"band_layout must be one of {list(BAND_LAYOUTS)}.")
    note_pos = brief.get("note_position")
    if note_pos is not None and note_pos not in NOTE_POSITIONS:
        errors.append(f"note_position must be one of {list(NOTE_POSITIONS)}.")
    note_color = brief.get("note_color")
    if note_color is not None and not (isinstance(note_color, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", note_color)):
        errors.append("note_color must be a hex colour like #666666.")
    family_layout = brief.get("family_layout")
    if family_layout is not None and family_layout not in FAMILY_LAYOUTS:
        errors.append(f"family_layout must be one of {list(FAMILY_LAYOUTS)}.")
    sidebar_group = brief.get("sidebar_group")
    if sidebar_group is not None and (not isinstance(sidebar_group, str) or not sidebar_group.strip()):
        errors.append("sidebar_group must be a non-empty group name string.")
    band_divider = brief.get("band_divider")
    if band_divider is not None and band_divider not in BAND_DIVIDERS:
        errors.append(f"band_divider must be one of {list(BAND_DIVIDERS)}.")
    band_subtitles = brief.get("band_subtitles")
    if band_subtitles is not None:
        if not isinstance(band_subtitles, dict) or not all(
            isinstance(k, str) and isinstance(v, str) for k, v in band_subtitles.items()
        ):
            errors.append("band_subtitles must be an object mapping group names to subtitle text.")
    border = brief.get("border")
    if border is not None and not (
        isinstance(border, bool) or (isinstance(border, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", border))
    ):
        errors.append("border must be true, false, or a hex colour like #CCCCCC.")
    frag_colors = brief.get("fragment_colors")
    if frag_colors is not None:
        if not isinstance(frag_colors, list):
            errors.append("fragment_colors must be a list of {smarts, color, include_attaching_bond?} objects.")
        else:
            for idx, item in enumerate(frag_colors, 1):
                if not isinstance(item, dict) or not isinstance(item.get("smarts"), str) or not item["smarts"].strip():
                    errors.append(f"fragment_colors[{idx}] needs a non-empty smarts pattern.")
                    continue
                if Chem.MolFromSmarts(item["smarts"]) is None:
                    errors.append(f"fragment_colors[{idx}]: invalid SMARTS {item['smarts']!r}.")
                col = item.get("color")
                if not (isinstance(col, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", col)):
                    errors.append(f"fragment_colors[{idx}]: color must be a hex colour like #0B4F8A.")
    footnotes = brief.get("footnotes")
    if footnotes is not None and not (isinstance(footnotes, list) and all(isinstance(f, str) for f in footnotes)):
        errors.append("footnotes must be a list of text lines.")
    for key in ("title", "conditions"):
        if brief.get(key) is not None and not isinstance(brief[key], str):
            errors.append(f"{key} must be text.")
    highlight = brief.get("highlight_varying")
    if highlight is not None and not (highlight is True or highlight is False or (
            isinstance(highlight, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", highlight))):
        errors.append("highlight_varying must be true, false or a hex colour like #FF6600.")
    if brief.get("highlight_attaching_bond") is not None and not isinstance(brief["highlight_attaching_bond"], bool):
        errors.append("highlight_attaching_bond must be true or false.")
    fs = brief.get("font_size")
    if fs is not None and (
        isinstance(fs, bool)
        or not isinstance(fs, (int, float))
        or not math.isfinite(float(fs))
        or not (6.0 <= float(fs) <= 18.0)
    ):
        errors.append("font_size must be a number from 6 to 18 points.")
    tpl = brief.get("core_template")
    if tpl is not None:
        if not isinstance(tpl, dict) or not isinstance(tpl.get("smiles"), str) or not tpl["smiles"].strip():
            errors.append("core_template must be an object {smiles, coords}.")
        else:
            tmol = Chem.MolFromSmiles(tpl["smiles"])
            coords = tpl.get("coords")
            if tmol is None:
                errors.append("core_template.smiles is not a valid SMILES.")
            elif not (
                isinstance(coords, list)
                and len(coords) == tmol.GetNumAtoms()
                and all(
                    isinstance(pt, (list, tuple))
                    and len(pt) == 2
                    and all(
                        isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v))
                        for v in pt
                    )
                    for pt in coords
                )
            ):
                errors.append(f"core_template.coords must hold {tmol.GetNumAtoms()} finite [x, y] pairs matching core_template.smiles.")
    group_colors = brief.get("group_colors")
    if group_colors is not None and group_colors != "auto":
        if not isinstance(group_colors, dict) or not all(
            isinstance(k, str) and isinstance(v, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", v)
            for k, v in group_colors.items()
        ):
            errors.append('group_colors must be "auto" or an object mapping group names to #RRGGBB colours.')

    species = brief.get("species")
    if not isinstance(species, list) or not species:
        return errors + ["species: list every compound, each with an id and a smiles or a name."]
    if len(species) > MAX_SPECIES:
        errors.append(f"A scope panel holds at most {MAX_SPECIES} compounds.")
    ids: set[str] = set()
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
        if not entry.get("smiles") and not entry.get("name"):
            errors.append(f"Species {ident} needs a smiles or a name.")
        if not isinstance(entry.get("values") or {}, dict):
            errors.append(f"Species {ident}: values must be an object of field -> value.")
        if entry.get("secondary_of") is not None:
            every_id = {str(e.get("id")) for e in brief.get("species") or [] if isinstance(e, dict)}
            main = str(entry["secondary_of"])
            if main == str(ident) or main not in every_id:
                errors.append(f"Species {ident}: secondary_of must name another species of this brief.")
        if entry.get("drawn_with") is not None:
            by_id = {str(e.get("id")): e for e in brief.get("species") or [] if isinstance(e, dict)}
            main = by_id.get(str(entry["drawn_with"]))
            if main is None or main is entry:
                errors.append(f"Species {ident}: drawn_with must name another species of this brief.")
            elif main.get("drawn_with") is not None or main.get("secondary_of") is not None:
                errors.append(f"Species {ident}: drawn_with must name a species drawn with its own structure.")
            elif entry.get("secondary_of") is not None:
                errors.append(f"Species {ident}: a species is a secondary product or drawn with another, not both.")
            elif _text(main.get("group")) != _text(entry.get("group")):
                errors.append(f"Species {ident}: drawn_with must name a species of the same group.")
        if entry.get("definition") is not None and not isinstance(entry["definition"], str):
            errors.append(f'Species {ident}: definition must be text (a line such as "Alk = C7H15").')
        if entry.get("note") is not None and not isinstance(entry["note"], str):
            errors.append(f"Species {ident}: note must be text (a line under the compound, e.g. 'not formed').")
        if entry.get("family_layout") is not None and entry["family_layout"] not in ("below", "beside"):
            errors.append(f"Species {ident}: family_layout must be 'below' or 'beside'.")

    fields, field_errors = _fields(brief)
    errors += field_errors
    if any(f["key"] == NOTE_COLUMN for f in fields):
        errors.append(f"{NOTE_COLUMN!r} is reserved for the per-compound note; name the field otherwise.")
    if any(f["key"] == DEFINITION_COLUMN for f in fields):
        errors.append(f"{DEFINITION_COLUMN!r} is reserved for the per-compound definition line; name the field "
                      "otherwise.")
    known = {f["key"] for f in fields}
    for entry in species:
        if isinstance(entry, dict) and isinstance(entry.get("values") or {}, dict):
            for key in entry.get("values") or {}:
                if key not in known:
                    errors.append(f"Species {entry.get('id')}: a value for {key!r}, which is not in fields.")
    return errors


def _free_directory() -> Path:
    base = Path(tempfile.gettempdir()) / "scope-figure"
    candidate, index = base, 2
    while candidate.exists():
        candidate = base.with_name(f"{base.name}_{index}")
        index += 1
    return candidate


def _text(value: Any) -> str:
    return "" if value is None else str(value)


def _varying_atoms(
    grounded: list[dict],
    *,
    extend_shared_rings: bool = True,
    prune_multi_varying_hub: bool = False,
) -> tuple[dict[str, list[int]], str | None]:
    """For each compound, the atoms outside the core all of them share (their SMILES indices).

    The core is the maximum common substructure of every compound, matched by element and
    bond order, whole rings only, so a ring is never split into a highlighted half.
    """
    from rdkit.Chem import rdFMCS
    mols = {g["id"]: Chem.MolFromSmiles(g["smiles"]) for g in grounded}
    if len(mols) < 2:
        return {}, "highlight_varying needs at least two compounds to compare."
    found = rdFMCS.FindMCS(list(mols.values()), timeout=10, ringMatchesRingOnly=True, completeRingsOnly=True,
                           atomCompare=rdFMCS.AtomCompare.CompareElements,
                           bondCompare=rdFMCS.BondCompare.CompareOrder)
    if found.canceled or found.numAtoms < 3:
        return {}, ("highlight_varying found no core of three or more atoms that every compound shares, "
                    "so nothing was highlighted.")
    core = Chem.MolFromSmarts(found.smartsString)
    core_matches = {ident: tuple(mol.GetSubstructMatch(core)) for ident, mol in mols.items()}
    matched = {ident: set(m) for ident, m in core_matches.items()}
    if extend_shared_rings:
        # One awkward compound must not shrink the core for everyone: an aryl ring shared by a clear
        # majority (two thirds) of the compounds belongs to the scaffold, so a table whose last rows
        # are alkyl amides still highlights only the substituent of its aryl rows.
        matched = _extend_core_by_shared_rings(mols, matched)
    if prune_multi_varying_hub:
        # When a colour-cluster's conserved core is a ring system plus an acyclic hub branch whose
        # hub varies on >= 2 distinct outgoing branches across the cluster (e.g. C-nucleophile
        # band modifying both ester CO2R and alpha-substituent R' on a quaternary C* attached to DNP),
        # prune that multi-varying acyclic partner branch off the conserved ring core so the entire
        # coupling partner highlights cleanly in the band colour.
        n_core = core.GetNumAtoms()
        for c_idx in range(n_core):
            first_id = next(iter(mols))
            a0 = mols[first_id].GetAtomWithIdx(core_matches[first_id][c_idx])
            if a0.IsInRing():
                continue
            # Check if this acyclic core atom attaches directly to a conserved ring atom
            ring_c_nbs = [
                nb_c for nb_c in range(n_core)
                if nb_c != c_idx
                and mols[first_id].GetBondBetweenAtoms(core_matches[first_id][c_idx], core_matches[first_id][nb_c]) is not None
                and mols[first_id].GetAtomWithIdx(core_matches[first_id][nb_c]).IsInRing()
            ]
            if len(ring_c_nbs) != 1:
                continue
            r_c = ring_c_nbs[0]
            # Count distinct outgoing core/non-core branches from c_idx that contain any non-core atom across the cluster
            varying_core_branches: set[int] = set()
            has_direct_noncore = False
            for ident, mol in mols.items():
                keep = matched[ident]
                h_idx = core_matches[ident][c_idx]
                r_idx = core_matches[ident][r_c]
                inv_map = {core_matches[ident][k]: k for k in range(n_core)}
                for nb in mol.GetAtomWithIdx(h_idx).GetNeighbors():
                    nb_i = nb.GetIdx()
                    if nb_i == r_idx:
                        continue
                    if nb_i not in keep:
                        has_direct_noncore = True
                        continue
                    # BFS in this outgoing branch (without crossing back through h_idx) to see if it reaches any non-core atom
                    seen_b = {h_idx, nb_i}
                    stack_b = [nb_i]
                    reaches_var = False
                    while stack_b:
                        cur = stack_b.pop()
                        for nxt in mol.GetAtomWithIdx(cur).GetNeighbors():
                            ni = nxt.GetIdx()
                            if ni in seen_b:
                                continue
                            if ni not in keep:
                                reaches_var = True
                                break
                            seen_b.add(ni)
                            stack_b.append(ni)
                        if reaches_var:
                            break
                    if reaches_var and nb_i in inv_map:
                        varying_core_branches.add(inv_map[nb_i])
            if len(varying_core_branches) + (1 if has_direct_noncore else 0) >= 2:
                # Prune entire acyclic substituent rooted at h_idx (on the side away from r_idx)
                for ident, mol in mols.items():
                    h_idx = core_matches[ident][c_idx]
                    r_idx = core_matches[ident][r_c]
                    drop = {h_idx}
                    stack_d = [h_idx]
                    while stack_d:
                        cur = stack_d.pop()
                        for nxt in mol.GetAtomWithIdx(cur).GetNeighbors():
                            ni = nxt.GetIdx()
                            if ni == r_idx or ni in drop:
                                continue
                            drop.add(ni)
                            stack_d.append(ni)
                    matched[ident] -= drop
                break
    varying = {}
    for ident, mol in mols.items():
        keep = matched[ident]
        varying[ident] = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIdx() not in keep]
    return varying, None


def _ring_systems(mol) -> list[set[int]]:
    """Atom index sets of a molecule's fused rings, one set per ring system."""
    systems: list[set[int]] = []
    for ring in mol.GetRingInfo().AtomRings():
        merged = set(ring)
        for other in [s for s in systems if s & merged]:
            merged |= other
            systems.remove(other)
        systems.append(merged)
    return systems


def _ring_query(mol, atoms: set[int]):
    """(canonical ring SMILES, query) for one ring system, independent of atom numbering."""
    bonds = [b.GetIdx() for b in mol.GetBonds()
             if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms]
    if not bonds:
        return None, None
    canon = Chem.MolFragmentToSmiles(
        mol,
        atomsToUse=sorted(atoms),
        bondsToUse=bonds,
        canonical=True,
        isomericSmiles=False,
    )
    if not canon:
        return None, None
    query = Chem.MolFromSmarts(canon)
    return canon, (query if query is not None else True)


def _extend_core_by_shared_rings(mols: dict, matched: dict, share: float = 2 / 3) -> dict:
    """Add core-attached ring systems shared by most compounds to each compound's core atoms."""
    per_mol = {}
    for ident, mol in mols.items():
        anchors = set(matched[ident])
        adjacent = {b.GetOtherAtomIdx(k) for k in anchors for b in mol.GetAtomWithIdx(k).GetBonds()}
        systems = []
        for atoms in _ring_systems(mol):
            if len(atoms) < 6 or not (atoms & (anchors | adjacent)):
                continue
            smart, query = _ring_query(mol, atoms)
            if query is not None:
                systems.append((atoms, smart, query))
        per_mol[ident] = systems
    candidates = {}
    for systems in per_mol.values():
        for _, smart, query in systems:
            candidates[smart] = query
    wanted = max(2, math.ceil(len(mols) * share))
    shared = {smart for smart, query in candidates.items()
              if sum(1 for systems in per_mol.values() if any(s == smart for _, s, _ in systems)) >= wanted}
    if not shared:
        return matched
    out = {}
    for ident, mol in mols.items():
        keep = set(matched[ident])
        for atoms, smart, _ in per_mol[ident]:
            if smart in shared:
                keep |= atoms
        out[ident] = keep
    return out


def _resolve_group_colors(brief: dict, house: Any) -> dict[str, str]:
    raw = brief.get("group_colors")
    if not raw:
        return {}
    if isinstance(raw, dict):
        return {str(k): str(v).upper() for k, v in raw.items()}
    from ..publication.palettes import resolve_palette
    slug = brief_style(brief)[0]
    band_colors = resolve_palette(house if house is not None else slug)["band_colors"]
    groups = list(dict.fromkeys(_text(e.get("group")) for e in brief.get("species") or []
                                if isinstance(e, dict) and _text(e.get("group"))))
    return {g: band_colors[i % len(band_colors)] for i, g in enumerate(groups)}


def _highlight_brief(
    brief: dict,
    grounded: list[dict],
    house: Any = None,
    group_colors: dict[str, str] | None = None,
) -> tuple[dict, dict[str, int], list[str], str | None]:
    """The brief with varying groups and/or SMARTS synthon fragments coloured.

    A compound that sets its own color, atom_colors or bond_colors keeps them, and secondary
    by-products (``secondary_of``) stay subordinate grey. ``fragment_colors`` paints matched
    synthons across all primary structures; ``highlight_varying`` paints atoms outside the
    maximum common substructure (excluding atoms already painted by ``fragment_colors``).
    """
    wanted = brief.get("highlight_varying")
    frag_rules = brief.get("fragment_colors") or []
    if not wanted and not frag_rules:
        return brief, {}, [], None
    warnings: list[str] = []
    applied_note = None
    default_colour = HIGHLIGHT
    varying: dict[str, list[int]] = {}
    secondary_ids = {str(e["id"]) for e in brief.get("species") or [] if isinstance(e, dict) and e.get("secondary_of")}
    if wanted:
        house_var = house.figure_convention("substrate_scope", "variation_color") if house is not None else None
        if isinstance(wanted, str):
            default_colour = wanted.upper()
        elif house_var:
            default_colour = str(house_var).upper()
            applied_note = f"substrate_scope.variation_color={default_colour}"
        primary_grounded = [g for g in grounded if g["id"] not in secondary_ids]
        group_by_id = {str(e["id"]): _text(e.get("group")) for e in brief.get("species") or [] if isinstance(e, dict)}
        gcolors_map = group_colors or {}
        distinct_cols = {gcolors_map.get(group_by_id.get(g["id"], "")) for g in primary_grounded if gcolors_map.get(group_by_id.get(g["id"], ""))}
        if len(distinct_cols) >= 2:
            # Multi-partner scope with distinct band colours: compute varying atoms per colour cluster
            # so e.g. Blue aryl bands highlight the aryl partner while Orange nucleophile bands highlight
            # the nucleophile partner. Singleton colour clusters fall back to global MCS.
            clusters: dict[str, list[dict]] = {}
            for g in primary_grounded:
                c_key = gcolors_map.get(group_by_id.get(g["id"], "")) or default_colour
                clusters.setdefault(c_key, []).append(g)
            global_var: dict[str, list[int]] | None = None
            for c_key, c_items in clusters.items():
                if len(c_items) >= 2:
                    c_var, c_prob = _varying_atoms(c_items, extend_shared_rings=False, prune_multi_varying_hub=True)
                    if c_var:
                        varying.update(c_var)
                        continue
                if global_var is None:
                    global_var, g_prob = _varying_atoms(primary_grounded)
                    if g_prob:
                        warnings.append(g_prob)
                for g in c_items:
                    if g["id"] in (global_var or {}):
                        varying[g["id"]] = global_var[g["id"]]
        else:
            varying, problem = _varying_atoms(primary_grounded)
            if problem:
                warnings.append(problem)
    compiled_frags = [(Chem.MolFromSmarts(r["smarts"]), r["color"].upper(), bool(r.get("include_attaching_bond")))
                      for r in frag_rules if Chem.MolFromSmarts(r["smarts"]) is not None]
    inc_attach_var = brief.get("highlight_attaching_bond", True) is not False
    smiles = {g["id"]: g["smiles"] for g in grounded}
    styled = copy.deepcopy(brief)
    counts: dict[str, int] = {}
    gcolors = group_colors or {}
    for entry in styled["species"]:
        ident = str(entry["id"])
        if entry.get("secondary_of") or ident not in smiles:
            continue
        if any(k in entry for k in ("color", "atom_colors", "bond_colors")):
            continue
        mol = Chem.MolFromSmiles(smiles[ident])
        if mol is None:
            continue
        contracted_inner: set[int] = set()
        if entry.get("definition"):
            from ..publication.layout import label_group
            named = label_group(mol, entry["definition"])
            if named and len(named["atoms"]) > 1:
                contracted_inner = set(named["atoms"][1:])
        atom_specs: list[dict] = []
        bond_specs: list[dict] = []
        claimed: set[int] = set()
        for pat, fcol, inc_attach in compiled_frags:
            matched: set[int] = set()
            for m in mol.GetSubstructMatches(pat):
                matched.update(m)
            fresh = sorted(matched - claimed - contracted_inner)
            if not fresh:
                continue
            fset = set(fresh)
            atom_specs.append({"atoms": fresh, "color": fcol})
            bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()
                     if ({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & fset if inc_attach
                         else {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= fset)
                     and not ({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & contracted_inner)]
            if bonds:
                bond_specs.append({"bonds": bonds, "color": fcol})
            claimed.update(fset)
        if wanted:
            var_atoms = [a for a in (varying.get(ident) or []) if a not in claimed and a not in contracted_inner]
            if var_atoms:
                colour = gcolors.get(_text(entry.get("group"))) or default_colour
                vset = set(var_atoms)
                atom_specs.append({"atoms": var_atoms, "color": colour})
                vbonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()
                          if (({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & vset if inc_attach_var
                               else {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= vset)
                              and not ({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= claimed)
                              and not ({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & contracted_inner))]
                if vbonds:
                    bond_specs.append({"bonds": vbonds, "color": colour})
                claimed.update(vset)
        if atom_specs:
            entry["atom_colors"] = atom_specs
            if bond_specs:
                entry["bond_colors"] = bond_specs
            counts[ident] = len(claimed)
    return styled, counts, warnings, applied_note


def _cell_fields(fields: list[dict], notes: bool, definitions: bool = False) -> list[dict]:
    """The lines under each structure, as the publication layout reads them.

    One field reads as the corpus scope tables do, on the number's line ("3a, 92%", the
    number bold); say what the number is in a footnote or the conditions, or set
    ``show_label``. With several fields each has its own centred line, naming its field. A note, when any
    compound has one, is an extra unlabelled line that is left out where it is empty. A
    definition ("Alk = C7H15") joins the number's line: "3p, Alk = C7H15, 63%".
    A field with ``show_label`` false is unnamed even beside others; an ``optional`` one is
    left out where its value is empty rather than drawn as a dash.
    """
    columns = {f["key"]: f"v{i}" for i, f in enumerate(fields, 1)}
    compact = len(fields) == 1 and not fields[0].get("show_label")
    cells = [{"column": columns[f["key"]], "label": "" if compact or f.get("hide_label") else f["label"],
              **({"unit": f["unit"]} if f["unit"] else {}), **({"optional": True} if f.get("optional") else {}),
              **({"format": f["format"]} if f.get("format") else {}),
              **({"inline": True} if compact else {})}
             for f in fields]
    if definitions:
        cells.insert(0, {"column": DEFINITION_COLUMN, "label": "", "optional": True, "inline": True})
    if notes:
        cells.append({"column": NOTE_COLUMN, "label": "", "optional": True})
    return cells


def _ground_header(header: dict | None, *, default_abbreviate: list[str] | None = None,
                   include_alongside: bool = False) -> tuple[dict | None, list[str]]:
    """The header (or sub_scheme) with every structure as a checked SMILES (names resolved like species)."""
    if not header:
        return None, []
    out: dict[str, Any] = {k: list(header.get(k) or []) for k in ("above", "below")}
    if header.get("title"):
        out["title"] = str(header["title"])
    if header.get("bond_scale") is not None:
        out["bond_scale"] = float(header["bond_scale"])
    if header.get("placeholder_style") is not None:
        out["placeholder_style"] = str(header["placeholder_style"])
    errors: list[str] = []
    sides = ("substrates", "products", "alongside") if include_alongside else ("substrates", "products")
    for side in sides:
        raw_items = header.get(side)
        if not raw_items:
            if side != "alongside":
                out[side] = []
            continue
        items = [{"id": f"header {side} {n}", **item} for n, item in enumerate(raw_items, 1)]
        structural = [item for item in items if not item.get("text") or item.get("smiles") or item.get("name")]
        grounded, more = _ground(structural)
        errors += more
        by_id = {item["id"]: item["smiles"] for item in grounded}
        out[side] = []
        for item in items:
            if item["id"] in by_id:
                entry = {"smiles": by_id[item["id"]]}
                for opt in ("rotation", "coords", "flip_x", "flip_y", "atom_labels", "atom_colors", "bond_colors", "placeholder_style"):
                    if item.get(opt) is not None:
                        entry[opt] = item[opt]
                if "abbreviate" in item and item["abbreviate"] is not None:
                    entry["abbreviate"] = [str(g) for g in item["abbreviate"]]
                elif default_abbreviate and not item.get("atom_labels"):
                    entry["abbreviate"] = [str(g) for g in default_abbreviate]
                if item.get("color"):
                    entry["color"] = item["color"].upper()
            elif item not in structural:
                entry = {"text": item["text"]}
            else:
                continue
            if item.get("label"):
                entry["label"] = str(item["label"])
            out[side].append(entry)
    return out, errors


def _ground_sub_schemes(sub_schemes: list[dict] | None,
                        default_abbreviate: list[str] | None = None) -> tuple[list[dict], list[str]]:
    if not sub_schemes:
        return [], []
    out: list[dict] = []
    errors: list[str] = []
    for sub in sub_schemes:
        g, errs = _ground_header(sub, default_abbreviate=default_abbreviate, include_alongside=True)
        errors += errs
        if g:
            out.append(g)
    return out, errors


def _header_has_aromatic_r_mark(header: dict | None) -> bool:
    """True when a scope header carries a numbered R mark ([*:1]..) on an aromatic ring."""
    if not isinstance(header, dict):
        return False
    for side in ("substrates", "products"):
        for item in header.get(side) or []:
            smi = item.get("smiles") if isinstance(item, dict) else None
            if not smi:
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            ring_info = mol.GetRingInfo()
            for atom in mol.GetAtoms():
                if atom.GetAtomicNum() != 0 or not atom.GetAtomMapNum() or atom.GetDegree() != 1:
                    continue
                bond, = atom.GetBonds()
                anchor = bond.GetOtherAtom(atom)
                if (
                    bond.GetBondType() == Chem.BondType.SINGLE
                    and anchor.GetIsAromatic()
                    and ring_info.NumAtomRings(anchor.GetIdx()) == 1
                ):
                    return True
    return False


def _write_inputs(work: Path, brief: dict, grounded: list[dict], fields: list[dict], render: bool,
                  header: dict | None = None, header_mark_color: str | None = None,
                  group_colors: dict[str, str] | None = None,
                  house: Any = None, sub_schemes: list[dict] | None = None) -> Path:
    columns = {f["key"]: f"v{i}" for i, f in enumerate(fields, 1)}
    notes = any(isinstance(e, dict) and e.get("note") for e in brief["species"])
    definitions = any(isinstance(e, dict) and e.get("definition") for e in brief["species"])
    secondary = any(isinstance(e, dict) and e.get("secondary_of") for e in brief["species"])
    family = any(isinstance(e, dict) and e.get("drawn_with") for e in brief["species"])
    with (work / "table.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["compound_id", "smiles", "label", "group", *columns.values(), *([NOTE_COLUMN] if notes else []),
                         *([DEFINITION_COLUMN] if definitions else []),
                         *([SECONDARY_COLUMN] if secondary else []),
                         *([DRAWN_WITH_COLUMN] if family else [])])
        by_id = {str(e["id"]): e for e in brief["species"]}
        for item in grounded:
            entry = by_id[item["id"]]
            values = entry.get("values") or {}
            writer.writerow([item["id"], item["smiles"], _text(entry.get("label")), _text(entry.get("group")),
                             *(_text(values.get(f["key"])) for f in fields),
                             *([_text(entry.get("note"))] if notes else []),
                             *([_text(entry.get("definition"))] if definitions else []),
                             *([_text(entry.get("secondary_of"))] if secondary else []),
                             *([_text(entry.get("drawn_with"))] if family else [])])
    style = {k: brief[k] for k in ("width_mm", "height_mm") if brief.get(k) is not None}
    slug = brief_style(brief)[0]
    if slug != DEFAULT_STYLE_PRESET:
        # The panel keeps its own text size; the preset sets the structures' geometry and font.
        preset = style_preset_as_manifest_style(slug)
        preset.pop("font_size")
        style.update(preset)
    if brief.get("font_size") is not None:
        style["font_size"] = float(brief["font_size"])
    if brief.get("bond_length") is not None:
        style["bond_length"] = float(brief["bond_length"])
    for stroke_key in ("line_width", "bold_width", "hash_spacing"):
        if brief.get(stroke_key) is not None:
            style[stroke_key] = float(brief[stroke_key])
    card_groups = list(house.convention("abbreviate_groups") or []) if house is not None else []
    has_brief_abbrev = "abbreviate" in brief and brief.get("abbreviate") is not None
    brief_groups = list(brief.get("abbreviate") or []) if has_brief_abbrev else None
    abbreviate_by_id: dict[str, list[str]] = {}
    for entry in brief["species"]:
        if not isinstance(entry, dict):
            continue
        ident = str(entry["id"])
        if "abbreviate" in entry and entry["abbreviate"] is not None:
            eff = list(entry["abbreviate"])
        elif has_brief_abbrev:
            eff = list(brief_groups)
        else:
            eff = list(card_groups)
        if eff:
            abbreviate_by_id[ident] = [str(g) for g in eff]
    family_layout_by_id = {
        str(e["id"]): str(e["family_layout"])
        for e in brief["species"]
        if isinstance(e, dict) and e.get("family_layout")
    }
    title = brief["title"] if "title" in brief and brief["title"] is not None else "Substrate scope"
    spec = {
        "mode": "scope", "table": "table.csv", "label_column": "label", "group_column": "group",
        **({"secondary_column": SECONDARY_COLUMN} if secondary else {}),
        **({"drawn_with_column": DRAWN_WITH_COLUMN} if family else {}),
        # A definition such as "Alk = C7H15" also draws that group as its label.
        **({"label_groups_from": DEFINITION_COLUMN} if definitions else {}),
        **({"abbreviate_by_id": abbreviate_by_id} if abbreviate_by_id else {}),
        **({"family_layout_by_id": family_layout_by_id} if family_layout_by_id else {}),
        "fields": _cell_fields(fields, notes, definitions),
        "title": title,
        "conditions": brief.get("conditions") or "",
        "footnotes": brief.get("footnotes") or [],
        "style": style,
        "native_render": render,
        **({"header": header} if header else {}),
        # Turns the reference depiction of the whole table, so a benzothiazole can sit on the left
        # where the source figure has it rather than on the right where RDKit puts it.
        **({"depiction_rotation": brief["depiction_rotation"]} if brief.get("depiction_rotation") else {}),
        **({"core_mirror": True} if brief.get("core_mirror") is True else {}),
        **({"core_template": brief["core_template"]} if brief.get("core_template") else {}),
        **({"highlight_attaching_bond": False} if brief.get("highlight_attaching_bond") is False else {}),
        **({"rmark_in_ring": True} if (
            brief["rmark_in_ring"] if "rmark_in_ring" in brief and brief["rmark_in_ring"] is not None
            else _header_has_aromatic_r_mark(header)
        ) else {}),
        **({"header_mark_color": header_mark_color} if header_mark_color else {}),
        **({"group_colors": group_colors} if group_colors else {}),
        **({"columns": brief["columns"]} if brief.get("columns") is not None else {}),
        **({"row_align": brief["row_align"]} if brief.get("row_align") is not None else {}),
        **({"band_style": brief["band_style"]} if brief.get("band_style") is not None else {}),
        **({"band_layout": brief["band_layout"]} if brief.get("band_layout") is not None else {}),
        **({"border": brief["border"]} if brief.get("border") else {}),
        **({"note_position": brief["note_position"]} if brief.get("note_position") else {}),
        **({"note_color": brief["note_color"]} if brief.get("note_color") else {}),
        **({"family_layout": brief["family_layout"]} if brief.get("family_layout") else {}),
        **({"sidebar_group": brief["sidebar_group"]} if brief.get("sidebar_group") else {}),
        **({"band_subtitles": brief["band_subtitles"]} if brief.get("band_subtitles") else {}),
        **({"band_divider": brief["band_divider"]} if brief.get("band_divider") else {}),
        **({"line_join": brief["label_separator"]} if brief.get("label_separator") is not None else {}),
        **({"density": brief["density"]} if brief.get("density") is not None else {}),
        **({"sub_schemes": sub_schemes} if sub_schemes else {}),
    }
    path = work / "spec.json"
    path.write_text(json.dumps(spec, ensure_ascii=False), encoding="utf-8")
    return path


def _readback(pages: list[Path], grounded: list[dict], header: dict | None = None,
              drawn_with: set[str] | None = None, sub_schemes: list[dict] | None = None) -> dict:
    wanted: Counter = Counter()
    for item in grounded:
        if item["id"] in (drawn_with or set()):
            continue  # shown by the structure it is drawn with
        wanted.update(semantic_key(m) for m in Chem.GetMolFrags(Chem.MolFromSmiles(item["smiles"]), asMols=True))
    if header:
        from ..publication.layout import header_identities
        wanted.update(header_identities({"header": header}))
    if sub_schemes:
        from ..publication.layout import sub_scheme_identities
        wanted.update(sub_scheme_identities({"sub_schemes": sub_schemes}))
    found: Counter = Counter()
    for page in pages:
        found.update(document_inventory(page, like=wanted))
    missing = sorted((wanted - found).elements())
    extra = sorted((found - wanted).elements())
    return {
        "status": "matched" if not missing and not extra else "mismatch",
        "structures_drawn": sum(found.values()),
        "missing": len(missing),
        "unexpected": len(extra),
    }


def draw_scope(brief: dict, output_path: str | None, render: bool) -> dict:
    """Draw a scope panel; called by draw_figure for ``kind: scope``."""
    from . import publication_figure as publication

    errors = _validate(brief)
    if errors:
        return _failure(errors, kind="scope")
    grounded, errors = _ground(brief["species"])
    if errors:
        return _failure(errors, kind="scope")
    sub_default_abbr = (
        list(brief.get("abbreviate") or [])
        if ("abbreviate" in brief and brief.get("abbreviate") is not None)
        else None
    )
    header, errors = _ground_header(brief.get("header"), default_abbreviate=sub_default_abbr)
    if errors:
        return _failure(errors, kind="scope")
    sub_schemes, errors = _ground_sub_schemes(brief.get("sub_schemes"), default_abbreviate=sub_default_abbr)
    if errors:
        return _failure(errors, kind="scope")
    fields, _ = _fields(brief)
    # Species listed under another's structure have no fragment of their own on the page.
    members = {str(e["id"]) for e in brief["species"] if e.get("drawn_with") is not None}
    drawn = [g for g in grounded if g["id"] not in members]

    target = Path(output_path).expanduser().resolve() if output_path else _free_directory()
    if target.exists():
        return _failure([f"Refusing to overwrite an existing folder: {target}"], kind="scope")

    house = brief_house(brief)
    group_colors = _resolve_group_colors(brief, house)
    variation_applied: str | None = None
    try:
        styled, highlighted, highlight_warnings, variation_applied = _highlight_brief(
            brief, drawn, house=house, group_colors=group_colors
        )
    except Exception as exc:  # a failed comparison leaves the panel uncoloured, and says so
        styled, highlighted, highlight_warnings = brief, {}, [f"highlight_varying could not compare the compounds: {exc}"]
    restyle = (
        house is not None
        or ("abbreviate" in brief and brief.get("abbreviate") is not None)
        or any(isinstance(e, dict) and any(k in e for k in SPECIES_STYLE) for e in styled["species"])
    )
    wanted = brief.get("highlight_varying")
    house_var = house.figure_convention("substrate_scope", "variation_color") if house is not None else None
    mark_color = None
    if header and highlighted and wanted:
        mark_color = wanted if isinstance(wanted, str) else (str(house_var) if house_var else HIGHLIGHT)
    try:
        with tempfile.TemporaryDirectory(prefix="scope-inputs-") as scratch:
            # A page that is edited afterwards is rendered after the edit, not by the builder.
            spec = _write_inputs(Path(scratch), brief, grounded, fields, render and not restyle,
                                 header=header, header_mark_color=mark_color, group_colors=group_colors,
                                 house=house, sub_schemes=sub_schemes)
            result = publication.publication_figure("create", str(spec), str(target))
    except Exception as exc:
        return _failure([f"The scope panel could not be drawn: {exc}"], kind="scope")
    if not result.get("ok"):
        return _failure([f"The panel has {result.get('conflicts', 'some')} data-binding conflict(s); "
                         f"see {result.get('output_dir')}."], kind="scope")

    project = json.loads((target / "project.json").read_text(encoding="utf-8"))
    per_page = Counter(c["page"] for c in project["compounds"].values())
    pages = [{"path": str(target / p["file"]), "file": p["file"], "compounds": per_page[i],
              **({"grid": p["grid"]} if p.get("grid") else {})}
             for i, p in enumerate(project["pages"])]
    checks = result["checks"]
    applied: list[str] = [variation_applied] if variation_applied else []
    if group_colors:
        applied.append("group_colors")
    skipped: list[str] = []
    style_warnings: list[str] = []
    if restyle:
        slug = brief_style(brief)[0]
        for page in pages:
            path = Path(page["path"])
            text, page_applied, skipped, warned = figure_house.apply_scope_conventions(
                path.read_text(encoding="utf-8"), styled, drawn, house, slug)
            path.write_text(str(text), encoding="utf-8")
            applied += [a for a in page_applied if a not in applied]
            style_warnings += [w for w in warned if w not in style_warnings]
    if mark_color:
        # The general reaction's R marks take the colour of what varies below (BJOC 22-127).
        for page in pages:
            path = Path(page["path"])
            text, painted = figure_house.paint_header_marks(path.read_text(encoding="utf-8"), mark_color)
            if painted:
                path.write_text(str(text), encoding="utf-8")
                applied.append("header_marks_highlighted")
    # One font declaration per face: two drawing paths each declare Arial, which leaves the page
    # with a duplicate entry.
    for page in pages:
        path = Path(page["path"])
        merged, dropped = figure_house.merge_duplicate_fonts(path.read_text(encoding="utf-8"))
        if dropped:
            path.write_text(str(merged), encoding="utf-8")
    if render:
        # Rendering is not a styling step: a plain panel needs its PNG too. This used
        # to sit inside ``if restyle`` so an unstyled scope panel with render=true
        # reported native_preview "unavailable" and wrote no png/ folder.
        png_dir = target / "png"
        png_dir.mkdir(exist_ok=True)
        try:
            for page in pages:
                _render_png(page["path"], str(png_dir / (Path(page["file"]).stem + ".png")))
            checks.setdefault("native_preview", {})["status"] = "rendered_pending_visual_review"
        except Exception as exc:
            checks.setdefault("native_preview", {})["error"] = str(exc)
    readback = _readback([Path(p["path"]) for p in pages], grounded, header, members, sub_schemes=sub_schemes)

    notes: list[str] = []
    warnings: list[str] = []
    for entry in brief["species"]:
        values = entry.get("values") or {}
        blank = [f["key"] for f in fields if values.get(f["key"]) in (None, "")]
        if blank:
            notes.append(f"species {entry['id']} has no {', '.join(blank)}; shown as a dash, not as zero.")
    warnings += style_warnings + highlight_warnings
    for item in checks["layout"]["issues"]:
        warnings.append(f"Layout check: {item}")
    for item in checks["data_binding"]["errors"]:
        warnings.append(f"Data binding: {item}")
    for item in project.get("warnings", []):
        warnings.append(f"{item.get('compound_id')}: {item.get('message')}")
    if readback["status"] != "matched":
        warnings.append(f"The saved pages do not match the brief: {readback['missing']} missing, "
                        f"{readback['unexpected']} unexpected structure(s).")

    preview = checks.get("native_preview", {})
    produced: list[Path] = [Path(p["path"]) for p in pages]
    if render and preview.get("status") == "rendered_pending_visual_review":
        pngs = sorted((target / "png").glob("*.png"))
        native: dict[str, Any] = {"status": "rendered", "png_paths": [str(p) for p in pngs]}
        produced += pngs
    else:
        reason = preview.get("error") or ("native rendering was not requested" if not render else "native rendering did not run")
        native = {"status": "not_run", "reason": reason}
        notes.append("The panel has not been rendered natively; look at a render before treating it as final."
                     if not render else "Native rendering did not run, so the panel is an unrendered draft.")

    report = {
        "ok": True,
        "operation": "draw_figure",
        "kind": "scope",
        "output_dir": str(target),
        "pages": pages,
        "species": [{k: g[k] for k in ("id", "label", "name", "smiles", "source")} for g in grounded],
        "fields": fields,
        "highlighted": highlighted,
        "style": style_report(brief_style(brief)[0], house, applied, skipped),
        "checks": {"data_binding": checks["data_binding"], "chemistry": checks["chemistry"]},
        "lint": {"issues": checks["layout"]["issues"], "relayout": None},
        "readback": readback,
        "native": native,
        "checks_passed": (checks["data_binding"]["status"] == "passed" and checks["chemistry"]["status"] == "passed"
                          and not checks["layout"]["issues"] and readback["status"] == "matched"),
        "notes": notes,
        "warnings": warnings,
    }
    return artifact_safety.with_artifacts(report, produced)


__all__ = ["SCOPE_KEYS", "draw_scope"]
