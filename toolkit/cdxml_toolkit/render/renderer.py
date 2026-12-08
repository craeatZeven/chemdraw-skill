"""
renderer.py — Render a SchemeDescriptor to a CDXML document.

Supports:
  - linear: single step (substrates → products)
  - sequential: multi-step in a single row
  - wrap: repeat — multi-row L→R with repeated structures
  - wrap: serpentine — zigzag layout (L→R, R→L, L→R, ...) with vertical arrows

Uses RDKit for SMILES → 2D coords (no ChemDraw COM dependency).
Uses cdxml_builder infrastructure for fragment/arrow/text XML generation.
Uses reaction_cleanup-style layout logic for positioning.
"""

from __future__ import annotations

import json
import math
import os
from contextlib import contextmanager
from copy import deepcopy
from functools import partial
from dataclasses import dataclass, field, replace as dataclass_replace
from typing import Any, Dict, List, Optional, Tuple
from xml.sax.saxutils import escape as xml_escape

from ..constants import (
    ACS_BOND_LENGTH,
    ACS_BOND_LENGTH_STR,
    ACS_BOND_SPACING,
    ACS_BOLD_WIDTH,
    ACS_CAPTION_FACE,
    ACS_CAPTION_SIZE,
    ACS_CHAIN_ANGLE_STR,
    ACS_HASH_SPACING,
    ACS_LABEL_FACE,
    ACS_LABEL_FONT,
    ACS_LABEL_SIZE,
    ACS_LINE_WIDTH,
    ACS_MARGIN_WIDTH,
    CDXML_FOOTER,
    CDXML_HEADER,
    LAYOUT_ABOVE_GAP,
    LAYOUT_BELOW_GAP,
    LAYOUT_FRAG_GAP_BONDS,
    LAYOUT_INTER_GAP_BONDS,
    LAYOUT_PLUS_GAP,
    LAYOUT_ROW_GAP,
)
from ..cdxml_utils import LABEL_H_WIDTH, drawn_fragment_bbox, hydrogens_lead
from ..overlay_geometry import OVERLAY_LINE, choose_generic_ring, overlay_box
from ..text_formatting import build_formatted_s_xml, is_formula_label, normalize_condition_text

from .route_graph import convergent_sections
from .schema import (
    ArrowContent,
    RunArrowEntry,
    SchemeDescriptor,
    SectionDescriptor,
    StepDescriptor,
    StepRunArrows,
    StructureRef,
)


# ---------------------------------------------------------------------------
# Text metrics for Arial 10pt Bold in ChemDraw
# (measured via bbox investigation: 135 fragments, 237 texts, 83 arrows)
# ---------------------------------------------------------------------------

_CHAR_WIDTH = 4.7       # average character width (proportional Arial)
RUN_LABEL_GAP = 6.0     # white space between run-arrow labels on one line
_LINE_ADVANCE = 11.5    # line-to-line distance (ChemDraw ~1.15× multiplier)
# Shortest reaction arrow, in bond lengths; a house style's measured arrow length raises it.
MIN_ARROW_BONDS = 5.0
_CAP_HEIGHT = 9.1       # baseline to top of uppercase letters
_DESCENT = 2.0          # baseline to bottom of descenders

# Fragment bbox padding beyond atom center positions (half of measured excess)
_FRAG_PAD_W = 3.3       # ±3.3 pt per side (6.6 pt total width excess)
_FRAG_PAD_H = 1.45      # ±1.45 pt per side (2.9 pt total height excess)
_LABEL_CHAR_W = 6.0     # Arial 10 pt label character beyond the first
_LABEL_DIGIT_W = 4.0    # subscript count or charge sign


# ---------------------------------------------------------------------------
# Multi-row constants
# ---------------------------------------------------------------------------

# Vertical gap between bottom of row N (including run arrows) and top of row N+1.
# ~55 pts matches real Report-scheme-extr-2 inter-row spacing.
ROW_GAP = 55.0


# ---------------------------------------------------------------------------
# Source JSON loader (reaction_parser output)
# ---------------------------------------------------------------------------

def _load_source_json(path: str) -> Dict[str, Dict]:
    """
    Load reaction_parser JSON, build species lookup by ID and by role.

    Returns a dict mapping keys to species dicts. Keys include:
      - species ID ("sp_0", "sp_1", ...)
      - "SM" / "DP" shortcuts
      - lowercase species name
    """
    with open(path, encoding="utf-8") as f:
        data = json.load(f)

    lookup: Dict[str, Dict] = {}
    for sp in data.get("species", []):
        sp_id = sp.get("id", "")
        if sp_id:
            lookup[sp_id] = sp
        if sp.get("is_sm"):
            lookup["SM"] = sp
        if sp.get("is_dp"):
            lookup["DP"] = sp
        # Register by lowercase name for flexible matching
        name = sp.get("name", "")
        if name:
            lookup[name.lower()] = sp
        # Register by CSV name too
        csv_name = sp.get("csv_name", "")
        if csv_name:
            lookup[csv_name.lower()] = sp
    return lookup


# ---------------------------------------------------------------------------
# ID generator (same pattern as cdxml_builder)
# ---------------------------------------------------------------------------

class _IDGen:
    """Simple incrementing integer ID generator."""
    def __init__(self, start: int = 1000):
        self._n = start

    def next(self) -> int:
        v = self._n
        self._n += 1
        return v


# ---------------------------------------------------------------------------
# Resolved structure: SMILES → atoms/bonds in CDXML points
# ---------------------------------------------------------------------------

@dataclass
class ResolvedFragment:
    """A structure that has been resolved to atom/bond data + XML."""
    ref: StructureRef
    atoms: List[Dict]
    bonds: List[Dict]
    xml: str = ""                # <fragment> XML string
    frag_id: int = 0             # XML element ID
    # Bounding box (CDXML points): min_x, min_y, max_x, max_y
    bbox: Tuple[float, float, float, float] = (0, 0, 0, 0)
    # Current center position
    cx: float = 0
    cy: float = 0


@dataclass
class ResolvedStep:
    """A step with all structures resolved and laid out."""
    descriptor: StepDescriptor
    substrates: List[ResolvedFragment]
    products: List[ResolvedFragment]
    above_structures: List[ResolvedFragment]
    above_text: List[str]
    below_text: List[str]
    below_structures: List[ResolvedFragment]
    # Arrow geometry (set during layout)
    arrow_tail_x: float = 0
    arrow_tail_y: float = 0
    arrow_head_x: float = 0
    arrow_head_y: float = 0


# ---------------------------------------------------------------------------
# SMILES → atom/bond dicts (using structure_from_image + normalize)
# ---------------------------------------------------------------------------

_DEPICTION_CACHE_MAX = 512
_depiction_cache: Dict[Tuple[Any, ...], Tuple[List[Dict], List[Dict]]] = {}


def _cache_get(key: Tuple[Any, ...]) -> Optional[Tuple[List[Dict], List[Dict]]]:
    cached = _depiction_cache.get(key)
    if cached is None:
        return None
    return deepcopy(cached[0]), deepcopy(cached[1])


def _cache_put(key: Tuple[Any, ...], atoms: List[Dict], bonds: List[Dict]) -> None:
    if len(_depiction_cache) >= _DEPICTION_CACHE_MAX:
        _depiction_cache.clear()
    _depiction_cache[key] = (deepcopy(atoms), deepcopy(bonds))


def _add_explicit_hydrogens_2d(mol: Any, atom_indices: Tuple[int, ...]) -> Any:
    """Append explicit H atoms ONLY on ``atom_indices`` (0-based heavy-atom indices) while keeping
    all heavy-atom indices and 2D coordinates intact, placing each H symmetrically along the widest
    open angular bisector of its parent atom."""
    if not atom_indices or mol is None or mol.GetNumConformers() == 0:
        return mol
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    n_heavy = mol.GetNumAtoms()
    valid = sorted({
        int(i) for i in atom_indices
        if 0 <= int(i) < n_heavy and mol.GetAtomWithIdx(int(i)).GetTotalNumHs() > 0
    })
    if not valid:
        return mol

    src_conf = mol.GetConformer()
    heavy_xy = [(src_conf.GetAtomPosition(i).x, src_conf.GetAtomPosition(i).y) for i in range(n_heavy)]
    mol_h = Chem.AddHs(mol, onlyOnAtoms=valid, addCoords=False)
    conf_h = Chem.Conformer(mol_h.GetNumAtoms())
    for i, (hx, hy) in enumerate(heavy_xy):
        conf_h.SetAtomPosition(i, Point3D(hx, hy, 0.0))

    placed_h_xy: list[tuple[float, float]] = []
    for p_idx in valid:
        px, py = heavy_xy[p_idx]
        p_atom = mol_h.GetAtomWithIdx(p_idx)
        heavy_nbs = [nb.GetIdx() for nb in p_atom.GetNeighbors() if nb.GetIdx() < n_heavy]
        h_nbs = sorted(nb.GetIdx() for nb in p_atom.GetNeighbors() if nb.GetIdx() >= n_heavy)
        if not h_nbs:
            continue
        lens = [math.hypot(heavy_xy[nb][0] - px, heavy_xy[nb][1] - py) for nb in heavy_nbs]
        lens = [ln for ln in lens if ln > 0.2]
        blen = (sorted(lens)[len(lens) // 2] if lens else 1.5) * 0.94
        angs = sorted(math.atan2(heavy_xy[nb][1] - py, heavy_xy[nb][0] - px) for nb in heavy_nbs)
        if not angs:
            cand_gaps = [(math.pi / 2.0, 2.0 * math.pi)]
        elif len(angs) == 1:
            cand_gaps = [(angs[0], 2.0 * math.pi)]
        else:
            gaps = []
            for k in range(len(angs)):
                a0 = angs[k]
                a1 = angs[(k + 1) % len(angs)] + (2.0 * math.pi if k + 1 == len(angs) else 0.0)
                gaps.append((a0, a1 - a0))
            max_gap = max(g[1] for g in gaps)
            cand_gaps = [g for g in gaps if g[1] >= max_gap * 0.85]
        # Among near-widest open gaps, pick the one minimizing crowding against non-neighbor heavy atoms
        # and prior explicit Hs, with a gentle tie-breaker favoring outward-facing bisectors.
        nb_set = set(heavy_nbs) | {p_idx}
        non_nb_pts = [heavy_xy[i] for i in range(n_heavy) if i not in nb_set] + placed_h_xy
        all_other_pts = [heavy_xy[i] for i in range(n_heavy) if i != p_idx] + placed_h_xy
        m_h = len(h_nbs)
        best_gap_choice = cand_gaps[0]
        if len(cand_gaps) > 1 and all_other_pts:
            # Core centroid of immediate neighbors + 2-hop atoms gives a clean local "inward" reference
            two_hop = set(heavy_nbs)
            for nb in heavy_nbs:
                for nb2 in mol_h.GetAtomWithIdx(nb).GetNeighbors():
                    if nb2.GetIdx() < n_heavy and nb2.GetIdx() != p_idx:
                        two_hop.add(nb2.GetIdx())
            core_cx = sum(heavy_xy[i][0] for i in two_hop) / max(len(two_hop), 1)
            core_cy = sum(heavy_xy[i][1] for i in two_hop) / max(len(two_hop), 1)
            best_score = -1e9
            for g_start, g_span in cand_gaps:
                pts_here = [
                    (px + blen * math.cos(g_start + g_span * (k + 1) / (m_h + 1)),
                     py + blen * math.sin(g_start + g_span * (k + 1) / (m_h + 1)))
                    for k in range(m_h)
                ]
                min_clear = min(math.hypot(hx - ox, hy - oy) for hx, hy in pts_here for ox, oy in all_other_pts)
                repulsion = sum(
                    1.0 / (max(math.hypot(hx - ox, hy - oy), 0.35) ** 2)
                    for hx, hy in pts_here
                    for ox, oy in non_nb_pts
                )
                outward = sum(
                    math.hypot(hx - core_cx, hy - core_cy)
                    for hx, hy in pts_here
                ) / m_h
                score = min_clear - 0.55 * repulsion + 0.25 * outward + 0.15 * g_span
                if score > best_score:
                    best_score = score
                    best_gap_choice = (g_start, g_span)
        gap_start, gap_span = best_gap_choice
        for k, h_idx in enumerate(h_nbs):
            ang = gap_start + gap_span * (k + 1) / (m_h + 1)
            hx, hy = px + blen * math.cos(ang), py + blen * math.sin(ang)
            conf_h.SetAtomPosition(h_idx, Point3D(hx, hy, 0.0))
            placed_h_xy.append((hx, hy))

    mol_h.RemoveAllConformers()
    mol_h.AddConformer(conf_h, assignId=True)
    return mol_h


def _smiles_to_fragment_data(
    smiles: str,
    center_x: float = 200.0,
    center_y: float = 300.0,
    ring_hints: Tuple[Tuple[int, int, int], ...] = (),
    explicit_hydrogens: Tuple[int, ...] = (),
) -> Optional[Tuple[List[Dict], List[Dict]]]:
    """
    Convert SMILES to atom/bond dicts in CDXML point coordinates.

    Returns (atoms, bonds) or None on failure.
    """
    ex_hs = tuple(sorted({int(i) for i in explicit_hydrogens}))
    cache_key = ("smiles", smiles, round(center_x, 4), round(center_y, 4), tuple(ring_hints), ex_hs)
    cached = _cache_get(cache_key)
    if cached is not None:
        return cached

    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:
        raise RuntimeError("RDKit is required for SMILES→structure conversion")

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None

    if not ring_hints or not _depict_with_rings(mol, ring_hints):
        AllChem.Compute2DCoords(mol)

    source_mol = Chem.Mol(mol)
    if ex_hs:
        mol = _add_explicit_hydrogens_2d(mol, ex_hs)

    # Kekulize for explicit single/double bonds.
    # Use a copy because clearAromaticFlags=True corrupts the mol on failure.
    mol_kek = Chem.RWMol(mol)
    try:
        Chem.Kekulize(mol_kek, clearAromaticFlags=True)
        mol = mol_kek
    except Exception:
        # Kekulization failed -- use original mol with aromatic bonds.
        # _rdkit_mol_to_atom_bond_dicts handles AROMATIC -> order 2 fallback.
        pass

    # Extract atom/bond dicts
    atoms, bonds = _extract_mol_atom_bond_dicts(mol, source_mol=source_mol)

    # Normalize to CDXML coordinate space (scale + flip y + center)
    from ..image.structure_from_image import normalize_for_cdxml
    atoms, bonds = normalize_for_cdxml(atoms, bonds, center_x, center_y)
    _separate_components(atoms, bonds)

    _cache_put(cache_key, atoms, bonds)
    return atoms, bonds


def _depict_with_rings(mol: Any, ring_hints) -> bool:
    """2D coordinates for a structure drawn with generic rings, laid out as if each ring were
    there: a ring of ``members`` carbons is added through each bonded pair (i, j), the whole
    is depicted, and the added atoms are dropped. The arc then takes the ring's place instead
    of crossing a chain that RDKit drew zigzag across it. False when that cannot be done."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor

    try:
        work = Chem.RWMol(mol)
        for i, j, members in ring_hints:
            previous = i
            for _ in range(int(members) - 2):
                added = work.AddAtom(Chem.Atom(6))
                work.AddBond(previous, added, Chem.BondType.SINGLE)
                previous = added
            work.AddBond(previous, j, Chem.BondType.SINGLE)
        Chem.SanitizeMol(work)
        rdDepictor.Compute2DCoords(work)
        placed = work.GetConformer()
        conf = Chem.Conformer(mol.GetNumAtoms())
        for k in range(mol.GetNumAtoms()):
            conf.SetAtomPosition(k, placed.GetAtomPosition(k))
        mol.RemoveAllConformers()
        mol.AddConformer(conf, assignId=True)
        return True
    except Exception:
        return False


def _extract_mol_atom_bond_dicts(mol: Any, source_mol: Optional[Any] = None) -> Tuple[List[Dict], List[Dict]]:
    """Extract atom/bond dicts from *mol*, preserving dative bonds, radicals, and pre-Kekulize semantic_key."""
    from rdkit import Chem
    from ..chemistry_semantics import _elemental_metal, semantic_key
    from ..image.structure_from_image import _rdkit_mol_to_atom_bond_dicts

    source_cx = semantic_key(source_mol if source_mol is not None else mol)
    try:
        atoms, bonds = _rdkit_mol_to_atom_bond_dicts(mol)
    except ValueError as exc:
        if "unsupported_radical" in str(exc):
            from ..cdxml_builder import mol_to_atom_bond_dicts
            atoms, bonds = mol_to_atom_bond_dicts(mol, normalize=False)
        else:
            raise

    if atoms:
        atoms[0]["_source_cxsmiles"] = source_cx
    for i, atom in enumerate(mol.GetAtoms()):
        if i < len(atoms):
            n_rad = atom.GetNumRadicalElectrons()
            if n_rad > 0 and not _elemental_metal(atom):
                atoms[i]["num_radical_electrons"] = n_rad
                atoms[i]["radical"] = "Doublet" if n_rad == 1 else "Triplet"
                atoms[i]["num_hydrogens"] = atom.GetTotalNumHs(includeNeighbors=False)

    dative_right = {
        Chem.BondType.DATIVE,
        Chem.BondType.DATIVER,
        Chem.BondType.DATIVEONE,
    }
    for bi, bond in enumerate(mol.GetBonds()):
        if bi < len(bonds):
            bt = bond.GetBondType()
            if bt in dative_right:
                bonds[bi]["order"] = "dative"
            elif bt == Chem.BondType.DATIVEL:
                bonds[bi]["order"] = "dative"
                bonds[bi]["atom1"], bonds[bi]["atom2"] = bonds[bi]["atom2"], bonds[bi]["atom1"]
    return atoms, bonds


_ION_GAP = 3.0  # white space between the labels of two ions of a salt (pt)


def _separate_components(atoms: List[Dict], bonds: List[Dict]) -> None:
    """Move the parts of a salt apart where their labels would run together.

    RDKit places disconnected parts one bond apart whatever their labels, so
    Na+ and OH- printed as "OHNa+". Parts that already clear each other keep
    RDKit's placement; the drawing stays centred where it was.
    """
    owner = {a["index"]: a["index"] for a in atoms}

    def root(i):
        while owner[i] != i:
            i = owner[i]
        return i

    for b in bonds:
        owner[root(b["atom1"])] = root(b["atom2"])
    parts: Dict[int, List[Dict]] = {}
    for a in atoms:
        parts.setdefault(root(a["index"]), []).append(a)
    if len(parts) < 2:
        return
    before = _fragment_bbox(atoms)
    def extent(part):
        # A label is about 10 pt tall, taller than a bare carbon's box.
        x1, _, x2, _ = _fragment_bbox(part)
        reach = [5.0 if _label_overhang(a) or a.get("symbol", "C") != "C" else _FRAG_PAD_H for a in part]
        return (x1, min(a["y"] - r for a, r in zip(part, reach)),
                x2, max(a["y"] + r for a, r in zip(part, reach)))

    placed: List[List[Dict]] = []
    for part in sorted(parts.values(), key=lambda p: _fragment_bbox(p)[0]):
        for other in placed:
            box, other_box = extent(part), extent(other)
            level = box[1] < other_box[3] and other_box[1] < box[3]
            if level and box[0] < other_box[2] + _ION_GAP:
                _shift_atoms(part, other_box[2] + _ION_GAP - box[0], 0.0)
        placed.append(part)
    after = _fragment_bbox(atoms)
    _shift_atoms(atoms, (before[0] + before[2] - after[0] - after[2]) / 2.0, 0.0)


def _align_mol_to_reference(
    target_mol,
    ref_mol,
    center_x: float = 200.0,
    center_y: float = 300.0,
    explicit_hydrogens: Tuple[int, ...] = (),
) -> Optional[Tuple[List[Dict], List[Dict]]]:
    """
    Align target_mol's 2D layout to ref_mol using MCS, then extract
    atom/bond dicts in CDXML coordinates.

    Uses RDKit's GenerateDepictionMatching2DStructure to orient the target
    so its shared scaffold matches the reference orientation.

    Returns (atoms, bonds) or None if alignment fails or MCS is too small.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem, rdFMCS
    except ImportError:
        return None

    if target_mol is None or ref_mol is None:
        return None

    ex_hs = tuple(sorted({int(i) for i in explicit_hydrogens}))
    cache_key: Optional[Tuple[Any, ...]] = None
    try:
        ref_conf_sig: Any = None
        if ref_mol.GetNumConformers() > 0:
            c0 = ref_mol.GetConformer()
            ref_conf_sig = tuple(
                (round(c0.GetAtomPosition(i).x, 2), round(c0.GetAtomPosition(i).y, 2))
                for i in range(min(ref_mol.GetNumAtoms(), 8))
            )
        cache_key = (
            "align",
            Chem.MolToCXSmiles(target_mol),
            Chem.MolToCXSmiles(ref_mol),
            ref_conf_sig,
            round(center_x, 4),
            round(center_y, 4),
            ex_hs,
        )
        cached = _cache_get(cache_key)
        if cached is not None:
            return cached
    except Exception:
        cache_key = None

    # Find MCS between target and reference (use CompareAny on bond order so oxidized/reduced
    # derivatives such as lactam C(=O)-N -> iminium C=[N+] keep the exact same scaffold orientation).
    try:
        mcs_result = rdFMCS.FindMCS(
            [target_mol, ref_mol],
            timeout=5,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            bondCompare=rdFMCS.BondCompare.CompareAny,
        )
    except Exception:
        return None

    # When a mechanistic ring closure/opening (e.g. phenonium 3-membered ring from an acyclic
    # alkene) breaks strict ring-matching MCS, preserve exact local ring geometry via Compute2DCoords
    # and apply a rigid 2D Kabsch rotation onto the relaxed MCS so the reaction axis stays aligned.
    relaxed_result = None
    try:
        relaxed_result = rdFMCS.FindMCS(
            [target_mol, ref_mol],
            timeout=5,
            ringMatchesRingOnly=False,
            completeRingsOnly=False,
            bondCompare=rdFMCS.BondCompare.CompareAny,
        )
    except Exception:
        relaxed_result = None

    use_rigid_kabsch = (
        relaxed_result is not None
        and relaxed_result.numAtoms >= 5
        and (
            mcs_result.numAtoms < 3
            or relaxed_result.numAtoms >= max(mcs_result.numAtoms + 4, int(math.ceil(1.8 * mcs_result.numAtoms)))
        )
    )

    if use_rigid_kabsch:
        mcs_mol = Chem.MolFromSmarts(relaxed_result.smartsString)
        if mcs_mol is None:
            return None
        ref_match = ref_mol.GetSubstructMatch(mcs_mol)
        target_match = target_mol.GetSubstructMatch(mcs_mol)
        if not ref_match or not target_match:
            return None
        if ref_mol.GetNumConformers() == 0:
            AllChem.Compute2DCoords(ref_mol)
        AllChem.Compute2DCoords(target_mol)
        try:
            from rdkit.Geometry import Point3D
            rconf = ref_mol.GetConformer()
            tconf = target_mol.GetConformer()
            n_m = len(ref_match)
            rcx = sum(rconf.GetAtomPosition(i).x for i in ref_match) / n_m
            rcy = sum(rconf.GetAtomPosition(i).y for i in ref_match) / n_m
            tcx = sum(tconf.GetAtomPosition(i).x for i in target_match) / n_m
            tcy = sum(tconf.GetAtomPosition(i).y for i in target_match) / n_m
            num = sum(
                (tconf.GetAtomPosition(ti).x - tcx) * (rconf.GetAtomPosition(ri).y - rcy)
                - (tconf.GetAtomPosition(ti).y - tcy) * (rconf.GetAtomPosition(ri).x - rcx)
                for ri, ti in zip(ref_match, target_match)
            )
            den = sum(
                (tconf.GetAtomPosition(ti).x - tcx) * (rconf.GetAtomPosition(ri).x - rcx)
                + (tconf.GetAtomPosition(ti).y - tcy) * (rconf.GetAtomPosition(ri).y - rcy)
                for ri, ti in zip(ref_match, target_match)
            )
            theta = math.atan2(num, den)
            ct, st = math.cos(theta), math.sin(theta)
            for idx_a in range(target_mol.GetNumAtoms()):
                p = tconf.GetAtomPosition(idx_a)
                dx, dy = p.x - tcx, p.y - tcy
                tconf.SetAtomPosition(idx_a, Point3D(rcx + dx * ct - dy * st, rcy + dx * st + dy * ct, 0.0))
        except Exception:
            pass
    else:
        if mcs_result.numAtoms < 3:
            return None  # MCS too small for meaningful alignment

        # Build the MCS query mol
        mcs_mol = Chem.MolFromSmarts(mcs_result.smartsString)
        if mcs_mol is None:
            return None

        # Get substructure matches
        ref_match = ref_mol.GetSubstructMatch(mcs_mol)
        target_match = target_mol.GetSubstructMatch(mcs_mol)

        if not ref_match or not target_match:
            return None

        # Build atom map: (ref_idx, target_idx) for MCS atoms
        atom_map = list(zip(ref_match, target_match))

        # Ensure reference has 2D coordinates
        if ref_mol.GetNumConformers() == 0:
            AllChem.Compute2DCoords(ref_mol)

        # Generate aligned 2D coordinates for target
        try:
            AllChem.Compute2DCoords(target_mol)
            AllChem.GenerateDepictionMatching2DStructure(
                target_mol, ref_mol, atomMap=atom_map
            )
        except Exception:
            # Alignment failed — fall back to standard coords
            AllChem.Compute2DCoords(target_mol)

    # For disconnected salts (e.g. [Cl-].[N+]...), GenerateDepictionMatching2DStructure aligns
    # the organic ion to ref_mol while leaving unmapped counterions far away near (0, 0).
    # Reposition every unmapped counterion cleanly beside its oppositely charged partner.
    try:
        from rdkit.Geometry import Point3D
        frags_idx = Chem.GetMolFrags(target_mol)
        if len(frags_idx) >= 2 and target_mol.GetNumConformers() > 0:
            conf_t = target_mol.GetConformer()
            mapped_set = set(target_match)
            main_frag = max(frags_idx, key=lambda fg: (len(set(fg) & mapped_set), len(fg)))
            main_pts = [(conf_t.GetAtomPosition(i).x, conf_t.GetAtomPosition(i).y) for i in main_frag]
            mx_max = max(p[0] for p in main_pts)
            my_mid = (min(p[1] for p in main_pts) + max(p[1] for p in main_pts)) / 2.0
            for fg in frags_idx:
                if fg is main_frag or (set(fg) & mapped_set):
                    continue
                fg_charge = sum(target_mol.GetAtomWithIdx(i).GetFormalCharge() for i in fg)
                fg_pts = [(conf_t.GetAtomPosition(i).x, conf_t.GetAtomPosition(i).y) for i in fg]
                fcx = sum(p[0] for p in fg_pts) / len(fg_pts)
                fcy = sum(p[1] for p in fg_pts) / len(fg_pts)
                # Prefer placing beside an oppositely charged atom on main_frag in the clearest direction
                opp_atoms = [
                    i for i in main_frag
                    if fg_charge != 0 and target_mol.GetAtomWithIdx(i).GetFormalCharge() * fg_charge < 0
                ]
                if opp_atoms:
                    ax = conf_t.GetAtomPosition(opp_atoms[0]).x
                    ay = conf_t.GetAtomPosition(opp_atoms[0]).y
                    best_xy = (ax + 1.65, ay - 0.35)
                    best_clear = -1.0
                    chosen_xy = None
                    for cand_dx, cand_dy in ((1.65, -0.35), (1.75, 0.20), (1.65, -0.95), (-1.70, 0.20), (0.0, -1.75), (0.0, 1.75)):
                        tx, ty = ax + cand_dx, ay + cand_dy
                        clr = min(math.hypot(tx - px, ty - py) for px, py in main_pts)
                        if chosen_xy is None and clr >= 1.10:
                            chosen_xy = (tx, ty)
                        if clr > best_clear:
                            best_clear = clr
                            best_xy = (tx, ty)
                    target_x, target_y = chosen_xy if chosen_xy is not None else best_xy
                else:
                    target_x, target_y = mx_max + 2.0, my_mid
                dx_s, dy_s = target_x - fcx, target_y - fcy
                for i in fg:
                    p = conf_t.GetAtomPosition(i)
                    conf_t.SetAtomPosition(i, Point3D(p.x + dx_s, p.y + dy_s, 0.0))
    except Exception:
        pass

    _straighten_pendant_chains(target_mol)

    source_mol = Chem.Mol(target_mol)
    if ex_hs:
        target_mol = _add_explicit_hydrogens_2d(target_mol, ex_hs)

    # Kekulize for explicit bonds
    mol_kek = Chem.RWMol(target_mol)
    try:
        Chem.Kekulize(mol_kek, clearAromaticFlags=True)
        target_mol = mol_kek
    except Exception:
        pass

    # Extract atom/bond dicts
    atoms, bonds = _extract_mol_atom_bond_dicts(target_mol, source_mol=source_mol)

    # Normalize to CDXML coordinate space
    from ..image.structure_from_image import normalize_for_cdxml
    atoms, bonds = normalize_for_cdxml(atoms, bonds, center_x, center_y)

    if cache_key is not None:
        _cache_put(cache_key, atoms, bonds)

    return atoms, bonds


# ---------------------------------------------------------------------------
# Fragment XML builder (adapted from cdxml_builder._build_fragment)
# ---------------------------------------------------------------------------

# Element number lookup
ELEMENT_NUMBERS = {
    "H":  1,  "He": 2,  "Li": 3,  "Be": 4,  "B":  5,  "C":  6,  "N":  7,
    "O":  8,  "F":  9,  "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14,
    "P":  15, "S":  16, "Cl": 17, "Ar": 18, "K":  19, "Ca": 20, "Ti": 22,
    "V":  23, "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29,
    "Zn": 30, "Ga": 31, "Ge": 32, "As": 33, "Se": 34, "Br": 35, "Kr": 36,
    "Rb": 37, "Sr": 38, "Zr": 40, "Mo": 42, "Ru": 44, "Rh": 45, "Pd": 46,
    "Ag": 47, "Cd": 48, "In": 49, "Sn": 50, "Sb": 51, "Te": 52, "I":  53,
    "Xe": 54, "Cs": 55, "Ba": 56, "La": 57, "Ce": 58, "Pr": 59, "Nd": 60,
    "W":  74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79, "Hg": 80,
    "Tl": 81, "Pb": 82, "Bi": 83,
}

# Bond stereo
BOND_STEREO_ATTR = {
    1: "WedgeBegin",
    4: "Wavy",
    6: "WedgedHashBegin",
}


from contextvars import ContextVar

_fragment_receipts = ContextVar('fragment_receipts', default=None)

# How a charge is drawn on an ordinary structure: a superscript sign in the atom's label, or
# ChemDraw's circled sign beside the atom (a CirclePlus/CircleMinus symbol representing the
# atom's Charge), as most corpus figures show charges (P24).
CHARGE_STYLES = ("superscript", "circled")
_CHARGE_STYLE = ContextVar('charge_style', default="superscript")
_CHARGE_REACH = 16.0   # room kept round a circled charge in layouts (its centre up to ~12 pt out, plus its radius)


@contextmanager
def charge_style(style: str):
    if style not in CHARGE_STYLES:
        raise ValueError(f"charges are drawn {' or '.join(CHARGE_STYLES)}, not {style!r}")
    token = _CHARGE_STYLE.set(style)
    try:
        yield
    finally:
        _CHARGE_STYLE.reset(token)


# Superscript digits for a generic group's number, so "R1" is written as one run "R¹".
_SUPERSCRIPT = {0: "⁰", 1: "¹", 2: "²", 3: "³", 4: "⁴", 5: "⁵",
                6: "⁶", 7: "⁷", 8: "⁸", 9: "⁹"}


def _circled(atom: Dict) -> bool:
    return _CHARGE_STYLE.get() == "circled" and abs(int(atom.get("charge") or 0)) == 1


def _build_fragment(
    atoms: List[Dict],
    bonds: List[Dict],
    ids: _IDGen,
) -> Tuple[str, Dict[int, int], int]:
    """
    Build a <fragment> XML string from atom/bond dicts.

    Returns (xml_string, atom_id_map, fragment_xml_id).
    """
    atom_id_map: Dict[int, int] = {}
    label_text: Dict[int, str] = {}   # what each labelled atom shows, for placing circled charges
    frag_id = ids.next()

    xs = [a["x"] for a in atoms]
    ys = [a["y"] for a in atoms]
    bb_x1, bb_y1 = min(xs), min(ys)
    bb_x2, bb_y2 = max(xs), max(ys)

    lines: List[str] = []
    lines.append(
        f'<fragment id="{frag_id}" '
        f'BoundingBox="{bb_x1:.2f} {bb_y1:.2f} {bb_x2:.2f} {bb_y2:.2f}" '
        f'Z="{ids.next()}">'
    )

    for a in atoms:
        atom_xml_id = ids.next()
        atom_id_map[a["index"]] = atom_xml_id
        ax, ay = a["x"], a["y"]
        z = ids.next()

        sym = a.get("symbol", "C")
        elem_num = a.get('atomic_number', ELEMENT_NUMBERS.get(sym, 6))
        nh = a.get("num_hydrogens")
        charge = a.get("charge", 0)
        isotope = a.get("isotope")
        rad = a.get("radical")
        rad_attr_val: Optional[str] = None
        if isinstance(rad, str) and rad in ("Doublet", "Triplet", "Singlet", "Diradical"):
            rad_attr_val = "Triplet" if rad == "Diradical" else rad
        else:
            n_rad = int(rad) if isinstance(rad, (int, float)) else int(a.get("num_radical_electrons", 0))
            if n_rad == 1:
                rad_attr_val = "Doublet"
            elif n_rad >= 2:
                rad_attr_val = "Triplet"

        attrs = [
            f'id="{atom_xml_id}"',
            f'p="{ax:.2f} {ay:.2f}"',
            f'Z="{z}"',
        ]

        circled = _circled(a)
        # A charged carbon keeps no "C" label when its charge is circled beside it.
        is_carbon = (sym == "C" and (not charge or circled) and not isotope)
        is_variable = elem_num == 0
        if is_variable:
            # Element=0 is accepted by some parsers but cannot be opened by
            # ChemDraw. Use its native generic substituent node instead.
            if charge or isotope:
                raise ValueError('Charged or isotopically labelled variable atoms are unsupported')
            # A numbered R group ([*:2] in the SMILES) is R2, drawn R with a raised 2.
            number = a.get('generic_number')
            attrs.extend(['NodeType="GenericNickname"', f'GenericNickname="R{number or ""}"'])
        elif not is_carbon:
            attrs.append(f'Element="{elem_num}"')
            if nh is not None:
                attrs.append(f'NumHydrogens="{nh}"')
            if isotope:
                attrs.append(f'Isotope="{isotope}"')
            attrs.append('NeedsClean="yes"')
            if charge:
                attrs.append(f'Charge="{charge}"')
        elif rad_attr_val and nh is not None:
            attrs.append(f'NumHydrogens="{nh}"')
        if is_carbon and charge:
            attrs.append(f'Charge="{charge}"')

        if rad_attr_val:
            attrs.append(f'Radical="{rad_attr_val}"')

        if a.get('enhanced_stereo_type'):
            attrs.append(f'EnhancedStereoType="{a["enhanced_stereo_type"]}"')
            attrs.append(f'EnhancedStereoGroupNum="{a["enhanced_stereo_group"]}"')

        if is_carbon:
            lines.append(f'<n {" ".join(attrs)}/>')
        else:
            # Heteroatom needs a text label
            lines.append(f'<n {" ".join(attrs)}>')
            lx = ax - 3.25
            ly = ay + 3.52
            # The first letter is centred on the atom and the rest ("r" of Br) follows it.
            label_w = max(len(sym) * 5.5, 6.0)
            lbx1 = ax - 3.0
            lby1 = ay - 7.52
            lbx2 = lbx1 + label_w
            lby2 = ay
            tid = ids.next()
            t_line = len(lines)   # its box is set from the text it ends up showing, below
            lines.append(
                f'<t id="{tid}" p="{lx:.2f} {ly:.2f}" '
                f'BoundingBox="{lbx1:.2f} {lby1:.2f} {lbx2:.2f} {lby2:.2f}" '
                f'LabelJustification="Left">'
            )
            # Use isotope-specific symbol for display (e.g. D for deuterium)
            if is_variable:
                display_text = "R"
            elif sym == "H" and isotope == 2:
                display_text = "D"
            elif sym == "H" and isotope == 3:
                display_text = "T"
            else:
                display_text = sym
                if nh is not None and nh > 0:
                    display_text += "H" if nh == 1 else f"H{nh}"
            if isotope and not (sym == 'H' and isotope in (2, 3)):
                lines.append(
                    f'<s font="{ACS_LABEL_FONT}" size="{ACS_LABEL_SIZE}" '
                    f'color="0" face="64">{int(isotope)}</s>'
                )
            if is_variable and a.get('generic_number'):
                # "R¹" as one run: a real superscript character is drawn as written, where a face-64
                # run is drawn as a raised prefix (that is how an isotope is written) and read "¹R".
                number = int(a['generic_number'])
                display_text += _SUPERSCRIPT.get(number, str(number))
            lines.append(
                f'<s font="{ACS_LABEL_FONT}" size="{ACS_LABEL_SIZE}" '
                f'color="0" face="{ACS_LABEL_FACE}">{xml_escape(display_text)}</s>'
            )
            label_text[a["index"]] = display_text
            shown = display_text
            if charge and not circled:
                charge_text = (str(abs(charge)) if abs(charge) > 1 else '') + ('+' if charge > 0 else '-')
                shown += charge_text
                lines.append(
                    f'<s font="{ACS_LABEL_FONT}" size="{ACS_LABEL_SIZE}" '
                    f'color="0" face="64">{charge_text}</s>'
                )
            # The box ChemDraw will draw the label in (label_geometry, fitted to its own saves),
            # the one model every check measures against (P42).
            from ..label_geometry import label_box
            gx1, gy1, gx2, gy2 = label_box(shown, ax, ay, "Left", float(ACS_LABEL_SIZE))
            lines[t_line] = lines[t_line].replace(
                f'BoundingBox="{lbx1:.2f} {lby1:.2f} {lbx2:.2f} {lby2:.2f}"',
                f'BoundingBox="{gx1:.2f} {gy1:.2f} {gx2:.2f} {gy2:.2f}"')
            lines.append('</t>')
            lines.append('</n>')

    # Bonds
    for b in bonds:
        bid = ids.next()
        z = ids.next()
        a1 = atom_id_map.get(b["atom1"], 0)
        a2 = atom_id_map.get(b["atom2"], 0)
        order = b.get("order", 1)
        order_str_upper = str(order).upper()
        if order_str_upper.endswith("DATIVEL"):
            a1, a2 = a2, a1

        attrs = [
            f'id="{bid}"',
            f'Z="{z}"',
            f'B="{a1}"',
            f'E="{a2}"',
        ]
        if order == 2 or order == "2":
            attrs.append('Order="2"')
        elif order == 3 or order == "3":
            attrs.append('Order="3"')
        elif b.get("dative") or order in ("dative", 9) or "DATIVE" in order_str_upper:
            attrs.append('Order="dative"')

        cfg = b.get("cfg", 0)
        if cfg in BOND_STEREO_ATTR:
            attrs.append(f'Display="{BOND_STEREO_ATTR[cfg]}"')

        dp = b.get("double_pos")
        if dp:
            attrs.append(f'DoublePosition="{dp}"')

        lines.append(f'<b {" ".join(attrs)}/>')

    circled_atoms = [a for a in atoms if a.get("charge") and _circled(a)]
    if circled_atoms:
        # Placed as on a projection: beside the atom, upper right where that keeps the P1 3 pt
        # from every bond and label, otherwise in the freest direction.
        from ..templates.conformers import _place_charges
        placing = [{"index": a["index"], "x": a["x"], "y": a["y"],
                    "symbol": label_text.get(a["index"], "C"), "show_label": a["index"] in label_text,
                    "charge": a.get("charge") if _circled(a) else 0} for a in atoms]
        _place_charges(placing, [{"atom1": b["atom1"], "atom2": b["atom2"]} for b in bonds])
        for atom in placing:
            if not atom.get("charge_box"):
                continue
            x1, y1, x2, y2 = atom["charge_box"]
            kind = "CirclePlus" if int(atom["charge"]) > 0 else "CircleMinus"
            lines.append(
                f'<graphic id="{ids.next()}" BoundingBox="{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}" '
                f'Z="{ids.next()}" GraphicType="Symbol" SymbolType="{kind}">'
                f'<represent attribute="Charge" object="{atom_id_map[atom["index"]]}"/></graphic>')
    lines.append('</fragment>')
    fragment_xml = "\n".join(lines)
    source_cx = atoms[0].get('_source_cxsmiles') if atoms else None
    if source_cx:
        from ..chemistry_semantics import validate_fragment
        receipt = validate_fragment(source_cx, fragment_xml)
        collector = _fragment_receipts.get()
        if collector is not None:
            collector.append({'fragment_id': frag_id, **receipt})
    return fragment_xml, atom_id_map, frag_id


def _parse_formula_node_runs(raw: str) -> Tuple[str, List[Tuple[str, int]]]:
    """Parse catalyst/reagent formula markup (``Ir^{III*}``, ``Ni^{0}L_{n}``) into (plain, [(seg, face)])."""
    import re as _re
    tokens = _re.split(r'(\^\{[^}]+\}|_\{[^}]+\}|\^[0-9IVX+\-*]+)', str(raw))
    runs: List[Tuple[str, int]] = []
    plain_parts: List[str] = []
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith('^{') and tok.endswith('}'):
            body = tok[2:-1]
            runs.append((body, 65))  # bold + superscript
            plain_parts.append(body)
        elif tok.startswith('_{') and tok.endswith('}'):
            body = tok[2:-1]
            runs.append((body, 33))  # bold + subscript
            plain_parts.append(body)
        elif tok.startswith('^'):
            body = tok[1:]
            runs.append((body, 65))  # bold + superscript
            plain_parts.append(body)
        else:
            runs.append((tok, 1))    # bold
            plain_parts.append(tok)
    return "".join(plain_parts), runs


def _build_formula_node_xml(frag: ResolvedFragment, ids: _IDGen) -> Tuple[str, Dict[int, int], int]:
    """Emit a crisp bold (optionally colored) formula-text <t> node for a text-only cycle species."""
    from xml.sax.saxutils import escape as _xml_escape
    plain_txt, runs = _parse_formula_node_runs(frag.ref.text or "")
    tid, zid = ids.next(), ids.next()
    color_attr = frag.ref.text_color if (frag.ref.text_color and str(frag.ref.text_color).startswith("#")) else "0"
    size = 10.0
    s_xml = "".join(
        f'<s font="3" size="{int(size)}" color="{color_attr}" face="{face}">{_xml_escape(seg)}</s>'
        for seg, face in runs
    )
    x1, y1, x2, y2 = frag.bbox
    ty = frag.cy + 3.6
    xml = (
        f'<t id="{tid}" p="{frag.cx:.2f} {ty:.2f}" '
        f'BoundingBox="{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}" '
        f'Z="{zid}" CaptionJustification="Center" Justification="Center" InterpretChemically="no">'
        f'{s_xml}</t>'
    )
    return xml, {}, tid


def _build_resolved_fragment(frag: ResolvedFragment, ids: _IDGen) -> Tuple[str, Dict[int, int], int]:
    if getattr(frag.ref, "text", None) and not frag.ref.smiles and not getattr(frag, "conformer", None):
        return _build_formula_node_xml(frag, ids)
    if getattr(frag, "conformer", None):
        from xml.etree import ElementTree as ET
        from .conformer import xml

        parts = xml(frag, ids.next)
        fragment = ET.fromstring(parts[0])
        return "\n".join(parts), {}, int(fragment.get("id"))
    return _build_fragment(frag.atoms, frag.bonds, ids)


# ---------------------------------------------------------------------------
# Text builder
# ---------------------------------------------------------------------------

_UNI_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-")
_UNI_SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def _upgrade_runs_typography(run_xml: str, size: float, base_face: int = 0) -> str:
    """Convert raw Unicode sub/superscripts into native CDXML face runs, format hν with Symbol font,
    and OR any requested ``base_face`` (e.g. face=3 bold-italic for cycle center titles)."""
    import re as _re
    size_str = f"{size:g}"

    def _rewrite_s(m: Any) -> str:
        font_id, sz, col, face_s, body = m.group(1), m.group(2), m.group(3), (m.group(4) or "0"), m.group(5)
        raw_f = int(face_s)
        f_int = ((raw_f & ~96) if (base_face and (raw_f & 96) == 96) else raw_f) | base_face
        # Replace standalone hν / hv token with italic Arial h + Symbol Greek n
        if body.strip() in ("hν", "hv") and base_face == 0:
            lead = body[: len(body) - len(body.lstrip())]
            trail = body[len(body.rstrip()) :]
            out = ""
            if lead:
                out += f'<s font="{font_id}" size="{size_str}" color="{col}" face="{f_int}">{lead}</s>'
            out += f'<s font="3" size="{size_str}" color="{col}" face="{f_int | 2}">h</s>'
            out += f'<s font="4" size="{size_str}" color="{col}" face="{f_int & ~2}">n</s>'
            if trail:
                out += f'<s font="{font_id}" size="{size_str}" color="{col}" face="{f_int}">{trail}</s>'
            return out
        # Split Unicode superscript/subscript characters into native CDXML face="64" / face="32" runs
        chunks = _re.split(r'([⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+|[₀₁₂₃₄₅₆₇₈₉]+)', body)
        if len(chunks) == 1 and not _re.search(r'\bhν\b', body):
            return f'<s font="{font_id}" size="{size_str}" color="{col}" face="{f_int}">{body}</s>'
        built = []
        for ch in chunks:
            if not ch:
                continue
            if ch[0] in "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻":
                built.append(f'<s font="{font_id}" size="{size_str}" color="{col}" face="{(f_int & ~32) | 64}">{ch.translate(_UNI_SUP)}</s>')
            elif ch[0] in "₀₁₂₃₄₅₆₇₈₉":
                built.append(f'<s font="{font_id}" size="{size_str}" color="{col}" face="{(f_int & ~64) | 32}">{ch.translate(_UNI_SUB)}</s>')
            elif "hν" in ch:
                for sub_tok in _re.split(r'(hν)', ch):
                    if not sub_tok:
                        continue
                    if sub_tok == "hν":
                        built.append(f'<s font="3" size="{size_str}" color="{col}" face="{f_int | 2}">h</s>')
                        built.append(f'<s font="4" size="{size_str}" color="{col}" face="{f_int & ~2}">n</s>')
                    else:
                        built.append(f'<s font="{font_id}" size="{size_str}" color="{col}" face="{f_int}">{sub_tok}</s>')
            else:
                built.append(f'<s font="{font_id}" size="{size_str}" color="{col}" face="{f_int}">{ch}</s>')
        return "".join(built)

    return _re.sub(
        r'<s font="([^"]+)" size="([^"]+)" color="([^"]+)"(?:\s+face="(\d+)")?>(.*?)</s>',
        _rewrite_s,
        run_xml,
        flags=_re.S,
    )


def _build_text_element(
    text_lines: List[str],
    x: float,
    y: float,
    ids: _IDGen,
    justification: str = "Center",
    use_formatting: bool = True,
    font_size: Optional[float] = None,
    base_face: int = 0,
) -> Tuple[str, int]:
    """
    Build a standalone <t> element for condition text.

    Parameters
    ----------
    font_size : float, optional
        Override font size (default: ACS_CAPTION_SIZE, typically 10pt).

    Returns (xml_string, text_xml_id).
    """
    size = float(font_size if font_size is not None else ACS_CAPTION_SIZE)
    scale = size / float(ACS_CAPTION_SIZE)
    char_w = _CHAR_WIDTH * scale
    cap_h = _CAP_HEIGHT * scale
    descent = _DESCENT * scale
    line_adv = _LINE_ADVANCE * scale

    tid = ids.next()
    z = ids.next()

    max_chars = max((len(ln) for ln in text_lines), default=1)
    n = len(text_lines)
    w = max_chars * char_w

    if justification == "Left":
        bx1, bx2 = x, x + w
    elif justification == "Right":
        bx1, bx2 = x - w, x
    else:
        bx1, bx2 = x - w / 2.0, x + w / 2.0
    by1 = y - cap_h
    by2 = y + max(0, n - 1) * line_adv + descent

    parts = [
        f'<t id="{tid}" p="{x:.2f} {y:.2f}" '
        f'BoundingBox="{bx1:.2f} {by1:.2f} {bx2:.2f} {by2:.2f}" '
        f'Z="{z}" '
        f'CaptionJustification="{justification}" '
        f'Justification="{justification}" '
        f'InterpretChemically="no" '
        f'LineHeight="auto">'
    ]

    if use_formatting:
        # Use chemistry-aware text formatting for each line.
        # ChemDraw requires \n INSIDE <s> text content for line breaks —
        # newlines between XML elements are treated as whitespace.
        formatted_runs = []
        for i, line in enumerate(text_lines):
            run = build_formatted_s_xml(
                line,
                font=ACS_LABEL_FONT,
                size=size,
                color="0",
            )
            run = _upgrade_runs_typography(run, size, base_face=base_face)
            if i < len(text_lines) - 1:
                # Inject \n before the closing </s> of this line's last run
                # so ChemDraw renders a line break
                last_close = run.rfind("</s>")
                if last_close >= 0:
                    run = run[:last_close] + "\n" + run[last_close:]
            formatted_runs.append(run)
        parts.append("".join(formatted_runs))
    else:
        text = "\n".join(xml_escape(ln) for ln in text_lines)
        face_v = (int(ACS_CAPTION_FACE) | base_face) if base_face else ACS_CAPTION_FACE
        parts.append(
            f'<s font="{ACS_LABEL_FONT}" size="{size:g}" '
            f'color="0" face="{face_v}">{text}</s>'
        )

    parts.append("</t>")
    return "\n".join(parts), tid


def _build_label_element(
    label: str,
    x: float,
    y: float,
    ids: _IDGen,
) -> Tuple[str, int]:
    """Build a compound label centered below a structure: a number ("1", "TS2") as written, a
    formula ("PhB(OH)2") with its subscripts."""
    return _build_text_element(
        [label], x, y, ids, justification="Center", use_formatting=is_formula_label(label),
    )


# ---------------------------------------------------------------------------
# Arrow builder
# ---------------------------------------------------------------------------

def _arrow_kind(style: Optional[str]) -> Optional[str]:
    """The ``kind`` for _build_arrow: reversible, resonance and retro change the arrow shape."""
    return style if style in ("reversible", "resonance", "retro") else None

def _build_arrow(
    tail_x: float,
    tail_y: float,
    head_x: float,
    head_y: float,
    ids: _IDGen,
    dashed: bool = False,
    nogo: bool = False,
    kind: Optional[str] = None,
) -> Tuple[str, int]:
    """Build an <arrow> element. Returns (xml_string, arrow_xml_id).

    Parameters
    ----------
    nogo : bool
        If True, adds ``NoGo="Cross"`` — ChemDraw's native failed-arrow
        rendering (bold X through the arrow shaft).
    kind : "reversible" | "resonance" | "retro" | None
        ``reversible`` is ChemDraw's equilibrium arrow (two half-headed
        shafts); ``resonance`` is one shaft with a full head at both ends;
        ``retro`` is ChemDraw's open double-shaft retrosynthesis arrow.
    """
    aid = ids.next()
    z = ids.next()

    bx1 = min(tail_x, head_x)
    by1 = min(tail_y, head_y) - 4.0
    bx2 = max(tail_x, head_x)
    by2 = max(tail_y, head_y) + 4.0

    cx3 = (tail_x + head_x) / 2.0
    cy3 = tail_y + 100.0

    attrs = [
        f'id="{aid}"',
        f'BoundingBox="{bx1:.2f} {by1:.2f} {bx2:.2f} {by2:.2f}"',
        f'Z="{z}"',
        f'FillType="None"',
        f'ArrowheadHead="Full"',
        f'ArrowheadType="Solid"',
        f'HeadSize="1000"',
        f'ArrowheadCenterSize="875"',
        f'ArrowheadWidth="250"',
        f'Head3D="{head_x:.2f} {head_y:.2f} 0"',
        f'Tail3D="{tail_x:.2f} {tail_y:.2f} 0"',
        f'LineWidth="{ACS_LINE_WIDTH}"',
    ]

    if kind == "reversible":
        attrs = [a for a in attrs if not a.startswith('ArrowheadHead=')]
        attrs += ['ArrowheadHead="HalfLeft"', 'ArrowheadTail="HalfLeft"',
                  'ArrowShaftSpacing="300"']
    elif kind == "resonance":
        attrs.append('ArrowheadTail="Full"')
    elif kind == "retro":
        attrs = [a for a in attrs if not a.startswith('ArrowheadType=')]
        attrs += ['ArrowheadType="Angle"', 'LineType="Double"', 'ArrowShaftSpacing="300"']
    if dashed:
        attrs.append('LineType="Dashed"')
    if nogo:
        attrs.append('NoGo="Cross"')

    xml = f'<arrow {" ".join(attrs)}/>'
    return xml, aid


def _build_failed_x(
    cx: float,
    cy: float,
    ids: _IDGen,
) -> str:
    """Build a bold 'X' text element centered on an arrow midpoint.

    .. deprecated::
        Use ``NoGo="Cross"`` on the ``<arrow>`` element instead.
        This function is kept for backwards compatibility.
    """
    tid = ids.next()
    z = ids.next()
    # Position slightly above arrow line so X sits centered on it
    py = cy + 3.5  # baseline offset — text anchor is at baseline
    return (
        f'<t id="{tid}" p="{cx:.2f} {py:.2f}" Z="{z}" '
        f'Justification="Center" InterpretChemically="no" '
        f'CaptionJustification="Center">\n'
        f'<s font="{ACS_LABEL_FONT}" size="12" color="0" face="1">X</s>\n'
        f'</t>'
    )


def _is_letter_condition(text_lines: List[str]) -> bool:
    """Check if below-arrow text is a letter condition like 'a' or 'b,c'."""
    if len(text_lines) != 1:
        return False
    import re
    return bool(re.match(r'^[a-z](,\s*[a-z])*$', text_lines[0].strip()))


def _build_letter_label(
    letter: str,
    cx: float,
    y: float,
    ids: _IDGen,
) -> Tuple[str, int]:
    """Build a small letter label centered above an arrow."""
    tid = ids.next()
    z = ids.next()
    # Position slightly above arrow line
    py = y - 6.0
    xml = (
        f'<t id="{tid}" p="{cx:.2f} {py:.2f}" Z="{z}" '
        f'Justification="Center" InterpretChemically="no" '
        f'CaptionJustification="Center">\n'
        f'<s font="{ACS_LABEL_FONT}" size="8" color="0" face="1">'
        f'{xml_escape(letter)}</s>\n'
        f'</t>'
    )
    return xml, tid


def _build_condition_key(
    condition_key: Dict[str, str],
    left_x: float,
    top_y: float,
    ids: _IDGen,
) -> Tuple[str, float]:
    """Build the condition key block below the scheme.

    Returns (xml_string, bottom_y).
    """
    xml_parts: List[str] = []
    y = top_y
    for letter in sorted(condition_key.keys()):
        text = condition_key[letter]
        tid = ids.next()
        z = ids.next()
        # Format: "(a) conditions text" — letter in italic, rest in regular
        # Use build_formatted_s_xml for chemistry-aware subscript formatting
        letter_run = (
            f'<s font="{ACS_LABEL_FONT}" size="{ACS_CAPTION_SIZE}" '
            f'color="0" face="2">({xml_escape(letter)})</s>'
        )
        text_run = build_formatted_s_xml(
            f" {text}",
            font=ACS_LABEL_FONT,
            size=ACS_CAPTION_SIZE,
            color="0",
        )
        xml_parts.append(
            f'<t id="{tid}" p="{left_x:.2f} {y:.2f}" Z="{z}" '
            f'InterpretChemically="no">\n'
            f'{letter_run}{text_run}\n'
            f'</t>'
        )
        y += 14.0  # line spacing
    return "\n".join(xml_parts), y


def _build_vertical_arrow(
    x: float,
    top_y: float,
    bottom_y: float,
    ids: _IDGen,
    condition_lines: Optional[List[str]] = None,
    condition_side: str = "right",
    dashed: bool = False,
    nogo: bool = False,
    kind: Optional[str] = None,
) -> Tuple[str, int]:
    """
    Build a vertical down arrow with optional condition text beside it.

    Parameters
    ----------
    x : float
        Horizontal position of the arrow.
    top_y : float
        Y coordinate of the arrow tail (top, in CDXML y-down coords).
    bottom_y : float
        Y coordinate of the arrow head (bottom).
    condition_lines : list of str, optional
        Condition text lines placed beside the arrow.
    condition_side : "right" or "left"
        Which side of the arrow to place condition text.
    nogo : bool
        If True, adds ``NoGo="Cross"`` for failed arrow.

    Returns (xml_string, arrow_xml_id).
    """
    arrow_xml, aid = _build_arrow(x, top_y, x, bottom_y, ids, dashed=dashed, nogo=nogo, kind=kind)

    if not condition_lines:
        return arrow_xml, aid

    # Place condition text beside the arrow
    mid_y = (top_y + bottom_y) / 2.0
    text_offset = 12.0  # horizontal gap from arrow shaft
    if condition_side == "right":
        text_x = x + text_offset
        justification = "Left"
    else:
        text_x = x - text_offset
        justification = "Right"

    # p.y is the first line baseline. To vertically center the visual
    # text block on the arrow midpoint:
    #   visual_top = p.y - _CAP_HEIGHT
    #   visual_bottom = p.y + (n-1)*_LINE_ADVANCE + _DESCENT
    #   visual_center = visual_top + text_h/2 = mid_y
    #   → p.y = mid_y - text_h/2 + _CAP_HEIGHT
    text_h = _estimate_text_height(condition_lines)
    text_y = mid_y - text_h / 2.0 + _CAP_HEIGHT

    txt_xml, _ = _build_text_element(
        condition_lines, text_x, text_y, ids, justification=justification,
    )

    return arrow_xml + "\n" + txt_xml, aid


def _build_run_arrow(
    tail_x: float,
    head_x: float,
    y: float,
    input_label: str,
    output_label: str,
    ids: _IDGen,
) -> Tuple[str, List[int]]:
    """
    Build a simple run arrow with input/output labels.

    Returns (xml_string, [element_ids]).
    """
    parts = []
    all_ids = []

    # Arrow
    arrow_xml, arrow_id = _build_arrow(tail_x, y, head_x, y, ids)
    parts.append(arrow_xml)
    all_ids.append(arrow_id)

    # Input label (left of arrow) — center text vertically on arrow.
    # p.y is baseline; visual center = p.y - (_CAP_HEIGHT - _DESCENT)/2
    # To center on arrow at y: p.y = y + (_CAP_HEIGHT - _DESCENT)/2
    label_baseline_y = y + (_CAP_HEIGHT - _DESCENT) / 2.0
    inp_xml, inp_id = _build_text_element(
        [input_label], tail_x - 5.0, label_baseline_y, ids,
        justification="Right", use_formatting=False,
    )
    parts.append(inp_xml)
    all_ids.append(inp_id)

    # Output label (right of arrow) — center text vertically on arrow
    if output_label:
        out_xml, out_id = _build_text_element(
            [output_label], head_x + 5.0, label_baseline_y, ids,
            justification="Left", use_formatting=False,
        )
        parts.append(out_xml)
        all_ids.append(out_id)

    return "\n".join(parts), all_ids


# ---------------------------------------------------------------------------
# Layout helpers
# ---------------------------------------------------------------------------

def _label_overhang(atom: Dict) -> float:
    """Horizontal reach of an atom label beyond its centred first character.

    Labels start on the atom ("Br", "OH") and ChemDraw may flip hydrogens to
    the left ("HO"), so the extra characters can reach either side.
    """
    symbol = atom.get("symbol", "C")
    hydrogens = atom.get("num_hydrogens") or 0
    if symbol == "C" and not atom.get("charge") and not atom.get("isotope"):
        return 0.0
    extra = _LABEL_CHAR_W * (len(symbol) - 1)
    if hydrogens:
        extra += LABEL_H_WIDTH + (_LABEL_DIGIT_W if hydrogens > 1 else 0.0)
    if atom.get("charge"):
        extra += _LABEL_DIGIT_W
    return extra


def _fragment_bbox(atoms: List[Dict]) -> Tuple[float, float, float, float]:
    """Compute (min_x, min_y, max_x, max_y) from atom positions.

    Includes padding for bond lines and the first label character
    (measured: +6.6pt width, +2.9pt height) plus the width of longer
    labels such as "Br" or "OH".  A lone atom's label is drawn on one side,
    as ChemDraw writes it (OH-, Br- rightwards; H2O, HCl leftwards).
    """
    if any(a.get("charge") and _circled(a) and not a.get("_charge_reach") for a in atoms):
        r = _CHARGE_REACH
        atoms = [{**a, "_charge_reach": True, "reach": tuple(a.get("reach", ())) + ((-r, -r), (r, r))}
                 if a.get("charge") and _circled(a) else a for a in atoms]
    reach = [(a["x"] + dx, a["y"] + dy) for a in atoms for dx, dy in a.get("reach", ())]
    if reach:
        # A dashed arc or outline drawn over the structure later is part of what it occupies.
        x1, y1, x2, y2 = _fragment_bbox([{k: v for k, v in a.items() if k != "reach"} for a in atoms])
        return (min([x1] + [p[0] for p in reach]), min([y1] + [p[1] for p in reach]),
                max([x2] + [p[0] for p in reach]), max([y2] + [p[1] for p in reach]))
    if len(atoms) == 1:
        atom = atoms[0]
        overhang = _label_overhang(atom)
        left = hydrogens_lead(atom.get("symbol", "C"), atom.get("num_hydrogens"))
        return (
            atom["x"] - _FRAG_PAD_W - (overhang if left else 0.0),
            atom["y"] - _FRAG_PAD_H,
            atom["x"] + _FRAG_PAD_W + (0.0 if left else overhang),
            atom["y"] + _FRAG_PAD_H,
        )
    return (
        min(a["x"] - _FRAG_PAD_W - _label_overhang(a) for a in atoms),
        min(a["y"] for a in atoms) - _FRAG_PAD_H,
        max(a["x"] + _FRAG_PAD_W + _label_overhang(a) for a in atoms),
        max(a["y"] for a in atoms) + _FRAG_PAD_H,
    )


def _bbox_width(bbox: Tuple[float, float, float, float]) -> float:
    return bbox[2] - bbox[0]


def _bbox_height(bbox: Tuple[float, float, float, float]) -> float:
    return bbox[3] - bbox[1]


def _bbox_center(bbox: Tuple[float, float, float, float]) -> Tuple[float, float]:
    return ((bbox[0] + bbox[2]) / 2.0, (bbox[1] + bbox[3]) / 2.0)


def _shift_atoms(atoms: List[Dict], dx: float, dy: float) -> None:
    """Translate all atoms in place."""
    for a in atoms:
        a["x"] += dx
        a["y"] += dy


def _estimate_text_width(lines: List[str]) -> float:
    """Estimate text block width in CDXML points."""
    if not lines:
        return 0
    return max(len(ln) for ln in lines) * _CHAR_WIDTH


def _estimate_text_height(lines: List[str]) -> float:
    """Estimate visual text block height (cap-height + line advances + descent)."""
    n = len(lines)
    if n == 0:
        return 0.0
    return _CAP_HEIGHT + max(0, n - 1) * _LINE_ADVANCE + _DESCENT


# ---------------------------------------------------------------------------
# Structure resolver
# ---------------------------------------------------------------------------

ORIENTATIONS = ("flip_horizontal", "flip_vertical", "rotate_90", "rotate_180", "rotate_270")


def _is_valid_orientation_step(step: Any) -> bool:
    if isinstance(step, str):
        return step in ORIENTATIONS
    if isinstance(step, dict):
        keys = set(step)
        if keys == {"bond", "angle"}:
            bond = step["bond"]
            ang = step["angle"]
            return (
                isinstance(bond, (list, tuple))
                and len(bond) == 2
                and all(isinstance(i, int) and not isinstance(i, bool) and i >= 0 for i in bond)
                and bond[0] != bond[1]
                and isinstance(ang, (int, float))
                and not isinstance(ang, bool)
            )
        if keys == {"rotate"}:
            ang = step["rotate"]
            return isinstance(ang, (int, float)) and not isinstance(ang, bool)
    return False


def is_valid_orientation(orientation: Any) -> bool:
    """True when ``orientation`` is a valid dihedral name, bond-angle/rotate object, or 1-3 step list."""
    if _is_valid_orientation_step(orientation):
        return True
    if isinstance(orientation, (list, tuple)) and 1 <= len(orientation) <= 3:
        return all(_is_valid_orientation_step(step) for step in orientation)
    return False


def has_explicit_angle_orientation(orientation: Any) -> bool:
    """True when ``orientation`` explicitly pins a bond angle or arbitrary rotation."""
    if not orientation:
        return False
    steps = list(orientation) if isinstance(orientation, (list, tuple)) else [orientation]
    return any(isinstance(step, dict) for step in steps)


def _orient_fragment(frag: ResolvedFragment, orientation: Optional[Any]) -> ResolvedFragment:
    """Mirror or turn a resolved structure about its centre, keeping its stereochemistry.

    Accepts one orientation name from ``ORIENTATIONS``, a bond-angle/rotation object
    (``{"bond": [i, j], "angle": deg}`` or ``{"rotate": deg}`` with screen math angles
    where 0 deg points right and +90 deg points up), or a 1-3 step sequence of them.
    """
    if not orientation:
        return frag
    steps = list(orientation) if isinstance(orientation, (list, tuple)) else [orientation]
    for step in steps:
        if not _is_valid_orientation_step(step):
            raise ValueError(
                f"orientation step must be one of {list(ORIENTATIONS)}, "
                f"{{'bond': [i, j], 'angle': deg}}, or {{'rotate': deg}}, not {step!r}"
            )
        cx, cy = _bbox_center(_fragment_bbox(frag.atoms))
        if isinstance(step, dict):
            if "bond" in step:
                i, j = step["bond"]
                if not (0 <= i < len(frag.atoms) and 0 <= j < len(frag.atoms)):
                    raise ValueError(f"orientation bond [{i}, {j}] out of range for {len(frag.atoms)} atoms")
                ai, aj = frag.atoms[i], frag.atoms[j]
                cur_math = math.atan2(-(aj["y"] - ai["y"]), aj["x"] - ai["x"])
                tgt_math = math.radians(float(step["angle"]))
                a_cdxml = -(tgt_math - cur_math)
            else:
                a_cdxml = -math.radians(float(step["rotate"]))
            cos_a, sin_a = math.cos(a_cdxml), math.sin(a_cdxml)
            for atom in frag.atoms:
                dx, dy = atom["x"] - cx, atom["y"] - cy
                atom["x"] = cx + dx * cos_a - dy * sin_a
                atom["y"] = cy + dx * sin_a + dy * cos_a
            continue
        if step == "rotate_90":
            for atom in frag.atoms:
                dx, dy = atom["x"] - cx, atom["y"] - cy
                atom["x"], atom["y"] = cx - dy, cy + dx
        elif step == "rotate_270":
            for atom in frag.atoms:
                dx, dy = atom["x"] - cx, atom["y"] - cy
                atom["x"], atom["y"] = cx + dy, cy - dx
        else:
            flip_x = step in ("flip_horizontal", "rotate_180")
            flip_y = step in ("flip_vertical", "rotate_180")
            for atom in frag.atoms:
                if flip_x:
                    atom["x"] = 2 * cx - atom["x"]
                if flip_y:
                    atom["y"] = 2 * cy - atom["y"]
        if step in ("flip_horizontal", "flip_vertical"):
            swap_cfg = {1: 6, 6: 1}
            swap_side = {"Left": "Right", "Right": "Left"}
            for bond in frag.bonds:
                bond["cfg"] = swap_cfg.get(bond.get("cfg"), bond.get("cfg"))
                if bond.get("double_pos") in swap_side:
                    bond["double_pos"] = swap_side[bond["double_pos"]]
    frag.bbox = _fragment_bbox(frag.atoms)
    frag.cx, frag.cy = _bbox_center(frag.bbox)
    return frag


def _resolve_structure(
    ref: StructureRef,
    center_x: float = 200.0,
    center_y: float = 300.0,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> ResolvedFragment:
    """Resolve a StructureRef, then mirror or turn it as ``ref.orientation`` asks; a structure
    with generic rings or overlays then claims the room they will be drawn in."""
    frag = _resolve_structure_unoriented(ref, center_x, center_y, source_data, reference_mol)
    if ref.orientation:
        frag = _orient_fragment(frag, ref.orientation)
        frag.ref = dataclass_replace(frag.ref, orientation=ref.orientation)
    marks = getattr(ref, "overlays", ()) or ()
    if marks and frag.atoms:
        box = _overlay_box(frag.atoms, marks, frag.bonds)
        if box is not None:
            # Kept as offsets from one atom, so they move with the structure wherever it is placed.
            anchor = frag.atoms[0]
            anchor["reach"] = [(box[0] - anchor["x"], box[1] - anchor["y"]), (box[2] - anchor["x"], box[3] - anchor["y"])]
            frag.bbox = _fragment_bbox(frag.atoms)
            frag.cx, frag.cy = _bbox_center(frag.bbox)
    return frag


def _resolve_structure_unoriented(
    ref: StructureRef,
    center_x: float = 200.0,
    center_y: float = 300.0,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> ResolvedFragment:
    """
    Resolve a StructureRef to atoms/bonds in CDXML coordinates.

    Resolution order (three tiers):
      1. Source JSON — species ID or shorthand lookup
      2. Declared SMILES — from StructureRef.smiles
      3. Name resolution — reagent_db → PubChem cascade

    Parameters
    ----------
    reference_mol : RDKit Mol, optional
        When provided, the structure is aligned to this reference via MCS.
        This orients shared scaffolds to match the reference (product) layout.
    """
    smiles = ref.smiles
    label = ref.label
    if ref.text and not smiles and not ref.conformer:
        plain_txt, _ = _parse_formula_node_runs(ref.text)
        tw = max(_estimate_text_width([plain_txt]) * 1.08, 16.0)
        th = 12.0
        atoms = [{
            "x": center_x,
            "y": center_y,
            "symbol": "C",
            "reach": [(-tw / 2.0, -th / 2.0), (tw / 2.0, th / 2.0)],
        }]
        bbox = (center_x - tw / 2.0, center_y - th / 2.0, center_x + tw / 2.0, center_y + th / 2.0)
        return ResolvedFragment(ref=ref, atoms=atoms, bonds=[], bbox=bbox, cx=center_x, cy=center_y)
    if ref.conformer:
        from .conformer import fragment

        return fragment(ref.id, ref.conformer, label)

    # Tier 1: Source JSON lookup (by ref.id)
    if source_data and not smiles:
        # Try exact id, then lowercase
        sp = source_data.get(ref.id) or source_data.get(ref.id.lower())
        if sp:
            smiles = sp.get("smiles")
            # JSON label overrides ref label when ref has none
            if label is None and sp.get("label"):
                label = sp["label"]

    # Tier 2: Declared SMILES
    if smiles:
        # A structure with generic rings is depicted with room for them (see _depict_with_rings).
        ring_hints = tuple((o["atoms"][0], o["atoms"][1], int(o.get("members", 6)))
                           for o in getattr(ref, "overlays", ()) or () if o.get("shape") == "ring")
        explicit_hs = tuple(int(i) for i in (getattr(ref, "explicit_hydrogens", ()) or ()))
        # Try MCS alignment to reference if available
        if reference_mol is not None and not ring_hints:
            try:
                from rdkit import Chem
                target_mol = Chem.MolFromSmiles(smiles)
                if target_mol is not None:
                    aligned = _align_mol_to_reference(
                        target_mol, reference_mol, center_x, center_y,
                        explicit_hydrogens=explicit_hs,
                    )
                    if aligned is not None:
                        atoms, bonds = aligned
                        bbox = _fragment_bbox(atoms)
                        cx, cy = _bbox_center(bbox)
                        resolved_ref = StructureRef(
                            id=ref.id, smiles=smiles, name=ref.name, file=ref.file,
                            cdxml_id=ref.cdxml_id, label=label, explicit_hydrogens=explicit_hs,
                        )
                        return ResolvedFragment(
                            ref=resolved_ref, atoms=atoms, bonds=bonds,
                            bbox=bbox, cx=cx, cy=cy,
                        )
            except Exception:
                pass  # Fall through to standard coords

        result = _smiles_to_fragment_data(
            smiles, center_x, center_y, ring_hints, explicit_hydrogens=explicit_hs,
        )
        if result is None:
            raise ValueError(f"Failed to generate 2D coords for '{ref.id}' (SMILES: {smiles})")
        atoms, bonds = result
        bbox = _fragment_bbox(atoms)
        cx, cy = _bbox_center(bbox)
        resolved_ref = StructureRef(
            id=ref.id, smiles=smiles, name=ref.name, file=ref.file,
            cdxml_id=ref.cdxml_id, label=label, explicit_hydrogens=explicit_hs,
        )
        return ResolvedFragment(
            ref=resolved_ref, atoms=atoms, bonds=bonds, bbox=bbox, cx=cx, cy=cy,
        )

    # Tier 3: Name resolution (reagent_db cascade)
    name = ref.name
    # If source_data had a species with a name, use it for resolution
    if not name and source_data:
        sp = source_data.get(ref.id) or source_data.get(ref.id.lower())
        if sp:
            name = sp.get("name")

    if name:
        try:
            from ..resolve.reagent_db import get_reagent_db
            db = get_reagent_db()
            entry = db.entry_for_name(name.lower())
            if entry and entry.get("smiles"):
                smi = entry["smiles"]
                if isinstance(smi, list):
                    smi = smi[0]
                ref_copy = StructureRef(
                    id=ref.id, smiles=smi, label=label,
                )
                return _resolve_structure(
                    ref_copy, center_x, center_y,
                    reference_mol=reference_mol,
                )
        except Exception:
            pass
        raise ValueError(
            f"Cannot resolve structure '{ref.id}' by name '{name}'. "
            f"Provide a SMILES string instead."
        )

    if ref.file:
        raise NotImplementedError(
            f"File-based structure loading not yet implemented for '{ref.id}'"
        )

    # Tier 4: Try the ID itself as a compound name in reagent_db
    try:
        from ..resolve.reagent_db import get_reagent_db
        db = get_reagent_db()
        entry = db.entry_for_name(ref.id.lower())
        if entry and entry.get("smiles"):
            smi = entry["smiles"]
            if isinstance(smi, list):
                smi = smi[0]
            ref_copy = StructureRef(
                id=ref.id, smiles=smi, label=label,
            )
            return _resolve_structure(
                ref_copy, center_x, center_y,
                reference_mol=reference_mol,
            )
    except ImportError:
        pass

    raise ValueError(
        f"Structure '{ref.id}' has no smiles, name, or file — cannot resolve. "
        f"Provide explicit smiles: or name: in the structures block."
    )


# ---------------------------------------------------------------------------
# Layout engine: linear (single step)
# ---------------------------------------------------------------------------

def _layout_linear(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
    arrow_y: float = 300.0,
) -> Tuple[str, float]:
    """
    Layout a single-step scheme: substrates → products.

    Returns (inner_xml, lowest_y).
    """
    xml, lowest_y, _, _ = _layout_steps_row(scheme, scheme.steps, ids, start_x=100.0,
                                            arrow_y=arrow_y, source_data=source_data,
                                            reference_mol=reference_mol)
    return xml, lowest_y


# ---------------------------------------------------------------------------
# Layout engine: sequential (multi-step, with wrap:repeat support)
# ---------------------------------------------------------------------------

def _split_into_rows(
    steps: List[StepDescriptor],
    steps_per_row: Optional[int],
) -> List[List[StepDescriptor]]:
    """Split steps into row groups for wrap:repeat."""
    if steps_per_row is None or steps_per_row >= len(steps):
        return [steps]
    rows = []
    for i in range(0, len(steps), steps_per_row):
        rows.append(steps[i:i + steps_per_row])
    return rows


def _split_serpentine_rows(
    steps: List[StepDescriptor],
    steps_per_row: int,
) -> Tuple[List[List[StepDescriptor]], List[Optional[StepDescriptor]]]:
    """
    Split steps into horizontal rows + transition steps for serpentine layout.

    Returns (rows, transitions) where:
      - rows[i] = list of steps rendered horizontally in row i
      - transitions[i] = the step between row i and row i+1 (rendered as
        a vertical arrow), or None if row i is the last row.
    """
    rows: List[List[StepDescriptor]] = []
    transitions: List[Optional[StepDescriptor]] = []
    i = 0
    while i < len(steps):
        row = steps[i:i + steps_per_row]
        rows.append(row)
        i += steps_per_row
        if i < len(steps):
            # The next step becomes the vertical transition arrow
            transitions.append(steps[i])
            i += 1
        else:
            transitions.append(None)
    return rows, transitions


_ROW_START_X = 80.0


def _auto_steps_per_row(
    scheme: SchemeDescriptor,
    budget: float,
    source_data: Optional[Dict[str, Dict]],
    reference_mol: Optional[Any],
) -> int:
    """Largest steps-per-row whose widest row still fits in ``budget`` pt.

    Rows are measured by laying them out on a throwaway id counter, so the
    result matches what the real layout will produce. When even one step per
    row is wider than the budget, one step per row is returned and the caller's
    geometry check has to flag the overflow.
    """
    steps = scheme.steps
    token = _fragment_receipts.set(None)  # trial rows are not part of the drawing
    try:
        for per_row in range(len(steps), 0, -1):
            rows = (_split_serpentine_rows(steps, per_row)[0]
                    if scheme.wrap == "serpentine"
                    else _split_into_rows(steps, per_row))
            widest = 0.0
            for index, row in enumerate(rows):
                carried = scheme.wrap == "continue" and index > 0 and _continues(rows[index - 1], row)
                _, _, edge_x, _ = _layout_steps_row(
                    scheme, row, _IDGen(1), start_x=_ROW_START_X, arrow_y=300.0,
                    source_data=source_data, reference_mol=reference_mol,
                    skip_first_substrate_id=-1 if carried else None,
                    skip_first_substrate_cursor_x=_ROW_START_X if carried else None)
                widest = max(widest, edge_x - _ROW_START_X)
            if widest <= budget:
                return per_row
        return 1
    finally:
        _fragment_receipts.reset(token)


def _continues(previous: List[StepDescriptor], row: List[StepDescriptor]) -> bool:
    """Whether a row's first step starts from the structure the previous row ended with."""
    return bool(previous and row and previous[-1].products and row[0].substrates
                and row[0].substrates[0] == previous[-1].products[-1])


def _layout_sequential(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """
    Layout a multi-step sequential scheme.

    Supports wrap:continue (multi-row L->R; a row after the first starts with
    the arrow that leaves the structure the row above ended with, so every
    structure is drawn once), wrap:repeat (the same, but each row starts by
    drawing that structure again), wrap:serpentine (zigzag with vertical
    arrows between rows), and single-row (no wrapping).

    Returns (inner_xml, lowest_y).
    """
    wrap = scheme.wrap
    steps_per_row = scheme.steps_per_row
    if (steps_per_row is None and scheme.max_row_width
            and wrap in ("repeat", "continue", "serpentine") and len(scheme.steps) > 1):
        steps_per_row = _auto_steps_per_row(
            scheme, scheme.max_row_width, source_data, reference_mol)

    # Single row: no wrapping needed
    if (wrap not in ("repeat", "continue", "serpentine")
            or steps_per_row is None
            or steps_per_row >= len(scheme.steps)):
        xml, lowest_y, _, _ = _layout_steps_row(
            scheme, scheme.steps, ids, start_x=80.0, arrow_y=300.0,
            source_data=source_data, reference_mol=reference_mol)
        return xml, lowest_y

    if wrap == "serpentine":
        return _layout_serpentine(scheme, ids, source_data=source_data,
                                  reference_mol=reference_mol, steps_per_row=steps_per_row)

    # --- Multi-row wrap:repeat ---
    rows = _split_into_rows(scheme.steps, steps_per_row)

    # Assign run arrows to rows with step numbers adjusted to be 1-indexed
    # within each row.  Step N (1-indexed overall) -> row (N-1)//spr,
    # adjusted step = N - row_idx * spr.
    row_run_arrows: Dict[int, List[StepRunArrows]] = {}
    for sra in scheme.run_arrows:
        row_idx = (sra.step - 1) // steps_per_row
        adjusted_step = sra.step - row_idx * steps_per_row
        row_run_arrows.setdefault(row_idx, []).append(
            StepRunArrows(step=adjusted_step, runs=sra.runs))

    xml_parts: List[str] = []
    arrow_y = 300.0
    lowest_y = arrow_y
    previous_bottom: Optional[float] = None

    last_product_id: Optional[int] = None
    for row_idx, row_steps in enumerate(rows):
        row_ra = row_run_arrows.get(row_idx, [])
        # wrap:continue: the structure that ended the row above is not drawn again; this row
        # starts at the margin with the arrow that leaves it.
        carried = (wrap == "continue" and row_idx > 0 and last_product_id is not None
                   and _continues(rows[row_idx - 1], row_steps))

        def layout(at_y: float, row_ids: _IDGen, row_steps=row_steps, row_ra=row_ra, carried=carried,
                   carried_id=last_product_id):
            return _layout_steps_row(
                scheme, row_steps, row_ids,
                start_x=80.0, arrow_y=at_y,
                source_data=source_data,
                run_arrows=row_ra,
                reference_mol=reference_mol,
                skip_first_substrate_id=carried_id if carried else None,
                skip_first_substrate_cursor_x=80.0 if carried else None,
            )

        arrow_y = _next_arrow_y(layout, arrow_y, previous_bottom, LAYOUT_ROW_GAP)
        row_xml, row_lowest, _, row_info = layout(arrow_y, ids)
        last_product_id = row_info.get("last_product_id")
        xml_parts.append(row_xml)
        previous_bottom = _drawn_extent(row_xml)[1]
        lowest_y = max(row_lowest, previous_bottom)

    return "\n".join(xml_parts), lowest_y


def _next_arrow_y(layout, arrow_y: float, previous_bottom: Optional[float], gap: float) -> float:
    """Arrow height that puts a row's top ``gap`` below ``previous_bottom``.

    The row is measured by laying it out on a throwaway id counter.
    """
    if previous_bottom is None:
        return arrow_y
    token = _fragment_receipts.set(None)  # trial rows are not part of the drawing
    try:
        top, _ = _drawn_extent(layout(0.0, _IDGen(1))[0])
    finally:
        _fragment_receipts.reset(token)
    return previous_bottom + gap - top


def _drawn_extent(row_xml: str) -> Tuple[float, float]:
    """Top and bottom of what a laid-out row draws: structures with their labels, text, arrows."""
    from xml.etree import ElementTree as ET

    tops, bottoms = [], []
    for el in ET.fromstring(f"<row>{row_xml}</row>"):
        if el.tag == "fragment":
            box = drawn_fragment_bbox(el)
        elif el.get("BoundingBox"):
            box = tuple(float(v) for v in el.get("BoundingBox").split()[:4])
        else:
            continue
        if box:
            tops.append(box[1])
            bottoms.append(box[3])
    return (min(tops), max(bottoms)) if tops else (0.0, 0.0)


def _apply_abbrev_footprint(frag: ResolvedFragment, scheme: SchemeDescriptor) -> ResolvedFragment:
    """Shrink *frag.bbox* to its post-abbreviation visible footprint when *scheme.abbreviate_map* contracts groups."""
    groups = (getattr(scheme, "abbreviate_map", None) or {}).get(frag.ref.id)
    if groups and frag.ref.smiles:
        from ..mcp_runtime import figure_mechanism as FM
        FM._init_visible_footprint(frag, frag.ref.smiles, groups)
    return frag


def _refresh_bbox(frag: ResolvedFragment) -> None:
    """Recompute *frag.bbox*, *frag.cx*, *frag.cy* preserving post-abbreviation visible footprint when set."""
    if getattr(frag, "_vis_atoms", None):
        from ..mcp_runtime import figure_mechanism as FM
        FM._recompute_bbox(frag)
    else:
        frag.bbox = _fragment_bbox(frag.atoms)
        frag.cx, frag.cy = _bbox_center(frag.bbox)


def _layout_serpentine(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
    steps_per_row: Optional[int] = None,
) -> Tuple[str, float]:
    """
    Layout a serpentine (zigzag) multi-row scheme.

    Row 1 flows L→R, vertical down arrow at right edge, Row 2 flows R→L,
    vertical down arrow at left edge, Row 3 flows L→R, etc.

    Transition steps between rows are rendered as vertical arrows with
    their conditions placed beside the arrow.

    Returns (inner_xml, lowest_y).
    """
    steps_per_row = steps_per_row or scheme.steps_per_row or 3
    left_margin = 80.0

    rows, transitions = _split_serpentine_rows(scheme.steps, steps_per_row)

    bond_len = ACS_BOND_LENGTH
    frag_gap = bond_len * LAYOUT_FRAG_GAP_BONDS * scheme.gap_scale
    inter_gap = max(bond_len * LAYOUT_INTER_GAP_BONDS, LAYOUT_PLUS_GAP) * scheme.gap_scale

    xml_parts: List[str] = []
    arrow_y = 300.0
    right_edge = 0.0  # will be set from first row's width
    lowest_y = arrow_y
    last_product_frag_id: Optional[int] = None
    last_product_cursor_x: Optional[float] = None  # cursor pos after pre-placed substrate

    def _get_ref(sid: str) -> StructureRef:
        if sid in scheme.structures:
            return scheme.structures[sid]
        return StructureRef(id=sid)

    for row_idx, row_steps in enumerate(rows):
        direction = "ltr" if row_idx % 2 == 0 else "rtl"

        if direction == "ltr":
            start_x = left_margin
        else:
            start_x = right_edge

        # For rows after the first, the first substrate was placed by
        # the transition step's product. Pass skip_first_substrate_id
        # so _layout_steps_row doesn't redraw it.
        skip_id = last_product_frag_id if row_idx > 0 else None
        skip_cursor = last_product_cursor_x if row_idx > 0 else None

        row_xml, row_lowest_y, row_edge, row_info = _layout_steps_row(
            scheme, row_steps, ids,
            start_x=start_x, arrow_y=arrow_y,
            source_data=source_data,
            direction=direction,
            skip_first_substrate_id=skip_id,
            skip_first_substrate_cursor_x=skip_cursor,
            reference_mol=reference_mol,
        )
        xml_parts.append(row_xml)
        lowest_y = max(lowest_y, row_lowest_y)

        # After row 1, record the right edge for RTL alignment
        if row_idx == 0:
            right_edge = row_edge

        # --- Transition: vertical arrow + product of transition step ---
        transition = transitions[row_idx]
        if transition is not None:
            vert_x = row_info["last_product_cx"]

            # Condition text from the transition step
            cond_lines: List[str] = []
            if transition.below_arrow and transition.below_arrow.text:
                cond_lines = transition.below_arrow.text[:]
            if transition.above_arrow and transition.above_arrow.text:
                cond_lines = transition.above_arrow.text + cond_lines
            cond_lines = [normalize_condition_text(t) for t in cond_lines]
            if transition.yield_:
                cond_lines.append(transition.yield_)

            # Reserve enough vertical clearance below the whole row and for multi-line transition
            # conditions plus the next row's above-arrow conditions so rows never collide.
            last_prod_bottom = row_info["last_product_bottom"]
            vert_top_y = last_prod_bottom + 8.0
            cond_span = (len(cond_lines) * _LINE_ADVANCE + 22.0) if cond_lines else 0.0
            next_row_above = 0.0
            if row_idx + 1 < len(rows):
                next_above_lines = max(
                    (len(s.above_arrow.text) if (s.above_arrow and s.above_arrow.text) else 0)
                    for s in rows[row_idx + 1]
                )
                if next_above_lines:
                    next_row_above = next_above_lines * _LINE_ADVANCE + 18.0
            vert_len = max(ROW_GAP, cond_span, (row_lowest_y - vert_top_y) + next_row_above)
            vert_bottom_y = vert_top_y + vert_len

            # Condition text placement: right side for right-edge arrows,
            # left side for left-edge arrows
            cond_side = "right" if direction == "ltr" else "left"

            vert_xml, _ = _build_vertical_arrow(
                vert_x, vert_top_y, vert_bottom_y, ids,
                condition_lines=cond_lines if cond_lines else None,
                condition_side=cond_side,
                dashed=(transition.arrow_style == "dashed"),
                nogo=(transition.arrow_style == "failed"),
                kind=_arrow_kind(transition.arrow_style),
            )
            xml_parts.append(vert_xml)

            # Place any co-substrates of the vertical transition step (transition.substrates[1:])
            # neatly on the opposite side of the vertical arrow from cond_side.
            if len(transition.substrates) > 1:
                co_side = -1.0 if cond_side == "right" else 1.0
                co_ymid = (vert_top_y + vert_bottom_y) / 2.0
                co_cursor_x = vert_x + co_side * 16.0
                for co_sid in transition.substrates[1:]:
                    co_frag = _apply_abbrev_footprint(
                        _resolve_structure(
                            _get_ref(co_sid),
                            center_x=co_cursor_x,
                            center_y=co_ymid,
                            source_data=source_data,
                            reference_mol=reference_mol,
                        ),
                        scheme,
                    )
                    co_w = _bbox_width(co_frag.bbox)
                    co_cx = co_cursor_x + co_side * (co_w / 2.0 + 4.0)
                    _shift_atoms(co_frag.atoms, co_cx - co_frag.cx, co_ymid - co_frag.cy)
                    _refresh_bbox(co_frag)
                    co_xml, _, _ = _build_resolved_fragment(co_frag, ids)
                    xml_parts.append(co_xml)
                    if co_frag.ref.label:
                        cl_xml, _ = _build_label_element(co_frag.ref.label, co_frag.cx, co_frag.bbox[3] + 14.0, ids)
                        xml_parts.append(cl_xml)
                    co_cursor_x = (co_frag.bbox[0] - inter_gap) if co_side < 0 else (co_frag.bbox[2] + inter_gap)

            # Place the transition step's product below the vertical arrow.
            prod_ref = _get_ref(transition.products[0])
            prod_frag = _apply_abbrev_footprint(
                _resolve_structure(
                    prod_ref,
                    center_x=vert_x,
                    center_y=vert_bottom_y + 25.0,
                    source_data=source_data,
                    reference_mol=reference_mol,
                ),
                scheme,
            )
            prod_h = _bbox_height(prod_frag.bbox)
            target_cy = vert_bottom_y + frag_gap * 1.0 + prod_h / 2.0
            dx = vert_x - prod_frag.cx
            dy = target_cy - prod_frag.cy
            _shift_atoms(prod_frag.atoms, dx, dy)
            _refresh_bbox(prod_frag)

            frag_xml, _, frag_id = _build_resolved_fragment(prod_frag, ids)
            xml_parts.append(frag_xml)

            prod_bottom = prod_frag.bbox[3]
            if prod_frag.ref.label:
                lbl_y = prod_frag.bbox[3] + 14.0
                lbl_xml, _ = _build_label_element(
                    prod_frag.ref.label, prod_frag.cx, lbl_y, ids,
                )
                xml_parts.append(lbl_xml)
                prod_bottom = lbl_y + _DESCENT
            lowest_y = max(lowest_y, prod_bottom)

            last_product_frag_id = frag_id

            next_direction = "rtl" if direction == "ltr" else "ltr"
            if next_direction == "rtl":
                last_product_cursor_x = prod_frag.bbox[0] - inter_gap
            else:
                last_product_cursor_x = prod_frag.bbox[2] + inter_gap

            arrow_y = prod_frag.cy
        else:
            last_product_frag_id = None
            last_product_cursor_x = None

    return "\n".join(xml_parts), lowest_y


# ---------------------------------------------------------------------------
# Layout engine: divergent (one SM → multiple products on branch rows)
# ---------------------------------------------------------------------------

# Gap between the bottom of one branch row and the top of the next (halved
# between rows: branch rows have no run arrows, so they can sit closer).
_DIVERGENT_BRANCH_GAP = 2.5 * ACS_BOND_LENGTH
_LABEL_ROOM_ABOVE = 20.0  # a compound number under a structure above an arrow


def _layout_divergent(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """
    Layout a divergent scheme: one SM gives multiple products.

    Detects the shared substrate (appears in multiple steps) and renders it
    once on the left.  Each step is a row with its own horizontal arrow; the
    arrow tails share one column joined by a vertical line.

    Returns (inner_xml, lowest_y).
    """
    steps = scheme.steps
    if not steps:
        return "", 300.0

    # --- Identify shared substrate ---
    # Count how many steps each substrate ID appears in
    from collections import Counter
    sub_counts: Counter = Counter()
    for step in steps:
        for sid in step.substrates:
            sub_counts[sid] += 1

    # The shared substrate is the one appearing in the most steps
    shared_id = sub_counts.most_common(1)[0][0] if sub_counts else None

    # If no substrate appears more than once, just stack steps vertically
    if shared_id is None or sub_counts[shared_id] < 2:
        # Fall back to stacking as independent rows
        return _layout_divergent_stacked(scheme, ids, source_data,
                                        reference_mol=reference_mol)

    # Separate steps: those sharing the substrate vs others
    shared_steps = [s for s in steps if shared_id in s.substrates]
    other_steps = [s for s in steps if shared_id not in s.substrates]

    # --- Resolve shared substrate once ---
    def _get_ref(sid: str) -> StructureRef:
        if sid in scheme.structures:
            return scheme.structures[sid]
        return StructureRef(id=sid)

    bond_len = ACS_BOND_LENGTH
    frag_gap = bond_len * LAYOUT_FRAG_GAP_BONDS * scheme.gap_scale
    inter_gap = max(bond_len * LAYOUT_INTER_GAP_BONDS, LAYOUT_PLUS_GAP) * scheme.gap_scale
    min_arrow_len = MIN_ARROW_BONDS * bond_len

    start_x = 100.0
    arrow_y = 300.0

    sm_ref = _get_ref(shared_id)
    sm_frag = _resolve_structure(sm_ref, center_x=200.0, center_y=arrow_y,
                                 source_data=source_data,
                                 reference_mol=reference_mol)
    # Position SM at start
    sm_w = _bbox_width(sm_frag.bbox)
    cx_target = start_x + sm_w / 2.0
    dx = cx_target - sm_frag.cx
    dy = arrow_y - sm_frag.cy
    _shift_atoms(sm_frag.atoms, dx, dy)
    sm_frag.bbox = _fragment_bbox(sm_frag.atoms)
    sm_frag.cx, sm_frag.cy = _bbox_center(sm_frag.bbox)

    xml_parts: List[str] = []
    all_frag_ids: List[int] = []
    step_metadata: List[Dict] = []

    # Build SM fragment
    sm_xml, _, sm_frag_id = _build_resolved_fragment(sm_frag, ids)
    xml_parts.append(sm_xml)
    all_frag_ids.append(sm_frag_id)

    # SM label
    if sm_frag.ref.label:
        lbl_xml, _ = _build_label_element(
            sm_frag.ref.label, sm_frag.cx, sm_frag.bbox[3] + 14.0, ids)
        xml_parts.append(lbl_xml)

    sm_right_x = sm_frag.bbox[2]
    lowest_y = arrow_y + 60.0

    # Every branch is a row with its own horizontal arrow.  The arrows share one
    # tail column right of the starting material, joined by a vertical connector,
    # so each product reads as made from the starting material (a column of
    # stacked vertical arrows reads as a chain, 1 -> 3 -> 4).
    # A branch's other substrates (the co-substrate of a Michael addition, say) and
    # any reagent structures stand above its arrow, in one row over the text.  The
    # co-substrates are recorded as reactants of the step, the reagents above it.
    branches = []
    for step in shared_steps:
        above_text = [normalize_condition_text(t) for t in step.above_arrow.text] if step.above_arrow else []
        below_text = [normalize_condition_text(t) for t in step.below_arrow.text] if step.below_arrow else []
        if step.yield_:
            below_text.append(step.yield_)
        products = [_resolve_structure(_get_ref(sid), source_data=source_data,
                                       reference_mol=reference_mol)
                    for sid in step.products]
        over = [(_resolve_structure(_get_ref(sid), source_data=source_data,
                                    reference_mol=reference_mol), "reactant")
                for sid in step.substrates if sid != shared_id]
        if step.above_arrow:
            over += [(_resolve_structure(_get_ref(sid), source_data=source_data,
                                         reference_mol=reference_mol), "above")
                     for sid in step.above_arrow.structures]
        branches.append((step, above_text, below_text, products, over))

    def _over_width(over) -> float:
        if not over:
            return 0.0
        return sum(_bbox_width(f.bbox) for f, _ in over) + inter_gap * (len(over) - 1)

    def _over_height(over) -> float:
        return max((_bbox_height(f.bbox) + (_LABEL_ROOM_ABOVE if f.ref.label else 0.0)
                    for f, _ in over), default=0.0)

    content_w = max((max(_estimate_text_width(above), _estimate_text_width(below), _over_width(over), 0)
                     for _, above, below, _, over in branches), default=0)
    arrow_len = max(content_w + 10.0, min_arrow_len)
    tail_x = sm_right_x + frag_gap * 0.3
    head_x = tail_x + arrow_len
    arrow_mid_x = (tail_x + head_x) / 2.0
    tail_ys: List[float] = []
    previous_bottom: Optional[float] = None

    for step, above_text, below_text, products, over in branches:
        # Extent of the row above and below its arrow line.
        above_h = 0.0
        text_h = 0.0
        if above_text:
            text_h = (max(0, len(above_text) - 1) * _LINE_ADVANCE + _DESCENT + _CAP_HEIGHT)
            above_h = LAYOUT_BELOW_GAP + text_h
        # The structures above the arrow sit over the text (4 pt apart), or
        # LAYOUT_ABOVE_GAP over the arrow when there is no text.
        over_base = (LAYOUT_BELOW_GAP + text_h + 4.0) if above_text else LAYOUT_ABOVE_GAP
        if over:
            above_h = over_base + _over_height(over)
        below_h = 0.0
        if below_text:
            below_h = (LAYOUT_BELOW_GAP + _CAP_HEIGHT
                       + max(0, len(below_text) - 1) * _LINE_ADVANCE + _DESCENT)
        for frag in products:
            above_h = max(above_h, frag.cy - frag.bbox[1])
            # The compound label sits 14 pt below the structure.
            below_h = max(below_h, frag.bbox[3] - frag.cy + (14.0 + _DESCENT if frag.ref.label else 0.0))
        if previous_bottom is None:
            branch_y = arrow_y
        else:
            branch_y = previous_bottom + _DIVERGENT_BRANCH_GAP / 2.0 + above_h
        tail_ys.append(branch_y)

        step_meta: Dict[str, Any] = {
            "reactant_ids": [sm_frag_id],
            "product_ids": [],
            "arrow_id": 0,
            "above_ids": [],
            "below_ids": [],
        }
        arrow_xml, arrow_id = _build_arrow(
            tail_x, branch_y, head_x, branch_y, ids,
            dashed=(step.arrow_style == "dashed"),
            nogo=(step.arrow_style == "failed"),
            kind=_arrow_kind(step.arrow_style))
        xml_parts.append(arrow_xml)
        step_meta["arrow_id"] = arrow_id

        # Above-arrow text (p.y = baseline of the first line), its visual bottom
        # LAYOUT_BELOW_GAP above the arrow like the text below it.
        if above_text:
            text_below_baseline = max(0, len(above_text) - 1) * _LINE_ADVANCE + _DESCENT
            text_y = branch_y - LAYOUT_BELOW_GAP - text_below_baseline
            txt_xml, txt_id = _build_text_element(above_text, arrow_mid_x, text_y, ids,
                                                  use_formatting=True)
            xml_parts.append(txt_xml)
            step_meta["above_ids"].append(txt_id)
        if below_text:
            text_y = branch_y + LAYOUT_BELOW_GAP + _CAP_HEIGHT
            txt_xml, txt_id = _build_text_element(below_text, arrow_mid_x, text_y, ids)
            xml_parts.append(txt_xml)
            step_meta["below_ids"].append(txt_id)

        over_x = arrow_mid_x - _over_width(over) / 2.0
        for frag, role in over:
            fw, fh = _bbox_width(frag.bbox), _bbox_height(frag.bbox)
            label_h = _LABEL_ROOM_ABOVE if frag.ref.label else 0.0
            _shift_atoms(frag.atoms, over_x + fw / 2.0 - frag.cx,
                         branch_y - over_base - label_h - fh / 2.0 - frag.cy)
            frag.bbox = _fragment_bbox(frag.atoms)
            frag.cx, frag.cy = _bbox_center(frag.bbox)
            ofrag_xml, _, ofrag_id = _build_resolved_fragment(frag, ids)
            xml_parts.append(ofrag_xml)
            all_frag_ids.append(ofrag_id)
            step_meta["reactant_ids" if role == "reactant" else "above_ids"].append(ofrag_id)
            if frag.ref.label:
                lbl_xml, _ = _build_label_element(frag.ref.label, frag.cx, frag.bbox[3] + 14.0, ids)
                xml_parts.append(lbl_xml)
            over_x += fw + inter_gap

        cursor_x = head_x + frag_gap * 1.0
        for prod_frag in products:
            pw = _bbox_width(prod_frag.bbox)
            _shift_atoms(prod_frag.atoms, cursor_x + pw / 2.0 - prod_frag.cx, branch_y - prod_frag.cy)
            prod_frag.bbox = _fragment_bbox(prod_frag.atoms)
            prod_frag.cx, prod_frag.cy = _bbox_center(prod_frag.bbox)
            pfrag_xml, _, pfrag_id = _build_resolved_fragment(prod_frag, ids)
            xml_parts.append(pfrag_xml)
            step_meta["product_ids"].append(pfrag_id)
            all_frag_ids.append(pfrag_id)
            if prod_frag.ref.label:
                lbl_xml, _ = _build_label_element(
                    prod_frag.ref.label, prod_frag.cx, prod_frag.bbox[3] + 14.0, ids)
                xml_parts.append(lbl_xml)
            cursor_x = prod_frag.bbox[2] + inter_gap

        previous_bottom = branch_y + below_h
        lowest_y = max(lowest_y, previous_bottom)
        step_metadata.append(step_meta)

    if len(tail_ys) > 1:
        line_id, line_z = ids.next(), ids.next()
        xml_parts.append(
            f'<graphic id="{line_id}" Z="{line_z}" GraphicType="Line" '
            f'BoundingBox="{tail_x:.2f} {tail_ys[0]:.2f} {tail_x:.2f} {tail_ys[-1]:.2f}"/>')

    # Steps that do not start from the shared substrate are drawn as their own
    # rows underneath, rather than dropped.
    previous_bottom = _drawn_extent("\n".join(xml_parts))[1]
    for step in other_steps:
        row_scheme = SchemeDescriptor(structures=scheme.structures, steps=[step],
                                      layout="linear", gap_scale=scheme.gap_scale)

        def row_layout(at_y, row_ids, row_scheme=row_scheme):
            return _layout_linear(row_scheme, row_ids, source_data=source_data,
                                  reference_mol=reference_mol, arrow_y=at_y)

        row_y = _next_arrow_y(row_layout, arrow_y, previous_bottom, _DIVERGENT_BRANCH_GAP)
        row_xml, row_lowest = row_layout(row_y, ids)
        xml_parts.append(row_xml)
        previous_bottom = _drawn_extent(row_xml)[1]
        lowest_y = max(lowest_y, row_lowest, previous_bottom)

    # --- Build <scheme> ---
    scheme_id = ids.next()
    scheme_parts = [f'<scheme id="{scheme_id}">']
    for meta in step_metadata:
        step_id = ids.next()
        attrs = [f'id="{step_id}"']
        if meta["reactant_ids"]:
            attrs.append(f'ReactionStepReactants="{" ".join(str(x) for x in meta["reactant_ids"])}"')
        if meta["product_ids"]:
            attrs.append(f'ReactionStepProducts="{" ".join(str(x) for x in meta["product_ids"])}"')
        attrs.append(f'ReactionStepArrows="{meta["arrow_id"]}"')
        if meta["above_ids"]:
            attrs.append(f'ReactionStepObjectsAboveArrow="{" ".join(str(x) for x in meta["above_ids"])}"')
        if meta["below_ids"]:
            attrs.append(f'ReactionStepObjectsBelowArrow="{" ".join(str(x) for x in meta["below_ids"])}"')
        scheme_parts.append(f'<step {" ".join(attrs)}/>')
    scheme_parts.append('</scheme>')
    xml_parts.append("\n".join(scheme_parts))

    return "\n".join(xml_parts), lowest_y


_FAN_DIRECTIONS = ("left", "right", "down", "up")


def _layout_fan(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """One starting material in the middle, an arrow leaving it for each product: left, right,
    then down and up (BJOC 22-103 figure 1 panel c). Each branch keeps its conditions, and its
    co-substrates stand over its arrow (beside a vertical one) and count as reactants.

    Routes that are not one starting material with two to four products, that have steps not
    starting from it, or that would be wider than ``max_row_width``, are drawn by the divergent
    layout instead.
    """
    from collections import Counter

    steps = scheme.steps
    counts = Counter(sid for step in steps for sid in step.substrates)
    shared_id = counts.most_common(1)[0][0] if counts else None
    shared = [s for s in steps if shared_id in s.substrates]
    if shared_id is None or not 2 <= len(shared) <= len(_FAN_DIRECTIONS) or len(shared) != len(steps):
        scheme.drawn_layout = "divergent"
        return _layout_divergent(scheme, ids, source_data=source_data, reference_mol=reference_mol)

    def get_ref(sid: str) -> StructureRef:
        return scheme.structures.get(sid) or StructureRef(id=sid)

    def resolve(sid: str) -> _ResolvedFragment:
        return _resolve_structure(get_ref(sid), source_data=source_data, reference_mol=reference_mol)

    bond_len = ACS_BOND_LENGTH
    frag_gap = bond_len * LAYOUT_FRAG_GAP_BONDS * scheme.gap_scale
    inter_gap = max(bond_len * LAYOUT_INTER_GAP_BONDS, LAYOUT_PLUS_GAP) * scheme.gap_scale
    min_arrow_len = MIN_ARROW_BONDS * bond_len
    label_room = 14.0 + _DESCENT

    branches = []
    for step, direction in zip(shared, _FAN_DIRECTIONS):
        above = [normalize_condition_text(t) for t in step.above_arrow.text] if step.above_arrow else []
        below = [normalize_condition_text(t) for t in step.below_arrow.text] if step.below_arrow else []
        if step.yield_:
            below.append(step.yield_)
        over = [(resolve(sid), "reactant") for sid in step.substrates if sid != shared_id]
        if step.above_arrow:
            over += [(resolve(sid), "above") for sid in step.above_arrow.structures]
        products = [resolve(sid) for sid in step.products]
        over_w = sum(_bbox_width(f.bbox) for f, _ in over) + inter_gap * max(0, len(over) - 1)
        if direction in ("left", "right"):
            length = max(_estimate_text_width(above) + 10.0, _estimate_text_width(below) + 10.0,
                         over_w + 10.0, min_arrow_len)
        else:
            lines = len(above) + len(below)
            length = max(min_arrow_len, lines * _LINE_ADVANCE + 10.0)
        branches.append({"step": step, "dir": direction, "above": above, "below": below, "over": over,
                         "products": products, "len": length, "over_w": over_w})

    sm = resolve(shared_id)
    sm_w, sm_h = _bbox_width(sm.bbox), _bbox_height(sm.bbox)

    def reach(branch) -> float:
        """How far a branch reaches from the starting material's edge along its direction."""
        prods = branch["products"]
        if branch["dir"] in ("left", "right"):
            size = sum(_bbox_width(f.bbox) for f in prods) + inter_gap * max(0, len(prods) - 1)
        else:
            size = max((_bbox_height(f.bbox) + (label_room if f.ref.label else 0.0) for f in prods), default=0.0)
        return frag_gap * 1.3 + branch["len"] + size

    left = max((reach(b) for b in branches if b["dir"] == "left"), default=0.0)
    right = max((reach(b) for b in branches if b["dir"] == "right"), default=0.0)
    if scheme.max_row_width and left + sm_w + right > scheme.max_row_width:
        # Wider than the row budget: the stacked divergent layout fits where the fan does not.
        scheme.drawn_layout = "divergent"
        return _layout_divergent(scheme, ids, source_data=source_data, reference_mol=reference_mol)
    up = max((reach(b) for b in branches if b["dir"] == "up"), default=0.0)
    over_tall = max((_bbox_height(f.bbox) + 40.0 for b in branches if b["dir"] in ("left", "right")
                     for f, _ in b["over"]), default=0.0)
    cx = 80.0 + left + sm_w / 2.0
    cy = 120.0 + max(up, over_tall) + sm_h / 2.0
    _shift_atoms(sm.atoms, cx - sm.cx, cy - sm.cy)
    sm.bbox = _fragment_bbox(sm.atoms)
    sm.cx, sm.cy = _bbox_center(sm.bbox)

    xml_parts: List[str] = []
    sm_xml, _, sm_id = _build_resolved_fragment(sm, ids)
    xml_parts.append(sm_xml)
    sm_bottom = sm.bbox[3]
    if sm.ref.label:
        lbl_xml, _ = _build_label_element(sm.ref.label, sm.cx, sm.bbox[3] + 14.0, ids)
        xml_parts.append(lbl_xml)
        sm_bottom = sm.bbox[3] + label_room
    lowest_y = sm_bottom

    def place(frag, x, y, meta_key, meta):
        _shift_atoms(frag.atoms, x - frag.cx, y - frag.cy)
        frag.bbox = _fragment_bbox(frag.atoms)
        frag.cx, frag.cy = _bbox_center(frag.bbox)
        fxml, _, fid = _build_resolved_fragment(frag, ids)
        xml_parts.append(fxml)
        meta[meta_key].append(fid)
        bottom = frag.bbox[3]
        if frag.ref.label:
            lxml, _ = _build_label_element(frag.ref.label, frag.cx, frag.bbox[3] + 14.0, ids)
            xml_parts.append(lxml)
            bottom += label_room
        return bottom

    metadata: List[Dict[str, Any]] = []
    for b in branches:
        meta: Dict[str, Any] = {"reactant_ids": [sm_id], "product_ids": [], "arrow_id": 0,
                                "above_ids": [], "below_ids": []}
        step = b["step"]
        if b["dir"] in ("left", "right"):
            sign = -1.0 if b["dir"] == "left" else 1.0
            y = sm.cy
            tail = (sm.bbox[0] - frag_gap * 0.3) if sign < 0 else (sm.bbox[2] + frag_gap * 0.3)
            head = tail + sign * b["len"]
            tail_xy, head_xy = (tail, y), (head, y)
            mid = (tail + head) / 2.0
            text_h = 0.0
            if b["above"]:
                text_h = max(0, len(b["above"]) - 1) * _LINE_ADVANCE + _DESCENT + _CAP_HEIGHT
                txt, tid = _build_text_element(b["above"], mid, y - LAYOUT_BELOW_GAP - (text_h - _CAP_HEIGHT), ids,
                                               use_formatting=True)
                xml_parts.append(txt)
                meta["above_ids"].append(tid)
            if b["below"]:
                txt, tid = _build_text_element(b["below"], mid, y + LAYOUT_BELOW_GAP + _CAP_HEIGHT, ids)
                xml_parts.append(txt)
                meta["below_ids"].append(tid)
                lowest_y = max(lowest_y, y + LAYOUT_BELOW_GAP + _CAP_HEIGHT
                               + (len(b["below"]) - 1) * _LINE_ADVANCE + _DESCENT)
            base = (LAYOUT_BELOW_GAP + text_h + 4.0) if b["above"] else LAYOUT_ABOVE_GAP
            ox = mid - b["over_w"] / 2.0
            for frag, role in b["over"]:
                fw, fh = _bbox_width(frag.bbox), _bbox_height(frag.bbox)
                lift = _LABEL_ROOM_ABOVE if frag.ref.label else 0.0
                place(frag, ox + fw / 2.0, y - base - lift - fh / 2.0,
                      "reactant_ids" if role == "reactant" else "above_ids", meta)
                ox += fw + inter_gap
            cursor = head + sign * frag_gap
            for frag in b["products"]:
                fw = _bbox_width(frag.bbox)
                lowest_y = max(lowest_y, place(frag, cursor + sign * fw / 2.0, y, "product_ids", meta))
                cursor += sign * (fw + inter_gap)
        else:
            sign = 1.0 if b["dir"] == "down" else -1.0
            x = sm.cx
            tail = (sm_bottom + frag_gap * 0.3) if sign > 0 else (sm.bbox[1] - frag_gap * 0.3)
            head = tail + sign * b["len"]
            tail_xy, head_xy = (x, tail), (x, head)
            mid = (tail + head) / 2.0
            lines = b["above"] + b["below"]
            if lines:
                block = (len(lines) - 1) * _LINE_ADVANCE + _CAP_HEIGHT + _DESCENT
                txt, tid = _build_text_element(lines, x + 6.0, mid - block / 2.0 + _CAP_HEIGHT, ids,
                                               justification="Left", use_formatting=True)
                xml_parts.append(txt)
                meta["above_ids"].append(tid)
            ox = x - 8.0
            for frag, role in b["over"]:
                fw = _bbox_width(frag.bbox)
                place(frag, ox - fw / 2.0, mid, "reactant_ids" if role == "reactant" else "above_ids", meta)
                ox -= fw + inter_gap
            for frag in b["products"]:
                fh = _bbox_height(frag.bbox)
                if sign > 0:
                    y = head + frag_gap + fh / 2.0
                else:
                    y = head - frag_gap - (label_room if frag.ref.label else 0.0) - fh / 2.0
                lowest_y = max(lowest_y, place(frag, x, y, "product_ids", meta))
        arrow_xml, arrow_id = _build_arrow(tail_xy[0], tail_xy[1], head_xy[0], head_xy[1], ids,
                                           dashed=(step.arrow_style == "dashed"),
                                           nogo=(step.arrow_style == "failed"),
                                           kind=_arrow_kind(step.arrow_style))
        xml_parts.append(arrow_xml)
        meta["arrow_id"] = arrow_id
        lowest_y = max(lowest_y, head_xy[1])
        metadata.append(meta)

    scheme_parts = [f'<scheme id="{ids.next()}">']
    for meta in metadata:
        attrs = [f'id="{ids.next()}"',
                 f'ReactionStepReactants="{" ".join(str(x) for x in meta["reactant_ids"])}"',
                 f'ReactionStepProducts="{" ".join(str(x) for x in meta["product_ids"])}"',
                 f'ReactionStepArrows="{meta["arrow_id"]}"']
        if meta["above_ids"]:
            attrs.append(f'ReactionStepObjectsAboveArrow="{" ".join(str(x) for x in meta["above_ids"])}"')
        if meta["below_ids"]:
            attrs.append(f'ReactionStepObjectsBelowArrow="{" ".join(str(x) for x in meta["below_ids"])}"')
        scheme_parts.append(f'<step {" ".join(attrs)}/>')
    scheme_parts.append('</scheme>')
    xml_parts.append("\n".join(scheme_parts))
    return "\n".join(xml_parts), lowest_y


def _layout_radial(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """Hub-and-spoke derivatization layout (2x2 / 2x3 synthetic applications panel).

    One central hub compound (optionally framed in a circular backdrop) branches via smooth
    90-degree elbow-curved arrows to 2-6 derivatized products arranged symmetrically in left
    and right columns. Products are MCS-aligned to the oriented hub scaffold and positioned
    using post-abbreviation visible bounding boxes.
    """
    from collections import Counter
    from ..mcp_runtime import figure_mechanism as FM

    steps = scheme.steps
    counts = Counter(sid for step in steps for sid in step.substrates)
    shared_id = counts.most_common(1)[0][0] if counts else None
    shared = [s for s in steps if shared_id in s.substrates]
    if shared_id is None or not 2 <= len(shared) <= 6 or len(shared) != len(steps):
        scheme.drawn_layout = "divergent"
        return _layout_divergent(scheme, ids, source_data=source_data, reference_mol=reference_mol)

    def get_ref(sid: str) -> StructureRef:
        return scheme.structures.get(sid) or StructureRef(id=sid)

    def _vis_footprint(frag: ResolvedFragment, sid: str) -> ResolvedFragment:
        groups = (scheme.abbreviate_map or {}).get(sid)
        if groups and frag.ref.smiles:
            FM._init_visible_footprint(frag, frag.ref.smiles, groups)
        return frag

    # Resolve central hub FIRST (independent of any last-product reference_mol, keeping its
    # requested orientation) and build an RDKit 2D template from its oriented coordinates so
    # every product inherits the exact same scaffold orientation.
    sm = _vis_footprint(
        _resolve_structure(get_ref(shared_id), source_data=source_data, reference_mol=None),
        shared_id,
    )
    hub_ref_mol = reference_mol
    if sm.ref.smiles and sm.atoms:
        try:
            from rdkit import Chem
            from rdkit.Geometry import Point3D

            rm = Chem.MolFromSmiles(sm.ref.smiles)
            if rm is not None and rm.GetNumAtoms() == len(sm.atoms):
                conf = Chem.Conformer(rm.GetNumAtoms())
                scale_to_rd = 1.5 / ACS_BOND_LENGTH
                for idx, atom in enumerate(sm.atoms):
                    conf.SetAtomPosition(
                        idx,
                        Point3D(atom["x"] * scale_to_rd, -atom["y"] * scale_to_rd, 0.0),
                    )
                rm.AddConformer(conf, assignId=True)
                hub_ref_mol = rm
        except Exception:
            pass

    def resolve_prod(sid: str) -> ResolvedFragment:
        frag = _resolve_structure(get_ref(sid), source_data=source_data, reference_mol=hub_ref_mol)
        return _vis_footprint(frag, sid)

    bond_len = ACS_BOND_LENGTH
    frag_gap = bond_len * LAYOUT_FRAG_GAP_BONDS * scheme.gap_scale
    inter_gap = max(bond_len * LAYOUT_INTER_GAP_BONDS, LAYOUT_PLUS_GAP) * scheme.gap_scale
    label_room = 14.0 + _DESCENT

    # Assign branches into left (even index: 0, 2, 4) and right (odd index: 1, 3, 5) columns.
    branches: List[Dict[str, Any]] = []
    for idx, step in enumerate(shared):
        side = "left" if idx % 2 == 0 else "right"
        row_idx = idx // 2
        above = [normalize_condition_text(t) for t in step.above_arrow.text] if step.above_arrow else []
        below = [normalize_condition_text(t) for t in step.below_arrow.text] if step.below_arrow else []
        if step.yield_ and not scheme.has_condition_pill:
            below.append(step.yield_)
        prods = [resolve_prod(sid) for sid in step.products]
        prod_w = sum(_bbox_width(f.bbox) for f in prods) + inter_gap * max(0, len(prods) - 1)
        prod_h = max((_bbox_height(f.bbox) for f in prods), default=30.0)
        has_lbl = any(f.ref.label for f in prods)
        cond_lines = above if above else below
        cond_w = max(_estimate_text_width(cond_lines), 58.0 if scheme.has_condition_pill else 40.0)
        branches.append({
            "step": step,
            "side": side,
            "row": row_idx,
            "above": above,
            "below": below,
            "cond_lines": cond_lines,
            "cond_w": cond_w,
            "products": prods,
            "prod_w": prod_w,
            "prod_h": prod_h,
            "has_lbl": has_lbl,
        })

    n_rows = max(b["row"] for b in branches) + 1
    sm_w, sm_h = _bbox_width(sm.bbox), _bbox_height(sm.bbox)
    sm_total_h = sm_h + (label_room if sm.ref.label else 0.0)
    if scheme.hub_box_shape == "circle":
        # Tight true circumradius over visible atoms + label (matching apply_species_boxes +5.5 pt)
        vis_idx = getattr(sm, "_vis_atoms", None) or list(range(len(sm.atoms)))
        vis_pts = [(sm.atoms[i]["x"], sm.atoms[i]["y"]) for i in vis_idx]
        lbl_off = 12.0
        if sm.ref.label:
            vis_pts.append((sm.cx, sm.bbox[3] + lbl_off + 2.0))
        vcx = (sm.bbox[0] + sm.bbox[2]) / 2.0
        vcy = (sm.bbox[1] + sm.bbox[3] + ((lbl_off + 2.0) if sm.ref.label else 0.0)) / 2.0
        hub_r = max((math.hypot(px - vcx, py - vcy) for px, py in vis_pts), default=36.0) + 5.5
    else:
        lbl_off = 14.0
        hub_r = max(sm_w, sm_total_h) / 2.0 + 10.0

    left_col_w = max((b["prod_w"] for b in branches if b["side"] == "left"), default=40.0)
    right_col_w = max((b["prod_w"] for b in branches if b["side"] == "right"), default=40.0)
    max_cond_w = max((b["cond_w"] for b in branches), default=58.0)
    max_prod_h = max((b["prod_h"] for b in branches), default=40.0)

    r_elb = 10.0
    stem_dx = 13.0
    pill_margin = 24.0 if scheme.has_condition_pill else 16.0
    h_shaft_len = max(max_cond_w + pill_margin, hub_r - stem_dx - r_elb + 54.0, 72.0)

    # Compute symmetric horizontal layout around hub center cx
    left_head_x = 80.0 + left_col_w + frag_gap
    elbow_left_x = left_head_x + h_shaft_len
    cx = elbow_left_x + r_elb + stem_dx
    elbow_right_x = cx + stem_dx + r_elb
    right_head_x = elbow_right_x + h_shaft_len
    left_col_cx = 80.0 + left_col_w / 2.0
    right_col_cx = right_head_x + frag_gap + right_col_w / 2.0

    # Vertical row centers around hub center cy (compact Nature Comm ~1.75:1 landscape proportion)
    pill_top_room = 36.0 if scheme.has_condition_pill else 22.0
    rim_dy = math.sqrt(max(hub_r * hub_r - stem_dx * stem_dx, 16.0))
    if n_rows == 1:
        cy = 110.0 + max(hub_r, max_prod_h / 2.0) + pill_top_room
        row_ys = [cy]
    elif n_rows == 2:
        row_half_sep = max(rim_dy + r_elb - 2.5, max_prod_h * 0.50 + 6.0)
        top_need = max(max_prod_h / 2.0, pill_top_room + 8.0)
        cy = 96.0 + row_half_sep + top_need
        row_ys = [cy - row_half_sep, cy + row_half_sep]
    else:
        row_sep = max(max_prod_h + label_room + 26.0, hub_r * 1.10)
        cy = 96.0 + row_sep + max(max_prod_h / 2.0, pill_top_room + 8.0)
        row_ys = [cy - row_sep, cy, cy + row_sep]

    # Place central hub so apply_species_boxes circular backdrop center (bcy = sm.cy + (lbl_off + 2)/2) equals cy exactly
    sm_cy_target = (cy - (lbl_off + 2.0) / 2.0) if (sm.ref.label and scheme.hub_box_shape == "circle") else cy
    _shift_atoms(sm.atoms, cx - sm.cx, sm_cy_target - sm.cy)
    FM._recompute_bbox(sm)

    xml_parts: List[str] = []
    sm_xml, _, sm_id = _build_resolved_fragment(sm, ids)
    xml_parts.append(sm_xml)
    lowest_y = sm.bbox[3]
    if sm.ref.label:
        lbl_xml, _ = _build_label_element(sm.ref.label, sm.cx, sm.bbox[3] + lbl_off, ids)
        xml_parts.append(lbl_xml)
        lowest_y = max(lowest_y, sm.bbox[3] + label_room)

    def _elbow_arc(acx: float, acy: float, r: float, p_tail: Tuple[float, float], p_head: Tuple[float, float]) -> str:
        xs = [p_tail[0], p_head[0]]
        ys = [p_tail[1], p_head[1]]
        return (
            f'<arrow id="{ids.next()}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
            f'Z="{ids.next()}" FillType="None" LineWidth="{ACS_LINE_WIDTH}" '
            f'ArrowheadHead="None" ArrowheadTail="None" AngularSize="90.00" '
            f'Head3D="{p_head[0]:.2f} {p_head[1]:.2f} 0" Tail3D="{p_tail[0]:.2f} {p_tail[1]:.2f} 0" '
            f'Center3D="{acx:.2f} {acy:.2f} 0" MajorAxisEnd3D="{acx + r:.2f} {acy:.2f} 0" '
            f'MinorAxisEnd3D="{acx:.2f} {acy - r:.2f} 0"/>'
        )

    def _stem_line(x1: float, y1: float, x2: float, y2: float) -> str:
        return (
            f'<arrow id="{ids.next()}" BoundingBox="{min(x1, x2):.2f} {min(y1, y2):.2f} {max(x1, x2):.2f} {max(y1, y2):.2f}" '
            f'Z="{ids.next()}" FillType="None" LineWidth="{ACS_LINE_WIDTH}" '
            f'ArrowheadHead="None" ArrowheadTail="None" '
            f'Head3D="{x2:.2f} {y2:.2f} 0" Tail3D="{x1:.2f} {y1:.2f} 0"/>'
        )

    metadata: List[Dict[str, Any]] = []
    pill_v_gap = 15.0 if scheme.has_condition_pill else LAYOUT_BELOW_GAP
    for b in branches:
        step = b["step"]
        meta: Dict[str, Any] = {"reactant_ids": [sm_id], "product_ids": [], "arrow_id": 0,
                                "above_ids": [], "below_ids": []}
        sign = -1.0 if b["side"] == "left" else 1.0
        ry = row_ys[b["row"]]
        head_x = left_head_x if sign < 0 else right_head_x
        col_cx = left_col_cx if sign < 0 else right_col_cx

        # Determine branch vertical position relative to hub center (top, middle, bottom)
        if abs(ry - cy) < 1.0:
            # Middle horizontal row: straight arrow from hub rim
            tail_x = cx + sign * (hub_r + 2.0)
            arrow_xml, arrow_id = _build_arrow(tail_x, ry, head_x, ry, ids,
                                               dashed=(step.arrow_style == "dashed"),
                                               nogo=(step.arrow_style == "failed"),
                                               kind=_arrow_kind(step.arrow_style))
            xml_parts.append(arrow_xml)
            mid_x = (tail_x + head_x) / 2.0
            cond_above = True
        else:
            v_sign = -1.0 if ry < cy else 1.0
            stem_x = cx + sign * stem_dx
            elbow_x = elbow_left_x if sign < 0 else elbow_right_x
            # Rim y of hub circle at stem_x
            rim_dy = math.sqrt(max(hub_r * hub_r - stem_dx * stem_dx, 16.0))
            y_rim = cy + v_sign * (rim_dy - 1.0)
            y_arc_v = ry - v_sign * r_elb
            # Optional straight vertical stem from hub circle rim to elbow start
            if (v_sign < 0 and y_rim > y_arc_v + 0.5) or (v_sign > 0 and y_rim < y_arc_v - 0.5):
                xml_parts.append(_stem_line(stem_x, y_rim, stem_x, y_arc_v))
            # Exact 90-degree smooth elbow quarter-circle (ChemDraw arcs run Tail3D anticlockwise to Head3D)
            acx, acy = elbow_x, y_arc_v
            p_vert = (stem_x, y_arc_v)
            p_horiz = (elbow_x, ry)
            if (sign < 0 and v_sign < 0) or (sign > 0 and v_sign > 0):
                # Top-left (East->North) and Bottom-right (West->South) are anticlockwise on screen
                xml_parts.append(_elbow_arc(acx, acy, r_elb, p_vert, p_horiz))
            else:
                # Top-right (North->West) and Bottom-left (South->East) anticlockwise
                xml_parts.append(_elbow_arc(acx, acy, r_elb, p_horiz, p_vert))
            # Horizontal arrow shaft with full arrowhead into the product
            arrow_xml, arrow_id = _build_arrow(elbow_x, ry, head_x, ry, ids,
                                               dashed=(step.arrow_style == "dashed"),
                                               nogo=(step.arrow_style == "failed"),
                                               kind=_arrow_kind(step.arrow_style))
            xml_parts.append(arrow_xml)
            mid_x = (elbow_x + head_x) / 2.0
            cond_above = (v_sign < 0)

        meta["arrow_id"] = arrow_id

        # Place condition text (symmetric gap from arrow shaft to pill edge above & below)
        lines = b["cond_lines"]
        if lines:
            if cond_above:
                if scheme.has_condition_pill:
                    # apply_condition_pills sets pill_bot = ty + (n-1)*_LINE_ADVANCE + 2.5 + 6.0
                    ty = ry - pill_v_gap - (len(lines) - 1) * _LINE_ADVANCE - 2.5
                else:
                    text_h = max(0, len(lines) - 1) * _LINE_ADVANCE + _DESCENT
                    ty = ry - pill_v_gap - text_h
                txt, tid = _build_text_element(lines, mid_x, ty, ids, use_formatting=True)
                xml_parts.append(txt)
                meta["above_ids"].append(tid)
            else:
                if scheme.has_condition_pill:
                    # apply_condition_pills sets pill_top = ty - 7.5 - 6.0 -> gap = pill_v_gap - 6.0
                    ty = ry + pill_v_gap + 7.5
                else:
                    ty = ry + pill_v_gap + _CAP_HEIGHT
                txt, tid = _build_text_element(lines, mid_x, ty, ids, use_formatting=True)
                xml_parts.append(txt)
                meta["below_ids"].append(tid)
                lowest_y = max(lowest_y, ty + max(0, len(lines) - 1) * _LINE_ADVANCE + _DESCENT + 8.0)

        # Place product(s) centered cleanly in left or right column at row y
        prods = b["products"]
        if len(prods) == 1:
            frag = prods[0]
            _shift_atoms(frag.atoms, col_cx - frag.cx, ry - frag.cy)
            FM._recompute_bbox(frag)
            fxml, _, fid = _build_resolved_fragment(frag, ids)
            xml_parts.append(fxml)
            meta["product_ids"].append(fid)
            lowest_y = max(lowest_y, frag.bbox[3])
            if frag.ref.label:
                lxml, _ = _build_label_element(frag.ref.label, frag.cx, frag.bbox[3] + 14.0, ids)
                xml_parts.append(lxml)
                lowest_y = max(lowest_y, frag.bbox[3] + label_room)
        else:
            cursor = col_cx - b["prod_w"] / 2.0
            for idx_p, frag in enumerate(prods):
                if idx_p:
                    pxml, _ = _build_text_element(["+"], cursor - inter_gap / 2.0, ry + 3.5, ids)
                    xml_parts.append(pxml)
                fw = _bbox_width(frag.bbox)
                _shift_atoms(frag.atoms, cursor + fw / 2.0 - frag.cx, ry - frag.cy)
                FM._recompute_bbox(frag)
                fxml, _, fid = _build_resolved_fragment(frag, ids)
                xml_parts.append(fxml)
                meta["product_ids"].append(fid)
                lowest_y = max(lowest_y, frag.bbox[3])
                if frag.ref.label:
                    lxml, _ = _build_label_element(frag.ref.label, frag.cx, frag.bbox[3] + 14.0, ids)
                    xml_parts.append(lxml)
                    lowest_y = max(lowest_y, frag.bbox[3] + label_room)
                cursor += fw + inter_gap
        metadata.append(meta)

    scheme_parts = [f'<scheme id="{ids.next()}">']
    for meta in metadata:
        attrs = [f'id="{ids.next()}"',
                 f'ReactionStepReactants="{" ".join(str(x) for x in meta["reactant_ids"])}"',
                 f'ReactionStepProducts="{" ".join(str(x) for x in meta["product_ids"])}"',
                 f'ReactionStepArrows="{meta["arrow_id"]}"']
        if meta["above_ids"]:
            attrs.append(f'ReactionStepObjectsAboveArrow="{" ".join(str(x) for x in meta["above_ids"])}"')
        if meta["below_ids"]:
            attrs.append(f'ReactionStepObjectsBelowArrow="{" ".join(str(x) for x in meta["below_ids"])}"')
        scheme_parts.append(f'<step {" ".join(attrs)}/>')
    scheme_parts.append('</scheme>')
    xml_parts.append("\n".join(scheme_parts))
    return "\n".join(xml_parts), lowest_y


def _layout_divergent_stacked(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """Fallback: stack divergent steps vertically when no shared substrate."""
    xml_parts: List[str] = []
    arrow_y = 300.0
    lowest_y = arrow_y

    for step in scheme.steps:
        sub_scheme = SchemeDescriptor(
            structures=scheme.structures,
            steps=[step],
            layout="linear",
        )
        row_xml, row_lowest = _layout_linear(sub_scheme, ids, arrow_y=arrow_y,
                                             source_data=source_data,
                                             reference_mol=reference_mol)
        xml_parts.append(row_xml)
        lowest_y = row_lowest
        arrow_y = row_lowest + _DIVERGENT_BRANCH_GAP

    return "\n".join(xml_parts), lowest_y


# ---------------------------------------------------------------------------
# Layout engine: stacked-rows (multiple independent sub-schemes)
# ---------------------------------------------------------------------------

SECTION_GAP = 3.0 * ACS_BOND_LENGTH  # white space between independent sections
SECTION_LABEL_X = 40.0               # left margin for section labels


def _layout_stacked_rows(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
    section_gap: float = SECTION_GAP,
) -> Tuple[str, float]:
    """
    Layout multiple independent sub-schemes stacked vertically.

    Each section is rendered as its own row (linear or sequential).
    Section labels like "(i)", "(ii)" are placed at the left margin.

    Returns (inner_xml, lowest_y).
    """
    sections = scheme.sections
    if not sections:
        # Fall back to linear if no sections defined
        return _layout_linear(scheme, ids, source_data=source_data,
                              reference_mol=reference_mol)

    # --- Partition run_arrows by section ---
    # Global step numbers are 1-indexed across all sections.  Build a map
    # from global step number → (section_index, local_step_number).
    global_step = 1
    sec_run_arrows: Dict[int, List[StepRunArrows]] = {}
    for sec_idx, sec in enumerate(sections):
        for local_step in range(1, len(sec.steps) + 1):
            # Map this global step to this section
            for sra in scheme.run_arrows:
                if sra.step == global_step:
                    sec_run_arrows.setdefault(sec_idx, []).append(
                        StepRunArrows(step=local_step, runs=sra.runs))
            global_step += 1

    xml_parts: List[str] = []
    arrow_y = 300.0
    lowest_y = arrow_y
    previous_bottom: Optional[float] = None
    # Content starts to the right of section labels
    content_start_x = 100.0

    for sec_idx, sec in enumerate(sections):
        # --- Render this section's steps ---
        # Create a temporary sub-scheme sharing the structure definitions
        sub_scheme = SchemeDescriptor(
            structures=scheme.structures,
            steps=sec.steps,
            layout=sec.layout or "linear",
            wrap=scheme.wrap,
            gap_scale=scheme.gap_scale,
            substrate_layout=scheme.substrate_layout,
            abbreviate_map=scheme.abbreviate_map,
            has_condition_pill=scheme.has_condition_pill,
        )
        sec_ref_mol = _product_mol_for_steps(
            sec.steps, scheme.structures, source_data,
        )
        if sec_ref_mol is None:
            sec_ref_mol = reference_mol  # fallback to global
        section_ra = sec_run_arrows.get(sec_idx, [])

        # A section wider than the budget wraps like a sequential scheme; run
        # arrows are numbered within the section, so they keep it on one row.
        section_rows = [sec.steps]
        if scheme.max_row_width and len(sec.steps) > 1 and not section_ra:
            per_row = _auto_steps_per_row(
                sub_scheme, scheme.max_row_width, source_data, sec_ref_mol)
            section_rows = _split_into_rows(sec.steps, per_row)

        def layout(at_y: float, row_ids: _IDGen, row_steps=None, sub_scheme=sub_scheme,
                   section_ra=section_ra, sec_ref_mol=sec_ref_mol):
            return _layout_steps_row(
                sub_scheme, row_steps, row_ids,
                start_x=content_start_x, arrow_y=at_y,
                source_data=source_data,
                run_arrows=section_ra,
                reference_mol=sec_ref_mol,
            )

        arrow_y = _next_arrow_y(partial(layout, row_steps=section_rows[0]), arrow_y,
                                previous_bottom, section_gap)

        # --- Section label ---
        if sec.label:
            # Place label at the left margin, vertically centered on arrow_y
            # Baseline is below center, so use arrow_y + small offset
            label_xml, _ = _build_text_element(
                [sec.label], SECTION_LABEL_X, arrow_y + 4.0, ids,
                justification="Left", use_formatting=False,
            )
            xml_parts.append(label_xml)

        for row_index, row_steps in enumerate(section_rows):
            if row_index:
                arrow_y = _next_arrow_y(partial(layout, row_steps=row_steps), arrow_y,
                                        previous_bottom, LAYOUT_ROW_GAP)
            row_xml, row_lowest, _, _ = layout(arrow_y, ids, row_steps=row_steps)
            xml_parts.append(row_xml)
            previous_bottom = _drawn_extent(row_xml)[1]
            lowest_y = max(row_lowest, previous_bottom)

    return "\n".join(xml_parts), lowest_y


# ---------------------------------------------------------------------------
# Core row layout: positions steps in a single row (LTR or RTL)
# ---------------------------------------------------------------------------

STACKED_PLUS_GAP = 16.0   # vertical room for the "+" between stacked substrates
LABEL_ROOM = 20.0         # a compound number below a structure: baseline 14 pt + descent


def _place_stacked_substrates(
    subs: List[ResolvedFragment],
    cursor_x: float,
    arrow_y: float,
    inter_gap: float,
    is_rtl: bool,
    ids: _IDGen,
    xml_parts: List[str],
    step_meta: Dict[str, Any],
    all_frag_ids: List[int],
) -> Tuple[float, float, float]:
    """Draw a step's substrates in one column, a "+" between them, centred on the arrow.

    Returns the cursor after the column, the column's bottom and its centre x.
    """
    col_w = max(_bbox_width(s.bbox) for s in subs)
    heights = [_bbox_height(s.bbox) + (LABEL_ROOM if s.ref.label else 0.0) for s in subs]
    total = sum(heights) + STACKED_PLUS_GAP * (len(subs) - 1)
    col_cx = cursor_x - col_w / 2.0 if is_rtl else cursor_x + col_w / 2.0
    top = arrow_y - total / 2.0
    for k, sub in enumerate(subs):
        if k:
            plus_xml, _ = _build_text_element(['+'], col_cx, top + STACKED_PLUS_GAP / 2.0 + 3.5, ids)
            xml_parts.append(plus_xml)
            top += STACKED_PLUS_GAP
        _shift_atoms(sub.atoms, col_cx - sub.cx, top + _bbox_height(sub.bbox) / 2.0 - sub.cy)
        sub.bbox = _fragment_bbox(sub.atoms)
        sub.cx, sub.cy = _bbox_center(sub.bbox)
        frag_xml, _, frag_id = _build_resolved_fragment(sub, ids)
        sub.xml, sub.frag_id = frag_xml, frag_id
        xml_parts.append(frag_xml)
        step_meta["reactant_ids"].append(frag_id)
        all_frag_ids.append(frag_id)
        if sub.ref.label:
            lbl_xml, _ = _build_label_element(sub.ref.label, sub.cx, sub.bbox[3] + 14.0, ids)
            xml_parts.append(lbl_xml)
        top += heights[k]
    next_x = col_cx - col_w / 2.0 - inter_gap if is_rtl else col_cx + col_w / 2.0 + inter_gap
    return next_x, top, col_cx


def _layout_steps_row(
    scheme: SchemeDescriptor,
    steps: List[StepDescriptor],
    ids: _IDGen,
    start_x: float = 100.0,
    arrow_y: float = 300.0,
    source_data: Optional[Dict[str, Dict]] = None,
    run_arrows: Optional[List[StepRunArrows]] = None,
    direction: str = "ltr",
    skip_first_substrate_id: Optional[int] = None,
    skip_first_substrate_cursor_x: Optional[float] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float, float, Dict]:
    """
    Layout multiple steps in a single row.

    Parameters
    ----------
    run_arrows : optional
        Run arrows for this row (step numbers are 1-indexed within this row).
        If None, uses scheme.run_arrows with original step numbers.
    direction : str
        "ltr" for left-to-right (default), "rtl" for right-to-left.
        For RTL, start_x is the RIGHT edge; cursor moves leftward.
        Arrows point left, substrates on right, products on left.
    skip_first_substrate_id : optional int
        If set, the first step's substrate is already placed (e.g. by a
        vertical arrow in serpentine mode). This frag_id is used in the
        scheme metadata but the structure is not drawn or positioned.
    skip_first_substrate_cursor_x : optional float
        When skip_first_substrate_id is set, the cursor position after the
        pre-placed substrate. For LTR this is the substrate's right_x + gap;
        for RTL this is the substrate's left_x - gap.

    Returns (xml_string, lowest_y, row_edge_x, row_info) where:
        lowest_y = bottom extent of this row including run arrows
        row_edge_x = rightmost x for LTR, leftmost x for RTL
        row_info = dict with extra metadata:
            "last_product_cx" : float — center x of the last product placed
            "last_product_bottom" : float — bottom y extent of last product + label
            "first_substrate_cx" : float — center x of the first substrate
    """
    is_rtl = (direction == "rtl")
    bond_len = ACS_BOND_LENGTH
    frag_gap = bond_len * LAYOUT_FRAG_GAP_BONDS * scheme.gap_scale    # gap between fragment and arrow
    inter_gap = max(bond_len * LAYOUT_INTER_GAP_BONDS, LAYOUT_PLUS_GAP) * scheme.gap_scale   # gap between adjacent fragments

    # --- Phase 1: Resolve all structures ---
    def _get_ref(sid: str) -> StructureRef:
        """Get StructureRef from declared structures or create a bare one for source lookup."""
        if sid in scheme.structures:
            return scheme.structures[sid]
        # Not declared — create a bare ref (will be resolved via source_data)
        return StructureRef(id=sid)

    resolved_steps: List[ResolvedStep] = []
    for step in steps:
        subs = [_apply_abbrev_footprint(_resolve_structure(_get_ref(sid), source_data=source_data,
                                                           reference_mol=reference_mol), scheme)
                for sid in step.substrates]
        prods = [_apply_abbrev_footprint(_resolve_structure(_get_ref(pid), source_data=source_data,
                                                            reference_mol=reference_mol), scheme)
                 for pid in step.products]

        above_structs = []
        above_text = []
        below_text = []
        below_structs = []

        if step.above_arrow:
            for sid in step.above_arrow.structures:
                above_structs.append(
                    _resolve_structure(_get_ref(sid), source_data=source_data,
                                      reference_mol=reference_mol))
            above_text = [normalize_condition_text(t) for t in step.above_arrow.text]
        if step.below_arrow:
            for sid in step.below_arrow.structures:
                below_structs.append(
                    _resolve_structure(_get_ref(sid), source_data=source_data,
                                      reference_mol=reference_mol))
            below_text = [normalize_condition_text(t) for t in step.below_arrow.text]

        # Add yield to below-arrow text if present
        if step.yield_:
            below_text.append(step.yield_)

        resolved_steps.append(ResolvedStep(
            descriptor=step,
            substrates=subs,
            products=prods,
            above_structures=above_structs,
            above_text=above_text,
            below_text=below_text,
            below_structures=below_structs,
        ))

    # --- Phase 2: Compute arrow lengths from content ---
    min_arrow_len = MIN_ARROW_BONDS * bond_len
    use_letter_conditions = bool(scheme.condition_key)

    for rs in resolved_steps:
        # Check if this step uses letter conditions
        is_letter = (use_letter_conditions
                     and _is_letter_condition(rs.below_text))
        rs._is_letter_cond = is_letter

        # Width of above-arrow content
        above_width = 0.0
        for af in rs.above_structures:
            above_width += _bbox_width(af.bbox) + inter_gap
        above_text_w = _estimate_text_width(rs.above_text)
        above_width = max(above_width, above_text_w)

        # Width of below-arrow content (skip if using letter label)
        below_width = 0.0
        if not is_letter:
            for bf in rs.below_structures:
                below_width += _bbox_width(bf.bbox) + inter_gap
            below_text_w = _estimate_text_width(rs.below_text)
            below_width = max(below_width, below_text_w)

        content_width = max(above_width, below_width)
        rs._arrow_len = max(content_width + 10.0, min_arrow_len)

    # --- Phase 3: Position everything ---
    # For LTR: cursor_x = left edge of next element, moves right.
    # For RTL: cursor_x = right edge of next element, moves left.
    cursor_x = start_x

    xml_parts: List[str] = []
    all_frag_ids: List[int] = []
    step_metadata: List[Dict] = []  # for <scheme><step> elements

    # Track extra info for serpentine/multi-row callers
    _last_product_cx: float = start_x
    _last_product_bottom: float = arrow_y
    _first_substrate_cx: float = start_x
    _stack_bottom: float = arrow_y
    _last_product_id: Optional[int] = None

    for step_idx, rs in enumerate(resolved_steps):
        step_meta: Dict[str, Any] = {
            "reactant_ids": [],
            "product_ids": [],
            "arrow_id": 0,
            "above_ids": [],
            "below_ids": [],
        }

        # -- Substrates --
        # Skip first substrate if: (a) pre-placed by vertical arrow (serpentine), or
        # (b) shared intermediate from the previous step's product.
        start_sub_idx = 0
        if step_idx == 0 and skip_first_substrate_id is not None:
            # Skip only the pre-placed leading intermediate (index 0); still draw co-substrates (index 1+)!
            start_sub_idx = 1 if rs.substrates else 0
            step_meta["reactant_ids"].append(skip_first_substrate_id)
            if skip_first_substrate_cursor_x is not None:
                cursor_x = skip_first_substrate_cursor_x
            # When co-substrates follow a pre-placed serpentine intermediate, add "+" before them
            if start_sub_idx < len(rs.substrates) and skip_first_substrate_cursor_x is not None:
                plus_x = cursor_x + inter_gap / 2.0 if not is_rtl else cursor_x - inter_gap / 2.0
                plus_xml, _ = _build_plus_element(plus_x, arrow_y, ids)
                xml_parts.append(plus_xml)
                cursor_x = cursor_x + inter_gap if not is_rtl else cursor_x - inter_gap
        elif step_idx > 0:
            prev_products = resolved_steps[step_idx - 1].descriptor.products
            curr_substrates = rs.descriptor.substrates
            if (len(curr_substrates) >= 1 and len(prev_products) >= 1
                    and curr_substrates[0] == prev_products[-1]):
                start_sub_idx = 1
                # Use the previous step's product fragment ID
                prev_meta = step_metadata[step_idx - 1]
                if prev_meta["product_ids"]:
                    step_meta["reactant_ids"].append(prev_meta["product_ids"][-1])

        stacked = (getattr(scheme, "substrate_layout", "inline") == "stacked_plus"
                   and len(rs.substrates) - start_sub_idx >= 2)
        if stacked:
            cursor_x, column_bottom, column_cx = _place_stacked_substrates(
                rs.substrates[start_sub_idx:], cursor_x, arrow_y, inter_gap, is_rtl, ids,
                xml_parts, step_meta, all_frag_ids)
            _stack_bottom = max(_stack_bottom, column_bottom)
            if step_idx == 0 and start_sub_idx == 0:
                _first_substrate_cx = column_cx
        for i in range(len(rs.substrates) if stacked else start_sub_idx, len(rs.substrates)):
            sub = rs.substrates[i]
            if i:
                plus_x = cursor_x + inter_gap / 2 if is_rtl else cursor_x - inter_gap / 2
                plus_xml, _ = _build_text_element(['+'], plus_x, arrow_y + 3.5, ids)
                xml_parts.append(plus_xml)
            bbox = sub.bbox
            w = _bbox_width(bbox)
            # Shift to position
            if is_rtl:
                cx_target = cursor_x - w / 2.0
            else:
                cx_target = cursor_x + w / 2.0
            cy_target = arrow_y
            dx = cx_target - sub.cx
            dy = cy_target - sub.cy
            _shift_atoms(sub.atoms, dx, dy)
            _refresh_bbox(sub)

            frag_xml, _, frag_id = _build_resolved_fragment(sub, ids)
            sub.xml = frag_xml
            sub.frag_id = frag_id
            xml_parts.append(frag_xml)
            step_meta["reactant_ids"].append(frag_id)
            all_frag_ids.append(frag_id)

            # Track first substrate center
            if step_idx == 0 and i == 0:
                _first_substrate_cx = sub.cx

            # Compound label below structure
            if sub.ref.label:
                label_x = sub.cx
                label_y = sub.bbox[3] + 14.0  # below structure
                lbl_xml, lbl_id = _build_label_element(
                    sub.ref.label, label_x, label_y, ids,
                )
                xml_parts.append(lbl_xml)

            if is_rtl:
                cursor_x = sub.bbox[0] - inter_gap
            else:
                cursor_x = sub.bbox[2] + inter_gap

        # -- Arrow --
        if is_rtl:
            # RTL: tail on right (near substrate), head on left (near product)
            arrow_tail_x = cursor_x - frag_gap * 0.3
            arrow_head_x = arrow_tail_x - rs._arrow_len
        else:
            arrow_tail_x = cursor_x + frag_gap * 0.3
            arrow_head_x = arrow_tail_x + rs._arrow_len
        arrow_mid_x = (arrow_tail_x + arrow_head_x) / 2.0

        dashed = (rs.descriptor.arrow_style == "dashed")
        failed = (rs.descriptor.arrow_style == "failed")
        arrow_xml, arrow_id = _build_arrow(
            arrow_tail_x, arrow_y, arrow_head_x, arrow_y, ids,
            dashed=dashed, nogo=failed,
            kind=_arrow_kind(rs.descriptor.arrow_style),
        )
        xml_parts.append(arrow_xml)
        step_meta["arrow_id"] = arrow_id

        rs.arrow_tail_x = arrow_tail_x
        rs.arrow_tail_y = arrow_y
        rs.arrow_head_x = arrow_head_x
        rs.arrow_head_y = arrow_y

        # -- Above-arrow content --
        # Structures above arrow
        above_cursor_x = arrow_mid_x
        if rs.above_structures:
            total_above_w = sum(_bbox_width(af.bbox) for af in rs.above_structures)
            total_above_w += inter_gap * max(0, len(rs.above_structures) - 1)
            above_cursor_x = arrow_mid_x - total_above_w / 2.0

            # If there's text below above-arrow structures (e.g. "(1.2 eq)"),
            # push structures higher to make room for the text between
            # structure bottom and arrow.
            # Gap layout: struct -(4pt)- text -(2pt)- arrow
            above_text_height = 0.0
            if rs.above_text:
                n_abt = len(rs.above_text)
                # Visual text height + struct-to-text gap (4pt)
                above_text_height = (
                    _CAP_HEIGHT + max(0, n_abt - 1) * _LINE_ADVANCE + _DESCENT + 4.0
                )

            for af in rs.above_structures:
                af_w = _bbox_width(af.bbox)
                af_h = _bbox_height(af.bbox)
                label_height = 20.0 if af.ref.label else 0.0
                # Position above the arrow, with extra room for text below structure
                target_cx = above_cursor_x + af_w / 2.0
                if rs.above_text:
                    # text sits LAYOUT_BELOW_GAP above arrow; struct sits above text
                    target_cy = arrow_y - LAYOUT_BELOW_GAP - above_text_height - label_height - af_h / 2.0
                else:
                    # no text: struct sits LAYOUT_ABOVE_GAP above arrow
                    target_cy = arrow_y - LAYOUT_ABOVE_GAP - label_height - af_h / 2.0
                dx = target_cx - af.cx
                dy = target_cy - af.cy
                _shift_atoms(af.atoms, dx, dy)
                af.bbox = _fragment_bbox(af.atoms)
                af.cx, af.cy = _bbox_center(af.bbox)

                frag_xml, _, frag_id = _build_resolved_fragment(af, ids)
                af.xml = frag_xml
                af.frag_id = frag_id
                xml_parts.append(frag_xml)
                step_meta["above_ids"].append(frag_id)
                all_frag_ids.append(frag_id)

                # Label for above-arrow structure
                if af.ref.label:
                    lbl_xml, _ = _build_label_element(
                        af.ref.label, af.cx, af.bbox[3] + 14.0, ids,
                    )
                    xml_parts.append(lbl_xml)

                above_cursor_x += af_w + inter_gap

        # Above-arrow text (equiv text for above structures, or condition text)
        # p.y is the BASELINE of the first line.
        # Position so that the visual bottom (last baseline + descent) sits
        # LAYOUT_BELOW_GAP above the arrow (same gap as below-arrow content).
        if rs.above_text:
            n_abt = len(rs.above_text)
            # Distance from first baseline to visual bottom
            text_below_baseline = max(0, n_abt - 1) * _LINE_ADVANCE + _DESCENT
            text_y = arrow_y - LAYOUT_BELOW_GAP - text_below_baseline
            if rs.above_structures:
                # Text sits between above-arrow structures and the arrow.
                # Structures were already pushed higher to make room.
                pass  # text_y is already correct
            txt_xml, txt_id = _build_text_element(
                rs.above_text, arrow_mid_x, text_y, ids,
                use_formatting=True,
            )
            xml_parts.append(txt_xml)
            step_meta["above_ids"].append(txt_id)

        # -- Below-arrow content --
        # p.y is the BASELINE of the first line.
        # Visual top = p.y - _CAP_HEIGHT, so set p.y so that
        # (p.y - _CAP_HEIGHT) = arrow_y + LAYOUT_BELOW_GAP.
        below_y = arrow_y + LAYOUT_BELOW_GAP + _CAP_HEIGHT

        # Below-arrow structures first
        if rs.below_structures:
            below_struct_y = arrow_y + LAYOUT_BELOW_GAP
            total_below_w = sum(_bbox_width(bf.bbox) for bf in rs.below_structures)
            total_below_w += inter_gap * max(0, len(rs.below_structures) - 1)
            below_cursor_x = arrow_mid_x - total_below_w / 2.0

            for bf in rs.below_structures:
                bf_w = _bbox_width(bf.bbox)
                bf_h = _bbox_height(bf.bbox)
                target_cx = below_cursor_x + bf_w / 2.0
                target_cy = below_struct_y + bf_h / 2.0 + 4.0
                dx = target_cx - bf.cx
                dy = target_cy - bf.cy
                _shift_atoms(bf.atoms, dx, dy)
                bf.bbox = _fragment_bbox(bf.atoms)
                bf.cx, bf.cy = _bbox_center(bf.bbox)

                frag_xml, _, frag_id = _build_resolved_fragment(bf, ids)
                bf.xml = frag_xml
                bf.frag_id = frag_id
                xml_parts.append(frag_xml)
                step_meta["below_ids"].append(frag_id)
                all_frag_ids.append(frag_id)

                if bf.ref.label:
                    lbl_xml, _ = _build_label_element(
                        bf.ref.label, bf.cx, bf.bbox[3] + 14.0, ids,
                    )
                    xml_parts.append(lbl_xml)

                below_cursor_x += bf_w + inter_gap

            # Adjust text Y to be below the structures
            below_y = max(bf.bbox[3] for bf in rs.below_structures) + 14.0

        # Below-arrow text (or letter label for condition key mode)
        if rs.below_text:
            if rs._is_letter_cond:
                # Letter condition: render small italic label above arrow
                letter_text = rs.below_text[0].strip()
                lbl_xml, lbl_id = _build_letter_label(
                    letter_text, arrow_mid_x, arrow_y, ids,
                )
                xml_parts.append(lbl_xml)
                step_meta["above_ids"].append(lbl_id)
            else:
                txt_xml, txt_id = _build_text_element(
                    rs.below_text, arrow_mid_x, below_y, ids,
                )
                xml_parts.append(txt_xml)
                step_meta["below_ids"].append(txt_id)

        if is_rtl:
            cursor_x = arrow_head_x - frag_gap * 1.0
        else:
            cursor_x = arrow_head_x + frag_gap * 1.0

        # -- Products --
        for i, prod in enumerate(rs.products):
            if i:
                plus_x = cursor_x + inter_gap / 2 if is_rtl else cursor_x - inter_gap / 2
                plus_xml, _ = _build_text_element(['+'], plus_x, arrow_y + 3.5, ids)
                xml_parts.append(plus_xml)
            bbox = prod.bbox
            w = _bbox_width(bbox)
            if is_rtl:
                cx_target = cursor_x - w / 2.0
            else:
                cx_target = cursor_x + w / 2.0
            cy_target = arrow_y
            dx = cx_target - prod.cx
            dy = cy_target - prod.cy
            _shift_atoms(prod.atoms, dx, dy)
            _refresh_bbox(prod)

            frag_xml, _, frag_id = _build_resolved_fragment(prod, ids)
            prod.xml = frag_xml
            prod.frag_id = frag_id
            xml_parts.append(frag_xml)
            step_meta["product_ids"].append(frag_id)
            all_frag_ids.append(frag_id)

            prod_bottom = prod.bbox[3]
            if prod.ref.label:
                lbl_xml, _ = _build_label_element(
                    prod.ref.label, prod.cx, prod.bbox[3] + 14.0, ids,
                )
                xml_parts.append(lbl_xml)
                prod_bottom = prod.bbox[3] + 14.0 + 6.0  # label baseline + descent

            # Track last product info for serpentine callers
            _last_product_cx = prod.cx
            _last_product_bottom = prod_bottom
            _last_product_id = getattr(prod, "frag_id", None)

            if is_rtl:
                cursor_x = prod.bbox[0] - inter_gap
            else:
                cursor_x = prod.bbox[2] + inter_gap

        step_metadata.append(step_meta)

    # --- Phase 4: Build <scheme> with <step> elements ---
    scheme_id = ids.next()
    scheme_parts = [f'<scheme id="{scheme_id}">']
    for meta in step_metadata:
        step_id = ids.next()
        attrs = [f'id="{step_id}"']
        if meta["reactant_ids"]:
            attrs.append(f'ReactionStepReactants="{" ".join(str(x) for x in meta["reactant_ids"])}"')
        if meta["product_ids"]:
            attrs.append(f'ReactionStepProducts="{" ".join(str(x) for x in meta["product_ids"])}"')
        attrs.append(f'ReactionStepArrows="{meta["arrow_id"]}"')
        if meta["above_ids"]:
            attrs.append(f'ReactionStepObjectsAboveArrow="{" ".join(str(x) for x in meta["above_ids"])}"')
        if meta["below_ids"]:
            attrs.append(f'ReactionStepObjectsBelowArrow="{" ".join(str(x) for x in meta["below_ids"])}"')
        scheme_parts.append(f'<step {" ".join(attrs)}/>')
    scheme_parts.append('</scheme>')
    xml_parts.append("\n".join(scheme_parts))

    # --- Phase 5: Run arrows ---
    # Compute lowest_y from row content (always needed for return value)
    lowest_y = arrow_y + 60.0  # baseline estimate
    for rs in resolved_steps:
        if rs.below_text:
            n_blt = len(rs.below_text)
            # below_y baseline + distance to visual bottom + margin
            below_vis_bottom = (
                arrow_y + LAYOUT_BELOW_GAP + _CAP_HEIGHT  # first baseline
                + max(0, n_blt - 1) * _LINE_ADVANCE + _DESCENT  # to visual bottom
                + 4.0  # margin
            )
            lowest_y = max(lowest_y, below_vis_bottom)
        for bf in rs.below_structures:
            lowest_y = max(lowest_y, bf.bbox[3] + 20.0)
    lowest_y = max(lowest_y, _stack_bottom + 4.0)

    # Determine which run arrows to render
    effective_run_arrows = run_arrows if run_arrows is not None else scheme.run_arrows

    if effective_run_arrows:
        base_y = lowest_y + 6.0  # tighter gap between conditions text and run arrows
        lowest_y = base_y
        # Each run takes the highest free line below the conditions; runs of
        # neighbouring steps share a line unless their labels would meet.
        taken: List[Tuple[float, float, float, float]] = []

        for sra in effective_run_arrows:
            step_idx = sra.step - 1  # 0-indexed
            if step_idx < 0 or step_idx >= len(resolved_steps):
                continue
            rs = resolved_steps[step_idx]

            # Run arrow matches the reaction arrow exactly (same tail/head X),
            # just translated vertically below the scheme content.
            run_tail_x = rs.arrow_tail_x
            run_head_x = rs.arrow_head_x
            run_y = base_y

            for run_entry in sra.runs:
                note_height = 10.0 if run_entry.note else 0.0
                left = run_tail_x - 5.0 - _estimate_text_width([run_entry.input_label])
                right = run_head_x + 5.0 + _estimate_text_width([run_entry.output_label or ""])
                if run_entry.note:
                    half = _estimate_text_width([run_entry.note]) / 2.0
                    mid = (run_tail_x + run_head_x) / 2.0
                    left, right = min(left, mid - half), max(right, mid + half)
                while any(left < x2 + RUN_LABEL_GAP and x1 < right + RUN_LABEL_GAP
                          and run_y < y2 and y1 < run_y + note_height + 18.0
                          for x1, y1, x2, y2 in taken):
                    run_y += 18.0
                taken.append((left, run_y, right, run_y + note_height + 18.0))
                if run_entry.note:
                    # Text centered above this specific run arrow
                    note_y = run_y - 1.0
                    note_xml, _ = _build_text_element(
                        [run_entry.note],
                        (run_tail_x + run_head_x) / 2.0,
                        note_y, ids,
                        justification="Center",
                        use_formatting=False,
                    )
                    xml_parts.append(note_xml)
                    run_y += note_height  # space for note text
                run_xml, _ = _build_run_arrow(
                    run_tail_x, run_head_x,
                    run_y,
                    run_entry.input_label,
                    run_entry.output_label,
                    ids,
                )
                xml_parts.append(run_xml)
                run_y += 18.0  # stack multiple runs
                lowest_y = max(lowest_y, run_y)

    # Compute row edge (rightmost for LTR, leftmost for RTL)
    row_edge_x = cursor_x

    row_info = {
        "last_product_cx": _last_product_cx,
        "last_product_bottom": _last_product_bottom,
        "first_substrate_cx": _first_substrate_cx,
        "last_product_id": _last_product_id,
    }
    return "\n".join(xml_parts), lowest_y, row_edge_x, row_info


# ---------------------------------------------------------------------------
# Document assembly
# ---------------------------------------------------------------------------

def _format_header(bbox: str) -> str:
    """Format the full CDXML header with ACS style."""
    return CDXML_HEADER.format(
        bbox=bbox,
        label_font=ACS_LABEL_FONT,
        label_size=ACS_LABEL_SIZE,
        label_face=ACS_LABEL_FACE,
        caption_size=ACS_CAPTION_SIZE,
        hash_spacing=ACS_HASH_SPACING,
        margin_width=ACS_MARGIN_WIDTH,
        line_width=ACS_LINE_WIDTH,
        bold_width=ACS_BOLD_WIDTH,
        bond_length=ACS_BOND_LENGTH_STR,
        bond_spacing=ACS_BOND_SPACING,
        chain_angle=ACS_CHAIN_ANGLE_STR,
    )


_PAGE_OPEN = (
    '<page id="{page_id}" BoundingBox="0 0 1620 2160" '
    'HeaderPosition="36" FooterPosition="36" '
    'PrintTrimMarks="yes" HeightPages="3" WidthPages="3">'
)
_PAGE_CLOSE = "</page>"


def _product_mol_for_steps(
    steps: List[StepDescriptor],
    structures: Dict[str, StructureRef],
    source_data: Optional[Dict[str, Dict]] = None,
    pick: str = "last",
) -> Optional[Any]:
    """
    Build an RDKit Mol with 2D coords for the product of given steps.

    Parameters
    ----------
    steps : list of StepDescriptor
    structures : dict mapping structure IDs to StructureRef
    source_data : optional reaction_parser JSON species lookup
    pick : "last" (default) = last step's last product;
           "first" = first step's first product (for divergent).

    Returns an RDKit Mol with 2D conformer, or None.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:
        return None

    pid: Optional[str] = None
    if pick == "first":
        if steps and steps[0].products:
            pid = steps[0].products[0]
    else:
        if steps and steps[-1].products:
            pid = steps[-1].products[-1]

    if pid is None:
        return None

    product_smiles: Optional[str] = None
    ref = structures.get(pid)
    if ref and ref.smiles:
        product_smiles = ref.smiles
    elif source_data:
        sp = source_data.get(pid) or source_data.get(pid.lower())
        if sp:
            product_smiles = sp.get("smiles")

    if not product_smiles:
        return None

    mol = Chem.MolFromSmiles(product_smiles)
    if mol is None:
        return None

    AllChem.Compute2DCoords(mol)
    return mol


def _straighten_pendant_chains(mol: Any) -> None:
    """Normalize unbranched achiral acyclic side chains attached to an upright ring onto a crisp
    alternating horizontal +/-30 deg trans-zigzag whenever RDKit droops the second bond vertically
    (~+/-90 deg) and the horizontal layout stays >= 1.15 bond lengths clear of every other atom."""
    try:
        from rdkit import Chem
        from rdkit.Geometry import Point3D
    except ImportError:
        return
    if mol is None or mol.GetNumConformers() == 0 or mol.GetNumAtoms() < 7:
        return
    conf = mol.GetConformer()
    ri = mol.GetRingInfo()
    ring_atoms = {idx for r in ri.AtomRings() for idx in r}
    if not ring_atoms:
        return
    for r_idx in sorted(ring_atoms):
        r_atom = mol.GetAtomWithIdx(r_idx)
        for nb in r_atom.GetNeighbors():
            c0 = nb.GetIdx()
            if c0 in ring_atoms:
                continue
            # Walk unbranched achiral acyclic chain starting at r_idx -> c0 -> c1 -> ...
            chain = [c0]
            prev = r_idx
            cur = c0
            valid = True
            while True:
                a_cur = mol.GetAtomWithIdx(cur)
                if cur in ring_atoms or a_cur.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                    valid = False
                    break
                nexts = [x.GetIdx() for x in a_cur.GetNeighbors() if x.GetIdx() != prev]
                if len(nexts) == 0:
                    break
                if len(nexts) > 1:
                    valid = False
                    break
                nxt = nexts[0]
                b = mol.GetBondBetweenAtoms(cur, nxt)
                if b is None or b.GetBondType() == Chem.BondType.TRIPLE or b.GetStereo() != Chem.BondStereo.STEREONONE:
                    valid = False
                    break
                chain.append(nxt)
                prev, cur = cur, nxt
            if not valid or len(chain) < 3:
                continue
            pr = conf.GetAtomPosition(r_idx)
            p0 = conf.GetAtomPosition(chain[0])
            p1 = conf.GetAtomPosition(chain[1])
            v0x, v0y = p0.x - pr.x, p0.y - pr.y
            bl = math.hypot(v0x, v0y)
            if bl < 0.2 or abs(v0x) < 0.65 * bl:
                continue
            v1x, v1y = p1.x - p0.x, p1.y - p0.y
            bl1 = math.hypot(v1x, v1y) or bl
            # Trigger only when bond 2 droops steeply vertical (~+/-90 deg) instead of zigzagging horizontally
            if abs(v1y) < 0.80 * bl1:
                continue
            sx = 1.0 if v0x >= 0.0 else -1.0
            dy_sign = -1.0 if v0y >= 0.0 else 1.0
            new_pts: Dict[int, Tuple[float, float]] = {}
            cx_p, cy_p = p0.x, p0.y
            for step_i, a_idx in enumerate(chain[1:]):
                b_seg = mol.GetBondBetweenAtoms(chain[step_i], a_idx)
                pa = conf.GetAtomPosition(chain[step_i])
                pb = conf.GetAtomPosition(a_idx)
                seg_len = math.hypot(pb.x - pa.x, pb.y - pa.y)
                if seg_len < 0.2:
                    seg_len = bl
                cx_p += sx * 0.8660254 * seg_len
                cy_p += dy_sign * 0.5 * seg_len
                new_pts[a_idx] = (cx_p, cy_p)
                dy_sign = -dy_sign
            # Safety clearance check against all atoms outside this chain + attachment vertex
            chain_set = set(chain) | {r_idx}
            min_clear = 1.15 * bl
            clash = False
            for a_idx, (nx_p, ny_p) in new_pts.items():
                for o_idx in range(mol.GetNumAtoms()):
                    if o_idx in chain_set:
                        continue
                    po = conf.GetAtomPosition(o_idx)
                    if math.hypot(nx_p - po.x, ny_p - po.y) < min_clear:
                        clash = True
                        break
                if clash:
                    break
            if not clash:
                for a_idx, (nx_p, ny_p) in new_pts.items():
                    conf.SetAtomPosition(a_idx, Point3D(nx_p, ny_p, 0.0))


def _snap_primary_ring_upright(mol: Any) -> None:
    """Rigidly orient a 2D RDKit conformer by its core ring system so every molecule shares one
    consistent ACS/Nature visual grammar:
      1. Fused bicyclic/polycyclic core (e.g. indane 6+5, indole, naphthalene, quinoline): align
         the fused ring-center axis (aromatic/larger ring on LEFT -> partner ring on RIGHT) to
         0.0 deg STRICTLY HORIZONTAL (making the shared fused C-C bond strictly vertical and the
         benzene ring strictly upright). For achiral bicyclic cores with an asymmetric substituent
         on the right ring, prefer the substituent on the upper side (y-up > ring center).
      2. Single aromatic 6-membered ring (no fused partner): snap its ring bonds to the upright
         vertical Kekule grid (30/90/150 deg).
    """
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    if mol is None or mol.GetNumConformers() == 0:
        return
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    if n < 6:
        return

    def _rotate_conf(deg_ccw: float) -> None:
        if abs(deg_ccw) < 0.15:
            return
        rad = math.radians(deg_ccw)
        ca, sa = math.cos(rad), math.sin(rad)
        cx_m = sum(conf.GetAtomPosition(i).x for i in range(n)) / n
        cy_m = sum(conf.GetAtomPosition(i).y for i in range(n)) / n
        for i in range(n):
            p = conf.GetAtomPosition(i)
            dx, dy = p.x - cx_m, p.y - cy_m
            conf.SetAtomPosition(i, Point3D(cx_m + dx * ca - dy * sa, cy_m + dx * sa + dy * ca, 0.0))

    ri = mol.GetRingInfo()
    rings = [list(r) for r in ri.AtomRings()]
    # Case 1: Fused bicyclic / polycyclic core -> make the two fused ring centroids strictly horizontal!
    best_pair = None
    best_pair_score = (-1, -1)
    for i in range(len(rings)):
        si = set(rings[i])
        for j in range(i + 1, len(rings)):
            if len(si & set(rings[j])) >= 2:
                ai = sum(1 for a in rings[i] if mol.GetAtomWithIdx(a).GetIsAromatic())
                aj = sum(1 for a in rings[j] if mol.GetAtomWithIdx(a).GetIsAromatic())
                sc = (ai + aj, len(rings[i]) + len(rings[j]))
                if sc > best_pair_score:
                    best_pair_score = sc
                    # Put aromatic / larger ring on the LEFT (r_left), partner ring on the RIGHT (r_right)
                    if (ai, len(rings[i])) >= (aj, len(rings[j])):
                        best_pair = (rings[i], rings[j])
                    else:
                        best_pair = (rings[j], rings[i])
    if best_pair is not None:
        r_left, r_right = best_pair
        c1x = sum(conf.GetAtomPosition(a).x for a in r_left) / len(r_left)
        c1y = sum(conf.GetAtomPosition(a).y for a in r_left) / len(r_left)
        c2x = sum(conf.GetAtomPosition(a).x for a in r_right) / len(r_right)
        c2y = sum(conf.GetAtomPosition(a).y for a in r_right) / len(r_right)
        axis_deg = math.degrees(math.atan2(c2y - c1y, c2x - c1x))
        _rotate_conf(-axis_deg)
        # If achiral (no explicit chiral tags), prefer exocyclic substituent on r_right pointing UP
        # (y > cy_right in RDKit y-up coords -> top-right in ChemDraw y-down, matching Nature/JACS convention)
        has_chiral = any(
            mol.GetAtomWithIdx(k).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            for k in range(n)
        )
        if not has_chiral:
            core_set = set(r_left) | set(r_right)
            cy_r = sum(conf.GetAtomPosition(a).y for a in r_right) / len(r_right)
            sub_ys = []
            for a_idx in r_right:
                atom = mol.GetAtomWithIdx(a_idx)
                for nb in atom.GetNeighbors():
                    if nb.GetIdx() not in core_set:
                        sub_ys.append(conf.GetAtomPosition(a_idx).y - cy_r)
            if sub_ys and (sum(sub_ys) / len(sub_ys)) < -0.15:
                # Mirror vertically across horizontal ring midline (preserves 0-deg horizontal fused axis!)
                for i in range(n):
                    p = conf.GetAtomPosition(i)
                    conf.SetAtomPosition(i, Point3D(p.x, 2.0 * cy_r - p.y, 0.0))
        return

    # Case 2: Single aromatic 6-membered ring -> snap ring bonds to vertical/30-deg upright Kekule grid
    ring_bonds: List[Tuple[int, int]] = []
    for ring in rings:
        if len(ring) == 6 and all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
            for i in range(6):
                ring_bonds.append((ring[i], ring[(i + 1) % 6]))
            break
    if not ring_bonds:
        ring_bonds = [
            (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
            for b in mol.GetBonds()
            if b.GetIsAromatic()
        ]
    if not ring_bonds:
        return
    sx = 0.0
    sy = 0.0
    for u, v in ring_bonds:
        pu, pv = conf.GetAtomPosition(u), conf.GetAtomPosition(v)
        ang = math.atan2(pv.y - pu.y, pv.x - pu.x)
        sx += math.cos(6.0 * ang)
        sy += math.sin(6.0 * ang)
    if math.hypot(sx, sy) < 1e-6:
        return
    mean_mod60 = (math.degrees(math.atan2(sy, sx)) / 6.0) % 60.0
    delta_deg = 30.0 - mean_mod60
    if delta_deg > 30.0:
        delta_deg -= 60.0
    elif delta_deg < -30.0:
        delta_deg += 60.0
    _rotate_conf(delta_deg)
    _straighten_pendant_chains(mol)


def _orient_ref_mol_aryl_left(mol: Any) -> Any:
    """Snap primary aromatic ring upright (0 deg tilt), then rigidly rotate 180 deg if aromatic rings sit on the right."""
    try:
        from rdkit.Geometry import Point3D
        if mol is None or mol.GetNumConformers() == 0:
            return mol
        _snap_primary_ring_upright(mol)
        conf = mol.GetConformer()
        n = mol.GetNumAtoms()
        if n < 6:
            return mol
        all_xs = [conf.GetAtomPosition(i).x for i in range(n)]
        arom_xs = [conf.GetAtomPosition(i).x for i in range(n) if mol.GetAtomWithIdx(i).GetIsAromatic()]
        if not arom_xs:
            return mol
        mol_cx = (min(all_xs) + max(all_xs)) / 2.0
        arom_cx = sum(arom_xs) / len(arom_xs)
        if arom_cx > mol_cx + 0.15:
            # Rigid 180-deg rotation in 2D preserves both upright vertical ring bonds and all stereochemistry
            for i in range(n):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, Point3D(-p.x, -p.y, 0.0))
    except Exception:
        pass
    return mol


def _identify_product_mol(
    scheme: SchemeDescriptor,
    source_data: Optional[Dict[str, Dict]] = None,
) -> Optional[Any]:
    """
    Identify the main product and create an RDKit Mol with 2D coords.

    This mol serves as the reference for MCS alignment of all other
    structures in the scheme — shared scaffolds are oriented to match
    the product's layout, producing visually consistent schemes.

    Reference product selection:
      - explicit ``scheme.orientation_ref`` species id (if valid with SMILES)
      - catalytic-cycle / cycle: largest heavy-atom leaving product with SMILES
      - linear / sequential: product of the LAST step
      - divergent: product of the FIRST (horizontal) step
      - stacked-rows: product of the first section's last step

    Returns an RDKit Mol with 2D conformer, or None if RDKit is
    unavailable or no product SMILES can be resolved.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:
        Chem = None
        AllChem = None

    orient_ref_id = getattr(scheme, "orientation_ref", None)
    if orient_ref_id and Chem is not None and orient_ref_id in scheme.structures:
        ref = scheme.structures[orient_ref_id]
        if ref.smiles:
            mol = Chem.MolFromSmiles(ref.smiles)
            if mol is not None:
                AllChem.Compute2DCoords(mol)
                return _orient_ref_mol_aryl_left(mol)

    if scheme.layout in ("catalytic-cycle", "cycle") and Chem is not None:
        # Pick the largest heavy-atom leaving organic product (skipping text catalyst nodes with smiles=None)
        all_subs = {s for st in scheme.steps for s in st.substrates}
        leaving_pids = [p for st in scheme.steps for p in st.products if p not in all_subs]
        cand_pids = leaving_pids or [p for st in scheme.steps for p in st.products]
        best_mol = None
        best_heavy = -1
        for pid in cand_pids:
            ref = scheme.structures.get(pid)
            if not ref or not ref.smiles:
                continue
            m = Chem.MolFromSmiles(ref.smiles)
            if m is not None and m.GetNumHeavyAtoms() > best_heavy:
                best_heavy = m.GetNumHeavyAtoms()
                best_mol = m
        if best_mol is not None:
            AllChem.Compute2DCoords(best_mol)
            return _orient_ref_mol_aryl_left(best_mol)
        return None

    if scheme.layout == "divergent":
        return _product_mol_for_steps(
            scheme.steps, scheme.structures, source_data, pick="first",
        )
    elif scheme.layout == "stacked-rows":
        if scheme.sections:
            return _product_mol_for_steps(
                scheme.sections[0].steps, scheme.structures, source_data,
            )
        return None
    else:
        # linear / sequential — last step's last product
        return _product_mol_for_steps(
            scheme.steps, scheme.structures, source_data,
        )


def _layout_convergent(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """Layout a convergent multi-branch route as stacked arm rows merging into the final row."""
    rows = SchemeDescriptor(
        structures=scheme.structures,
        layout="stacked-rows",
        wrap=scheme.wrap,
        max_row_width=scheme.max_row_width,
        gap_scale=scheme.gap_scale,
        substrate_layout=scheme.substrate_layout,
        abbreviate_map=scheme.abbreviate_map,
        has_condition_pill=scheme.has_condition_pill,
        condition_key=scheme.condition_key,
        run_arrows=scheme.run_arrows,
        sections=[SectionDescriptor(steps=steps) for steps in convergent_sections(scheme.steps)],
    )
    return _layout_stacked_rows(
        rows,
        ids,
        source_data=source_data,
        reference_mol=reference_mol,
        section_gap=LAYOUT_ROW_GAP,
    )


def _boxes_overlap(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> bool:
    return min(a[2], b[2]) > max(a[0], b[0]) and min(a[3], b[3]) > max(a[1], b[1])


def _ray_box_exit_t(
    px: float,
    py: float,
    dx: float,
    dy: float,
    box: Tuple[float, float, float, float],
    pad: float,
) -> float:
    """Return smallest positive t in (0, 1) where P(t) = (px + t*dx, py + t*dy) exits padded *box*."""
    bx0, by0, bx1, by1 = box[0] - pad, box[1] - pad, box[2] + pad, box[3] + pad
    tx = ((bx1 - px) / dx if dx > 0 else (bx0 - px) / dx) if abs(dx) > 1e-6 else float("inf")
    ty = ((by1 - py) / dy if dy > 0 else (by0 - py) / dy) if abs(dy) > 1e-6 else float("inf")
    t = min(tx, ty)
    if not math.isfinite(t):
        return 0.25
    return max(0.08, min(0.45, t))


def _ray_box_exit_unclamped(
    px: float,
    py: float,
    dx: float,
    dy: float,
    box: Tuple[float, float, float, float],
    pad: float,
) -> float:
    """Return the true ``t`` in (0, 1] where ``P(t)`` leaves the padded *box*.

    Unlike :func:`_ray_box_exit_t` this does not clamp to ``[0.08, 0.45]``, so the
    result really sits on the box edge — needed to start a connector arrow at a
    structure's border instead of inside it.
    """
    bx0, by0, bx1, by1 = box[0] - pad, box[1] - pad, box[2] + pad, box[3] + pad
    tx = ((bx1 - px) / dx if dx > 0 else (bx0 - px) / dx) if abs(dx) > 1e-6 else float("inf")
    ty = ((by1 - py) / dy if dy > 0 else (by0 - py) / dy) if abs(dy) > 1e-6 else float("inf")
    t = min(tx, ty)
    if not math.isfinite(t) or t <= 0:
        return 0.0
    return min(1.0, t)


def _text_box_at(lines: List[str], x: float, y: float) -> Tuple[float, float, float, float]:
    max_chars = max((len(ln) for ln in lines), default=1)
    w = max_chars * _CHAR_WIDTH
    top = y - _CAP_HEIGHT
    bottom = y + max(0, len(lines) - 1) * _LINE_ADVANCE + _DESCENT
    return (x - w / 2.0, top, x + w / 2.0, bottom)


def _overlay_box(atoms: List[Dict], overlays: Any, bonds: Optional[List[Dict]] = None
                 ) -> Optional[Tuple[float, float, float, float]]:
    """Box of the dashed outlines a brief will draw over this structure, or None.

    ``overlays`` are [{atoms, shape}] with 0-based SMILES atom indices; atom dicts carry the
    1-based ``index`` of the same order. The box holds the outline as it will be drawn.
    """
    by_index = {a.get("index"): a for a in atoms}
    box: Optional[Tuple[float, float, float, float]] = None
    for item in overlays or ():
        if item.get("shape") == "ring":
            # A generic ring: an arc through two bonded atoms, away from the rest of the molecule.
            ends = [(float(by_index[i + 1]["x"]), float(by_index[i + 1]["y"]))
                    for i in item.get("atoms") or () if i + 1 in by_index]
            rest = [(float(by_index[i + 1]["x"]), float(by_index[i + 1]["y"]))
                    for i in item.get("away") or () if i + 1 in by_index]
            if len(ends) == 2:
                away = (sum(p[0] for p in rest) / len(rest), sum(p[1] for p in rest) / len(rest)) if rest else None
                # The side the drawing step will choose: clear of the structure's own bonds.
                segments = [((float(by_index[b["atom1"]]["x"]), float(by_index[b["atom1"]]["y"])),
                             (float(by_index[b["atom2"]]["x"]), float(by_index[b["atom2"]]["y"])))
                            for b in bonds or () if b.get("atom1") in by_index and b.get("atom2") in by_index]
                points = choose_generic_ring(ends[0], ends[1], away, item.get("members", 6), segments)[0]
                v = [float(x) for x in points.split()]
                part = (min(v[0::2]) - OVERLAY_LINE, min(v[1::2]) - OVERLAY_LINE,
                        max(v[0::2]) + OVERLAY_LINE, max(v[1::2]) + OVERLAY_LINE)
                box = part if box is None else _union_box(box, part)
            continue
        points = [(float(by_index[i + 1]["x"]), float(by_index[i + 1]["y"]))
                  for i in item.get("atoms") or () if i + 1 in by_index]
        if not points:
            continue
        part = overlay_box(list(dict.fromkeys(points)), shape=item.get("shape", "circle"))
        box = part if box is None else _union_box(box, part)
    return box


def _union_box(a: Tuple[float, float, float, float], b: Optional[Tuple[float, float, float, float]]
               ) -> Tuple[float, float, float, float]:
    if b is None:
        return a
    return (min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]))


def _cycle_arc_span(cx: float, cy: float, radius: float, a0: float, a1: float,
                    box0: Tuple[float, float, float, float], box1: Tuple[float, float, float, float],
                    pad: float, min_length: float,
                    sub_boxes0: Optional[List[Tuple[float, float, float, float]]] = None,
                    sub_boxes1: Optional[List[Tuple[float, float, float, float]]] = None,
                    ) -> Optional[Tuple[float, float]]:
    """Angles of the arc from the species at a0 to the next at a1 (a1 > a0, both on the circle),
    clipped where the circle leaves each species' geometry (per-atom boxes when provided, else its
    bounding box) and ``pad`` beyond; None if too short."""
    def inside(box, subs, t):
        x, y = cx + radius * math.cos(t), cy + radius * math.sin(t)
        if not (box[0] - pad < x < box[2] + pad and box[1] - pad < y < box[3] + pad):
            return False
        if subs:
            return any(sb[0] - pad < x < sb[2] + pad and sb[1] - pad < y < sb[3] + pad for sb in subs)
        return True

    step = math.radians(0.25)
    # Scan across the full angular span of each species' bounding box so L-shaped or ring-hollow
    # fragments (whose center a0/a1 lies in empty space) still clip cleanly outside EVERY atom/bond.
    def _in_outer(box, t):
        x, y = cx + radius * math.cos(t), cy + radius * math.sin(t)
        return box[0] - pad < x < box[2] + pad and box[1] - pad < y < box[3] + pad

    t_last0 = None
    t_cur = a0
    while t_cur < a1:
        if inside(box0, sub_boxes0, t_cur):
            t_last0 = t_cur
        elif t_last0 is not None and not _in_outer(box0, t_cur):
            break
        t_cur += step
    start = (t_last0 + step) if t_last0 is not None else a0

    t_first1 = None
    t_cur = a1
    while t_cur > start:
        if inside(box1, sub_boxes1, t_cur):
            t_first1 = t_cur
        elif t_first1 is not None and not _in_outer(box1, t_cur):
            break
        t_cur -= step
    end = (t_first1 - step) if t_first1 is not None else a1

    if end <= start or (end - start) * radius < min_length:
        return None
    return start, end


# An equilibrium step of a cycle is two arcs, one each way, this far apart (centre to centre),
# each with a half head whose barb stands outside the pair: on the left of its own travel, as
# the two shafts of ChemDraw's straight equilibrium arrow both carry HalfLeft.
CYCLE_EQUILIBRIUM_GAP = 3.0
CYCLE_EQUILIBRIUM_BARB = "HalfLeft"
_BARB_REACH = 1.5   # how far a half head's barb stands off its shaft (ArrowheadWidth 250 at 0.6 pt)


def _build_cycle_arc(cx: float, cy: float, radius: float, start: float, end: float, ids: _IDGen,
                     dashed: bool = False, head: str = "Full",
                     reverse: bool = False) -> Tuple[str, int, List[Tuple[float, float]]]:
    """A step of a cycle as ChemDraw's own arc arrow, running clockwise on the page from the
    angle ``start`` to ``end`` (``reverse``: back from ``end`` to ``start``). Returns (xml, id,
    points from tail to head).

    ChemDraw runs an arc anticlockwise from Tail3D through AngularSize degrees, so a clockwise
    arrow is written from its far end with the head on the tail end, as figure_mechanism writes
    curved arrows (toolkit/tests/data/native-arc-arrows.cdxml); an anticlockwise one is the same
    arc with the head on Head3D.
    """
    pts = [(cx + radius * math.cos(start + (end - start) * k / 32), cy + radius * math.sin(start + (end - start) * k / 32))
           for k in range(33)]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    aid, z = ids.next(), ids.next()
    first, last = pts[0], pts[-1]
    attrs = [
        f'id="{aid}"', f'BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}"', f'Z="{z}"',
        'FillType="None"', f'LineWidth="{ACS_LINE_WIDTH}"',
        f'ArrowheadHead="{head}"' if reverse else 'ArrowheadHead="None"',
        'ArrowheadTail="None"' if reverse else f'ArrowheadTail="{head}"',
        'ArrowheadType="Solid"', 'HeadSize="1000"', 'ArrowheadCenterSize="875"', 'ArrowheadWidth="250"',
        f'AngularSize="{math.degrees(end - start):.2f}"',
        f'Head3D="{first[0]:.2f} {first[1]:.2f} 0"', f'Tail3D="{last[0]:.2f} {last[1]:.2f} 0"',
        f'Center3D="{cx:.2f} {cy:.2f} 0"', f'MajorAxisEnd3D="{cx + radius:.2f} {cy:.2f} 0"',
        f'MinorAxisEnd3D="{cx:.2f} {cy - radius:.2f} 0"',
    ]
    if dashed:
        attrs.append('LineType="Dashed"')
    return f'<arrow {" ".join(attrs)}/>', aid, (pts[::-1] if reverse else pts)


def _build_cycle_equilibrium(cx: float, cy: float, radius: float, start: float, end: float, ids: _IDGen,
                             reverse: bool = False
                             ) -> Tuple[List[str], List[Tuple[float, float]], List[Tuple[float, float]], int]:
    """An equilibrium step of a cycle: the forward arc just outside the cycle's circle and the
    backward arc just inside, over one span, both half-headed. Returns (xml parts, forward
    points, backward points, the forward arc's id), points from tail to head."""
    half = CYCLE_EQUILIBRIUM_GAP / 2.0
    forward, forward_id, out_pts = _build_cycle_arc(
        cx, cy, radius + half, start, end, ids, head=CYCLE_EQUILIBRIUM_BARB, reverse=reverse
    )
    backward, _, in_pts = _build_cycle_arc(
        cx, cy, radius - half, start, end, ids, head=CYCLE_EQUILIBRIUM_BARB, reverse=(not reverse)
    )
    return [forward, backward], out_pts, in_pts, forward_id


def _along(path: List[Tuple[float, float]], frac: float) -> Tuple[float, float]:
    """The point a fraction of the way along a polyline, by length."""
    lengths = [math.dist(a, b) for a, b in zip(path, path[1:])]
    goal = sum(lengths) * frac
    for (a, b), length in zip(zip(path, path[1:]), lengths):
        if goal <= length or length == lengths[-1] and (a, b) == (path[-2], path[-1]):
            t = 0.0 if length == 0 else min(1.0, goal / length)
            return a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t
        goal -= length
    return path[-1]


def _place_radial_text(
    lines: List[str],
    mx: float,
    my: float,
    dir_x: float,
    dir_y: float,
    placed_boxes: List[Tuple[float, float, float, float]],
    max_dist: Optional[float] = None,
) -> Optional[Tuple[float, float, Tuple[float, float, float, float]]]:
    """Find the closest radial offset along (dir_x, dir_y) from (mx, my) with zero box overlap."""
    limit = max_dist if max_dist is not None else 220.0
    d = 12.0
    while d <= limit:
        cx_t = mx + dir_x * d
        cy_t = my + dir_y * d
        # Shift baseline y so visual vertical center of text block sits at cy_t
        block_h = max(0, len(lines) - 1) * _LINE_ADVANCE + _CAP_HEIGHT + _DESCENT
        baseline_y = cy_t - block_h / 2.0 + _CAP_HEIGHT
        tbox = _text_box_at(lines, cx_t, baseline_y)
        if not any(_boxes_overlap(tbox, ob) for ob in placed_boxes):
            return cx_t, baseline_y, tbox
        d += 2.0
    return None


CYCLE_LABEL_REACH = 40.0    # a step's name stays this close to the middle of its own arc (P23)
CYCLE_CONNECTOR_MIN = 16.0  # an entering or leaving species' arrow is at least this long
_SIDE_GAP = 3.0             # between a side species and anything placed before it (P1)


def _box_gap_to(point: Tuple[float, float], box: Tuple[float, float, float, float]) -> float:
    x1, y1, x2, y2 = box
    return math.hypot(max(x1 - point[0], 0.0, point[0] - x2), max(y1 - point[1], 0.0, point[1] - y2))


def _place_near_arc(
    lines: List[str],
    mx: float,
    my: float,
    dir_x: float,
    dir_y: float,
    placed_boxes: List[Tuple[float, float, float, float]],
    centre: Tuple[float, float],
    reach: float = CYCLE_LABEL_REACH,
) -> Optional[Tuple[float, float, Tuple[float, float, float, float]]]:
    """Set a step's name against the middle of its arc, outside the circle: out along the
    radius first, then sliding along the arc either way, never further than ``reach`` from
    the arc's middle (BJOC 22-125 scheme 4). None when nothing that close is free."""
    tx, ty = -dir_y, dir_x
    block_h = max(0, len(lines) - 1) * _LINE_ADVANCE + _CAP_HEIGHT + _DESCENT
    radius = math.dist(centre, (mx, my))
    candidates = []
    for out in range(0, int(reach) + 41, 2):
        for along in range(0, int(reach) + 41, 4):
            for sign in ((1,) if along == 0 else (1, -1)):
                cx_t = mx + dir_x * out + tx * along * sign
                cy_t = my + dir_y * out + ty * along * sign
                baseline_y = cy_t - block_h / 2.0 + _CAP_HEIGHT
                box = _text_box_at(lines, cx_t, baseline_y)
                gap = _box_gap_to((mx, my), box)
                if gap <= reach and math.dist(centre, (cx_t, cy_t)) > radius:
                    candidates.append((gap, along, cx_t, baseline_y, box))
    for _, _, cx_t, baseline_y, box in sorted(candidates, key=lambda c: (round(c[0]), c[1])):
        if not any(_boxes_overlap(box, ob) for ob in placed_boxes):
            return cx_t, baseline_y, box
    return None


def _atom_label_box(atom: Dict, dx: float = 0.0, dy: float = 0.0) -> Tuple[float, float, float, float]:
    """Conservative visual bounding box around a single atom (including OH/NH/CO2H/Br/radical lobe overhang)."""
    ax, ay = atom["x"] + dx, atom["y"] + dy
    labelled = atom.get("symbol", "C") != "C" or atom.get("charge") or atom.get("is_abbreviation") or atom.get("isotope")
    is_rad = bool(atom.get("radical") or atom.get("num_radical_electrons"))
    if not labelled:
        if is_rad:
            # Reserve the native two-lobe p-orbital radical graphic (~8.6 pt each way vertically)
            # so entering/leaving arrowheads stop cleanly outside the shaded lobe.
            return (ax - 5.2, ay - 9.8, ax + 5.2, ay + 9.8)
        return (ax - 3.5, ay - 3.5, ax + 3.5, ay + 3.5)
    over = _label_overhang(atom)
    hw = 4.5 + over
    # ChemDraw stacks "NH" vertically (N on top, H underneath) on secondary amides/amines;
    # reserve extra vertical height so entering/leaving connector arrowheads never touch the H.
    hh = 11.5 if (atom.get("symbol") == "N" and (atom.get("num_hydrogens") or 0) >= 1) else 5.2
    return (ax - hw, ay - hh, ax + hw, ay + hh)


def _ray_box_exit_dist(
    ox: float, oy: float, ux: float, uy: float, box: Tuple[float, float, float, float]
) -> Optional[float]:
    """Distance along unit ray (ox, oy) + t*(ux, uy) where it exits ``box``, or None if no hit for t >= 0."""
    x1, y1, x2, y2 = box
    tmin, tmax = -1e9, 1e9
    for o, u, lo, hi in ((ox, ux, x1, x2), (oy, uy, y1, y2)):
        if abs(u) < 1e-9:
            if o < lo or o > hi:
                return None
        else:
            t1 = (lo - o) / u
            t2 = (hi - o) / u
            if t1 > t2:
                t1, t2 = t2, t1
            tmin = max(tmin, t1)
            tmax = min(tmax, t2)
            if tmin > tmax:
                return None
    return tmax if tmax >= 0.0 else None


def _connector_near_end(
    atoms: List[Dict],
    target: Tuple[float, float],
    dx: float = 0.0,
    dy: float = 0.0,
    anchor_idx: Optional[int] = None,
) -> Tuple[float, float]:
    """Where a connector leaves (or reaches) a side species: starts off ``anchor_idx`` (or the atom
    nearest the arc), clipped cleanly outside both its own and any intervening heteroatom label box
    (e.g. OH, NH, CO2H, Br) + 2.5 pt so the connector never slices through atom text."""
    if anchor_idx is not None and 0 <= int(anchor_idx) < len(atoms):
        best = atoms[int(anchor_idx)]
    else:
        best = min(atoms, key=lambda a: math.dist((a["x"] + dx, a["y"] + dy), target))
    bx, by = best["x"] + dx, best["y"] + dy
    length = math.dist((bx, by), target) or 1.0
    ux, uy = (target[0] - bx) / length, (target[1] - by) / length
    own_exit = _ray_box_exit_dist(bx, by, ux, uy, _atom_label_box(best, dx, dy))
    reach = (own_exit if own_exit is not None else 4.0) + 2.5
    # Advance past any other heteroatom label box that lies directly along the exit ray (e.g. OH beside alpha-C)
    for atom in atoms:
        if atom is best:
            continue
        is_het = atom.get("symbol", "C") != "C" or atom.get("charge") or atom.get("is_abbreviation")
        if not is_het:
            continue
        t_out = _ray_box_exit_dist(bx, by, ux, uy, _atom_label_box(atom, dx, dy))
        if t_out is not None and 0.0 < t_out < length - 8.0:
            reach = max(reach, t_out + 2.5)
    reach = min(reach, max(length - 4.0, 4.0))
    return bx + ux * reach, by + uy * reach


def _orient_side_fragment_toward_anchor(
    frag: _ResolvedFragment,
    anchor_idx: int,
    toward_dir: Tuple[float, float],
) -> None:
    """Rotate (and mirror if achiral) a side reagent so ``anchor_idx`` faces ``toward_dir``."""
    if not frag.atoms or not (0 <= anchor_idx < len(frag.atoms)) or len(frag.atoms) < 3:
        return
    # Never mirror a species with wedged/hashed stereo bonds (rigid 2D rotation preserves stereochemistry)
    has_stereo = any(
        b.get("display") in ("WedgeBegin", "WedgedHashBegin", "WedgeEnd", "WedgedHashEnd")
        for b in frag.bonds
    )
    tx, ty = toward_dir
    tnorm = math.hypot(tx, ty) or 1.0
    tx, ty = tx / tnorm, ty / tnorm
    orig_pts = [(a["x"], a["y"]) for a in frag.atoms]
    cx_m = sum(p[0] for p in orig_pts) / len(orig_pts)
    cy_m = sum(p[1] for p in orig_pts) / len(orig_pts)
    mirrors = (1.0,) if has_stereo else (1.0, -1.0)
    idx_map = {a.get("index", i + 1): i for i, a in enumerate(frag.atoms)}
    co_pairs: List[Tuple[int, int]] = []
    for b in frag.bonds:
        if b.get("order") == 2:
            i1 = idx_map.get(b.get("atom1"))
            i2 = idx_map.get(b.get("atom2"))
            if i1 is None or i2 is None:
                continue
            s1, s2 = frag.atoms[i1].get("symbol", "C"), frag.atoms[i2].get("symbol", "C")
            if s1 == "C" and s2 == "O":
                co_pairs.append((i1, i2))
            elif s1 == "O" and s2 == "C":
                co_pairs.append((i2, i1))
    best_score = -1e9
    best_pts = orig_pts
    # When an acyclic side reagent carries a C=O bond (e.g. amide/ketone radical), align the candidate
    # rotation angles so its primary C=O sits strictly vertical (+/-90 deg), eliminating any residual
    # 12-20 deg tilt inherited from MCS alignment to a 5-membered ring product.
    base_deg_offset = 0.0
    if co_pairs and len(frag.bonds) < len(frag.atoms):  # tree (acyclic)
        ic0, io0 = co_pairs[0]
        dx0 = orig_pts[io0][0] - orig_pts[ic0][0]
        dy0 = orig_pts[io0][1] - orig_pts[ic0][1]
        if math.hypot(dx0, dy0) > 1e-3:
            ang0 = math.degrees(math.atan2(dy0, dx0))  # y-down: -90 is straight UP
            base_deg_offset = (-90.0 - ang0) % 60.0
            if base_deg_offset > 30.0:
                base_deg_offset -= 60.0
    for mx in mirrors:
        for deg_step in range(0, 360, 60):
            deg = deg_step + (base_deg_offset if mx > 0 else -base_deg_offset)
            rad = math.radians(deg)
            ca, sa = math.cos(rad), math.sin(rad)
            cand: List[Tuple[float, float]] = []
            for px, py in orig_pts:
                dx = (px - cx_m) * mx
                dy = py - cy_m
                cand.append((cx_m + dx * ca - dy * sa, cy_m + dx * sa + dy * ca))
            ax_a, ay_a = cand[anchor_idx]
            proj_a = (ax_a - cx_m) * tx + (ay_a - cy_m) * ty
            # Penalize other atoms sitting further toward the arc than the anchor (e.g. OH/ethyl blocking anchor)
            max_other = max(
                ((p[0] - cx_m) * tx + (p[1] - cy_m) * ty for idx_o, p in enumerate(cand) if idx_o != anchor_idx),
                default=proj_a,
            )
            overshoot = max(0.0, max_other - proj_a)
            # Favor consistent horizontal molecular span (width > height) so side reagents match paper style
            span_x = max(p[0] for p in cand) - min(p[0] for p in cand)
            span_y = max(p[1] for p in cand) - min(p[1] for p in cand)
            horiz_bonus = 0.45 * (span_x - span_y)
            # ACS carbonyl-upright convention for acyclic amides/ketones/acids: keep C=O strictly vertical (+/-90 deg),
            # with O pointing UP (y-down -> cdy < 0) so identical reagents share one uniform horizontal backbone.
            co_bonus = 0.0
            for ic, io in co_pairs:
                cdx = cand[io][0] - cand[ic][0]
                cdy = cand[io][1] - cand[ic][1]
                clen = math.hypot(cdx, cdy) or 1.0
                if abs(cdx) < 0.25 * clen:
                    co_bonus += 24.0 + (6.0 if cdy < 0.0 else 0.0)
            score = proj_a - 1.4 * overshoot + horiz_bonus + co_bonus - (0.05 if mx < 0 else 0.0)
            if score > best_score:
                best_score = score
                best_pts = cand
    for a, (nx, ny) in zip(frag.atoms, best_pts):
        a["x"], a["y"] = nx, ny
    frag.bbox = _fragment_bbox(frag.atoms)
    frag.cx, frag.cy = _bbox_center(frag.bbox)


def _segment_hits_box(a: Tuple[float, float], b: Tuple[float, float],
                      box: Tuple[float, float, float, float]) -> bool:
    """Does the segment a-b pass through the box (sampled every point)?"""
    steps = max(2, int(math.dist(a, b)))
    for i in range(steps + 1):
        x = a[0] + (b[0] - a[0]) * i / steps
        y = a[1] + (b[1] - a[1]) * i / steps
        if box[0] <= x <= box[2] and box[1] <= y <= box[3]:
            return True
    return False


def _connector_arc_params(
    start_pt: Tuple[float, float],
    end_pt: Tuple[float, float],
    arc_tangent: Tuple[float, float],
    is_entering: bool,
    outward_normal: Optional[Tuple[float, float]] = None,
) -> Tuple[float, float, float, float, float, float]:
    """Compute exact circular arc ``(cx, cy, radius, begin, total, turn)`` in ChemDraw y-up polar frame.

    When the species endpoint lies in the natural forward/outward quadrant relative to ``arc_tangent``
    (``u > 0.18 * chord`` and ``v > 0.10 * chord`` with sweep ``<= 135 deg``), returns the unique
    **G1-tangent circle** (``center = P_join + R * N_out``, ``R = (u^2 + v^2) / (2v)``) whose tangent
    at the cycle join point matches ``arc_tangent`` with **0.0 deg kink**. Otherwise falls back to a
    gentle low-sagitta circular arc curving toward ``arc_tangent``.
    """
    sx, sy = start_pt
    ex, ey = end_pt
    chord = max(math.hypot(ex - sx, ey - sy), 1.0)
    tx, ty = arc_tangent
    tn = math.hypot(tx, ty) or 1.0
    tx, ty = tx / tn, ty / tn

    p_join = end_pt if is_entering else start_pt
    p_end = start_pt if is_entering else end_pt
    dx_d, dy_d = (-tx, -ty) if is_entering else (tx, ty)
    vx, vy = p_end[0] - p_join[0], p_end[1] - p_join[1]

    if outward_normal is not None:
        nx_o, ny_o = outward_normal
        nn = math.hypot(nx_o, ny_o) or 1.0
        nx_o, ny_o = nx_o / nn, ny_o / nn
    else:
        nx_o, ny_o = -dy_d, dx_d
        if vx * nx_o + vy * ny_o < 0.0:
            nx_o, ny_o = -nx_o, -ny_o

    u = vx * dx_d + vy * dy_d
    v = vx * nx_o + vy * ny_o
    if u > 0.18 * chord and v > 0.10 * chord:
        radius = (u * u + v * v) / (2.0 * v)
        total = 2.0 * math.atan2(v, u)
        if 10.0 <= radius <= 500.0 and math.degrees(total) <= 135.0:
            cx = p_join[0] + radius * nx_o
            cy = p_join[1] + radius * ny_o
            begin = math.atan2(-(sy - cy), sx - cx)
            # Verify minor-arc sign so curve departs P_join along +D_dir (toward P_end)
            mid_ang_pos = begin + total / 2.0
            mid_ang_neg = begin - total / 2.0
            # Expected midpoint along the G1-tangent arc from P_join toward P_end
            half_t = total / 2.0
            exp_mx = p_join[0] + radius * (math.sin(half_t) * dx_d + (1.0 - math.cos(half_t)) * nx_o)
            exp_my = p_join[1] + radius * (math.sin(half_t) * dy_d + (1.0 - math.cos(half_t)) * ny_o)
            p_pos = (cx + radius * math.cos(mid_ang_pos), cy - radius * math.sin(mid_ang_pos))
            p_neg = (cx + radius * math.cos(mid_ang_neg), cy - radius * math.sin(mid_ang_neg))
            turn = 1.0 if math.dist(p_pos, (exp_mx, exp_my)) <= math.dist(p_neg, (exp_mx, exp_my)) else -1.0
            return cx, cy, radius, begin, total, turn

    # Gentle fallback arc when geometry does not admit a <=135 deg G1-tangent circle
    ux, uy = (ex - sx) / chord, (ey - sy) / chord
    nx, ny = -uy, ux
    dot_nt = nx * tx + ny * ty
    side = (-1.0 if dot_nt >= 0.0 else 1.0) if is_entering else (1.0 if dot_nt >= 0.0 else -1.0)
    height = min(max(0.13 * chord, 2.2), 8.5)
    radius = chord * chord / (8.0 * height) + height / 2.0
    mx, my = (sx + ex) / 2.0, (sy + ey) / 2.0
    cx = mx - nx * side * (radius - height)
    cy = my - ny * side * (radius - height)
    total = 4.0 * math.atan(2.0 * height / chord)
    begin = math.atan2(-(sy - cy), sx - cx)
    apex = (mx + nx * side * height, my + ny * side * height)
    p_pos = (cx + radius * math.cos(begin + total / 2.0), cy - radius * math.sin(begin + total / 2.0))
    p_neg = (cx + radius * math.cos(begin - total / 2.0), cy - radius * math.sin(begin - total / 2.0))
    turn = 1.0 if math.dist(p_pos, apex) <= math.dist(p_neg, apex) else -1.0
    return cx, cy, radius, begin, total, turn


def _build_cycle_connector_arc(
    start_pt: Tuple[float, float],
    end_pt: Tuple[float, float],
    arc_tangent: Tuple[float, float],
    is_entering: bool,
    ids: _IDGen,
    outward_normal: Optional[Tuple[float, float]] = None,
) -> Tuple[str, int]:
    """Build a ChemDraw curved arc connector that merges tangentially into or peels off a catalytic cycle arc.

    For entering reagents (``is_entering=True``), the arc runs from ``start_pt`` (the species)
    into ``end_pt`` (the cycle arc) curving smoothly into ``arc_tangent`` with no arrowhead. For leaving
    products (``is_entering=False``), the arc runs from ``start_pt`` (the cycle arc) out to
    ``end_pt`` (the product) peeling smoothly off ``arc_tangent`` with a full arrowhead on ``end_pt``.
    """
    cx, cy, radius, begin, total, turn = _connector_arc_params(
        start_pt, end_pt, arc_tangent, is_entering, outward_normal=outward_normal
    )
    pts = [(cx + radius * math.cos(begin + turn * total * k / 16),
            cy - radius * math.sin(begin + turn * total * k / 16)) for k in range(17)]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    aid = ids.next()
    z = ids.next()
    # ChemDraw sweeps an arc anticlockwise on the page from Tail3D through AngularSize to Head3D.
    if turn >= 0.0:
        tail, head = pts[0], pts[-1]
        if is_entering:
            ends = 'ArrowheadHead="None" ArrowheadTail="None"'
        else:
            ends = 'ArrowheadHead="Full"'
    else:
        tail, head = pts[-1], pts[0]
        if is_entering:
            ends = 'ArrowheadHead="None" ArrowheadTail="None"'
        else:
            ends = 'ArrowheadTail="Full" ArrowheadHead="None"'
    xml = (
        f'<arrow id="{aid}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
        f'Z="{z}" FillType="None" LineWidth="{ACS_LINE_WIDTH}" {ends} ArrowheadType="Solid" '
        f'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" '
        f'AngularSize="{math.degrees(total):.2f}" '
        f'Head3D="{head[0]:.2f} {head[1]:.2f} 0" Tail3D="{tail[0]:.2f} {tail[1]:.2f} 0" '
        f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + radius:.2f} {cy:.2f} 0" '
        f'MinorAxisEnd3D="{cx:.2f} {cy - radius:.2f} 0"/>'
    )
    return xml, aid


def _build_paired_kiss_arc(
    start_pt: Tuple[float, float],
    kiss_pt: Tuple[float, float],
    end_pt: Tuple[float, float],
    ids: _IDGen,
) -> Tuple[str, int, List[Tuple[float, float]]]:
    """Build ONE continuous full-headed curved reaction arrow from ``start_pt`` (entering reagent)
    passing through ``kiss_pt`` (tangent contact on the cycle arc / SET badge) to ``end_pt`` (leaving product)."""
    x1, y1 = start_pt
    x2, y2 = kiss_pt
    x3, y3 = end_pt
    denom = 2.0 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    if abs(denom) > 1e-2:
        s1 = x1 * x1 + y1 * y1
        s2 = x2 * x2 + y2 * y2
        s3 = x3 * x3 + y3 * y3
        cx = (s1 * (y2 - y3) + s2 * (y3 - y1) + s3 * (y1 - y2)) / denom
        cy = (s1 * (x3 - x2) + s2 * (x1 - x3) + s3 * (x2 - x1)) / denom
        radius = math.hypot(x1 - cx, y1 - cy)
    else:
        cx, cy, radius = 0.0, 0.0, 1e9

    if 10.0 <= radius <= 500.0:
        # Angles in ChemDraw y-up polar frame: x = cx + r*cos(a), y = cy - r*sin(a)
        a1 = math.atan2(-(y1 - cy), x1 - cx)
        a2 = math.atan2(-(y2 - cy), x2 - cx)
        a3 = math.atan2(-(y3 - cy), x3 - cx)
        ccw_12 = (a2 - a1) % (2.0 * math.pi)
        ccw_13 = (a3 - a1) % (2.0 * math.pi)
        if ccw_12 < ccw_13:
            turn = 1.0
            total = ccw_13
        else:
            turn = -1.0
            total = (a1 - a3) % (2.0 * math.pi)
        if math.degrees(total) > 155.0:
            # Clamp over-curved >155 deg loops to a graceful <=140 deg arc bulging toward kiss_pt
            chord = max(math.hypot(x3 - x1, y3 - y1), 1.0)
            ux, uy = (x3 - x1) / chord, (y3 - y1) / chord
            nx, ny = -uy, ux
            mx, my = (x1 + x3) / 2.0, (y1 + y3) / 2.0
            perp = (x2 - mx) * nx + (y2 - my) * ny
            side = 1.0 if perp >= 0.0 else -1.0
            height = min(max(abs(perp), 0.14 * chord), 0.35 * chord)
            radius = chord * chord / (8.0 * height) + height / 2.0
            cx = mx - nx * side * (radius - height)
            cy = my - ny * side * (radius - height)
            total = 4.0 * math.atan(2.0 * height / chord)
            a1 = math.atan2(-(y1 - cy), x1 - cx)
            apex = (mx + nx * side * height, my + ny * side * height)
            p_pos = (cx + radius * math.cos(a1 + total / 2.0), cy - radius * math.sin(a1 + total / 2.0))
            p_neg = (cx + radius * math.cos(a1 - total / 2.0), cy - radius * math.sin(a1 - total / 2.0))
            turn = 1.0 if math.dist(p_pos, apex) <= math.dist(p_neg, apex) else -1.0
        pts = [(cx + radius * math.cos(a1 + turn * total * k / 16),
                cy - radius * math.sin(a1 + turn * total * k / 16)) for k in range(17)]
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        aid, z = ids.next(), ids.next()
        if turn >= 0.0:
            tail, head = pts[0], pts[-1]
            ends = 'ArrowheadHead="Full" ArrowheadTail="None"'
        else:
            tail, head = pts[-1], pts[0]
            ends = 'ArrowheadTail="Full" ArrowheadHead="None"'
        xml = (
            f'<arrow id="{aid}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
            f'Z="{z}" FillType="None" LineWidth="{ACS_LINE_WIDTH}" {ends} ArrowheadType="Solid" '
            f'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" '
            f'AngularSize="{math.degrees(total):.2f}" '
            f'Head3D="{head[0]:.2f} {head[1]:.2f} 0" Tail3D="{tail[0]:.2f} {tail[1]:.2f} 0" '
            f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + radius:.2f} {cy:.2f} 0" '
            f'MinorAxisEnd3D="{cx:.2f} {cy - radius:.2f} 0"/>'
        )
        return xml, aid, pts

    # Fallback: straight reaction arrow if the 3 points are nearly collinear
    xml, aid = _build_arrow(x1, y1, x3, y3, ids)
    return xml, aid, [start_pt, kiss_pt, end_pt]


def _sample_connector_arc(
    start_pt: Tuple[float, float],
    end_pt: Tuple[float, float],
    arc_tangent: Tuple[float, float],
    is_entering: bool,
    steps: int = 8,
    outward_normal: Optional[Tuple[float, float]] = None,
) -> List[Tuple[float, float]]:
    """Sample points along the exact ChemDraw curved connector arc for bulge collision checks."""
    cx, cy, radius, begin, total, turn = _connector_arc_params(
        start_pt, end_pt, arc_tangent, is_entering, outward_normal=outward_normal
    )
    return [(cx + radius * math.cos(begin + turn * total * k / steps),
             cy - radius * math.sin(begin + turn * total * k / steps)) for k in range(steps + 1)]


def _snug_label_pos(frag: ResolvedFragment, ring: Optional[Tuple[float, float, float, float]] = None) -> Tuple[float, float]:
    """Tightest zero-overlap ``(x, baseline_y)`` for a compound label directly beneath *frag*.

    Horizontally centers the label under the lowest visual band of the structure (e.g., under the
    indane core of an L-shaped organometallic/product species rather than floating under an empty
    corner beneath an upper side-chain arm).
    """
    if getattr(frag.ref, "text", None) or len(frag.atoms) <= 1:
        lbl_x = frag.cx
    else:
        max_atom_y = max(a["y"] for a in frag.atoms)
        bot_atoms = [a for a in frag.atoms if (max_atom_y - a["y"]) <= 18.0]
        if bot_atoms:
            lbl_x = (min(a["x"] for a in bot_atoms) + max(a["x"] for a in bot_atoms)) / 2.0
        else:
            lbl_x = frag.cx
    return lbl_x, _snug_label_y(frag, ring)


def _snug_label_y(frag: ResolvedFragment, ring: Optional[Tuple[float, float, float, float]] = None) -> float:
    """Tightest zero-overlap baseline y for a compound label directly beneath *frag*."""
    if getattr(frag.ref, "text", None):
        base_bottom = frag.bbox[3]
        gap = 10.8
    else:
        max_atom_y = max((a["y"] for a in frag.atoms), default=frag.bbox[3] - _FRAG_PAD_H)
        bottom_has_stacked_nh = any(
            (max_atom_y - a["y"]) < 3.0
            and a.get("symbol") == "N"
            and (a.get("num_hydrogens") or 0) >= 1
            for a in frag.atoms
        )
        bottom_has_het = any(
            (max_atom_y - a["y"]) < 3.0 and (
                a.get("symbol", "C") != "C"
                or a.get("charge")
                or a.get("is_abbreviation")
                or a.get("isotope")
            )
            for a in frag.atoms
        )
        base_bottom = max_atom_y + (9.6 if bottom_has_stacked_nh else (4.2 if bottom_has_het else 0.0))
        gap = 11.4
    if ring is not None:
        base_bottom = max(base_bottom, ring[3])
    return base_bottom + gap


def _layout_catalytic_cycle(
    scheme: SchemeDescriptor,
    ids: _IDGen,
    source_data: Optional[Dict[str, Dict]] = None,
    reference_mol: Optional[Any] = None,
) -> Tuple[str, float]:
    """
    Layout a closed catalytic cycle around a circle centered at (280.0, 240.0)
    with radius R = max(90.0, n_steps * 32.0), chord reaction arrows between
    consecutive intermediates, and radial condition labels outside/inside each arrow.
    """
    from .route_graph import cycle_order

    if not scheme.steps:
        return "", 240.0

    try:
        order = cycle_order(scheme.steps)
        ordered = [scheme.steps[i] for i in order]
    except Exception:
        ordered = list(scheme.steps)

    entry_steps = [s for s in ordered if getattr(s, "entry", False)]
    off_cycle_steps = [s for s in ordered if getattr(s, "off_cycle", False) and not getattr(s, "entry", False)]
    steps = [s for s in ordered if not getattr(s, "entry", False) and not getattr(s, "off_cycle", False)]
    if not steps:
        steps = ordered
        entry_steps = []
        off_cycle_steps = []

    n_steps = len(steps)
    cx, cy = 280.0, 240.0
    if entry_steps:
        cy = 310.0  # leave comfortable headroom above 12 o'clock for pre-catalyst entry
    gap_scale = max(float(getattr(scheme, "gap_scale", 1.0) or 1.0), 0.5)
    has_multi_side = any(len(s.substrates) >= 3 or len(s.products) >= 3 for s in steps)
    base_r = max(84.0 if has_multi_side else 62.0, n_steps * 15.0)
    radius = base_r * gap_scale
    min_r = getattr(scheme, "cycle_min_radius", None)
    if min_r is not None:
        radius = max(radius, float(min_r))
    connector_style = getattr(scheme, "connector_style", "straight") or "straight"

    # Identify each step's true ring intermediate regardless of substrate list order:
    # the ring species of step k is the substrate produced by step (k-1) % n_steps.
    ring_ids: List[str] = []
    for k, step in enumerate(steps):
        prev_prods = set(steps[(k - 1) % n_steps].products) if n_steps >= 2 else set()
        shared = [s for s in step.substrates if s in prev_prods and s in scheme.structures]
        sub_id = shared[0] if shared else (step.substrates[0] if step.substrates else None)
        if not sub_id or sub_id not in scheme.structures:
            raise ValueError(f"Catalytic cycle step {k + 1} has no valid substrate structure.")
        ring_ids.append(sub_id)

    # Prepare one intermediate fragment per step around the ring
    inter_frags: List[_ResolvedFragment] = []
    for k, sub_id in enumerate(ring_ids):
        frag = _resolve_structure(
            scheme.structures[sub_id],
            center_x=cx,
            center_y=cy,
            source_data=source_data,
            reference_mol=reference_mol,
        )
        if frag is None:
            raise ValueError(f"Could not prepare structure '{sub_id}' in catalytic cycle.")
        inter_frags.append(frag)
    # A dashed overlay drawn over an intermediate later (its fragment marked in every one) is
    # part of what the arrows and captions must clear.
    inter_overlays = [scheme.structures[sid].overlays if getattr(scheme.structures[sid], "overlays", ()) else () for sid in ring_ids]
    inter_rel = [_overlay_box(frag.atoms, ov, frag.bonds) for frag, ov in zip(inter_frags, inter_overlays)]

    pad = 5.5 * gap_scale
    min_arrow_len = 22.0
    is_ccw = getattr(scheme, "cycle_direction", "cw") == "ccw"
    start_deg = getattr(scheme, "cycle_start_angle", None)
    explicit_angles = getattr(scheme, "cycle_node_angles", None)
    base_angle = -math.pi / 2.0 + (math.radians(float(start_deg)) if start_deg is not None else 0.0)
    dir_sign = -1.0 if is_ccw else 1.0
    step_ang = 2.0 * math.pi / n_steps

    if explicit_angles is not None and len(explicit_angles) == n_steps:
        # Clock angles in degrees CW from 12 o'clock -> screen radians (y-down, 0 = 3 o'clock, -pi/2 = 12 o'clock)
        angles = [math.radians(float(deg) - 90.0) for deg in explicit_angles]
    else:
        angles = [base_angle + dir_sign * step_ang * k for k in range(n_steps)]

    def _step_arc_bounds(k_idx: int) -> Tuple[float, float]:
        nk_idx = (k_idx + 1) % n_steps
        if is_ccw:
            span_k = (angles[k_idx] - angles[nk_idx]) % (2.0 * math.pi)
            if span_k < 1e-6:
                span_k = 2.0 * math.pi / n_steps
            return angles[k_idx] - span_k, angles[k_idx]
        span_k = (angles[nk_idx] - angles[k_idx]) % (2.0 * math.pi)
        if span_k < 1e-6:
            span_k = 2.0 * math.pi / n_steps
        return angles[k_idx], angles[k_idx] + span_k

    def _frag_sub_boxes(frag: _ResolvedFragment, dx_f: float, dy_f: float, rel: Optional[Tuple[float, float, float, float]], lbl_box: Optional[Tuple[float, float, float, float]]) -> Optional[List[Tuple[float, float, float, float]]]:
        if len(frag.atoms) < 5:
            return None
        subs = [_atom_label_box(a, dx_f, dy_f) for a in frag.atoms]
        # Also include bond midpoints so an arc never slices a long bond between two carbons
        by_idx = {a.get("index"): a for a in frag.atoms if a.get("index") is not None}
        for b in frag.bonds:
            a1, a2 = by_idx.get(b.get("atom1")), by_idx.get(b.get("atom2"))
            if a1 and a2:
                mx_b = (a1["x"] + a2["x"]) / 2.0 + dx_f
                my_b = (a1["y"] + a2["y"]) / 2.0 + dy_f
                subs.append((mx_b - 3.0, my_b - 3.0, mx_b + 3.0, my_b + 3.0))
        if rel is not None:
            subs.append((rel[0] + dx_f, rel[1] + dy_f, rel[2] + dx_f, rel[3] + dy_f))
        if lbl_box is not None:
            subs.append(lbl_box)
        return subs

    # Ensure radius is large enough that structures do not overlap AND every step arc meets clearance
    step_has_side = [
        bool(
            [s for s in steps[k].substrates if s != ring_ids[k]]
            or [p for p in steps[k].products if p != ring_ids[(k + 1) % n_steps]]
            or getattr(steps[k], "enter_text", None)
            or getattr(steps[k], "leave_text", None)
        )
        for k in range(n_steps)
    ]
    # Large multi-atom intermediates (e.g., organometallic complexes) sit slightly outward along their
    # radial ray so the cycle circle stays tight & dense without bloating empty white interior space.
    out_pushes: List[float] = []
    for a_rad, frag in zip(angles, inter_frags):
        if len(frag.atoms) >= 6:
            hw_p = _bbox_width(frag.bbox) / 2.0
            hh_p = _bbox_height(frag.bbox) / 2.0
            rad_ext = abs(math.cos(a_rad)) * hw_p + abs(math.sin(a_rad)) * hh_p
            out_pushes.append(min(rad_ext * 0.34, 16.0))
        else:
            out_pushes.append(0.0)

    for _ in range(36):
        centers = [
            (cx + (radius + op) * math.cos(a), cy + (radius + op) * math.sin(a))
            for a, op in zip(angles, out_pushes)
        ]
        boxes: List[Tuple[float, float, float, float]] = []
        sub_lists: List[Optional[List[Tuple[float, float, float, float]]]] = []
        for (ix, iy), frag, rel in zip(centers, inter_frags, inter_rel):
            dx_, dy_ = ix - frag.cx, iy - frag.cy
            hw = _bbox_width(frag.bbox) / 2.0
            hh = _bbox_height(frag.bbox) / 2.0
            rel_box = (rel[0] + dx_, rel[1] + dy_, rel[2] + dx_, rel[3] + dy_) if rel is not None else None
            lbl_extra = 0.0
            lbl_box = None
            if frag.ref.label:
                lw = max(_estimate_text_width([frag.ref.label]), 8.0)
                lx_b, ly_b = _snug_label_pos(frag, rel)
                lx_b += dx_
                ly_b += dy_
                lbl_extra = max(0.0, ly_b + _DESCENT - (iy + hh))
                lbl_box = (lx_b - lw / 2.0 - 2.0, ly_b - _CAP_HEIGHT, lx_b + lw / 2.0 + 2.0, ly_b + _DESCENT)
            if rel_box is not None:
                boxes.append(_union_box((ix - hw, iy - hh, ix + hw, iy + hh + lbl_extra), rel_box))
            else:
                boxes.append((ix - hw, iy - hh, ix + hw, iy + hh + lbl_extra))
            sub_lists.append(_frag_sub_boxes(frag, dx_, dy_, rel, lbl_box))

        any_struct_overlap = any(
            _boxes_overlap(
                (boxes[i][0] - pad, boxes[i][1] - pad, boxes[i][2] + pad, boxes[i][3] + pad),
                (boxes[j][0] - pad, boxes[j][1] - pad, boxes[j][2] + pad, boxes[j][3] + pad),
            )
            for i in range(n_steps)
            for j in range(i + 1, n_steps)
        )
        arrows_ok = True
        for k in range(n_steps):
            nk = (k + 1) % n_steps
            a_lo, a_hi = _step_arc_bounds(k)
            b_lo, b_hi = (boxes[nk], boxes[k]) if is_ccw else (boxes[k], boxes[nk])
            s_lo, s_hi = (sub_lists[nk], sub_lists[k]) if is_ccw else (sub_lists[k], sub_lists[nk])
            req_len = 30.0 if step_has_side[k] else min_arrow_len
            req_deg = 20.0 if step_has_side[k] else 14.0
            sp = _cycle_arc_span(cx, cy, radius, a_lo, a_hi, b_lo, b_hi, pad, req_len, s_lo, s_hi)
            if sp is None or math.degrees(sp[1] - sp[0]) < req_deg:
                arrows_ok = False
                break
        if not any_struct_overlap and arrows_ok:
            break
        radius += 6.0

    # Ensure comfortable top/left canvas margins even after radius growth
    min_cy_needed = radius + (115.0 if entry_steps else 70.0)
    if cy < min_cy_needed:
        cy = min_cy_needed
    min_cx_needed = radius + 90.0
    if cx < min_cx_needed:
        cx = min_cx_needed

    xml_parts: List[str] = []
    placed_boxes: List[Tuple[float, float, float, float]] = []
    frag_ids: List[int] = []
    final_boxes: List[Tuple[float, float, float, float]] = []
    final_subs: List[Optional[List[Tuple[float, float, float, float]]]] = []
    centers = [
        (cx + (radius + op) * math.cos(a), cy + (radius + op) * math.sin(a))
        for a, op in zip(angles, out_pushes)
    ]
    lowest_y = cy + radius

    # 1. Place intermediate structures around the ring
    for k, ((ix, iy), frag) in enumerate(zip(centers, inter_frags)):
        _shift_atoms(frag.atoms, ix - frag.cx, iy - frag.cy)
        frag.bbox = _fragment_bbox(frag.atoms)
        frag.cx, frag.cy = _bbox_center(frag.bbox)
        frag_xml, _, fid = _build_resolved_fragment(frag, ids)
        xml_parts.append(frag_xml)
        frag_ids.append(fid)

        ring = _overlay_box(frag.atoms, inter_overlays[k], frag.bonds)
        box_y2 = frag.bbox[3]
        lbl_box_f = None
        if frag.ref.label:
            # The number sits snugly below the lowest visual core (or overlay when it reaches lower).
            lbl_x, lbl_y = _snug_label_pos(frag, ring)
            lbl_xml, _ = _build_label_element(frag.ref.label, lbl_x, lbl_y, ids)
            xml_parts.append(lbl_xml)
            box_y2 = lbl_y + _DESCENT
            lw = max(_estimate_text_width([frag.ref.label]), 8.0)
            lbl_box_f = (lbl_x - lw / 2.0 - 2.0, lbl_y - _CAP_HEIGHT, lbl_x + lw / 2.0 + 2.0, box_y2)

        fbox = _union_box((frag.bbox[0] - 2.0, frag.bbox[1] - 2.0, frag.bbox[2] + 2.0, box_y2 + 2.0), ring)
        final_boxes.append(fbox)
        final_subs.append(_frag_sub_boxes(frag, 0.0, 0.0, ring, lbl_box_f))
        placed_boxes.append(fbox)
        lowest_y = max(lowest_y, box_y2)

    # 2. Place the step arrows between consecutive intermediates: arcs of the circle the species
    # sit on (a cycle reads as a ring, BJOC 22-125 scheme 4), or a straight chord for an
    # equilibrium or failed step, and where the arc left between two species is too short.
    arrow_records: List[Tuple[float, float, float, float, int]] = []
    arrow_paths: List[List[Tuple[float, float]]] = []
    for k, step in enumerate(steps):
        nk = (k + 1) % n_steps
        a_lo, a_hi = _step_arc_bounds(k)
        box_lo, box_hi = (final_boxes[nk], final_boxes[k]) if is_ccw else (final_boxes[k], final_boxes[nk])
        sub_lo, sub_hi = (final_subs[nk], final_subs[k]) if is_ccw else (final_subs[k], final_subs[nk])
        span = None
        if n_steps >= 2 and step.arrow_style in (None, "solid", "dashed"):
            span = _cycle_arc_span(cx, cy, radius, a_lo, a_hi, box_lo, box_hi, pad, min_arrow_len, sub_lo, sub_hi)
        if n_steps >= 2 and step.arrow_style == "reversible":
            # Both arcs of the pair cover the span either radius leaves clear.
            half = CYCLE_EQUILIBRIUM_GAP / 2.0
            spans = [_cycle_arc_span(cx, cy, r, a_lo, a_hi, box_lo, box_hi, pad, min_arrow_len, sub_lo, sub_hi)
                     for r in (radius - half, radius + half)]
            if all(spans) and min(e for _, e in spans) - max(b for b, _ in spans) > min_arrow_len / radius:
                start, end = max(b for b, _ in spans), min(e for _, e in spans)
                parts, out_pts, in_pts, arc_id = _build_cycle_equilibrium(
                    cx, cy, radius, start, end, ids, reverse=is_ccw
                )
                xml_parts.extend(parts)
                arrow_records.append((out_pts[0][0], out_pts[0][1], out_pts[-1][0], out_pts[-1][1], arc_id))
                arrow_paths.append(out_pts)
                reach = 3.0 + _BARB_REACH
                for path in (out_pts, in_pts):
                    for a, b in zip(path[::4], path[4::4] + path[-1:]):
                        placed_boxes.append((min(a[0], b[0]) - reach, min(a[1], b[1]) - reach,
                                             max(a[0], b[0]) + reach, max(a[1], b[1]) + reach))
                    lowest_y = max(lowest_y, max(p[1] for p in path) + reach)
                continue
        if span is not None:
            arc_xml, arc_id, path = _build_cycle_arc(cx, cy, radius, span[0], span[1], ids,
                                                     dashed=(step.arrow_style == "dashed"),
                                                     reverse=is_ccw)
            xml_parts.append(arc_xml)
            arrow_records.append((path[0][0], path[0][1], path[-1][0], path[-1][1], arc_id))
            arrow_paths.append(path)
            for a, b in zip(path[::4], path[4::4] + path[-1:]):
                placed_boxes.append((min(a[0], b[0]) - 3.0, min(a[1], b[1]) - 3.0,
                                     max(a[0], b[0]) + 3.0, max(a[1], b[1]) + 3.0))
            lowest_y = max(lowest_y, max(p[1] for p in path) + 3.0)
            continue
        x0, y0 = centers[k]
        x1, y1 = centers[nk]
        dx, dy = x1 - x0, y1 - y0
        t0 = _ray_box_exit_t(x0, y0, dx, dy, final_boxes[k], pad)
        t1 = 1.0 - _ray_box_exit_t(x1, y1, -dx, -dy, final_boxes[nk], pad)
        if t1 <= t0 + 0.14:
            mid_t = (t0 + t1) / 2.0
            t0 = max(0.12, mid_t - 0.08)
            t1 = min(0.88, mid_t + 0.08)
        tx = x0 + dx * t0
        ty = y0 + dy * t0
        hx = x0 + dx * t1
        hy = y0 + dy * t1
        arrow_xml, arrow_id = _build_arrow(
            tx,
            ty,
            hx,
            hy,
            ids,
            dashed=(step.arrow_style == "dashed"),
            nogo=(step.arrow_style == "failed"),
            kind=_arrow_kind(step.arrow_style),
        )
        xml_parts.append(arrow_xml)
        arrow_records.append((tx, ty, hx, hy, arrow_id))
        arrow_paths.append([(tx, ty), (hx, hy)])
        abox = (min(tx, hx) - 1.5, min(ty, hy) - 3.0, max(tx, hx) + 1.5, max(ty, hy) + 3.0)
        placed_boxes.append(abox)
        lowest_y = max(lowest_y, abox[3])

    # 2a-pre. Reserve and emit optional centered annotation inside the catalytic cycle ring BEFORE
    # placing interior below_lines so step captions never collide with cycle_center_text.
    center_lines = [normalize_condition_text(str(t)) for t in (getattr(scheme, "cycle_center_text", None) or []) if str(t).strip()]
    if center_lines:
        block_h = (len(center_lines) - 1) * _LINE_ADVANCE
        c_y0 = cy - block_h / 2.0 + _CAP_HEIGHT / 2.0
        c_w = _estimate_text_width(center_lines)
        c_box = (
            cx - c_w / 2.0 - 4.0,
            c_y0 - _CAP_HEIGHT - 4.0,
            cx + c_w / 2.0 + 4.0,
            c_y0 + block_h + _DESCENT + 4.0,
        )
        placed_boxes.append(c_box)
        c_xml, _ = _build_text_element(center_lines, cx, c_y0, ids, use_formatting=True, base_face=3)
        xml_parts.append(c_xml)

    # 2a. Each step's name and conditions go against the middle of its own arc, outside the
    # circle, before anything entering or leaving is placed (P23): placed after those species,
    # a name was pushed out past them.
    above_of: Dict[int, List[int]] = {}
    below_of: Dict[int, List[int]] = {}
    name_boxes: List[Tuple[float, float, float, float]] = []
    for k, step in enumerate(steps):
        tx, ty, hx, hy, arrow_id = arrow_records[k]
        mx, my = _along(arrow_paths[k], 0.5)
        rx, ry = mx - cx, my - cy
        r_norm = math.hypot(rx, ry)
        if r_norm > 1e-6:
            rx, ry = rx / r_norm, ry / r_norm
        else:
            dx, dy = hx - tx, hy - ty
            c_len = math.hypot(dx, dy) or 1.0
            rx, ry = dy / c_len, -dx / c_len

        above_lines: List[str] = []
        if step.above_arrow and step.above_arrow.text:
            for raw in step.above_arrow.text:
                above_lines.append(normalize_condition_text(raw))

        below_lines: List[str] = []
        if step.below_arrow and step.below_arrow.text:
            for raw in step.below_arrow.text:
                below_lines.append(normalize_condition_text(raw))
        if step.yield_:
            y_str = f"({step.yield_})" if not step.yield_.startswith("(") else step.yield_
            below_lines.append(y_str)

        above_ids: List[int] = []
        below_ids: List[int] = []

        if above_lines:
            if getattr(step, "on_arc_above", False):
                block_h = max(0, len(above_lines) - 1) * _LINE_ADVANCE + _CAP_HEIGHT + _DESCENT
                py_t = my - block_h / 2.0 + _CAP_HEIGHT
                tbox = _text_box_at(above_lines, mx, py_t)
                # Reserve pill footprint directly on the arc midpoint so side species route cleanly around it
                pill_pad_x, pill_pad_y = 6.0, 4.0
                pbox = (tbox[0] - pill_pad_x, tbox[1] - pill_pad_y, tbox[2] + pill_pad_x, tbox[3] + pill_pad_y)
                placed_boxes.append(pbox)
                name_boxes.append(pbox)
                txt_xml, txt_id = _build_text_element(
                    above_lines, mx, py_t, ids, use_formatting=True
                )
                xml_parts.append(txt_xml)
                above_ids.append(txt_id)
                lowest_y = max(lowest_y, pbox[3])
            else:
                placed = _place_near_arc(above_lines, mx, my, rx, ry, placed_boxes, (cx, cy))
                if placed is None:
                    placed = _place_radial_text(above_lines, mx, my, rx, ry, placed_boxes)
                if placed is not None:
                    px_t, py_t, tbox = placed
                    placed_boxes.append((tbox[0] - 2.0, tbox[1] - 2.0, tbox[2] + 2.0, tbox[3] + 2.0))
                    name_boxes.append(tbox)
                    txt_xml, txt_id = _build_text_element(
                        above_lines, px_t, py_t, ids, use_formatting=True
                    )
                    xml_parts.append(txt_xml)
                    above_ids.append(txt_id)
                    lowest_y = max(lowest_y, tbox[3])

        if below_lines:
            # Try radially inside first; fall back to beside the arc outside if interior is tight
            placed = _place_radial_text(
                below_lines, mx, my, -rx, -ry, placed_boxes, max_dist=radius * 0.58
            )
            if placed is None:
                placed = _place_near_arc(below_lines, mx, my, rx, ry, placed_boxes, (cx, cy))
            if placed is None:
                placed = _place_radial_text(below_lines, mx, my, rx, ry, placed_boxes)
            if placed is not None:
                px_t, py_t, tbox = placed
                placed_boxes.append((tbox[0] - 2.0, tbox[1] - 2.0, tbox[2] + 2.0, tbox[3] + 2.0))
                name_boxes.append(tbox)
                txt_xml, txt_id = _build_text_element(
                    below_lines, px_t, py_t, ids, use_formatting=True
                )
                xml_parts.append(txt_xml)
                below_ids.append(txt_id)
                lowest_y = max(lowest_y, tbox[3])
        above_of[k], below_of[k] = above_ids, below_ids

    # 2a-post. Place pre-catalyst entry steps and off-cycle branches BEFORE side connectors (2b)
    # so entering/leaving species and curved arcs automatically steer clear of entry arrows & labels.
    ring_id_to_index = {ring_ids[k]: k for k in range(n_steps)}
    entry_metadata: List[Dict[str, Any]] = []
    for estep in entry_steps + off_cycle_steps:
        is_off = getattr(estep, "off_cycle", False) and not getattr(estep, "entry", False)
        if is_off:
            target_id = next((s for s in estep.substrates if s in ring_id_to_index), None)
            branch_id = next((p for p in estep.products if p in scheme.structures and p != target_id), None)
            co_ids = [s for s in estep.substrates if s != target_id]
        else:
            branch_id = estep.substrates[0] if estep.substrates else None
            target_id = next((p for p in estep.products if p in ring_id_to_index), None)
            co_ids = list(estep.substrates[1:])
        if not branch_id or branch_id not in scheme.structures or target_id not in ring_id_to_index:
            continue
        tk = ring_id_to_index[target_id]
        tbox = final_boxes[tk]
        tx_center, ty_center = centers[tk]
        ang_b = angles[tk]
        rx_b, ry_b = math.cos(ang_b), math.sin(ang_b)
        branch_arrow_len = 42.0
        b_frag = _resolve_structure(
            scheme.structures[branch_id],
            center_x=tx_center + rx_b * 80.0,
            center_y=ty_center + ry_b * 80.0,
            source_data=source_data,
            reference_mol=reference_mol,
        )
        if b_frag is None:
            continue
        bw, bh_f = _bbox_width(b_frag.bbox), _bbox_height(b_frag.bbox)
        lbl_h = 16.0 if b_frag.ref.label else 0.0
        t_exit_t = _ray_box_exit_t(tx_center, ty_center, rx_b * 100.0, ry_b * 100.0, tbox, 6.0) * 100.0
        b_half_proj = abs(rx_b) * (bw / 2.0 + 6.0) + abs(ry_b) * (bh_f / 2.0 + (lbl_h if ry_b < -0.5 else 0.0) + 6.0)
        b_dist = t_exit_t + branch_arrow_len + b_half_proj
        bx_c, by_c = tx_center + rx_b * b_dist, ty_center + ry_b * b_dist
        for extra_d in range(0, 140, 8):
            cand_x, cand_y = tx_center + rx_b * (b_dist + extra_d), ty_center + ry_b * (b_dist + extra_d)
            cand_box = (cand_x - bw / 2.0 - 4.0, cand_y - bh_f / 2.0 - 4.0, cand_x + bw / 2.0 + 4.0, cand_y + bh_f / 2.0 + lbl_h + 4.0)
            if not any(_boxes_overlap(cand_box, ob) for ob in placed_boxes):
                bx_c, by_c = cand_x, cand_y
                break
        _shift_atoms(b_frag.atoms, bx_c - b_frag.cx, by_c - b_frag.cy)
        b_frag.bbox = _fragment_bbox(b_frag.atoms)
        b_frag.cx, b_frag.cy = _bbox_center(b_frag.bbox)
        b_xml, _, b_fid = _build_resolved_fragment(b_frag, ids)
        xml_parts.append(b_xml)
        b_y2 = b_frag.bbox[3]
        if b_frag.ref.label:
            lbl_y = b_frag.bbox[3] + 14.0
            lbl_xml, _ = _build_label_element(b_frag.ref.label, b_frag.cx, lbl_y, ids)
            xml_parts.append(lbl_xml)
            b_y2 = lbl_y + _DESCENT
        bbox_placed = (b_frag.bbox[0] - 2.0, b_frag.bbox[1] - 2.0, b_frag.bbox[2] + 2.0, b_y2 + 2.0)
        placed_boxes.append(bbox_placed)
        name_boxes.append(bbox_placed)
        lowest_y = max(lowest_y, b_y2)

        if abs(rx_b) < 0.15 and ry_b < -0.5:
            ax_ring, ay_ring = tx_center, tbox[1] - 6.0
            ax_br, ay_br = tx_center, b_y2 + 6.0
            if ay_ring - ay_br < 20.0:
                ay_br = ay_ring - 20.0
        else:
            ax_ring = tx_center + rx_b * t_exit_t
            ay_ring = ty_center + ry_b * t_exit_t
            b_in_t = _ray_box_exit_t(b_frag.cx, b_frag.cy, -rx_b * 100.0, -ry_b * 100.0, bbox_placed, 4.0) * 100.0
            ax_br = b_frag.cx - rx_b * b_in_t
            ay_br = b_frag.cy - ry_b * b_in_t

        if is_off:
            a_tail_x, a_tail_y, a_head_x, a_head_y = ax_ring, ay_ring, ax_br, ay_br
        else:
            a_tail_x, a_tail_y, a_head_x, a_head_y = ax_br, ay_br, ax_ring, ay_ring
        earrow_xml, earrow_id = _build_arrow(
            a_tail_x, a_tail_y, a_head_x, a_head_y, ids,
            dashed=(estep.arrow_style == "dashed"),
            kind=_arrow_kind(estep.arrow_style),
        )
        xml_parts.append(earrow_xml)
        arr_box = (min(a_tail_x, a_head_x) - 3.0, min(a_tail_y, a_head_y) - 3.0,
                   max(a_tail_x, a_head_x) + 3.0, max(a_tail_y, a_head_y) + 3.0)
        placed_boxes.append(arr_box)
        name_boxes.append(arr_box)
        xmid, ymid = (a_tail_x + a_head_x) / 2.0, (a_tail_y + a_head_y) / 2.0
        adx, ady = a_head_x - a_tail_x, a_head_y - a_tail_y
        alen = math.hypot(adx, ady) or 1.0
        nx_b, ny_b = -ady / alen, adx / alen
        e_above_ids: List[int] = []
        e_below_ids: List[int] = []
        e_above_w = 0.0
        if estep.above_arrow and estep.above_arrow.text:
            e_lines = [normalize_condition_text(r) for r in estep.above_arrow.text]
            bh = (len(e_lines) - 1) * _LINE_ADVANCE
            e_above_w = _estimate_text_width(e_lines)
            if abs(rx_b) < 0.15 and ry_b < -0.5:
                tx_a, ty_a = xmid + 8.0, ymid - bh / 2.0 + _CAP_HEIGHT / 2.0
                t_xml, t_id = _build_text_element(e_lines, tx_a, ty_a, ids, justification="Left", use_formatting=True)
                tb_a = (tx_a - 2.0, ty_a - _CAP_HEIGHT - 2.0, tx_a + e_above_w + 4.0, ty_a + bh + _DESCENT + 2.0)
            else:
                just_a = "Left" if nx_b > 0.25 else ("Right" if nx_b < -0.25 else "Center")
                tx_a, ty_a = xmid + nx_b * 10.0, ymid + ny_b * 10.0 - bh / 2.0 + _CAP_HEIGHT / 2.0
                t_xml, t_id = _build_text_element(e_lines, tx_a, ty_a, ids, justification=just_a, use_formatting=True)
                if just_a == "Left":
                    tb_a = (tx_a - 2.0, ty_a - _CAP_HEIGHT - 2.0, tx_a + e_above_w + 4.0, ty_a + bh + _DESCENT + 2.0)
                elif just_a == "Right":
                    tb_a = (tx_a - e_above_w - 4.0, ty_a - _CAP_HEIGHT - 2.0, tx_a + 2.0, ty_a + bh + _DESCENT + 2.0)
                else:
                    tb_a = (tx_a - e_above_w / 2.0 - 2.0, ty_a - _CAP_HEIGHT - 2.0, tx_a + e_above_w / 2.0 + 2.0, ty_a + bh + _DESCENT + 2.0)
            xml_parts.append(t_xml)
            placed_boxes.append(tb_a)
            name_boxes.append(tb_a)
            e_above_ids.append(t_id)
        if estep.below_arrow and estep.below_arrow.text:
            e_lines = [normalize_condition_text(r) for r in estep.below_arrow.text]
            bh = (len(e_lines) - 1) * _LINE_ADVANCE
            e_below_w = _estimate_text_width(e_lines)
            if abs(rx_b) < 0.15 and ry_b < -0.5:
                tx_b, ty_b = xmid - 8.0, ymid - bh / 2.0 + _CAP_HEIGHT / 2.0
                t_xml, t_id = _build_text_element(e_lines, tx_b, ty_b, ids, justification="Right", use_formatting=True)
                tb_b = (tx_b - e_below_w - 4.0, ty_b - _CAP_HEIGHT - 2.0, tx_b + 2.0, ty_b + bh + _DESCENT + 2.0)
            else:
                just_b = "Left" if -nx_b > 0.25 else ("Right" if -nx_b < -0.25 else "Center")
                tx_b, ty_b = xmid - nx_b * 10.0, ymid - ny_b * 10.0 - bh / 2.0 + _CAP_HEIGHT / 2.0
                t_xml, t_id = _build_text_element(e_lines, tx_b, ty_b, ids, justification=just_b, use_formatting=True)
                if just_b == "Left":
                    tb_b = (tx_b - 2.0, ty_b - _CAP_HEIGHT - 2.0, tx_b + e_below_w + 4.0, ty_b + bh + _DESCENT + 2.0)
                elif just_b == "Right":
                    tb_b = (tx_b - e_below_w - 4.0, ty_b - _CAP_HEIGHT - 2.0, tx_b + 2.0, ty_b + bh + _DESCENT + 2.0)
                else:
                    tb_b = (tx_b - e_below_w / 2.0 - 2.0, ty_b - _CAP_HEIGHT - 2.0, tx_b + e_below_w / 2.0 + 2.0, ty_b + bh + _DESCENT + 2.0)
            xml_parts.append(t_xml)
            placed_boxes.append(tb_b)
            name_boxes.append(tb_b)
            e_below_ids.append(t_id)
        co_fids: List[int] = []
        for idx_co, co_id in enumerate(co_ids):
            co_struct = scheme.structures.get(co_id)
            if co_struct is None:
                continue
            co_frag = _resolve_structure(
                co_struct,
                center_x=xmid + max(54.0, e_above_w + 26.0) + 48.0 * idx_co,
                center_y=ymid - 6.0,
                source_data=source_data,
                reference_mol=reference_mol,
            )
            if co_frag is None:
                continue
            co_cx = xmid + max(38.0, e_above_w + 18.0) + _bbox_width(co_frag.bbox) / 2.0 + 48.0 * idx_co
            _shift_atoms(co_frag.atoms, co_cx - co_frag.cx, (ymid - 6.0) - co_frag.cy)
            co_frag.bbox = _fragment_bbox(co_frag.atoms)
            co_frag.cx, co_frag.cy = _bbox_center(co_frag.bbox)
            co_xml, _, co_fid = _build_resolved_fragment(co_frag, ids)
            xml_parts.append(co_xml)
            co_y2 = co_frag.bbox[3]
            if co_frag.ref.label:
                cl_xml, _ = _build_label_element(co_frag.ref.label, co_frag.cx, co_frag.bbox[3] + 14.0, ids)
                xml_parts.append(cl_xml)
                co_y2 = co_frag.bbox[3] + 14.0 + _DESCENT
            cbox = (co_frag.bbox[0] - 2.0, co_frag.bbox[1] - 2.0, co_frag.bbox[2] + 2.0, co_y2 + 2.0)
            placed_boxes.append(cbox)
            name_boxes.append(cbox)
            co_end = _connector_near_end(co_frag.atoms, (xmid, ymid))
            if connector_style == "curved":
                c_xml, _ = _build_cycle_connector_arc(co_end, (xmid, ymid), (adx / alen, ady / alen), True, ids)
            else:
                c_xml, _ = _build_arrow(co_end[0], co_end[1], xmid, ymid, ids)
            xml_parts.append(c_xml)
            co_fids.append(co_fid)
        entry_metadata.append({
            "reactant_ids": ([frag_ids[tk]] + co_fids) if is_off else ([b_fid] + co_fids),
            "product_ids": [b_fid] if is_off else [frag_ids[tk]],
            "arrow_id": earrow_id,
            "above_ids": e_above_ids,
            "below_ids": e_below_ids,
        })

    # 2b. Place entering reactants and departing products on radial connectors.
    # The ring intermediate drawn after step k is steps[k+1].substrates[0]; any other
    # species listed for the step enters or leaves the cycle there. Without this the
    # cycle only shows its intermediates and silently drops ArX / ArB(OH)2 / product.
    extra_in: Dict[int, List[int]] = {}
    extra_out: Dict[int, List[int]] = {}
    side_boxes: List[Tuple[float, float, float, float]] = []
    ring_sub_boxes: List[Tuple[float, float, float, float]] = [
        sb for subs, fb in zip(final_subs, final_boxes) for sb in (subs if subs else [fb])
    ]
    non_ring_obs: List[Tuple[float, float, float, float]] = list(placed_boxes[n_steps:])
    side_sub_boxes: List[Tuple[float, float, float, float]] = []
    cycle_warnings: List[str] = []
    for k, step in enumerate(steps):
        nk = (k + 1) % n_steps
        ring_here = ring_ids[k]
        ring_next = ring_ids[nk]
        entering = [s for s in step.substrates if s != ring_here]
        leaving = [p for p in step.products if p != ring_next]
        enter_texts = [normalize_condition_text(str(t)) for t in (getattr(step, "enter_text", None) or []) if str(t).strip()]
        leave_texts = [normalize_condition_text(str(t)) for t in (getattr(step, "leave_text", None) or []) if str(t).strip()]
        if not entering and not leaving and not enter_texts and not leave_texts:
            continue

        tx, ty, hx, hy, _aid = arrow_records[k]

        # Rule C (Paired side conversion on one step, e.g. 2 -> [SET] -> C):
        # When one entering reagent and one leaving product share a curved cycle arc, draw ONE
        # continuous full-headed curved arrow running from the entering reagent through the arc
        # midpoint (behind any on_arc SET pill) to the leaving product, with leave_text stacked
        # neatly beside that arc (no cluttered 3-stub fan).
        if connector_style == "curved" and len(entering) == 1 and len(leaving) == 1:
            mx_k, my_k = _along(arrow_paths[k], 0.5)
            rmx, rmy = mx_k - cx, my_k - cy
            rm_norm = math.hypot(rmx, rmy) or 1.0
            rmx, rmy = rmx / rm_norm, rmy / rm_norm
            tmx, tmy = (-dir_sign * rmy, dir_sign * rmx)  # unit cycle tangent at kiss midpoint
            paired_ends: Dict[str, Tuple[float, float]] = {}
            paired_ok = True
            for kind, sid, t_dir_s in (("in", entering[0], -1.0), ("out", leaving[0], 1.0)):
                struct = scheme.structures.get(sid)
                if struct is None:
                    paired_ok = False
                    continue
                frag = _resolve_structure(
                    struct, center_x=cx, center_y=cy, source_data=source_data, reference_mol=reference_mol,
                )
                if frag is None:
                    paired_ok = False
                    continue
                eff_anchor = getattr(struct, "anchor_atom", None)
                if eff_anchor is None and not getattr(struct, "orientation", None):
                    rad_atoms = [
                        i_a for i_a, a_d in enumerate(frag.atoms)
                        if a_d.get("radical") or a_d.get("num_radical_electrons")
                    ]
                    if len(rad_atoms) == 1:
                        eff_anchor = rad_atoms[0]
                # Outward-balanced upstream/downstream rays measured directly from the SET kiss midpoint so
                # angle(e_in - kiss, e_out - kiss) >= 108 deg, the 3-point circumcircle passes dead-center
                # through (mx_k, my_k) with AngularSize <= 144 deg, and the outgoing curve peels cleanly
                # away from the downstream cycle arc.
                sx0 = 0.56 * rmx + t_dir_s * 0.83 * tmx
                sy0 = 0.56 * rmy + t_dir_s * 0.83 * tmy
                sn0 = math.hypot(sx0, sy0) or 1.0
                sx0, sy0 = sx0 / sn0, sy0 / sn0
                if eff_anchor is not None and not getattr(struct, "orientation", None):
                    _orient_side_fragment_toward_anchor(frag, int(eff_anchor), (-sx0, -sy0))
                ring = _overlay_box(frag.atoms, getattr(struct, "overlays", ()), frag.bonds)
                f_hw, f_hh = _bbox_width(frag.bbox) / 2.0, _bbox_height(frag.bbox) / 2.0
                if frag.ref.label:
                    lx_p0, ly_p0 = _snug_label_pos(frag, ring)
                    label_dy = ly_p0 - frag.cy
                else:
                    lx_p0, ly_p0, label_dy = frag.cx, frag.bbox[3], None
                bottom = (frag.cy + label_dy + _DESCENT) if label_dy is not None else frag.bbox[3]
                base_box = _union_box((frag.bbox[0] - 2.0, frag.bbox[1] - 2.0, frag.bbox[2] + 2.0, bottom + 2.0), ring)
                lbl_rel_box = None
                if frag.ref.label and label_dy is not None:
                    lw_p = max(_estimate_text_width([frag.ref.label]), 8.0)
                    lbl_rel_box = (lx_p0 - lw_p / 2.0 - 2.0, ly_p0 - _CAP_HEIGHT - 1.0, lx_p0 + lw_p / 2.0 + 2.0, ly_p0 + _DESCENT + 1.0)
                dist0 = max(18.0, abs(sx0) * f_hw + abs(sy0) * f_hh + 12.0)
                far_cycle_k = [op for op in arrow_paths[k] if math.dist(op, (mx_k, my_k)) > 15.0]
                placed_pair = None
                best_pair_cost = float("inf")
                for ang_off in (0.0, 0.16, -0.16, 0.32, -0.32, 0.48, -0.48):
                    ca, sa = math.cos(ang_off), math.sin(ang_off)
                    rx_t, ry_t = sx0 * ca - sy0 * sa, sx0 * sa + sy0 * ca
                    for trial in range(0, 141, 3):
                        ox = (mx_k + rx_t * (dist0 + trial)) - frag.cx
                        oy = (my_k + ry_t * (dist0 + trial)) - frag.cy
                        fbox = (base_box[0] + ox, base_box[1] + oy, base_box[2] + ox, base_box[3] + oy)
                        grown = (fbox[0] - _SIDE_GAP, fbox[1] - _SIDE_GAP, fbox[2] + _SIDE_GAP, fbox[3] + _SIDE_GAP)
                        if any(_boxes_overlap(grown, ob) for ob in placed_boxes):
                            continue
                        ex_p, ey_p = _connector_near_end(frag.atoms, (mx_k, my_k), ox, oy, anchor_idx=eff_anchor)
                        d_kiss = math.dist((ex_p, ey_p), (mx_k, my_k))
                        if d_kiss < 16.0:
                            continue
                        if lbl_rel_box is not None:
                            lbox_cand = (lbl_rel_box[0] + ox, lbl_rel_box[1] + oy, lbl_rel_box[2] + ox, lbl_rel_box[3] + oy)
                            if _segment_hits_box((mx_k, my_k), (ex_p, ey_p), lbox_cand):
                                continue
                        ang_pen = 0.0
                        if kind == "out" and "in" in paired_ends:
                            vx1, vy1 = paired_ends["in"][0] - mx_k, paired_ends["in"][1] - my_k
                            vx2, vy2 = ex_p - mx_k, ey_p - my_k
                            n1 = math.hypot(vx1, vy1) or 1.0
                            n2 = math.hypot(vx2, vy2) or 1.0
                            cos_k = (vx1 * vx2 + vy1 * vy2) / (n1 * n2)
                            # Require obtuse angle >= 108 deg at kiss_pt (cos <= -0.31) so circumcircle stays <= 144 deg
                            if cos_k > -0.31:
                                ang_pen = 300.0 * (cos_k + 0.31)
                            _, _, k_preview = _build_paired_kiss_arc(paired_ends["in"], (mx_k, my_k), (ex_p, ey_p), _IDGen(99000))
                            if lbl_rel_box is not None:
                                lbox_cand = (lbl_rel_box[0] + ox, lbl_rel_box[1] + oy, lbl_rel_box[2] + ox, lbl_rel_box[3] + oy)
                                if any(_segment_hits_box(k_preview[pi], k_preview[pi + 1], lbox_cand) for pi in range(len(k_preview) - 1)):
                                    continue
                            # Prefer paired kiss arc cleanly separated from the cycle arc outside the SET badge
                            if any(
                                math.dist(kp, op) < 4.5
                                for kp in k_preview[1:-1]
                                if math.dist(kp, (mx_k, my_k)) > 15.0
                                for op in far_cycle_k
                            ):
                                ang_pen += 20.0
                        cost_p = d_kiss + 14.0 * abs(ang_off) + ang_pen
                        if cost_p < best_pair_cost:
                            best_pair_cost = cost_p
                            placed_pair = (ox, oy, ex_p, ey_p)
                        break
                if placed_pair is None:
                    ox = (mx_k + sx0 * (dist0 + 18.0)) - frag.cx
                    oy = (my_k + sy0 * (dist0 + 18.0)) - frag.cy
                    ex_p, ey_p = _connector_near_end(frag.atoms, (mx_k, my_k), ox, oy, anchor_idx=eff_anchor)
                else:
                    ox, oy, ex_p, ey_p = placed_pair
                _shift_atoms(frag.atoms, ox, oy)
                frag.bbox = _fragment_bbox(frag.atoms)
                frag.cx, frag.cy = _bbox_center(frag.bbox)
                ring = _overlay_box(frag.atoms, getattr(struct, "overlays", ()), frag.bonds)
                frag_xml, _, fid = _build_resolved_fragment(frag, ids)
                xml_parts.append(frag_xml)
                box_y2 = frag.bbox[3]
                lbl_x_p = frag.cx
                if frag.ref.label:
                    lbl_x_p, lbl_y_snug = _snug_label_pos(frag, ring)
                    lbl_y = frag.cy + label_dy if label_dy is not None else lbl_y_snug
                    lbl_xml, _ = _build_label_element(frag.ref.label, lbl_x_p, lbl_y, ids)
                    xml_parts.append(lbl_xml)
                    box_y2 = lbl_y + _DESCENT
                fbox = _union_box((frag.bbox[0] - 2.0, frag.bbox[1] - 2.0, frag.bbox[2] + 2.0, box_y2 + 2.0), ring)
                placed_boxes.append(fbox)
                side_boxes.append(fbox)
                lbl_box_p = None
                if frag.ref.label:
                    lw_p2 = max(_estimate_text_width([frag.ref.label]), 8.0)
                    lbl_box_p = (lbl_x_p - lw_p2 / 2.0 - 2.0, lbl_y - _CAP_HEIGHT, lbl_x_p + lw_p2 / 2.0 + 2.0, lbl_y + _DESCENT)
                p_subs = _frag_sub_boxes(frag, 0.0, 0.0, ring, lbl_box_p) or [fbox]
                side_sub_boxes.extend(p_subs)
                non_ring_obs.extend(p_subs)
                lowest_y = max(lowest_y, box_y2)
                paired_ends[kind] = (ex_p, ey_p)
                if kind == "in":
                    extra_in.setdefault(k, []).append(fid)
                else:
                    extra_out.setdefault(k, []).append(fid)

            if paired_ok and "in" in paired_ends and "out" in paired_ends:
                kiss_xml, _, kiss_pts = _build_paired_kiss_arc(
                    paired_ends["in"], (mx_k, my_k), paired_ends["out"], ids
                )
                xml_parts.append(kiss_xml)
                # Stack any leave_text (e.g. "-H+, -CO2") snugly inside the concave crook of the kiss arc
                # BEFORE adding kiss_box (check against actual curve segments + atom/label sub-boxes so the
                # outer rectangle of the curve never pushes byproducts far out into empty space!).
                if leave_texts:
                    split_lines = [part.strip() for lt in leave_texts for part in lt.split(",") if part.strip()]
                    if not split_lines:
                        split_lines = leave_texts
                    tw_l = max(_estimate_text_width(split_lines), 16.0)
                    bh_l = max(0, len(split_lines) - 1) * _LINE_ADVANCE + _CAP_HEIGHT + _DESCENT
                    k_mid = kiss_pts[len(kiss_pts) // 2]
                    lt_obs = ring_sub_boxes + non_ring_obs
                    placed_lt = None
                    best_lt_cost = float("inf")
                    for ang_l in (0.0, -0.22, 0.22, -0.44, 0.44, -0.68, 0.68):
                        ca, sa = math.cos(ang_l), math.sin(ang_l)
                        dx_l, dy_l = rmx * ca - rmy * sa, rmx * sa + rmy * ca
                        for d_l in range(12, 86, 2):
                            cand_lt_cost = d_l + 6.0 * abs(ang_l)
                            if cand_lt_cost >= best_lt_cost:
                                break
                            lx_c = k_mid[0] + dx_l * d_l
                            ly_c = k_mid[1] + dy_l * d_l
                            by_l = ly_c - bh_l / 2.0 + _CAP_HEIGHT
                            tb_l = (lx_c - tw_l / 2.0 - 2.0, by_l - _CAP_HEIGHT - 2.0, lx_c + tw_l / 2.0 + 2.0, by_l + max(0, len(split_lines) - 1) * _LINE_ADVANCE + _DESCENT + 2.0)
                            tb_l_pad = (tb_l[0] - 3.0, tb_l[1] - 3.0, tb_l[2] + 3.0, tb_l[3] + 3.0)
                            if any(_boxes_overlap(tb_l_pad, ob) for ob in lt_obs):
                                continue
                            if any(_segment_hits_box(kiss_pts[pi], kiss_pts[pi + 1], tb_l_pad) for pi in range(len(kiss_pts) - 1)):
                                continue
                            placed_lt = (lx_c, by_l, tb_l)
                            best_lt_cost = cand_lt_cost
                            break
                    if placed_lt is not None:
                        lx_c, by_l, tb_l = placed_lt
                        lt_xml, _ = _build_text_element(split_lines, lx_c, by_l, ids, justification="Center", use_formatting=True)
                        xml_parts.append(lt_xml)
                        placed_boxes.append(tb_l)
                        non_ring_obs.append(tb_l)
                        lowest_y = max(lowest_y, tb_l[3])
                kiss_box = (
                    min(p[0] for p in kiss_pts) - 2.0, min(p[1] for p in kiss_pts) - 2.0,
                    max(p[0] for p in kiss_pts) + 2.0, max(p[1] for p in kiss_pts) + 2.0,
                )
                placed_boxes.append(kiss_box)
                non_ring_obs.append(kiss_box)
                continue

        for kind, sids in (("in", entering), ("out", leaving)):
            n_kind = len(sids)
            for j, sid in enumerate(sids):
                struct = scheme.structures.get(sid)
                if struct is None:
                    continue
                # Stagger along the arc AND fan the outward ray when multiple species share one
                # step so species 2's connector never cuts through species 1 or a wide step name.
                if n_kind == 1:
                    frac_list = [0.46, 0.36, 0.56, 0.28] if kind == "in" else [0.50, 0.40, 0.60, 0.68]
                    fan_rad = 0.0
                else:
                    if kind == "in":
                        base_f = 0.14 + 0.20 * (j / (n_kind - 1))
                        # If no leaving species occupy the far end of the arc, allow flanking the step name
                        frac_list = [base_f, 0.84, 0.10, 0.72] if not leaving else [base_f, 0.10, 0.28]
                    else:
                        base_f = 0.66 + 0.20 * (j / (n_kind - 1))
                        frac_list = [base_f, 0.16, 0.90, 0.28] if not entering else [base_f, 0.90, 0.72]
                    fan_rad = math.radians((j - (n_kind - 1) / 2.0) * 24.0)

                frag = _resolve_structure(
                    struct,
                    center_x=cx,
                    center_y=cy,
                    source_data=source_data,
                    reference_mol=reference_mol,
                )
                if frag is None:
                    continue
                eff_anchor = getattr(struct, "anchor_atom", None)
                if eff_anchor is None and not getattr(struct, "orientation", None):
                    rad_atoms = [
                        i_a for i_a, a_d in enumerate(frag.atoms)
                        if a_d.get("radical") or a_d.get("num_radical_electrons")
                    ]
                    if len(rad_atoms) == 1:
                        eff_anchor = rad_atoms[0]
                if eff_anchor is not None and not getattr(struct, "orientation", None):
                    ax0_t, ay0_t = _along(arrow_paths[k], frac_list[0])
                    _orient_side_fragment_toward_anchor(frag, int(eff_anchor), (cx - ax0_t, cy - ay0_t))
                ring = _overlay_box(frag.atoms, getattr(struct, "overlays", ()), frag.bonds)
                blockers = name_boxes + side_sub_boxes + ring_sub_boxes
                all_obs = ring_sub_boxes + non_ring_obs
                other_arc_pts = [pt for m_i, ap in enumerate(arrow_paths) if m_i != k for pt in ap]
                chosen: Optional[Tuple[float, float, float, float, float, float, bool, Optional[float]]] = None
                chosen_cost = float("inf")
                fallback_choice = None
                angle_trials = (0.0, 0.22, -0.22, 0.44, -0.44) if n_kind > 1 else (0.0, 0.18, -0.18, 0.36, -0.36, 0.56, -0.56)
                for frac_idx, frac in enumerate(frac_list):
                    ax, ay = _along(arrow_paths[k], frac)
                    sx0, sy0 = ax - cx, ay - cy
                    s_norm = math.hypot(sx0, sy0) or 1.0
                    sx0, sy0 = sx0 / s_norm, sy0 / s_norm
                    arc_tan_k = (-dir_sign * sy0, dir_sign * sx0)  # unit tangent along cycle travel direction (y-down)
                    # Shallow tangential entry/exit ray (~38 deg off cycle tangent) so the G1-tangent
                    # circular arc stays short (20-38 pt) and glides into/out of the cycle with 0 deg kink.
                    if connector_style == "curved" and n_kind == 1:
                        t_sign = -1.0 if kind == "in" else 1.0
                        bx_s = 0.64 * sx0 + t_sign * 0.77 * arc_tan_k[0]
                        by_s = 0.64 * sy0 + t_sign * 0.77 * arc_tan_k[1]
                        b_norm = math.hypot(bx_s, by_s) or 1.0
                        sx, sy = bx_s / b_norm, by_s / b_norm
                    else:
                        cf, sf = math.cos(fan_rad), math.sin(fan_rad)
                        sx, sy = sx0 * cf - sy0 * sf, sx0 * sf + sy0 * cf
                    f_hw = _bbox_width(frag.bbox) / 2.0
                    f_hh = _bbox_height(frag.bbox) / 2.0
                    # Uniformly place compound numbers snugly below their structure (Nature/JACS convention)
                    label_above = False
                    if not frag.ref.label:
                        label_dy = None
                        lbl_base_box = None
                    else:
                        lx_s, ly_s = _snug_label_pos(frag, ring)
                        label_dy = ly_s - frag.cy
                        lw_s = max(_estimate_text_width([frag.ref.label]), 8.0)
                        lbl_base_box = (lx_s - lw_s / 2.0 - 2.0, ly_s - _CAP_HEIGHT, lx_s + lw_s / 2.0 + 2.0, ly_s + _DESCENT)
                    top = frag.bbox[1]
                    bottom = (frag.cy + label_dy + _DESCENT) if label_dy is not None else frag.bbox[3]
                    base_box = _union_box((frag.bbox[0] - 2.0, top - 2.0, frag.bbox[2] + 2.0, bottom + 2.0), ring)
                    base_subs = _frag_sub_boxes(frag, 0.0, 0.0, ring, lbl_base_box) or [base_box]
                    far_arc_k = [op for op in arrow_paths[k] if math.dist(op, (ax, ay)) > 11.0]
                    for ang_off in angle_trials:
                        ca, sa = math.cos(ang_off), math.sin(ang_off)
                        rx_t, ry_t = sx * ca - sy * sa, sx * sa + sy * ca
                        dist = max(12.0, min(f_hw, f_hh) * 0.50 + 8.0) + 10.0 * j
                        for trial in [float(e) for e in range(0, 211, 3)]:
                            ox = (ax + rx_t * (dist + trial)) - frag.cx
                            oy = (ay + ry_t * (dist + trial)) - frag.cy
                            cand_subs = [
                                (sb[0] + ox - _SIDE_GAP - 1.5, sb[1] + oy - _SIDE_GAP - 1.5,
                                 sb[2] + ox + _SIDE_GAP + 1.5, sb[3] + oy + _SIDE_GAP + 1.5)
                                for sb in base_subs
                            ]
                            if any(_boxes_overlap(cs, ob) for cs in cand_subs for ob in all_obs):
                                continue
                            if fallback_choice is None:
                                fallback_choice = (ox, oy, ax, ay, sx0, sy0, label_above, label_dy)
                            ex, ey = _connector_near_end(frag.atoms, (ax, ay), ox, oy, anchor_idx=eff_anchor)
                            conn_len = math.dist((ex, ey), (ax, ay))
                            min_conn = 15.0 if connector_style == "curved" else CYCLE_CONNECTOR_MIN
                            if conn_len < min_conn:
                                continue
                            g1_pen = 0.0
                            if connector_style == "curved":
                                d_dir = (-arc_tan_k[0], -arc_tan_k[1]) if kind == "in" else arc_tan_k
                                u_g1 = (ex - ax) * d_dir[0] + (ey - ay) * d_dir[1]
                                v_g1 = (ex - ax) * sx0 + (ey - ay) * sy0
                                if u_g1 <= 0.25 * conn_len or v_g1 <= 0.14 * conn_len:
                                    g1_pen = 55.0
                                else:
                                    th_g1 = math.degrees(2.0 * math.atan2(v_g1, u_g1))
                                    if th_g1 > 105.0:
                                        g1_pen = 45.0 + (th_g1 - 105.0)
                                    elif th_g1 < 18.0:
                                        g1_pen = 18.0 - th_g1
                            cand_cost = 1.6 * conn_len + 10.0 * abs(ang_off) + 3.0 * frac_idx + g1_pen
                            if cand_cost >= chosen_cost:
                                break
                            if connector_style == "curved":
                                c_pts = (
                                    _sample_connector_arc((ex, ey), (ax, ay), arc_tan_k, True, steps=10, outward_normal=(sx0, sy0))
                                    if kind == "in"
                                    else _sample_connector_arc((ax, ay), (ex, ey), arc_tan_k, False, steps=10, outward_normal=(sx0, sy0))
                                )
                                mid_c = c_pts[1:-2] if kind == "in" else c_pts[2:-1]
                                own_lbl_hit = False
                                if lbl_base_box is not None:
                                    own_lb = (
                                        lbl_base_box[0] + ox - 2.0, lbl_base_box[1] + oy - 2.0,
                                        lbl_base_box[2] + ox + 2.0, lbl_base_box[3] + oy + 2.0,
                                    )
                                    own_lbl_hit = any(
                                        _segment_hits_box(c_pts[p_i], c_pts[p_i + 1], own_lb)
                                        for p_i in range(len(c_pts) - 1)
                                    )
                                hit = own_lbl_hit or any(
                                    _segment_hits_box(c_pts[p_i], c_pts[p_i + 1], ob)
                                    for p_i in range(len(c_pts) - 1)
                                    for ob in blockers
                                ) or any(
                                    math.dist(cp, op) < 5.0
                                    for cp in c_pts[1:-1]
                                    for op in other_arc_pts
                                ) or any(
                                    math.dist(cp, op) < 3.4
                                    for cp in mid_c
                                    for op in far_arc_k
                                )
                            else:
                                own_lbl_hit = False
                                if lbl_base_box is not None:
                                    own_lb = (
                                        lbl_base_box[0] + ox - 2.0, lbl_base_box[1] + oy - 2.0,
                                        lbl_base_box[2] + ox + 2.0, lbl_base_box[3] + oy + 2.0,
                                    )
                                    own_lbl_hit = _segment_hits_box((ex, ey), (ax, ay), own_lb)
                                hit = own_lbl_hit or any(_segment_hits_box((ex, ey), (ax, ay), ob) for ob in blockers)
                            if hit:
                                continue
                            chosen = (ox, oy, ax, ay, sx0, sy0, label_above, label_dy)
                            chosen_cost = cand_cost
                            break
                if chosen is None:
                    if fallback_choice is not None:
                        chosen = fallback_choice
                    else:
                        ax, ay = _along(arrow_paths[k], frac_list[0])
                        sx0, sy0 = ax - cx, ay - cy
                        s_norm = math.hypot(sx0, sy0) or 1.0
                        sx0, sy0 = sx0 / s_norm, sy0 / s_norm
                        chosen = ((ax + sx0 * (radius * 0.48 + 34.0)) - frag.cx,
                                  (ay + sy0 * (radius * 0.48 + 34.0)) - frag.cy,
                                  ax, ay, sx0, sy0, False, None)
                    cycle_warnings.append(f"the arrow of {sid} crosses a name or structure; "
                                          "there was no clear place for it near its step")
                ox, oy, ax, ay, sx0, sy0, label_above, label_dy = chosen
                _shift_atoms(frag.atoms, ox, oy)
                frag.bbox = _fragment_bbox(frag.atoms)
                frag.cx, frag.cy = _bbox_center(frag.bbox)
                ring = _overlay_box(frag.atoms, getattr(struct, "overlays", ()), frag.bonds)
                frag_xml, _, fid = _build_resolved_fragment(frag, ids)
                xml_parts.append(frag_xml)

                box_y1, box_y2 = frag.bbox[1], frag.bbox[3]
                if frag.ref.label:
                    lbl_x, lbl_y_snug = _snug_label_pos(frag, ring)
                    lbl_y = frag.cy + label_dy if label_dy is not None else lbl_y_snug
                    lbl_xml, _ = _build_label_element(frag.ref.label, lbl_x, lbl_y, ids)
                    xml_parts.append(lbl_xml)
                    if label_above:
                        box_y1 = lbl_y - _CAP_HEIGHT
                    else:
                        box_y2 = lbl_y + _DESCENT

                fbox = _union_box((frag.bbox[0] - 2.0, box_y1 - 2.0, frag.bbox[2] + 2.0, box_y2 + 2.0), ring)
                placed_boxes.append(fbox)
                side_boxes.append(fbox)
                lbl_box_s = None
                if frag.ref.label:
                    lw_s2 = max(_estimate_text_width([frag.ref.label]), 8.0)
                    lbl_box_s = (lbl_x - lw_s2 / 2.0 - 2.0, lbl_y - _CAP_HEIGHT, lbl_x + lw_s2 / 2.0 + 2.0, lbl_y + _DESCENT)
                s_subs = _frag_sub_boxes(frag, 0.0, 0.0, ring, lbl_box_s) or [fbox]
                side_sub_boxes.extend(s_subs)
                non_ring_obs.extend(s_subs)
                lowest_y = max(lowest_y, box_y2)

                # connector arrow between the species and its arc, from anchor_atom (or nearest atom)
                ex, ey = _connector_near_end(frag.atoms, (ax, ay), anchor_idx=eff_anchor)
                if connector_style == "curved":
                    arc_tan = (-dir_sign * sy0, dir_sign * sx0)  # unit tangent along cycle travel direction (y-down)
                    if kind == "in":
                        conn_xml, conn_id = _build_cycle_connector_arc((ex, ey), (ax, ay), arc_tan, True, ids, outward_normal=(sx0, sy0))
                        arc_pts = _sample_connector_arc((ex, ey), (ax, ay), arc_tan, True, steps=6, outward_normal=(sx0, sy0))
                    else:
                        conn_xml, conn_id = _build_cycle_connector_arc((ax, ay), (ex, ey), arc_tan, False, ids, outward_normal=(sx0, sy0))
                        arc_pts = _sample_connector_arc((ax, ay), (ex, ey), arc_tan, False, steps=6, outward_normal=(sx0, sy0))
                    conn_box = (
                        min(p[0] for p in arc_pts) - 2.0, min(p[1] for p in arc_pts) - 2.0,
                        max(p[0] for p in arc_pts) + 2.0, max(p[1] for p in arc_pts) + 2.0,
                    )
                    placed_boxes.append(conn_box)
                    non_ring_obs.append(conn_box)
                elif kind == "in":
                    conn_xml, conn_id = _build_arrow(ex, ey, ax, ay, ids)
                    placed_boxes.append((min(ex, ax) - 1.5, min(ey, ay) - 3.0, max(ex, ax) + 1.5, max(ey, ay) + 3.0))
                else:
                    conn_xml, conn_id = _build_arrow(ax, ay, ex, ey, ids)
                    placed_boxes.append((min(ex, ax) - 1.5, min(ey, ay) - 3.0, max(ex, ax) + 1.5, max(ey, ay) + 3.0))
                xml_parts.append(conn_xml)

                if kind == "in":
                    extra_in.setdefault(k, []).append(fid)
                else:
                    extra_out.setdefault(k, []).append(fid)

        # Text-only peel-in / peel-out curved arrows (e.g. enter_text=["Ar-Br"], leave_text=["-e-"])
        for kind, tlist in (("in", enter_texts), ("out", leave_texts)):
            n_t = len(tlist)
            for j, txt in enumerate(tlist):
                if n_t == 1:
                    frac = 0.22 if kind == "in" else 0.78
                    fan_rad = 0.0
                else:
                    frac = (0.14 + 0.22 * (j / (n_t - 1))) if kind == "in" else (0.64 + 0.22 * (j / (n_t - 1)))
                    fan_rad = math.radians((j - (n_t - 1) / 2.0) * 26.0)
                ax, ay = _along(arrow_paths[k], frac)
                sx0, sy0 = ax - cx, ay - cy
                s_norm = math.hypot(sx0, sy0) or 1.0
                sx0, sy0 = sx0 / s_norm, sy0 / s_norm
                cf, sf = math.cos(fan_rad), math.sin(fan_rad)
                sx, sy = sx0 * cf - sy0 * sf, sx0 * sf + sy0 * cf
                tw = max(_estimate_text_width([txt]), 14.0)
                th = _CAP_HEIGHT + _DESCENT
                t_chosen = None
                arc_tan = (-dir_sign * sy0, dir_sign * sx0)
                for ang_off in (0.0, 0.22, -0.22, 0.42, -0.42):
                    ca, sa = math.cos(ang_off), math.sin(ang_off)
                    rx_t, ry_t = sx * ca - sy * sa, sx * sa + sy * ca
                    edge_pad_t = max(tw / 2.0 * abs(rx_t), (th / 2.0) * abs(ry_t)) + 4.0
                    for dist_t in range(32, 145, 5):
                        lx = ax + rx_t * dist_t
                        ly = ay + ry_t * dist_t
                        tbox = (lx - tw / 2.0 - 3.0, ly - _CAP_HEIGHT - 2.0, lx + tw / 2.0 + 3.0, ly + _DESCENT + 2.0)
                        if any(_boxes_overlap(tbox, ob) for ob in placed_boxes):
                            continue
                        ex_t, ey_t = lx - rx_t * edge_pad_t, ly - ry_t * edge_pad_t
                        if math.dist((ex_t, ey_t), (ax, ay)) < 16.0:
                            continue
                        if connector_style == "curved":
                            c_pts_t = (
                                _sample_connector_arc((ex_t, ey_t), (ax, ay), arc_tan, True, steps=10)
                                if kind == "in"
                                else _sample_connector_arc((ax, ay), (ex_t, ey_t), arc_tan, False, steps=10)
                            )
                            mid_ct = c_pts_t[2:-2] if kind == "in" else c_pts_t[2:]
                            if any(math.dist(cp, op) < 3.4 for cp in mid_ct for op in arrow_paths[k]):
                                continue
                        t_chosen = (lx, ly, tbox, rx_t, ry_t)
                        break
                    if t_chosen is not None:
                        break
                if t_chosen is None:
                    lx, ly = ax + sx * 42.0, ay + sy * 42.0
                    tbox = (lx - tw / 2.0 - 3.0, ly - _CAP_HEIGHT - 2.0, lx + tw / 2.0 + 3.0, ly + _DESCENT + 2.0)
                    rx_t, ry_t = sx, sy
                else:
                    lx, ly, tbox, rx_t, ry_t = t_chosen
                tx_xml, _ = _build_text_element([txt], lx, ly + _CAP_HEIGHT / 2.0 - 1.0, ids, justification="Center", use_formatting=True)
                xml_parts.append(tx_xml)
                placed_boxes.append(tbox)
                lowest_y = max(lowest_y, tbox[3])
                # Connector endpoint clipped just outside the text box along the ray toward the arc
                edge_pad = max(tw / 2.0 * abs(rx_t), (th / 2.0) * abs(ry_t)) + 4.0
                ex, ey = lx - rx_t * edge_pad, ly - ry_t * edge_pad
                arc_tan = (-dir_sign * sy0, dir_sign * sx0)
                if connector_style == "curved":
                    conn_xml, _ = (
                        _build_cycle_connector_arc((ex, ey), (ax, ay), arc_tan, True, ids)
                        if kind == "in"
                        else _build_cycle_connector_arc((ax, ay), (ex, ey), arc_tan, False, ids)
                    )
                else:
                    conn_xml, _ = _build_arrow(ex, ey, ax, ay, ids) if kind == "in" else _build_arrow(ax, ay, ex, ey, ids)
                xml_parts.append(conn_xml)

    # 3. The steps, with what each reads from and writes to
    step_metadata: List[Dict[str, Any]] = list(entry_metadata)
    for k, step in enumerate(steps):
        nk = (k + 1) % n_steps
        tx, ty, hx, hy, arrow_id = arrow_records[k]
        above_ids, below_ids = above_of[k], below_of[k]
        step_metadata.append({
            "reactant_ids": [frag_ids[k]] + extra_in.get(k, []),
            "product_ids": [frag_ids[nk]] + extra_out.get(k, []),
            "arrow_id": arrow_id,
            "above_ids": above_ids,
            "below_ids": below_ids,
        })

    # 4. Build <scheme> with <step> elements
    scheme_id = ids.next()
    scheme_parts = [f'<scheme id="{scheme_id}">']
    for meta in step_metadata:
        step_id = ids.next()
        attrs = [
            f'id="{step_id}"',
            f'ReactionStepReactants="{" ".join(str(x) for x in meta["reactant_ids"])}"',
            f'ReactionStepProducts="{" ".join(str(x) for x in meta["product_ids"])}"',
            f'ReactionStepArrows="{meta["arrow_id"]}"',
        ]
        if meta["above_ids"]:
            attrs.append(
                f'ReactionStepObjectsAboveArrow="{" ".join(str(x) for x in meta["above_ids"])}"'
            )
        if meta["below_ids"]:
            attrs.append(
                f'ReactionStepObjectsBelowArrow="{" ".join(str(x) for x in meta["below_ids"])}"'
            )
        scheme_parts.append(f'<step {" ".join(attrs)}/>')
    scheme_parts.append("</scheme>")
    xml_parts.append("\n".join(scheme_parts))

    if cycle_warnings:
        scheme.layout_warnings = list(getattr(scheme, "layout_warnings", []) or []) + cycle_warnings
    return "\n".join(xml_parts), lowest_y


def _render_impl(scheme: SchemeDescriptor, yaml_dir: Optional[str] = None) -> str:
    """
    Render a SchemeDescriptor to a CDXML document string.

    Parameters
    ----------
    scheme : SchemeDescriptor
        Parsed scheme from YAML.
    yaml_dir : str, optional
        Directory of the YAML file (for resolving relative source paths).

    Returns
    -------
    str
        Complete CDXML document.
    """
    ids = _IDGen(1000)

    # Load source JSON if specified
    source_data = None
    if scheme.source:
        source_path = scheme.source
        if not os.path.isabs(source_path) and yaml_dir:
            source_path = os.path.join(yaml_dir, source_path)
        source_data = _load_source_json(source_path)

    # --- Identify product reference Mol for alignment ---
    # The product of the last step is the reference for MCS alignment.
    # All other structures are aligned to match its scaffold orientation.
    ref_mol = _identify_product_mol(scheme, source_data)

    # Choose layout
    if scheme.layout == "linear":
        inner_xml, lowest_y = _layout_linear(scheme, ids, source_data=source_data,
                                              reference_mol=ref_mol)
    elif scheme.layout == "sequential":
        inner_xml, lowest_y = _layout_sequential(scheme, ids, source_data=source_data,
                                                  reference_mol=ref_mol)
    elif scheme.layout == "divergent":
        inner_xml, lowest_y = _layout_divergent(scheme, ids, source_data=source_data,
                                                 reference_mol=ref_mol)
    elif scheme.layout == "fan":
        inner_xml, lowest_y = _layout_fan(scheme, ids, source_data=source_data, reference_mol=ref_mol)
    elif scheme.layout == "radial":
        inner_xml, lowest_y = _layout_radial(scheme, ids, source_data=source_data, reference_mol=ref_mol)
    elif scheme.layout == "stacked-rows":
        inner_xml, lowest_y = _layout_stacked_rows(scheme, ids, source_data=source_data,
                                                    reference_mol=ref_mol)
    elif scheme.layout == "convergent":
        inner_xml, lowest_y = _layout_convergent(scheme, ids, source_data=source_data,
                                                  reference_mol=ref_mol)
    elif scheme.layout in ("catalytic-cycle", "cycle"):
        inner_xml, lowest_y = _layout_catalytic_cycle(scheme, ids, source_data=source_data,
                                                       reference_mol=ref_mol)
    else:
        raise NotImplementedError(
            f"Layout '{scheme.layout}' is not yet implemented. "
            f"Supported: linear, sequential, divergent, stacked-rows, convergent, catalytic-cycle"
        )

    # Condition key block below the scheme
    if scheme.condition_key:
        key_y = lowest_y + 20.0
        key_xml, _ = _build_condition_key(
            {k: normalize_condition_text(v) for k, v in scheme.condition_key.items()},
            80.0, key_y, ids,
        )
        inner_xml += "\n" + key_xml

    return _wrap_document(inner_xml, ids)


def _wrap_document(inner_xml: str, ids: _IDGen) -> str:
    """Put page content into a complete CDXML document."""
    page_id = ids.next()

    # Use a generous bounding box
    bbox = "0 0 1620 2160"
    from .conformer import palette_xml

    header = _format_header(bbox)
    if 'font="4"' in inner_xml and 'id="4"' not in header:
        header = header.replace(
            "</fonttable>",
            '\n  <font id="4" charset="iso-8859-1" name="Symbol"/>\n</fonttable>',
            1,
        )
    palette = palette_xml(inner_xml)
    if palette:
        header = header.replace("</colortable>", palette + "</colortable>", 1)

    # Resolve any inline color="#RRGGBB" attributes (e.g. colored formula catalyst nodes) into <colortable>
    if 'color="#' in inner_xml:
        import re as _re
        existing_colors = len(_re.findall(r'<color\s', header))
        hex_map: Dict[str, int] = {}
        extra_ct: List[str] = []

        def _sub_hex(m: Any) -> str:
            hx = m.group(1).upper()
            if hx not in hex_map:
                r = int(hx[1:3], 16) / 255.0
                g = int(hx[3:5], 16) / 255.0
                b = int(hx[5:7], 16) / 255.0
                hex_map[hx] = 2 + existing_colors + len(extra_ct)
                extra_ct.append(f'<color r="{r:.4f}" g="{g:.4f}" b="{b:.4f}"/>')
            return f'color="{hex_map[hx]}"'

        inner_xml = _re.sub(r'color="(#[0-9A-Fa-f]{6})"', _sub_hex, inner_xml)
        if extra_ct:
            header = header.replace("</colortable>", "".join(extra_ct) + "</colortable>", 1)

    doc_parts = [
        header,
        _PAGE_OPEN.format(page_id=page_id),
        inner_xml,
        _PAGE_CLOSE,
        CDXML_FOOTER,
    ]
    return "\n".join(doc_parts)


class _ValidatedCDXML(str):
    pass


def render_with(build) -> str:
    """Build page content with ``build(ids) -> inner_xml`` and wrap it like a rendered scheme.

    For figures that place their own objects (mechanisms) but still want the
    ACS document settings and the per-fragment validation receipts of ``render``.
    """
    def document() -> str:
        ids = _IDGen(1000)
        return _wrap_document(build(ids), ids)
    return _validated(document)


def render(scheme: SchemeDescriptor, yaml_dir: Optional[str] = None) -> str:
    """Render a scheme and retain per-fragment output-derived validation receipts."""
    return _validated(lambda: _render_impl(scheme, yaml_dir))


def _validated(produce) -> str:
    receipts = []
    token = _fragment_receipts.set(receipts)
    try:
        result = _ValidatedCDXML(produce())
        from xml.etree import ElementTree as ET
        root = ET.fromstring(result)
        page = root.find('page')
        fragment_ids = {node.get('id') for node in (page.findall('fragment') if page is not None else [])}
        validated_ids = {str(receipt['fragment_id']) for receipt in receipts}
        # A drawing that carries a generic label ([Rh], Ar) cannot be read back by design; it is
        # listed apart and does not fail the page. Any other receipt but 'preserved' does.
        unreadable = sorted(str(r['fragment_id']) for r in receipts if r.get('status') == 'not_checkable')
        failed = sorted({r.get('status') for r in receipts
                         if r.get('status') not in (None, 'preserved', 'not_checkable')})
        status = ('unverified' if not fragment_ids or fragment_ids != validated_ids
                  else failed[0] if failed else 'preserved')
        result.chemistry_validation = {
            'status': status, 'method': 'final_coordinate_fragment_roundtrips', 'fragments': receipts,
            **({'not_checkable': unreadable} if unreadable else {})}
        return result
    finally:
        _fragment_receipts.reset(token)


def render_to_file(
    scheme: SchemeDescriptor,
    output_path: str,
    yaml_dir: Optional[str] = None,
) -> None:
    """Render and write to a file."""
    cdxml = render(scheme, yaml_dir=yaml_dir)
    with open(output_path, "w", encoding="utf-8") as f:
        f.write(cdxml)
