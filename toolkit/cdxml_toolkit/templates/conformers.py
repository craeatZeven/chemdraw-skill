"""Pure-Python deterministic 2D conformer and perspective projection generators for CDXML.

Provides exact parametric coordinate and CDXML fragment/graphic builders for:
  - chair_cyclohexane (chair1 and ring-flipped chair2 with vertical axial and parallel equatorial vectors)
  - newman_projection (staggered and eclipsed with circle graphic and perimeter-clipped rear spokes)
  - haworth_pyranose (alpha/beta 6-membered perspective pyranose ring with Bold and WedgeBegin lower bonds)
  - fischer_projection (orthogonal Fischer cross backbone)
  - bicyclic_cage (norbornane, bicyclo_222, and adamantane with CrossingBonds)
  - build_conformer_cdxml (dispatcher to full ACS 1996 CDXML document)
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Mapping, Sequence
from xml.sax.saxutils import escape as xml_escape


_SIMPLE_ELEMENTS: dict[str, int] = {
    "H": 1,
    "Li": 3,
    "B": 5,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "Na": 11,
    "Mg": 12,
    "Al": 13,
    "Si": 14,
    "P": 15,
    "S": 16,
    "Cl": 17,
    "K": 19,
    "Ti": 22,
    "Fe": 26,
    "Ni": 28,
    "Cu": 29,
    "Zn": 30,
    "Br": 35,
    "Pd": 46,
    "Sn": 50,
    "I": 53,
}

BOND_DISPLAYS = frozenset({"Bold", "WedgeBegin", "WedgeEnd", "WedgedHashBegin", "WedgedHashEnd"})
_DISPLAY_ALIASES: dict[str, str] = {
    "WedgedHash": "WedgedHashBegin",
}


def _substituent(value: Any) -> tuple[str, str | None]:
    """Return a substituent's label and optional canonical CDXML bond display."""
    if isinstance(value, Mapping):
        if set(value) - {"label", "display"} or not isinstance(value.get("label"), str):
            raise ValueError('a structured substituent must be {"label": "...", "display": "..."}')
        label = value["label"].strip()
        display = value.get("display")
    elif isinstance(value, str):
        label = value.strip()
        display = None
    else:
        raise ValueError("a substituent label must be text, not a number")
    if not label:
        raise ValueError("a substituent label cannot be empty")
    if re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)", label):
        raise ValueError("a substituent label cannot be a bare number")
    if display is not None:
        display = _DISPLAY_ALIASES.get(display, display)
        if display not in BOND_DISPLAYS:
            raise ValueError(f"display must be one of {sorted(BOND_DISPLAYS)}, not {display!r}")
    return label, display


def _runs_xml(label: str, font: int = 3, size: int = 10) -> str:
    """Format a chemical label with subscripted digits as CDXML <s> runs."""
    parts = re.split(r"(?<=[A-Za-z\)])(\d+)", label)
    out: list[str] = []
    for idx, piece in enumerate(parts):
        if not piece:
            continue
        face = 32 if (idx % 2 == 1 and piece.isdigit()) else 0
        out.append(
            f'<s font="{font}" size="{size}" color="0" face="{face}">{xml_escape(piece)}</s>'
        )
    if not out:
        out.append(f'<s font="{font}" size="{size}" color="0" face="0">{xml_escape(label)}</s>')
    return "".join(out)


# Labels that are one heavy atom plus hydrogens: written as a plain element node.
_HYDRIDE_LABELS: dict[str, tuple[int, int]] = {
    "OH": (8, 1), "HO": (8, 1), "NH2": (7, 2), "H2N": (7, 2), "SH": (16, 1), "HS": (16, 1),
    "Me": (6, 3), "CH3": (6, 3), "H3C": (6, 3), "NH": (7, 1),
}

# Multi-atom labels: written as ChemDraw abbreviations (NodeType="Fragment" with the expansion);
# the first SMILES atom is the attachment atom.
_ABBREVIATION_SMILES: dict[str, str] = {
    "CH2OH": "CO", "HOCH2": "CO", "CHO": "C=O", "OHC": "C=O", "COOH": "C(=O)O", "CO2H": "C(=O)O",
    "HOOC": "C(=O)O", "CO2Me": "C(=O)OC", "MeO2C": "C(=O)OC", "OMe": "OC", "MeO": "OC",
    "OAc": "OC(C)=O", "AcO": "OC(C)=O", "NHAc": "NC(C)=O", "AcHN": "NC(C)=O", "Et": "CC",
    "iPr": "C(C)C", "tBu": "C(C)(C)C", "Ph": "c1ccccc1", "CN": "C#N", "NC": "C#N",
    "CH2OAc": "COC(C)=O", "CH2NH2": "CN", "OBn": "OCc1ccccc1", "BnO": "OCc1ccccc1",
}


def _abbreviation_inner_fragment(smiles: str, ax: float, ay: float, next_id) -> str:
    """Inner <fragment> expansion of an abbreviation, attached through an ExternalConnectionPoint."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor

    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    p0 = conf.GetAtomPosition(0)
    scale = 14.4 / 1.5
    ids = {a.GetIdx(): next_id() for a in mol.GetAtoms()}
    lines = [f'<fragment id="{next_id()}">']
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        x, y = ax + (pos.x - p0.x) * scale, ay - (pos.y - p0.y) * scale
        extra = ""
        if atom.GetAtomicNum() != 6:
            hydrogens = atom.GetTotalNumHs() - (1 if atom.GetIdx() == 0 else 0)
            extra = f' Element="{atom.GetAtomicNum()}" NumHydrogens="{max(0, hydrogens)}"'
        lines.append(f'<n id="{ids[atom.GetIdx()]}" p="{x:.2f} {y:.2f}"{extra}/>')
    for bond in mol.GetBonds():
        order = {Chem.BondType.DOUBLE: ' Order="2"', Chem.BondType.TRIPLE: ' Order="3"',
                 Chem.BondType.AROMATIC: ' Order="1.5"'}.get(bond.GetBondType(), "")
        lines.append(f'<b id="{next_id()}" B="{ids[bond.GetBeginAtomIdx()]}" E="{ids[bond.GetEndAtomIdx()]}"{order}/>')
    ecp = next_id()
    lines.append(f'<n id="{ecp}" NodeType="ExternalConnectionPoint" p="{ax - 14.4:.2f} {ay:.2f}" ExternalConnectionNum="1"/>')
    lines.append(f'<b id="{next_id()}" B="{ecp}" E="{ids[0]}"/>')
    lines.append("</fragment>")
    return "".join(lines)


def _segments_intersect(
    a: tuple[float, float],
    b: tuple[float, float],
    c: tuple[float, float],
    d: tuple[float, float],
) -> bool:
    """Return True if open segment AB strictly intersects open segment CD."""
    def ccw(p1: tuple[float, float], p2: tuple[float, float], p3: tuple[float, float]) -> float:
        return (p2[0] - p1[0]) * (p3[1] - p1[1]) - (p2[1] - p1[1]) * (p3[0] - p1[0])

    d1 = ccw(a, b, c)
    d2 = ccw(a, b, d)
    d3 = ccw(c, d, a)
    d4 = ccw(c, d, b)
    return (d1 * d2 < -1e-6) and (d3 * d4 < -1e-6)


def _build_fragment_and_cdxml(
    atoms: list[dict[str, Any]],
    bonds: list[dict[str, Any]],
    *,
    graphics_xml: list[str] | None = None,
    bond_length: float = 14.4,
    start_id: int = 1000,
) -> tuple[str, str, dict[int, int], dict[int, int]]:
    """Build `<fragment>` XML and full ACS 1996 `<CDXML>` document from atom/bond dicts."""
    nid = start_id

    def next_id() -> int:
        nonlocal nid
        nid += 1
        return nid

    frag_id = next_id()
    xs = [float(a["x"]) for a in atoms] if atoms else [0.0]
    ys = [float(a["y"]) for a in atoms] if atoms else [0.0]
    pad = 12.0
    bb_x1, bb_y1 = min(xs) - pad, min(ys) - pad
    bb_x2, bb_y2 = max(xs) + pad, max(ys) + pad

    atom_id_map: dict[int, int] = {}
    bond_id_map: dict[int, int] = {}

    for a in atoms:
        atom_id_map[int(a["index"])] = next_id()
    for b in bonds:
        bond_id_map[int(b["index"])] = next_id()

    frag_lines: list[str] = [
        f'<fragment id="{frag_id}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" Z="{next_id()}">'
    ]

    for a in atoms:
        idx = int(a["index"])
        aid = atom_id_map[idx]
        ax = float(a["x"])
        ay = float(a["y"])
        sym = str(a.get("symbol", "C"))
        show_label = bool(a.get("show_label", sym != "C"))
        z_atom = next_id()
        attrs = [f'id="{aid}"', f'p="{ax:.2f} {ay:.2f}"', f'Z="{a.get("z", z_atom)}"']
        if a.get("charge"):
            attrs.append(f'Charge="{int(a["charge"])}"')

        if not show_label and sym == "C":
            frag_lines.append(f'<n {" ".join(attrs)}/>')
            continue

        inner_xml = ""
        if sym in _SIMPLE_ELEMENTS and not a.get("generic"):
            el_num = _SIMPLE_ELEMENTS[sym]
            nh = int(a.get("num_hydrogens", 0))
            attrs.append(f'Element="{el_num}"')
            attrs.append(f'NumHydrogens="{nh}"')
        elif sym in _HYDRIDE_LABELS and not a.get("generic"):
            el_num, nh = _HYDRIDE_LABELS[sym]
            attrs.append(f'Element="{el_num}"')
            attrs.append(f'NumHydrogens="{nh}"')
        elif sym in _ABBREVIATION_SMILES and not a.get("generic"):
            attrs.append('NodeType="Fragment"')
            inner_xml = _abbreviation_inner_fragment(_ABBREVIATION_SMILES[sym], ax, ay, next_id)
        else:
            attrs.append('NodeType="GenericNickname"')
            attrs.append(f'GenericNickname="{xml_escape(sym)}"')

        just = str(a.get("justification", "Left"))
        tid = next_id()
        from ..label_geometry import label_box
        bx1, by1, bx2, by2 = label_box(sym, ax, ay, just)
        lx = bx1 if just != "Right" else bx2
        ly = ay + 3.90   # ChemDraw's own baseline for 10 pt labels
        frag_lines.append(
            f'<n {" ".join(attrs)}>{inner_xml}'
            f'<t id="{tid}" p="{lx:.2f} {ly:.2f}" '
            f'BoundingBox="{bx1:.2f} {by1:.2f} {bx2:.2f} {by2:.2f}" '
            f'LabelJustification="{just}" LabelAlignment="{just}">'
            f'{_runs_xml(sym)}</t></n>'
        )

    for b in bonds:
        b_idx = int(b["index"])
        bid = bond_id_map[b_idx]
        a1 = atom_id_map[int(b["atom1"])]
        a2 = atom_id_map[int(b["atom2"])]
        z_bond = next_id()
        attrs = [f'id="{bid}"', f'Z="{b.get("z", z_bond)}"', f'B="{a1}"', f'E="{a2}"']
        order = b.get("order", 1)
        if order in (2, "2"):
            attrs.append('Order="2"')
        elif order in (3, "3"):
            attrs.append('Order="3"')
        elif order == "dative":
            attrs.append('Order="dative"')

        display = b.get("display")
        if display:
            attrs.append(f'Display="{display}"')

        display2 = b.get("display2")
        if display2:
            attrs.append(f'Display2="{display2}"')

        double_pos = b.get("double_position")
        if double_pos:
            attrs.append(f'DoublePosition="{double_pos}"')

        crossing = b.get("crossing_bonds") or []
        if crossing:
            crossed_xml_ids = " ".join(str(bond_id_map[int(c)]) for c in crossing if int(c) in bond_id_map)
            if crossed_xml_ids:
                attrs.append(f'CrossingBonds="{crossed_xml_ids}"')

        frag_lines.append(f'<b {" ".join(attrs)}/>')

    # A charge is drawn as ChemDraw draws it: a circled symbol in the fragment that represents
    # the node's Charge, so the label itself stays the bare element.
    for a in atoms:
        if a.get("charge_box"):
            x1, y1, x2, y2 = a["charge_box"]
            kind = "CirclePlus" if int(a["charge"]) > 0 else "CircleMinus"
            frag_lines.append(
                f'<graphic id="{next_id()}" BoundingBox="{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}" '
                f'Z="{next_id()}" GraphicType="Symbol" SymbolType="{kind}">'
                f'<represent attribute="Charge" object="{atom_id_map[int(a["index"])]}"/></graphic>')

    frag_lines.append("</fragment>")
    fragment_xml = "\n".join(frag_lines)

    page_items: list[str] = []
    if graphics_xml:
        page_items.extend(graphics_xml)
    page_items.append(fragment_xml)

    cdxml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">\n'
        f'<CDXML BoundingBox="{bb_x1:.2f} {bb_y1:.2f} {bb_x2:.2f} {bb_y2:.2f}" '
        f'BondLength="{bond_length:g}" LabelFont="3" LabelSize="10" LabelFace="96" '
        'CaptionFont="3" CaptionSize="10" LineWidth="0.6" BoldWidth="2" HashSpacing="2.5" '
        'MarginWidth="1.6" BondSpacing="18" ChainAngle="120" LabelJustification="Auto" '
        'CaptionJustification="Left" color="0" bgcolor="1">'
        '<colortable>'
        '<color r="1" g="1" b="1"/>'
        '<color r="0" g="0" b="0"/>'
        '<color r="0.8392" g="0.9176" b="0.9725"/>'
        '</colortable>'
        '<fonttable>'
        '<font id="3" charset="iso-8859-1" name="Arial"/>'
        '<font id="5" charset="Unicode" name="SimSun"/>'
        '</fonttable>'
        '<page id="1">\n'
        + "\n".join(page_items)
        + "\n</page></CDXML>\n"
    )
    return fragment_xml, cdxml, atom_id_map, bond_id_map


def chair_cyclohexane(
    *,
    flip: bool = False,
    substituents: Mapping[int, Mapping[str, Any]] | None = None,
    cx: float = 180.0,
    cy: float = 160.0,
    bond_length: float = 14.4,
) -> dict[str, Any]:
    """Generate a 6-membered chair cyclohexane (chair1 or ring-flipped chair2).

    Parameters
    ----------
    flip : bool
        When False (`chair1`), C1/C3/C5 are down-puckered (`+y` axial) and C2/C4/C6
        are up-puckered (`-y` axial). When True (`chair2`), puckers and axial vectors
        invert while opposite ring bonds remain strictly parallel.
    substituents : mapping of 1..6 -> {"ax": label, "eq": label}, optional
        Substituents placed along exact vertical axial or parallel equatorial vectors.
        A label may be a string or {"label": "...", "display": "Bold"|"WedgeBegin"|"WedgedHashBegin"}
        ("WedgedHash" is accepted as an alias for "WedgedHashBegin").
    cx, cy : float
        Ring centroid in CDXML points.
    bond_length : float
        Target C-C and substituent bond length in points (default 14.4).
    """
    L = float(bond_length)
    sign_y = -1.0 if flip else 1.0

    # Three generator bond vectors (u = C1->C2, v = C2->C3, w = C3->C4) of exact length L.
    # Central symmetry guarantees opposite bonds (C4->C5 = -u, C5->C6 = -v, C6->C1 = -w)
    # are strictly parallel and equal in length.  60 deg / +-20 deg opens the chair corners
    # to 40 deg while keeping >= 3.0 pt clearance between rear axial H labels and front bonds.
    u = (L * math.cos(math.radians(-60.0)), sign_y * L * math.sin(math.radians(-60.0)))
    v = (L * math.cos(math.radians(160.0)), sign_y * L * math.sin(math.radians(160.0)))
    w = (L * math.cos(math.radians(-160.0)), sign_y * L * math.sin(math.radians(-160.0)))

    p1 = (cx - 0.5 * (u[0] + v[0] + w[0]), cy - 0.5 * (u[1] + v[1] + w[1]))
    p2 = (p1[0] + u[0], p1[1] + u[1])
    p3 = (p2[0] + v[0], p2[1] + v[1])
    p4 = (2.0 * cx - p1[0], 2.0 * cy - p1[1])
    p5 = (2.0 * cx - p2[0], 2.0 * cy - p2[1])
    p6 = (2.0 * cx - p3[0], 2.0 * cy - p3[1])
    ring_coords: list[tuple[float, float]] = [p1, p2, p3, p4, p5, p6]

    # Exact vertical axial vectors:
    # flip=False: C1, C3, C5 down (+L), C2, C4, C6 up (-L)
    # flip=True:  C1, C3, C5 up (-L), C2, C4, C6 down (+L)
    axial_vectors: dict[int, tuple[float, float]] = {}
    equatorial_vectors: dict[int, tuple[float, float]] = {}

    for k in range(6):
        pos = k + 1
        is_odd = (pos % 2 == 1)
        ay_dir = (1.0 if is_odd else -1.0) * sign_y
        axial_vectors[pos] = (0.0, ay_dir * L)

        # Equatorial vector is strictly parallel to the (k+1 -> k+2) and (k-1 -> k-2) ring bonds,
        # oriented outward from the ring centroid (cx, cy).
        b_start = ring_coords[(k + 1) % 6]
        b_end = ring_coords[(k + 2) % 6]
        dx = b_end[0] - b_start[0]
        dy = b_end[1] - b_start[1]
        norm = math.hypot(dx, dy) or 1.0
        ux, uy = dx / norm, dy / norm
        outward_x = ring_coords[k][0] - cx
        outward_y = ring_coords[k][1] - cy
        if ux * outward_x + uy * outward_y < 0.0:
            ux, uy = -ux, -uy
        equatorial_vectors[pos] = (ux * L, uy * L)

    atoms: list[dict[str, Any]] = []
    bonds: list[dict[str, Any]] = []
    # Front-to-back depth for chair perspective:
    #   flip=False (chair1): front carbons {5, 6, 1}, rear carbons {2, 3, 4}
    #   flip=True  (chair2): front carbons {2, 3, 4}, rear carbons {5, 6, 1}
    front_carbons = {2, 3, 4} if flip else {5, 6, 1}
    for k, (rx, ry) in enumerate(ring_coords, start=1):
        atoms.append({"index": k, "symbol": "C", "x": rx, "y": ry, "ring_position": k})
    for k in range(6):
        a1, a2 = k + 1, ((k + 1) % 6) + 1
        bonds.append({
            "index": k + 1,
            "atom1": a1,
            "atom2": a2,
            "order": 1,
            "is_ring_bond": True,
            "crossing_bonds": [],
            "z": 40 + k if (a1 in front_carbons and a2 in front_carbons) else 20 + k,
        })

    if substituents:
        for raw_pos, sub_map in substituents.items():
            pos = int(raw_pos)
            if not (1 <= pos <= 6) or not isinstance(sub_map, Mapping):
                continue
            rx, ry = ring_coords[pos - 1]
            for key, vec in (("ax", axial_vectors[pos]), ("axial", axial_vectors[pos]),
                             ("eq", equatorial_vectors[pos]), ("equatorial", equatorial_vectors[pos])):
                if key not in sub_map or not sub_map[key]:
                    continue
                label, display = _substituent(sub_map[key])
                new_idx = len(atoms) + 1
                sx, sy = rx + vec[0], ry + vec[1]
                just = "Right" if vec[0] < -0.25 * L else "Left"
                atoms.append({
                    "index": new_idx,
                    "symbol": label,
                    "x": sx,
                    "y": sy,
                    "show_label": True,
                    "justification": just,
                    "attachment": "ax" if key.startswith("ax") else "eq",
                    "ring_position": pos,
                })
                bonds.append({
                    "index": len(bonds) + 1,
                    "atom1": pos,
                    "atom2": new_idx,
                    "order": 1,
                    "display": display,
                    "attachment": "ax" if key.startswith("ax") else "eq",
                    "crossing_bonds": [],
                    "z": 50 + len(bonds) if pos in front_carbons else 10 + len(bonds),
                })

    # Detect true 3D crossings between ring bonds and substituent bonds (e.g. rear axial
    # C6-H passing behind front ring bond C3-C4 in chair2, or front axial C3-H passing
    # in front of rear ring bond C5-C6).
    atom_xy = {int(a["index"]): (float(a["x"]), float(a["y"])) for a in atoms}
    ring_bonds = [b for b in bonds if b.get("is_ring_bond")]
    sub_bonds = [b for b in bonds if not b.get("is_ring_bond")]
    for sb in sub_bonds:
        pos = int(sb["atom1"])
        sp1, sp2 = atom_xy[pos], atom_xy[int(sb["atom2"])]
        for rb in ring_bonds:
            ra1, ra2 = int(rb["atom1"]), int(rb["atom2"])
            if pos in (ra1, ra2):
                continue
            if _segments_intersect(sp1, sp2, atom_xy[ra1], atom_xy[ra2]):
                if pos in front_carbons:
                    sb["crossing_bonds"].append(rb["index"])
                    sb["z"] = max(int(sb.get("z", 50)), int(rb.get("z", 20)) + 10)
                else:
                    rb["crossing_bonds"].append(sb["index"])
                    rb["z"] = max(int(rb.get("z", 40)), int(sb.get("z", 10)) + 10)

    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(atoms, bonds, bond_length=L)
    return {
        "template": "chair",
        "conformation": "chair2" if flip else "chair1",
        "flip": bool(flip),
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "ring_coords": ring_coords,
        "axial_vectors": axial_vectors,
        "equatorial_vectors": equatorial_vectors,
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "graphics_xml": [],
        "cdxml": cdxml,
    }


def boat_cyclohexane(
    *,
    flip: bool = False,
    substituents: Mapping[int, Mapping[str, Any]] | None = None,
    cx: float = 180.0,
    cy: float = 160.0,
    bond_length: float = 14.4,
) -> dict[str, Any]:
    """Generate a 6-membered boat cyclohexane conformer with flagpole (ax) and bowsprit (eq) vectors."""
    L = float(bond_length)
    sy = -1.0 if flip else 1.0

    rel_coords = [
        (-1.18 * L, -0.46 * L * sy),  # C1 (left prow / flagpole)
        (-0.62 * L, +0.40 * L * sy),  # C2 (front-left deck)
        (+0.38 * L, +0.40 * L * sy),  # C3 (front-right deck)
        (+1.18 * L, -0.46 * L * sy),  # C4 (right stern / flagpole)
        (+0.62 * L, +0.02 * L * sy),  # C5 (rear-right deck)
        (-0.38 * L, +0.02 * L * sy),  # C6 (rear-left deck)
    ]
    ring_coords = [(cx + rx, cy + ry) for rx, ry in rel_coords]

    # Flagpole (ax) & bowsprit (eq) at prow/stern (C1, C4); axial & equatorial at deck carbons (C2, C3, C5, C6)
    axial_vectors: dict[int, tuple[float, float]] = {
        1: (+0.48 * L, -0.88 * L * sy),
        2: (0.0, +1.00 * L * sy),
        3: (0.0, +1.00 * L * sy),
        4: (-0.48 * L, -0.88 * L * sy),
        5: (0.0, -0.95 * L * sy),
        6: (0.0, -0.95 * L * sy),
    }
    equatorial_vectors: dict[int, tuple[float, float]] = {
        1: (-0.94 * L, -0.34 * L * sy),
        2: (-0.86 * L, +0.50 * L * sy),
        3: (+0.86 * L, +0.50 * L * sy),
        4: (+0.94 * L, -0.34 * L * sy),
        5: (+0.92 * L, -0.38 * L * sy),
        6: (-0.92 * L, -0.38 * L * sy),
    }

    atoms: list[dict[str, Any]] = []
    bonds: list[dict[str, Any]] = []
    front_carbons = {1, 2, 3, 4}
    for k, (rx, ry) in enumerate(ring_coords, start=1):
        atoms.append({"index": k, "symbol": "C", "x": rx, "y": ry, "ring_position": k})
    for k in range(6):
        a1, a2 = k + 1, ((k + 1) % 6) + 1
        bonds.append({
            "index": k + 1,
            "atom1": a1,
            "atom2": a2,
            "order": 1,
            "is_ring_bond": True,
            "crossing_bonds": [],
            "z": 40 + k if (a1 in front_carbons and a2 in front_carbons) else 20 + k,
        })

    if substituents:
        for raw_pos, sub_map in substituents.items():
            pos = int(raw_pos)
            if not (1 <= pos <= 6) or not isinstance(sub_map, Mapping):
                continue
            rx, ry = ring_coords[pos - 1]
            for key, vec in (("ax", axial_vectors[pos]), ("axial", axial_vectors[pos]),
                             ("eq", equatorial_vectors[pos]), ("equatorial", equatorial_vectors[pos])):
                if key not in sub_map or not sub_map[key]:
                    continue
                label, display = _substituent(sub_map[key])
                new_idx = len(atoms) + 1
                sx_, sy_ = rx + vec[0], ry + vec[1]
                just = "Right" if vec[0] < -0.25 * L else "Left"
                atoms.append({
                    "index": new_idx,
                    "symbol": label,
                    "x": sx_,
                    "y": sy_,
                    "show_label": True,
                    "justification": just,
                    "attachment": "ax" if key.startswith("ax") else "eq",
                    "ring_position": pos,
                })
                bonds.append({
                    "index": len(bonds) + 1,
                    "atom1": pos,
                    "atom2": new_idx,
                    "order": 1,
                    "display": display,
                    "attachment": "ax" if key.startswith("ax") else "eq",
                    "crossing_bonds": [],
                    "z": 50 + len(bonds) if pos in front_carbons else 10 + len(bonds),
                })

    atom_xy = {int(a["index"]): (float(a["x"]), float(a["y"])) for a in atoms}
    ring_bonds = [b for b in bonds if b.get("is_ring_bond")]
    sub_bonds = [b for b in bonds if not b.get("is_ring_bond")]
    for sb in sub_bonds:
        pos = int(sb["atom1"])
        sp1, sp2 = atom_xy[pos], atom_xy[int(sb["atom2"])]
        for rb in ring_bonds:
            ra1, ra2 = int(rb["atom1"]), int(rb["atom2"])
            if pos in (ra1, ra2):
                continue
            if _segments_intersect(sp1, sp2, atom_xy[ra1], atom_xy[ra2]):
                if pos in front_carbons:
                    sb["crossing_bonds"].append(rb["index"])
                    sb["z"] = max(int(sb.get("z", 50)), int(rb.get("z", 20)) + 10)
                else:
                    rb["crossing_bonds"].append(sb["index"])
                    rb["z"] = max(int(rb.get("z", 40)), int(sb.get("z", 10)) + 10)

    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(atoms, bonds, bond_length=L)
    return {
        "template": "boat",
        "conformation": "boat2" if flip else "boat1",
        "flip": bool(flip),
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "ring_coords": ring_coords,
        "axial_vectors": axial_vectors,
        "equatorial_vectors": equatorial_vectors,
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "graphics_xml": [],
        "cdxml": cdxml,
    }


def zimmerman_traxler_ts(
    *,
    flip: bool = False,
    metal: str = "Li",
    ring_atoms: Mapping[int, str] | None = None,
    forming_bonds: Sequence[Sequence[int]] | None = None,
    breaking_bonds: Sequence[Sequence[int]] | None = None,
    partial_bonds: Sequence[Sequence[int]] | None = None,
    substituents: Mapping[int, Mapping[str, Any]] | None = None,
    cx: float = 180.0,
    cy: float = 160.0,
    bond_length: float = 26.0,
) -> dict[str, Any]:
    """Generate a 6-membered chair-like Zimmerman-Traxler / pericyclic transition state.

    Default ring layout (1..6 around the chair):
      1 = metal (default "Li"), 2 = O (enolate), 3 = C (enolate C=C),
      4 = C (enolate alpha-C), 5 = C (aldehyde C=O), 6 = O (aldehyde).
    Default bonds: forming C4...C5 (Dash), coordinating M1...O6 (Dash),
    partial double O2=C3, C3=C4, C5=O6 (Order=2, Display2=Dash).
    """
    L = float(bond_length)
    sign_y = -1.0 if flip else 1.0
    # Open chair TS angles (-73 deg / +-10 deg) keep the authentic 3D chair silhouette while
    # giving enough interior waist clearance between the 0.18*L partial-double dashed rails
    # and clean corner room for concerted curved arrows without overlaps.
    u = (L * math.cos(math.radians(-73.0)), sign_y * L * math.sin(math.radians(-73.0)))
    v = (L * math.cos(math.radians(170.0)), sign_y * L * math.sin(math.radians(170.0)))
    w = (L * math.cos(math.radians(-170.0)), sign_y * L * math.sin(math.radians(-170.0)))

    p1 = (cx - 0.5 * (u[0] + v[0] + w[0]), cy - 0.5 * (u[1] + v[1] + w[1]))
    p2 = (p1[0] + u[0], p1[1] + u[1])
    p3 = (p2[0] + v[0], p2[1] + v[1])
    p4 = (2.0 * cx - p1[0], 2.0 * cy - p1[1])
    p5 = (2.0 * cx - p2[0], 2.0 * cy - p2[1])
    p6 = (2.0 * cx - p3[0], 2.0 * cy - p3[1])
    ring_coords: list[tuple[float, float]] = [p1, p2, p3, p4, p5, p6]

    axial_vectors: dict[int, tuple[float, float]] = {}
    equatorial_vectors: dict[int, tuple[float, float]] = {}
    for k in range(6):
        pos = k + 1
        ay_dir = (1.0 if pos % 2 == 1 else -1.0) * sign_y
        axial_vectors[pos] = (0.0, ay_dir * L * 0.88)
        b_start = ring_coords[(k + 1) % 6]
        b_end = ring_coords[(k + 2) % 6]
        dx, dy = b_end[0] - b_start[0], b_end[1] - b_start[1]
        norm = math.hypot(dx, dy) or 1.0
        ux, uy = dx / norm, dy / norm
        if ux * (ring_coords[k][0] - cx) + uy * (ring_coords[k][1] - cy) < 0.0:
            ux, uy = -ux, -uy
        equatorial_vectors[pos] = (ux * L * 0.88, uy * L * 0.88)

    ring_map: dict[int, str] = {1: str(metal or "Li"), 2: "O", 3: "C", 4: "C", 5: "C", 6: "O"}
    if ring_atoms:
        for k, v_sym in ring_atoms.items():
            pos = int(k)
            if 1 <= pos <= 6 and str(v_sym).strip():
                ring_map[pos] = str(v_sym).strip()

    front_carbons = {2, 3, 4} if flip else {5, 6, 1}
    atoms: list[dict[str, Any]] = []
    bonds: list[dict[str, Any]] = []
    for k, (rx, ry) in enumerate(ring_coords, start=1):
        sym = ring_map[k]
        atoms.append({
            "index": k,
            "symbol": sym,
            "x": rx,
            "y": ry,
            "show_label": sym != "C",
            "justification": "Center" if sym != "C" else "Left",
            "ring_position": k,
        })
    for k in range(6):
        a1, a2 = k + 1, ((k + 1) % 6) + 1
        bonds.append({
            "index": k + 1,
            "atom1": a1,
            "atom2": a2,
            "order": 1,
            "is_ring_bond": True,
            "crossing_bonds": [],
            "z": 40 + k if (a1 in front_carbons and a2 in front_carbons) else 20 + k,
        })

    if substituents:
        for raw_pos, sub_map in substituents.items():
            pos = int(raw_pos)
            if not (1 <= pos <= 6) or not isinstance(sub_map, Mapping):
                continue
            rx, ry = ring_coords[pos - 1]
            for key, vec in (("ax", axial_vectors[pos]), ("axial", axial_vectors[pos]),
                             ("eq", equatorial_vectors[pos]), ("equatorial", equatorial_vectors[pos])):
                if key not in sub_map or not sub_map[key]:
                    continue
                label, display = _substituent(sub_map[key])
                new_idx = len(atoms) + 1
                sx_, sy_ = rx + vec[0], ry + vec[1]
                just = "Right" if vec[0] < -0.25 * L else "Left"
                atoms.append({
                    "index": new_idx,
                    "symbol": label,
                    "x": sx_,
                    "y": sy_,
                    "show_label": True,
                    "justification": just,
                    "attachment": "ax" if key.startswith("ax") else "eq",
                    "ring_position": pos,
                })
                bonds.append({
                    "index": len(bonds) + 1,
                    "atom1": pos,
                    "atom2": new_idx,
                    "order": 1,
                    "display": display,
                    "attachment": "ax" if key.startswith("ax") else "eq",
                    "crossing_bonds": [],
                    "z": 50 + len(bonds) if pos in front_carbons else 10 + len(bonds),
                })

    dash_pairs = {
        tuple(sorted((int(p[0]), int(p[1]))))
        for p in (forming_bonds if forming_bonds is not None else [[4, 5]])
    } | {
        tuple(sorted((int(p[0]), int(p[1]))))
        for p in (breaking_bonds if breaking_bonds is not None else [[1, 6]])
    }
    partial_pairs = {
        tuple(sorted((int(p[0]), int(p[1]))))
        for p in (partial_bonds if partial_bonds is not None else [[2, 3], [3, 4], [5, 6]])
    }

    atom_xy = {int(a["index"]): (float(a["x"]), float(a["y"])) for a in atoms}

    for bond in bonds:
        pair = tuple(sorted((int(bond["atom1"]), int(bond["atom2"]))))
        if pair in dash_pairs:
            bond["order"] = 1
            bond["display"] = "Dash"
            bond.pop("display2", None)
            bond.pop("double_position", None)
        elif pair in partial_pairs:
            bond["order"] = 2
            bond["display2"] = "Dash"
            bx, by = atom_xy[int(bond["atom1"])]
            ex, ey = atom_xy[int(bond["atom2"])]
            cross = (ex - bx) * (cy - by) - (ey - by) * (cx - bx)
            bond["double_position"] = "Left" if cross > 0 else "Right"

    ring_bonds = [b for b in bonds if b.get("is_ring_bond")]
    sub_bonds = [b for b in bonds if not b.get("is_ring_bond")]
    for sb in sub_bonds:
        pos = int(sb["atom1"])
        sp1, sp2 = atom_xy[pos], atom_xy[int(sb["atom2"])]
        for rb in ring_bonds:
            ra1, ra2 = int(rb["atom1"]), int(rb["atom2"])
            if pos in (ra1, ra2):
                continue
            if _segments_intersect(sp1, sp2, atom_xy[ra1], atom_xy[ra2]):
                if pos in front_carbons:
                    sb["crossing_bonds"].append(rb["index"])
                    sb["z"] = max(int(sb.get("z", 50)), int(rb.get("z", 20)) + 10)
                else:
                    rb["crossing_bonds"].append(sb["index"])
                    rb["z"] = max(int(rb.get("z", 40)), int(sb.get("z", 10)) + 10)

    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(atoms, bonds, bond_length=L)
    return {
        "template": "zimmerman_traxler",
        "conformation": "chair2" if flip else "chair1",
        "flip": bool(flip),
        "metal": ring_map[1],
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "ring_coords": ring_coords,
        "axial_vectors": axial_vectors,
        "equatorial_vectors": equatorial_vectors,
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "graphics_xml": [],
        "cdxml": cdxml,
    }


CHARGE_SYMBOL = 8.0      # a circled charge's box, beside 10 pt labels
CHARGE_BOND_GAP = 3.5    # from any bond: the P1 3 pt with 0.5 pt to spare
CHARGE_LABEL_GAP = 3.5   # from every other atom's label: the P1 3 pt with 0.5 pt to spare
CHARGE_OWN_GAP = 3.5     # from its own atom's label too (natively 1.58 pt from [Rh] was too close)
# Directions tried for a charge, upper right first (where chemists write it), then fanning out.
_CHARGE_ANGLES = [-45 + sign * step for step in range(0, 181, 15) for sign in ((1, -1) if step else (1,))]


def _label_box(atom: Mapping[str, Any]) -> tuple[float, float, float, float] | None:
    """Where ChemDraw sets a label's glyphs (label_geometry: first or last character centred on
    the atom by justification, 4.6 pt above to 4.0 pt below it)."""
    from ..label_geometry import label_box
    sym = str(atom.get("symbol", "C"))
    if not atom.get("show_label", sym != "C"):
        return None
    return label_box(sym, float(atom["x"]), float(atom["y"]), str(atom.get("justification", "Left")))


def _box_distance(px: float, py: float, box: tuple[float, float, float, float]) -> float:
    x1, y1, x2, y2 = box
    return math.hypot(max(x1 - px, 0.0, px - x2), max(y1 - py, 0.0, py - y2))


def _segment_distance(px: float, py: float, a: tuple[float, float], b: tuple[float, float]) -> float:
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = max(0.0, min(1.0, ((px - a[0]) * dx + (py - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
    return math.hypot(px - a[0] - t * dx, py - a[1] - t * dy)


def _place_charges(atoms: list[dict[str, Any]], bonds: list[dict[str, Any]],
                   disc: tuple[float, float, float] | None = None) -> None:
    """Give every charged atom a ``charge_box``: a circled symbol beside it, as close as its own
    label allows, in the first direction (upper right first) that keeps the P1 3 pt from every
    bond, every other atom's label and the projection's disc, and clears the symbols already
    placed; failing that, the
    direction with the most room."""
    at = {int(a["index"]): (float(a["x"]), float(a["y"])) for a in atoms}
    segments = [(at[int(b["atom1"])], at[int(b["atom2"])]) for b in bonds]
    labels = {int(a["index"]): _label_box(a) for a in atoms}
    half = CHARGE_SYMBOL / 2
    placed: list[tuple[float, float]] = []
    for atom in atoms:
        if not atom.get("charge"):
            continue
        ax, ay = at[int(atom["index"])]
        own = labels[int(atom["index"])]
        best = None
        for angle in _CHARGE_ANGLES:
            ux, uy = math.cos(math.radians(angle)), math.sin(math.radians(angle))
            reach = half + 2.0
            while own and _box_distance(ax + ux * reach, ay + uy * reach, own) < half + CHARGE_OWN_GAP:
                reach += 0.5
            # Further out along the same direction until the bonds leave room (between two bonds
            # 120 degrees apart that is about 8 pt), but never more than a few points beyond.
            for step in range(0, 13):
                px, py = ax + ux * (reach + 0.5 * step), ay + uy * (reach + 0.5 * step)
                if min([_segment_distance(px, py, a, b) for a, b in segments] or [99.0]) >= half + CHARGE_BOND_GAP:
                    break
            room = min([_segment_distance(px, py, a, b) - half - CHARGE_BOND_GAP for a, b in segments]
                       + [_box_distance(px, py, box) - half - CHARGE_LABEL_GAP
                          for i, box in labels.items() if box and i != int(atom["index"])]
                       + [math.hypot(px - qx, py - qy) - 2 * half - CHARGE_OWN_GAP for qx, qy in placed]
                       + ([math.hypot(px - disc[0], py - disc[1]) - disc[2] - half - CHARGE_BOND_GAP]
                          if disc else [])
                       # A lone charged atom has no bonds and no neighbours: every term above is
                       # empty, and min() of nothing is a crash rather than a wide-open position.
                       or [99.0])
            if best is None or room > best[0]:
                best = (room, px, py)
            if room >= 0:
                best = (room, px, py)
                break
        _, px, py = best
        placed.append((px, py))
        atom["charge_box"] = (px, py, px + 8.0, py + 8.0)


def _charge_errors(charges: Any, front: Sequence[Any], rear: Sequence[Any]) -> None:
    if not isinstance(charges, Mapping) or set(charges) - {"front", "rear"}:
        raise ValueError("charges are given for front or rear, e.g. {\"rear\": [-1, 0, 0]}")
    for side, labels in (("front", front), ("rear", rear)):
        values = charges.get(side)
        if values is None:
            continue
        if not isinstance(values, (list, tuple)) or len(values) != 3:
            raise ValueError(f"charges {side} lists three values, one per {side} substituent")
        for value, entry in zip(values, labels):
            label, _ = _substituent(entry)
            if value not in (-1, 0, 1) or isinstance(value, bool):
                raise ValueError("a charge on a projection is plus or minus one, drawn as a circled sign")
            if value and label == "*":
                raise ValueError("an attached group carries its own charges, in its SMILES")
            if value and label in _ABBREVIATION_SMILES:
                raise ValueError(f"{label} is an abbreviation; it cannot carry a charge here")


def newman_projection(
    *,
    conformation: str = "staggered",
    dihedral_offset: float | None = None,
    front: Sequence[Any] = ("Me", "H", "H"),
    rear: Sequence[Any] = ("Br", "H", "Me"),
    cx: float = 180.0,
    cy: float = 160.0,
    bond_length: float = 24.0,
    attach: Mapping[str, Any] | None = None,
    charges: Mapping[str, Sequence[int]] | None = None,
) -> dict[str, Any]:
    """Generate a Newman projection (staggered or eclipsed) with circle graphic and perimeter-clipped rear spokes.

    Each front/rear substituent may be a label string or
    {"label": "...", "display": "Bold"|"WedgeBegin"|"WedgeEnd"|"WedgedHashBegin"|"WedgedHashEnd"}.

    ``attach`` bonds the front carbon to the rest of a molecule (BJOC 22-125 scheme 4): the
    front substituent written ``"*"`` is replaced by a drawn group ``{"root", "atoms",
    "bonds"}`` whose coordinates put the root at the origin with the bond into it arriving
    from -x; the group is turned so its +x runs outward along that spoke. An attached atom
    with ``charge`` (plus or minus one) is drawn with a circled sign beside it.

    ``charges`` puts a charge on a substituent, ``{"rear": [-1, 0, 0]}`` in the order of
    ``rear`` (the minus beside [Rh] in the same scheme); abbreviations cannot carry one.

    The molecule is a connected substituted ethane: the front carbon and one rear carbon share
    the projection centre and are bonded; rear bonds belong to the rear carbon and sit beneath
    the filled circle, so they appear to start at its rim. ``conformation="eclipsed"`` uses a
    14 degree dihedral offset (reported as ``dihedral_offset``) rather than 0, so eclipsed rear
    bonds stay visible beside the front bonds; pass ``dihedral_offset=0`` for exact eclipsing.
    """
    if len(front) != 3 or len(rear) != 3:
        raise ValueError("Newman projection requires exactly 3 front and 3 rear substituents.")

    L = float(bond_length)
    R = 0.48 * L
    front_angles = (-90.0, 30.0, 150.0)
    if dihedral_offset is not None:
        offset = float(dihedral_offset)
    else:
        conf_norm = conformation.strip().lower()
        if conf_norm == "staggered":
            offset = 60.0
        elif conf_norm == "eclipsed":
            offset = 14.0
        else:
            raise ValueError(f"Unsupported Newman conformation: {conformation!r}")
    rear_angles = tuple(a + offset for a in front_angles)

    atoms: list[dict[str, Any]] = [
        {"index": 1, "symbol": "C", "x": float(cx), "y": float(cy), "role": "front_center"}
    ]
    bonds: list[dict[str, Any]] = []
    front_spoke_ends: list[tuple[float, float]] = []
    rear_spoke_starts: list[tuple[float, float]] = []
    rear_spoke_ends: list[tuple[float, float]] = []

    front_labels = [_substituent(entry)[0] for entry in front]
    rear_labels = [_substituent(entry)[0] for entry in rear]
    if charges is not None:
        _charge_errors(charges, front, rear)
    if attach is not None and front_labels.count("*") != 1:
        raise ValueError('An attached group replaces exactly one front substituent written "*".')
    if attach is None and "*" in front_labels:
        raise ValueError('A front substituent "*" needs an attached group.')
    attached: list[tuple[float, int]] = []
    for theta_deg, entry in zip(front_angles, front):
        label, display = _substituent(entry)
        rad = math.radians(theta_deg)
        ex = cx + L * math.cos(rad)
        ey = cy + L * math.sin(rad)
        front_spoke_ends.append((ex, ey))
        if label == "*":
            attached.append((rad, len(atoms) + 1))
            atoms.append({"index": len(atoms) + 1, "symbol": "*", "x": ex, "y": ey})  # replaced below
            bonds.append({"index": len(bonds) + 1, "atom1": 1, "atom2": len(atoms), "order": 1,
                          "display": display, "role": "front_spoke"})
            continue
        sub_idx = len(atoms) + 1
        atoms.append({
            "index": sub_idx,
            "symbol": label,
            "x": ex,
            "y": ey,
            "show_label": True,
            "role": "front_substituent",
            "angle_deg": theta_deg,
        })
        bonds.append({
            "index": len(bonds) + 1,
            "atom1": 1,
            "atom2": sub_idx,
            "order": 1,
            "display": display,
            "role": "front_spoke",
        })

    # One real rear carbon behind the front carbon, bonded to it: the graph is a substituted
    # ethane. Rear spokes start at the rear carbon but are drawn beneath the filled disk, so
    # only the part outside the circle shows (the Newman convention).
    rear_idx = len(atoms) + 1
    atoms.append({
        "index": rear_idx, "symbol": "C", "x": float(cx), "y": float(cy),
        "show_label": False, "role": "rear_center", "z": 3,
    })
    bonds.append({
        "index": len(bonds) + 1, "atom1": 1, "atom2": rear_idx, "order": 1,
        "role": "front_rear", "z": 4,
    })
    for theta_deg, entry in zip(rear_angles, rear):
        label, display = _substituent(entry)
        rad = math.radians(theta_deg)
        sx = cx + R * math.cos(rad)
        sy = cy + R * math.sin(rad)
        ex = cx + L * math.cos(rad)
        ey = cy + L * math.sin(rad)
        rear_spoke_starts.append((sx, sy))
        rear_spoke_ends.append((ex, ey))
        sub_idx = len(atoms) + 1
        atoms.append({
            "index": sub_idx,
            "symbol": label,
            "x": ex,
            "y": ey,
            "show_label": True,
            "role": "rear_substituent",
            "angle_deg": theta_deg,
        })
        bonds.append({
            "index": len(bonds) + 1,
            "atom1": rear_idx,
            "atom2": sub_idx,
            "order": 1,
            "display": display,
            "role": "rear_spoke",
            "z": 5 + len(bonds),
        })

    if attached:
        rad, slot = attached[0]
        cos, sin = math.cos(rad), math.sin(rad)
        spoke = atoms[slot - 1]
        number: dict[int, int] = {}
        for entry in attach["atoms"]:
            gx, gy = float(entry["x"]), float(entry["y"])
            local = int(entry["index"])
            if local == int(attach["root"]):
                number[local] = slot
                target = spoke
            else:
                number[local] = len(atoms) + 1
                target = {"index": number[local]}
                atoms.append(target)
            target.update({k: v for k, v in entry.items() if k not in ("index", "x", "y")})
            target.update({"x": spoke["x"] + gx * cos - gy * sin, "y": spoke["y"] + gx * sin + gy * cos,
                           "role": "attached_root" if local == int(attach["root"]) else "attached",
                           "attach_index": local})
            target.setdefault("show_label", target.get("symbol", "C") != "C")
        for entry in attach["bonds"]:
            bonds.append({**{k: v for k, v in entry.items() if k not in ("atom1", "atom2", "index")},
                          "index": len(bonds) + 1, "atom1": number[int(entry["atom1"])],
                          "atom2": number[int(entry["atom2"])], "role": "attached"})

    if charges:
        for role, side in (("front_substituent", "front"), ("rear_substituent", "rear")):
            entries = front if side == "front" else rear
            values = [v for v, entry in zip(charges.get(side) or [0, 0, 0], entries)
                      if _substituent(entry)[0] != "*"]
            for atom, value in zip([a for a in atoms if a.get("role") == role], values):
                if value:
                    atom["charge"] = value
    for atom in atoms:
        if atom.get("role") == "attached" or atom.get("role") == "attached_root":
            if atom.get("charge") not in (None, 0, -1, 1):
                raise ValueError("a charge on a projection is plus or minus one, drawn as a circled sign")
    _place_charges(atoms, bonds, disc=(float(cx), float(cy), R))

    circle_graphic = (
        f'<graphic id="950" GraphicType="Oval" OvalType="Circle Filled" color="2" Z="100" '
        f'BoundingBox="{cx - R:.2f} {cy - R:.2f} {cx + R:.2f} {cy + R:.2f}" '
        f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + R:.2f} {cy:.2f} 0" '
        f'MinorAxisEnd3D="{cx:.2f} {cy + R:.2f} 0"/>'
    )
    circle_outline_graphic = (
        f'<graphic id="951" GraphicType="Oval" OvalType="Circle" color="3" Z="101" '
        f'BoundingBox="{cx - R:.2f} {cy - R:.2f} {cx + R:.2f} {cy + R:.2f}" '
        f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + R:.2f} {cy:.2f} 0" '
        f'MinorAxisEnd3D="{cx:.2f} {cy + R:.2f} 0"/>'
    )
    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(
        atoms, bonds, graphics_xml=[circle_graphic, circle_outline_graphic], bond_length=L
    )
    return {
        "template": "newman",
        "conformation": conformation,
        "dihedral_offset": offset,
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "circle_radius": R,
        "front_angles": front_angles,
        "rear_angles": rear_angles,
        "front_spoke_ends": front_spoke_ends,
        "rear_spoke_starts": rear_spoke_starts,
        "rear_spoke_ends": rear_spoke_ends,
        "graphic_xml": circle_graphic,
        "graphics_xml": [circle_graphic, circle_outline_graphic],
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "cdxml": cdxml,
    }


def _lower_up(sub_spec: Mapping[Any, Any], pos: int) -> bool:
    """True when ring atom ``pos`` carries an up substituent."""
    entry = sub_spec.get(pos) or sub_spec.get(str(pos)) or {}
    return bool(isinstance(entry, Mapping) and entry.get("up"))


def haworth_pyranose(
    *,
    anomer: str = "beta",
    substituents: Mapping[int, Mapping[str, Any]] | None = None,
    cx: float = 180.0,
    cy: float = 160.0,
    bond_length: float = 18.0,
) -> dict[str, Any]:
    """Generate a Haworth ring; up/down labels accept strings or {label, display} objects."""
    L = float(bond_length)
    anomer_norm = anomer.strip().lower()
    if anomer_norm not in ("alpha", "beta"):
        raise ValueError(f"anomer must be 'alpha' or 'beta', got {anomer!r}")

    # Ring vertices: C1 rightmost, C2 bottom-right, C3 bottom-left, C4 leftmost, C5 top-left, O6 top-right
    ring_coords: dict[int, tuple[float, float]] = {
        1: (cx + 1.35 * L, cy),
        2: (cx + 0.65 * L, cy + 0.72 * L),
        3: (cx - 0.65 * L, cy + 0.72 * L),
        4: (cx - 1.35 * L, cy),
        5: (cx - 0.65 * L, cy - 0.72 * L),
        6: (cx + 0.65 * L, cy - 0.72 * L),
    }

    atoms: list[dict[str, Any]] = []
    for pos in range(1, 7):
        rx, ry = ring_coords[pos]
        if pos == 6:
            atoms.append({
                "index": 6,
                "symbol": "O",
                "x": rx,
                "y": ry,
                "show_label": True,
                "num_hydrogens": 0,
                "ring_position": 6,
            })
        else:
            atoms.append({
                "index": pos,
                "symbol": "C",
                "x": rx,
                "y": ry,
                "show_label": False,
                "ring_position": pos,
            })

    # Perspective ring bonds:
    # C2-C3 bottom horizontal with Display="Bold"
    # Slanted lower bonds C1-C2 and C4-C3 with Display="WedgeBegin"
    bonds: list[dict[str, Any]] = [
        {"index": 1, "atom1": 1, "atom2": 2, "order": 1, "display": "WedgeBegin", "is_ring_bond": True},
        {"index": 2, "atom1": 2, "atom2": 3, "order": 1, "display": "Bold", "is_ring_bond": True},
        {"index": 3, "atom1": 4, "atom2": 3, "order": 1, "display": "WedgeBegin", "is_ring_bond": True},
        {"index": 4, "atom1": 4, "atom2": 5, "order": 1, "is_ring_bond": True},
        {"index": 5, "atom1": 5, "atom2": 6, "order": 1, "is_ring_bond": True},
        {"index": 6, "atom1": 6, "atom2": 1, "order": 1, "is_ring_bond": True},
    ]

    if substituents is None:
        c1_map = {"up": "OH"} if anomer_norm == "beta" else {"down": "OH"}
        sub_spec: Mapping[Any, Mapping[str, str]] = {
            1: c1_map,
            2: {"down": "OH"},
            3: {"up": "OH"},
            4: {"down": "OH"},
            5: {"up": "CH2OH"},
        }
    else:
        sub_spec = substituents

    for raw_pos, pos_map in sub_spec.items():
        pos = int(raw_pos)
        if not (1 <= pos <= 5) or not isinstance(pos_map, Mapping):
            continue
        rx, ry = ring_coords[pos]
        for direction, dy_sign in (("up", -1.0), ("down", 1.0)):
            entry = pos_map.get(direction)
            if not entry:
                continue
            label, display = _substituent(entry)
            new_idx = len(atoms) + 1
            sx, sy = rx, ry + dy_sign * L
            just = "Left"
            side = 1.0 if pos in (1, 2) else -1.0
            if direction == "up" and pos in (2, 3):
                # A vertical up bond from a lower ring atom would put the label inside the ring:
                # lean it outward so the label sits above the ring plane, outside the polygon.
                sx, sy = rx + side * 0.9 * L, ry - 0.2 * L
                just = "Left" if side > 0 else "Right"
            elif direction == "down" and pos in (1, 4) and _lower_up(sub_spec, 2 if pos == 1 else 3):
                # Make room for the neighbouring lower atom's outward up label: tuck this bond
                # under the ring, away from that label.
                sx, sy = rx - side * 0.42 * L, ry + 1.1 * L
            atoms.append({
                "index": new_idx,
                "symbol": label,
                "x": sx,
                "y": sy,
                "show_label": True,
                "justification": just,
                "direction": direction,
                "ring_position": pos,
            })
            bonds.append({
                "index": len(bonds) + 1,
                "atom1": pos,
                "atom2": new_idx,
                "order": 1,
                "display": display,
                "direction": direction,
            })

    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(atoms, bonds, bond_length=L)
    return {
        "template": "haworth",
        "anomer": anomer_norm,
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "ring_coords": ring_coords,
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "graphics_xml": [],
        "cdxml": cdxml,
    }


def fischer_projection(
    *,
    centers: Sequence[Mapping[str, Any]] = ({"left": "H", "right": "OH"},),
    top: Any = "CHO",
    bottom: Any = "CH2OH",
    cx: float = 180.0,
    cy: float = 120.0,
    bond_length: float = 18.0,
) -> dict[str, Any]:
    """Generate a Fischer cross; every substituent accepts a string or {label, display} object."""
    if not centers:
        centers = ({"left": "H", "right": "OH"},)
    L = float(bond_length)
    n_centers = len(centers)
    y_start = float(cy)

    top_label, top_display = _substituent(top)
    bottom_label, bottom_display = _substituent(bottom)
    atoms: list[dict[str, Any]] = [
        {"index": 1, "symbol": top_label, "x": float(cx), "y": y_start, "show_label": True, "role": "top"}
    ]
    bonds: list[dict[str, Any]] = []
    backbone_indices: list[int] = [1]

    for k, center in enumerate(centers, start=1):
        yk = y_start + k * L
        c_idx = len(atoms) + 1
        atoms.append({
            "index": c_idx,
            "symbol": "C",
            "x": float(cx),
            "y": yk,
            "show_label": False,
            "role": "chiral_center",
            "center_number": k,
        })
        bonds.append({
            "index": len(bonds) + 1,
            "atom1": backbone_indices[-1],
            "atom2": c_idx,
            "order": 1,
            "display": top_display if k == 1 else None,
            "orientation": "vertical",
        })
        backbone_indices.append(c_idx)

        left_label, left_display = _substituent(center.get("left", "H"))
        right_label, right_display = _substituent(center.get("right", "OH"))

        left_idx = len(atoms) + 1
        atoms.append({
            "index": left_idx,
            "symbol": left_label,
            "x": float(cx) - L,
            "y": yk,
            "show_label": True,
            "justification": "Right",
            "role": "left",
            "center_number": k,
        })
        bonds.append({
            "index": len(bonds) + 1,
            "atom1": c_idx,
            "atom2": left_idx,
            "order": 1,
            "display": left_display,
            "orientation": "horizontal",
        })

        right_idx = len(atoms) + 1
        atoms.append({
            "index": right_idx,
            "symbol": right_label,
            "x": float(cx) + L,
            "y": yk,
            "show_label": True,
            "justification": "Left",
            "role": "right",
            "center_number": k,
        })
        bonds.append({
            "index": len(bonds) + 1,
            "atom1": c_idx,
            "atom2": right_idx,
            "order": 1,
            "display": right_display,
            "orientation": "horizontal",
        })

    bot_idx = len(atoms) + 1
    y_bot = y_start + (n_centers + 1) * L
    atoms.append({
        "index": bot_idx,
        "symbol": bottom_label,
        "x": float(cx),
        "y": y_bot,
        "show_label": True,
        "role": "bottom",
    })
    bonds.append({
        "index": len(bonds) + 1,
        "atom1": backbone_indices[-1],
        "atom2": bot_idx,
        "order": 1,
        "display": bottom_display,
        "orientation": "vertical",
    })

    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(atoms, bonds, bond_length=L)
    return {
        "template": "fischer",
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "centers_count": n_centers,
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "graphics_xml": [],
        "cdxml": cdxml,
    }


def _project_3d_cage(
    pts3d: Mapping[int, tuple[float, float, float]],
    bond_pairs: Sequence[tuple[int, int]],
    az_deg: float,
    el_deg: float,
    cx: float,
    cy: float,
    bond_length: float,
) -> tuple[dict[int, tuple[float, float]], dict[int, float]]:
    """Orthographically project 3D cage coordinates (y up, z toward viewer) to CDXML 2D + depth."""
    az = math.radians(az_deg)
    el = math.radians(el_deg)
    ca, sa = math.cos(az), math.sin(az)
    ce, se = math.cos(el), math.sin(el)
    rotated: dict[int, tuple[float, float, float]] = {}
    for idx, (x, y, z) in pts3d.items():
        x1 = x * ca + z * sa
        z1 = -x * sa + z * ca
        y2 = y * ce - z1 * se
        z2 = y * se + z1 * ce
        rotated[idx] = (x1, -y2, z2)  # CDXML +y points downward

    lengths = [
        math.hypot(rotated[a][0] - rotated[b][0], rotated[a][1] - rotated[b][1])
        for a, b in bond_pairs
    ]
    mean_len = (sum(lengths) / len(lengths)) or 1.0
    scale = bond_length / mean_len
    xs = [v[0] for v in rotated.values()]
    ys = [v[1] for v in rotated.values()]
    mid_x = 0.5 * (min(xs) + max(xs))
    mid_y = 0.5 * (min(ys) + max(ys))
    coords = {
        idx: (cx + (v[0] - mid_x) * scale, cy + (v[1] - mid_y) * scale)
        for idx, v in rotated.items()
    }
    depths = {idx: v[2] * scale for idx, v in rotated.items()}
    return coords, depths


def _segment_crossing_params(
    a: tuple[float, float],
    b: tuple[float, float],
    c: tuple[float, float],
    d: tuple[float, float],
) -> tuple[float, float] | None:
    """Return intersection parameters (t, u) in (0, 1) if open segments AB and CD strictly cross."""
    rx, ry = b[0] - a[0], b[1] - a[1]
    sx, sy = d[0] - c[0], d[1] - c[1]
    denom = rx * sy - ry * sx
    if abs(denom) < 1e-9:
        return None
    qpx, qpy = c[0] - a[0], c[1] - a[1]
    t = (qpx * sy - qpy * sx) / denom
    u = (qpx * ry - qpy * rx) / denom
    if 1e-4 < t < 1.0 - 1e-4 and 1e-4 < u < 1.0 - 1e-4:
        return (t, u)
    return None


def bicyclic_cage(
    *,
    scaffold: str = "norbornane",
    substituents: Mapping[int, Any] | None = None,
    cx: float = 180.0,
    cy: float = 160.0,
    bond_length: float = 16.0,
) -> dict[str, Any]:
    """Generate a 3D perspective bridged cage with exact geometric CrossingBonds.

    Substituents accept strings or {"label": "...", "display": "Bold"|"WedgeBegin"|"WedgedHashBegin"}.
    """
    L = float(bond_length)
    scaf = scaffold.strip().lower()

    if scaf == "norbornane":
        # Bicyclo[2.2.1]heptane (C7H12): C1, C4 bridgeheads; C2-C3 front 2C bridge;
        # C5-C6 rear 2C bridge; C7 top methano bridge.  Front bond C3-C4 crosses rear C5-C6.
        pts3d = {
            1: (-0.75, 0.0, 0.0),
            2: (-0.50, -0.58, +0.78),
            3: (+0.50, -0.58, +0.78),
            4: (+0.75, 0.0, 0.0),
            5: (+0.50, -0.58, -0.78),
            6: (-0.50, -0.58, -0.78),
            7: (0.0, +0.66, 0.0),
        }
        bond_pairs = [
            (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (1, 7), (4, 7),
        ]
        coords, depths = _project_3d_cage(pts3d, bond_pairs, az_deg=-27.0, el_deg=12.0, cx=cx, cy=cy, bond_length=L)
    elif scaf in ("bicyclo_222", "bicyclo[2.2.2]octane"):
        scaf = "bicyclo_222"
        # Bicyclo[2.2.2]octane (C8H14): D3h barrel with C1 at top apex and C4 at bottom;
        # front bond C8-C4 crosses rear vertical bridge C5-C6 cleanly near its midpoint.
        r222 = math.sqrt(1.0 - 0.33**2)
        pts3d = {
            1: (0.0, +0.83, 0.0),
            2: (-r222, +0.50, 0.0),
            3: (-r222, -0.50, 0.0),
            4: (0.0, -0.83, 0.0),
            5: (0.5 * r222, +0.50, -0.5 * math.sqrt(3.0) * r222),
            6: (0.5 * r222, -0.50, -0.5 * math.sqrt(3.0) * r222),
            7: (0.5 * r222, +0.50, +0.5 * math.sqrt(3.0) * r222),
            8: (0.5 * r222, -0.50, +0.5 * math.sqrt(3.0) * r222),
        }
        bond_pairs = [
            (1, 2), (2, 3), (3, 4), (1, 5), (5, 6), (6, 4), (1, 7), (7, 8), (8, 4),
        ]
        coords, depths = _project_3d_cage(pts3d, bond_pairs, az_deg=10.0, el_deg=-24.0, cx=cx, cy=cy, bond_length=L)
    elif scaf == "adamantane":
        # Adamantane (tricyclo[3.3.1.1^3,7]decane, C10H16): exact diamondoid tetrahedral
        # cage oriented with bridgehead C1 at the top apex. Bridgeheads: 1, 3, 5, 7;
        # methylenes: 2 (1-3), 4 (3-5), 6 (5-7), 8 (7-1), 9 (1-5), 10 (3-7).
        # Front bond C7-C8 crosses rear chair bond C4-C5 nearly perpendicularly at midpoint.
        s2 = math.sqrt(2.0)
        s3 = math.sqrt(3.0)
        s6 = math.sqrt(6.0)
        ex = (1.0 / s2, -1.0 / s2, 0.0)
        ey = (1.0 / s3, 1.0 / s3, 1.0 / s3)
        ez = (-1.0 / s6, -1.0 / s6, 2.0 / s6)
        raw_diamond = {
            1: (1.0, 1.0, 1.0),
            2: (2.0, 0.0, 0.0),
            3: (1.0, -1.0, -1.0),
            4: (0.0, 0.0, -2.0),
            5: (-1.0, 1.0, -1.0),
            6: (-2.0, 0.0, 0.0),
            7: (-1.0, -1.0, 1.0),
            8: (0.0, 0.0, 2.0),
            9: (0.0, 2.0, 0.0),
            10: (0.0, -2.0, 0.0),
        }
        pts3d = {
            idx: (
                v[0] * ex[0] + v[1] * ex[1] + v[2] * ex[2],
                v[0] * ey[0] + v[1] * ey[1] + v[2] * ey[2],
                v[0] * ez[0] + v[1] * ez[1] + v[2] * ez[2],
            )
            for idx, v in raw_diamond.items()
        }
        bond_pairs = [
            (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7),
            (7, 8), (8, 1), (1, 9), (9, 5), (3, 10), (10, 7),
        ]
        coords, depths = _project_3d_cage(pts3d, bond_pairs, az_deg=-15.0, el_deg=22.0, cx=cx, cy=cy, bond_length=L)
    else:
        raise ValueError(f"Unsupported bicyclic/cage scaffold: {scaffold!r}")

    atoms: list[dict[str, Any]] = [
        {"index": idx, "symbol": "C", "x": pt[0], "y": pt[1], "show_label": False}
        for idx, pt in sorted(coords.items())
    ]

    bonds: list[dict[str, Any]] = []
    for b_idx, (a1, a2) in enumerate(bond_pairs, start=1):
        bonds.append({
            "index": b_idx,
            "atom1": a1,
            "atom2": a2,
            "order": 1,
            "is_front": False,
            "crossing_bonds": [],
        })

    # Detect true geometric crossings and order front-over-rear by 3D depth z at the crossing point.
    rear_indices: set[int] = set()
    for i, b1 in enumerate(bonds):
        a1, e1 = b1["atom1"], b1["atom2"]
        for b2 in bonds[i + 1 :]:
            a2, e2 = b2["atom1"], b2["atom2"]
            if len({a1, e1, a2, e2}) < 4:
                continue
            params = _segment_crossing_params(coords[a1], coords[e1], coords[a2], coords[e2])
            if params is None:
                continue
            t, u = params
            z1 = depths[a1] + t * (depths[e1] - depths[a1])
            z2 = depths[a2] + u * (depths[e2] - depths[a2])
            front, rear = (b1, b2) if z1 >= z2 else (b2, b1)
            front["is_front"] = True
            front["crossing_bonds"].append(rear["index"])
            rear_indices.add(rear["index"])

    for b in bonds:
        b["z"] = 10 + b["index"] if b["index"] in rear_indices else 50 + b["index"]

    if substituents:
        adj: dict[int, list[int]] = {idx: [] for idx in coords}
        for a1, a2 in bond_pairs:
            adj[a1].append(a2)
            adj[a2].append(a1)
        for raw_pos, entry in substituents.items():
            pos = int(raw_pos)
            if pos not in coords or not entry:
                continue
            label, display = _substituent(entry)
            px, py = coords[pos]
            # Point substituent along the outward bisector away from incident cage bonds;
            # fall back to centroid-outward if incident unit vectors cancel.
            vx, vy = 0.0, 0.0
            for nb in adj[pos]:
                nx, ny = coords[nb]
                nd = math.hypot(nx - px, ny - py) or 1.0
                vx -= (nx - px) / nd
                vy -= (ny - py) / nd
            norm = math.hypot(vx, vy)
            if norm < 0.25:
                vx, vy = px - cx, py - cy
                norm = math.hypot(vx, vy) or 1.0
            ux, uy = vx / norm, vy / norm
            sx, sy = px + ux * L, py + uy * L
            just = "Right" if ux < -0.25 else "Left"
            new_idx = len(atoms) + 1
            atoms.append({
                "index": new_idx,
                "symbol": label,
                "x": sx,
                "y": sy,
                "show_label": True,
                "justification": just,
                "attached_to": pos,
            })
            bonds.append({
                "index": len(bonds) + 1,
                "atom1": pos,
                "atom2": new_idx,
                "order": 1,
                "display": display,
                "is_front": False,
                "crossing_bonds": [],
                "z": 60 + len(bonds),
            })

    fragment_xml, cdxml, _, _ = _build_fragment_and_cdxml(atoms, bonds, bond_length=L)
    return {
        "template": scaf,
        "scaffold": scaf,
        "cx": float(cx),
        "cy": float(cy),
        "bond_length": L,
        "atoms": atoms,
        "bonds": bonds,
        "fragment_xml": fragment_xml,
        "graphics_xml": [],
        "cdxml": cdxml,
    }


def build_conformer(spec: Mapping[str, Any]) -> dict[str, Any]:
    """Dispatch on ``spec['template']`` and return the generated fragment and document."""
    if not isinstance(spec, Mapping):
        raise ValueError("spec must be a mapping with a 'template' key.")
    tmpl = str(spec.get("template") or spec.get("scaffold") or "").strip().lower()
    at = spec.get("at") or spec.get("center")
    cx = float(at[0] if isinstance(at, (list, tuple)) and len(at) >= 2 else spec.get("cx", 180.0))
    cy = float(at[1] if isinstance(at, (list, tuple)) and len(at) >= 2 else spec.get("cy", 160.0))

    if tmpl in ("chair", "chair_cyclohexane"):
        return chair_cyclohexane(
            flip=bool(spec.get("flip", False)),
            substituents=spec.get("substituents"),
            cx=cx,
            cy=cy,
            bond_length=float(spec.get("bond_length", 14.4)),
        )
    if tmpl in ("boat", "boat_cyclohexane"):
        return boat_cyclohexane(
            flip=bool(spec.get("flip", False)),
            substituents=spec.get("substituents"),
            cx=cx,
            cy=cy,
            bond_length=float(spec.get("bond_length", 14.4)),
        )
    if tmpl in ("zimmerman_traxler", "zt", "chair_ts"):
        return zimmerman_traxler_ts(
            flip=bool(spec.get("flip", False)),
            metal=str(spec.get("metal", "Li")),
            ring_atoms=spec.get("ring_atoms"),
            forming_bonds=spec.get("forming_bonds"),
            breaking_bonds=spec.get("breaking_bonds"),
            partial_bonds=spec.get("partial_bonds"),
            substituents=spec.get("substituents"),
            cx=cx,
            cy=cy,
            bond_length=float(spec.get("bond_length", 26.0)),
        )
    if tmpl in ("newman", "newman_projection"):
        return newman_projection(
            conformation=str(spec.get("conformation", "staggered")),
            dihedral_offset=(float(spec["dihedral_offset"]) if spec.get("dihedral_offset") is not None else None),
            front=tuple(spec.get("front", ("Me", "H", "H"))),
            rear=tuple(spec.get("rear", ("Br", "H", "Me"))),
            cx=cx,
            cy=cy,
            bond_length=float(spec.get("bond_length", 24.0)),
            attach=spec.get("attach"),
            charges=spec.get("charges"),
        )
    if tmpl in ("haworth", "haworth_pyranose"):
        return haworth_pyranose(
            anomer=str(spec.get("anomer", "beta")),
            substituents=spec.get("substituents"),
            cx=cx,
            cy=cy,
            bond_length=float(spec.get("bond_length", 18.0)),
        )
    if tmpl in ("fischer", "fischer_projection"):
        return fischer_projection(
            centers=tuple(spec.get("centers", ({"left": "H", "right": "OH"},))),
            top=spec.get("top", "CHO"),
            bottom=spec.get("bottom", "CH2OH"),
            cx=cx,
            cy=float(at[1] if isinstance(at, (list, tuple)) and len(at) >= 2 else spec.get("cy", 120.0)),
            bond_length=float(spec.get("bond_length", 18.0)),
        )
    if tmpl in ("norbornane", "bicyclo_222", "adamantane", "bicyclic_cage", "cage"):
        scaffold_name = str(spec.get("scaffold", "norbornane" if tmpl in ("bicyclic_cage", "cage") else tmpl))
        return bicyclic_cage(
            scaffold=scaffold_name,
            substituents=spec.get("substituents"),
            cx=cx,
            cy=cy,
            bond_length=float(spec.get("bond_length", 16.0)),
        )
    raise ValueError(f"Unknown conformer template: {tmpl!r}")


def build_conformer_cdxml(
    spec: Mapping[str, Any],
    output_path: str | Path | None = None,
) -> str:
    """Dispatch on ``spec['template']`` and return a complete ACS 1996 CDXML document."""
    cdxml = str(build_conformer(spec)["cdxml"])
    if output_path is not None:
        Path(output_path).write_text(cdxml, encoding="utf-8")
    return cdxml
