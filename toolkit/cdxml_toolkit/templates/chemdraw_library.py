"""Local ChemDraw template (.ctp/.cds) and Nicknames/*.cdxml discovery and extraction.

Reads native template libraries installed with a licensed desktop ChemDraw on the local host
without bundling or redistributing any proprietary vendor files. Returns gracefully with
``available=False`` or ``None`` on machines where ChemDraw is not installed.
"""
from __future__ import annotations

import math
import os
import statistics
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

# Known ChemDraw artwork/diagram .ctp palettes (all other .ctp palettes are treated as structure palettes).
_ARTWORK_PALETTES = frozenset({
    "advanced biodraw",
    "anatomy",
    "animals",
    "bio instruments",
    "bioart",
    "bugs",
    "clipware, part 1",
    "clipware, part 2",
    "microorganisms",
    "organelles",
    "shapes",
})

_BOND_ORDER_MAP = {
    "1": Chem.BondType.SINGLE,
    "2": Chem.BondType.DOUBLE,
    "3": Chem.BondType.TRIPLE,
    "1.5": Chem.BondType.AROMATIC,
    "dative": Chem.BondType.DATIVE,
}


def find_chemdraw_items_dir() -> Path | None:
    """Locate the installed host's ``ChemDraw Items`` directory, or None if unavailable.

    Honours ``CHEMDRAW_ITEMS_DIR`` when set (if that path does not exist, returns None rather
    than falling through so tests and offline runs remain isolated).
    """
    override = os.environ.get("CHEMDRAW_ITEMS_DIR")
    if override is not None:
        candidate = Path(override).expanduser()
        return candidate if candidate.is_dir() else None

    candidates: list[Path] = []
    if sys.platform == "win32":
        prog_data = Path(os.environ.get("ProgramData") or r"C:\ProgramData")
        for vendor in ("RevvitySignalsSoftware", "PerkinElmerInformatics", "CambridgeSoft"):
            candidates.append(prog_data / vendor / "ChemDrawApplications" / "ChemDraw" / "ChemDraw Items")
            candidates.append(prog_data / vendor / "ChemOffice" / "ChemDraw" / "ChemDraw Items")
            candidates.append(prog_data / vendor / "ChemDraw" / "ChemDraw Items")
        for base in (prog_data / "RevvitySignalsSoftware", prog_data / "PerkinElmerInformatics"):
            if base.is_dir():
                for found in sorted(base.glob("**/ChemDraw Items")):
                    if found.is_dir() and found not in candidates:
                        candidates.append(found)
    elif sys.platform == "darwin":
        app_root = Path("/Applications")
        if app_root.is_dir():
            for app in sorted(app_root.glob("ChemDraw*.app"), reverse=True):
                candidates.append(app / "Contents" / "SharedSupport" / "ChemDraw Items")
                candidates.append(app / "Contents" / "Resources" / "ChemDraw Items")
        for base in (
            Path("/Library/Application Support"),
            Path.home() / "Library" / "Application Support",
        ):
            for vendor in ("RevvitySignalsSoftware", "PerkinElmerInformatics", "CambridgeSoft", "ChemDraw"):
                candidates.append(base / vendor / "ChemDraw Items")

    for path in candidates:
        if path.is_dir():
            return path
    return None


def discover_chemdraw_templates(items_dir: str | Path | None = None) -> dict[str, Any]:
    """List installed ChemDraw style sheets (.cds), structure/artwork palettes (.ctp), and Nicknames."""
    root = Path(items_dir).expanduser() if items_dir is not None else find_chemdraw_items_dir()
    if root is None or not root.is_dir():
        return {
            "available": False,
            "items_dir": None,
            "style_sheets": [],
            "structure_templates": [],
            "artwork_templates": [],
            "nicknames": [],
            "paths": {"style_sheets": {}, "structure_templates": {}, "artwork_templates": {}, "nicknames_dir": None},
        }

    style_sheets: dict[str, str] = {}
    for p in sorted(root.glob("*.cds"), key=lambda x: x.stem.lower()):
        style_sheets[p.stem] = str(p)

    structure_templates: dict[str, str] = {}
    artwork_templates: dict[str, str] = {}
    for p in sorted(root.glob("*.ctp"), key=lambda x: x.stem.lower()):
        if p.stem.lower() in _ARTWORK_PALETTES:
            artwork_templates[p.stem] = str(p)
        else:
            structure_templates[p.stem] = str(p)

    nick_dir = root / "Nicknames"
    nicknames: list[str] = []
    if nick_dir.is_dir():
        nicknames = sorted((p.stem for p in nick_dir.glob("*.cdxml")), key=str.lower)

    return {
        "available": True,
        "items_dir": str(root),
        "style_sheets": list(style_sheets),
        "structure_templates": list(structure_templates),
        "artwork_templates": list(artwork_templates),
        "nicknames": nicknames,
        "paths": {
            "style_sheets": style_sheets,
            "structure_templates": structure_templates,
            "artwork_templates": artwork_templates,
            "nicknames_dir": str(nick_dir) if nick_dir.is_dir() else None,
        },
    }


def _fragment_to_rdkit_with_coords(
    frag: ET.Element,
) -> tuple[Chem.Mol, list[tuple[float, float]], list[int]] | None:
    """Parse one CDXML <fragment> (expanding any nested NodeType='Fragment' groups) into
    ``(sanitized RDKit Mol, [(x, y), ...], ext_conn_indices)``."""
    nodes = [n for n in frag.findall("n") if n.get("id")]
    if not nodes:
        return None
    rw = Chem.RWMol()
    id_to_idx: dict[str, int] = {}
    coords: list[tuple[float, float]] = []
    ext_indices: list[int] = []

    def _add_flat_fragment(sub_frag: ET.Element, is_nested: bool) -> int | None:
        """Add atoms/bonds of sub_frag into rw. For nested fragments, return the root atom idx attached to its ExternalConnectionPoint."""
        sub_nodes = [n for n in sub_frag.findall("n") if n.get("id")]
        if not sub_nodes:
            return None
        local_map: dict[str, int] = {}
        local_ext_ids: set[str] = set()
        for n in sub_nodes:
            nid = n.get("id", "")
            ntype = n.get("NodeType", "")
            p_raw = (n.get("p") or "0 0").split()
            px, py = (float(p_raw[0]), float(p_raw[1])) if len(p_raw) >= 2 else (0.0, 0.0)
            if ntype == "ExternalConnectionPoint":
                if is_nested:
                    local_ext_ids.add(nid)
                    continue
                idx = rw.AddAtom(Chem.Atom(0))
                ext_indices.append(idx)
                local_map[nid] = idx
                coords.append((px, py))
            elif ntype == "Fragment":
                inner = n.find("fragment")
                if inner is None:
                    return -1
                inner_root = _add_flat_fragment(inner, is_nested=True)
                if inner_root is None or inner_root < 0:
                    return -1
                local_map[nid] = inner_root
            elif ntype in ("GenericNickname", "Nickname", "Unspecified", "MultiAttachment", "VariableAttachment"):
                return -1
            else:
                elem = int(n.get("Element") or "6")
                atom = Chem.Atom(elem)
                if n.get("Charge"):
                    atom.SetFormalCharge(int(n.get("Charge")))
                if n.get("Isotope"):
                    atom.SetIsotope(int(n.get("Isotope")))
                idx = rw.AddAtom(atom)
                local_map[nid] = idx
                coords.append((px, py))

        nested_root: int | None = None
        for b in sub_frag.findall("b"):
            bid, eid = b.get("B"), b.get("E")
            if is_nested and (bid in local_ext_ids or eid in local_ext_ids):
                other = eid if bid in local_ext_ids else bid
                if other in local_map:
                    nested_root = local_map[other]
                continue
            if bid not in local_map or eid not in local_map:
                continue
            order = _BOND_ORDER_MAP.get(str(b.get("Order") or "1"), Chem.BondType.SINGLE)
            u, v = local_map[bid], local_map[eid]
            if u == v or rw.GetBondBetweenAtoms(u, v) is not None:
                continue
            rw.AddBond(u, v, order)

        if not is_nested:
            id_to_idx.update(local_map)
            return 0
        return nested_root

    status = _add_flat_fragment(frag, is_nested=False)
    if status is None or status < 0:
        return None

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return mol, coords, ext_indices


def _atom_smarts_token(atom: Chem.Atom) -> str:
    """Exact RDKit SMARTS atom primitive preserving element, aromaticity, H-count, and charge."""
    anum = atom.GetAtomicNum()
    parts = [f"#{anum}", "a" if atom.GetIsAromatic() else "A", f"H{atom.GetTotalNumHs()}"]
    chg = atom.GetFormalCharge()
    if chg > 0:
        parts.append(f"+{chg}" if chg > 1 else "+")
    elif chg < 0:
        parts.append(f"{chg}" if chg < -1 else "-")
    return "[" + ";".join(parts) + "]"


def _bond_smarts_symbol(bond: Chem.Bond) -> str:
    bt = bond.GetBondType()
    if bond.GetIsAromatic() or bt == Chem.BondType.AROMATIC:
        return ":"
    if bt == Chem.BondType.DOUBLE:
        return "="
    if bt == Chem.BondType.TRIPLE:
        return "#"
    return "-"


def _rooted_smarts(mol: Chem.Mol, root_idx: int, exclude: set[int]) -> str:
    """Emit a valid RDKit SMARTS starting at ``root_idx`` (index 0) excluding dummy atoms."""
    visited: set[int] = set()
    ring_digits: dict[tuple[int, int], int] = {}
    next_ring = 1
    parent_of: dict[int, int] = {}
    order: list[int] = []

    def _discover(u: int, parent: int) -> None:
        nonlocal next_ring
        visited.add(u)
        order.append(u)
        for b in mol.GetAtomWithIdx(u).GetBonds():
            v = b.GetOtherAtomIdx(u)
            if v in exclude or v == parent:
                continue
            if v not in visited:
                parent_of[v] = u
                _discover(v, u)
            else:
                key = (min(u, v), max(u, v))
                if key not in ring_digits:
                    ring_digits[key] = next_ring
                    next_ring += 1

    _discover(root_idx, -1)

    emitted: set[int] = set()
    children: dict[int, list[int]] = {u: [] for u in order}
    for v, p in parent_of.items():
        children[p].append(v)

    def _fmt_ring(num: int) -> str:
        return str(num) if num < 10 else f"%{num}"

    def _emit(u: int) -> str:
        emitted.add(u)
        atom = mol.GetAtomWithIdx(u)
        token = _atom_smarts_token(atom)
        # Ring closures attached to u
        closures: list[str] = []
        for b in atom.GetBonds():
            v = b.GetOtherAtomIdx(u)
            if v in exclude:
                continue
            key = (min(u, v), max(u, v))
            if key in ring_digits:
                bsym = _bond_smarts_symbol(b) if v in emitted else ""
                closures.append(bsym + _fmt_ring(ring_digits[key]))
        token += "".join(closures)
        kids = children.get(u) or []
        if not kids:
            return token
        parts = []
        for idx, v in enumerate(kids):
            b = mol.GetBondBetweenAtoms(u, v)
            sub = _bond_smarts_symbol(b) + _emit(v)
            if idx < len(kids) - 1:
                parts.append(f"({sub})")
            else:
                parts.append(sub)
        return token + "".join(parts)

    return _emit(root_idx)


def load_nickname_definition(
    name: str,
    items_dir: str | Path | None = None,
) -> tuple[str, str, str, str] | None:
    """Resolve one local ChemDraw ``Nicknames/<name>.cdxml`` into ``(smarts, expansion, left, right)``.

    Returns None when ChemDraw is not installed, the nickname file does not exist, or the
    file is not a single-attachment atomic fragment.
    """
    if not name or not isinstance(name, str):
        return None
    root = Path(items_dir).expanduser() if items_dir is not None else find_chemdraw_items_dir()
    if root is None:
        return None
    nick_dir = root / "Nicknames"
    if not nick_dir.is_dir():
        return None

    target = nick_dir / f"{name}.cdxml"
    if not target.is_file():
        lower = name.lower()
        target = next((p for p in nick_dir.glob("*.cdxml") if p.stem.lower() == lower), None)
        if target is None:
            return None

    try:
        xml_root = ET.parse(target).getroot()
    except Exception:
        return None
    frags = list(xml_root.findall("./page/fragment"))
    if len(frags) != 1:
        return None

    parsed = _fragment_to_rdkit_with_coords(frags[0])
    if parsed is None:
        return None
    mol, _coords, ext_indices = parsed
    if len(ext_indices) != 1:
        return None
    ext_idx = ext_indices[0]
    ext_nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(ext_idx).GetNeighbors()]
    if len(ext_nbs) != 1:
        return None
    root_idx = ext_nbs[0]

    exclude = {ext_idx}
    group_atoms = [i for i in range(mol.GetNumAtoms()) if i not in exclude]
    if not group_atoms:
        return None

    smarts = _rooted_smarts(mol, root_idx, exclude)
    if Chem.MolFromSmarts(smarts) is None:
        return None

    group_bonds = [
        b.GetIdx() for b in mol.GetBonds()
        if b.GetBeginAtomIdx() not in exclude and b.GetEndAtomIdx() not in exclude
    ]
    expansion = Chem.MolFragmentToSmiles(
        mol,
        atomsToUse=group_atoms,
        bondsToUse=group_bonds,
        rootedAtAtom=root_idx,
        canonical=True,
        isomericSmiles=False,
    )
    if not expansion or Chem.MolFromSmiles("*" + expansion) is None:
        return None

    label = target.stem
    return (smarts, expansion, label, label)


def extract_template_structures(cdxml_path: str | Path) -> list[dict[str, Any]]:
    """List every chemical structure page/fragment inside a converted ``.ctp`` -> ``.cdxml`` library."""
    path = Path(cdxml_path).expanduser().resolve()
    root = ET.parse(path).getroot()
    if root.tag != "CDXML":
        raise ValueError("A native CDXML template document is required")
    doc_bond = float(root.get("BondLength") or 14.4)
    entries: list[dict[str, Any]] = []
    for page_idx, page in enumerate(root.findall("page")):
        for frag_idx, frag in enumerate(page.findall("fragment")):
            parsed = _fragment_to_rdkit_with_coords(frag)
            if parsed is None:
                continue
            mol, coords, ext_indices = parsed
            if ext_indices:
                continue
            smi = Chem.MolToSmiles(mol, canonical=True)
            lengths = [
                math.hypot(
                    coords[b.GetEndAtomIdx()][0] - coords[b.GetBeginAtomIdx()][0],
                    coords[b.GetEndAtomIdx()][1] - coords[b.GetBeginAtomIdx()][1],
                )
                for b in mol.GetBonds()
            ]
            blen = statistics.median(lengths) if lengths else doc_bond
            entries.append({
                "page": page_idx,
                "fragment_index": frag_idx,
                "smiles": smi,
                "formula": rdMolDescriptors.CalcMolFormula(mol),
                "num_atoms": mol.GetNumAtoms(),
                "bond_length": round(float(blen), 2),
            })
    return entries


def template_page_to_core_template(
    cdxml_path: str | Path,
    page_index: int = 0,
    fragment_index: int = 0,
) -> dict[str, Any]:
    """Convert one structure in a ``.ctp`` -> ``.cdxml`` library into a ``core_template`` dict.

    Returns ``{"smiles": ..., "coords": [[x, y], ...]}`` with coordinates normalized to unit
    bond length (1.0) in the y-down frame and aligned 1-to-1 with RDKit's SMILES atom order,
    ready to pass directly to ``draw_figure`` (``kind: "scope"``).
    """
    path = Path(cdxml_path).expanduser().resolve()
    root = ET.parse(path).getroot()
    if root.tag != "CDXML":
        raise ValueError("A native CDXML template document is required")
    pages = root.findall("page")
    if not (0 <= page_index < len(pages)):
        raise ValueError(f"Template page {page_index} out of range (0..{len(pages) - 1})")
    frags = pages[page_index].findall("fragment")
    if not (0 <= fragment_index < len(frags)):
        raise ValueError(f"Fragment {fragment_index} out of range on page {page_index} (0..{len(frags) - 1})")
    parsed = _fragment_to_rdkit_with_coords(frags[fragment_index])
    if parsed is None:
        raise ValueError(f"Page {page_index} fragment {fragment_index} is not a flat chemical structure")
    mol, coords, ext_indices = parsed
    if ext_indices:
        raise ValueError("ExternalConnectionPoint fragments are nicknames, not whole core templates")

    doc_bond = float(root.get("BondLength") or 14.4)
    lengths = [
        math.hypot(
            coords[b.GetEndAtomIdx()][0] - coords[b.GetBeginAtomIdx()][0],
            coords[b.GetEndAtomIdx()][1] - coords[b.GetBeginAtomIdx()][1],
        )
        for b in mol.GetBonds()
    ]
    scale = statistics.median(lengths) if lengths and statistics.median(lengths) > 1e-3 else doc_bond

    smi = Chem.MolToSmiles(mol, canonical=True)
    order_prop = mol.GetProp("_smilesAtomOutputOrder")
    atom_order = [int(tok) for tok in order_prop.strip("[] ").split(",") if tok.strip()]
    ordered_coords = [coords[i] for i in atom_order]
    min_x = min(p[0] for p in ordered_coords)
    min_y = min(p[1] for p in ordered_coords)
    unit_coords = [
        [round((px - min_x) / scale, 4), round((py - min_y) / scale, 4)]
        for px, py in ordered_coords
    ]
    return {"smiles": smi, "coords": unit_coords}


__all__ = [
    "discover_chemdraw_templates",
    "extract_template_structures",
    "find_chemdraw_items_dir",
    "load_nickname_definition",
    "template_page_to_core_template",
]
