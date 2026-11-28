"""ACS Document 1996 CDXML writer for exam, lecture and paper figures.

Fixed style: Arial 10 pt, bond 14.4 pt, line 0.6, bold 2.0, hash spacing 2.5,
margin 1.6. RDKit supplies 2D coordinates; this module adds what plain
draw_molecule does not: abbreviation nodes (C10H21, OMe...) with correct
subscripts and label direction, rich-text markup ({i:}{b:}{bi:}{sub:}{sup:}),
Chinese text (SimSun font 5), arrows, boxes, bold compound codes, JACS/Angew
pastel ring fills, atom halos, multi-center organometallic attachments,
transition-state brackets, orbital lobes, non-covalent interactions,
3D conformer/projection templates, equilibrium/retrosynthetic/dashed/failed
arrows, curved electron arrows, native charge and electron symbols, polymer
brackets and aromatic ring circles.

Library use:  fig = Fig(); fig.mol('[*:1]CC(=O)O', at=(100, 80), labels={1: 'C10H21'}); fig.write('a.cdxml')
CLI use:      cdx.py build spec.json out.cdxml --render   (spec format: build_from_spec)
"""
from collections.abc import Mapping
import json
import math
import re
import sys
from pathlib import Path
import xml.etree.ElementTree as ET

from rdkit import Chem
from rdkit.Chem import rdDepictor, AllChem

BL = 14.4
SYM_WIDE = {'Si', 'Cl', 'Br', 'Mg', 'Na', 'Li'}
ELEM = {
    'H': 1, 'Li': 3, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Na': 11, 'Mg': 12,
    'Al': 13, 'Si': 14, 'P': 15, 'S': 16, 'Cl': 17, 'K': 19, 'Ca': 20, 'Ti': 22,
    'Cr': 24, 'Mn': 25, 'Fe': 26, 'Co': 27, 'Ni': 28, 'Cu': 29, 'Zn': 30, 'Se': 34,
    'Br': 35, 'Ru': 44, 'Rh': 45, 'Pd': 46, 'Ag': 47, 'Sn': 50, 'I': 53, 'Ir': 77,
    'Pt': 78, 'Au': 79, 'Hg': 80,
}
TOK = re.compile(r'\{(i|b|bi|sub|sup):([^{}]*)\}')
FACE = {'': 0, 'b': 1, 'i': 2, 'bi': 3, 'sub': 32, 'sup': 64}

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

_EXTRA_NAMED_COLORS = {
    "white": "#FFFFFF",
    "black": "#000000",
    "red": "#DC3220",
    "blue": "#005AB5",
    "green": "#008060",
    "purple": "#6A3D9A",
    "yellow": "#FCF3CF",
    "orange": "#FDEBD0",
    "teal": "#D1F2EB",
    "gray": "#808080",
    "grey": "#808080",
}


# Spec objects without a colour use the house palette's blue (black, #FF6600, #336699).
HOUSE_BLUE = '#336699'
ARROW_KINDS = ('forward', 'resonance', 'equilibrium', 'retro', 'dashed', 'failed', 'line')
SYMBOLS = ('LonePair', 'Electron', 'RadicalCation', 'RadicalAnion', 'CirclePlus', 'CircleMinus', 'Dagger',
           'DoubleDagger', 'Plus', 'Minus')
# Spec "kind" of an orbital -> native OrbitalType; Shaded exists only for the first four.
ORBITAL_KINDS = {'s': 's', 'oval': 'oval', 'lobe': 'lobe', 'p': 'p', 'sp3': 'hybridPlus', 'sp2': 'hybridPlus',
                 'sp': 'hybridPlus', 'hybrid': 'hybridPlus', 'hybrid_minus': 'hybridMinus', 'dz2': 'dz2Plus',
                 'dz2_minus': 'dz2Minus', 'dxy': 'dxy'}
_SHADEABLE = ('s', 'oval', 'lobe', 'p')
CARBON_LABELS = ('auto', 'all', 'none')


def orbital_type(kind='p', shaded='shaded'):
    """Native OrbitalType for a spec ``kind`` (s, p, sp3, dz2, dxy, lobe, oval) and fill
    (``"filled"``, ``"shaded"`` or ``"unfilled"``). A native name such as ``pShaded`` passes through."""
    text = str(kind)
    for base in ORBITAL_KINDS.values():
        if text in (base, base + 'Filled') or (text == base + 'Shaded' and base in _SHADEABLE):
            return text
    if text.lower() not in ORBITAL_KINDS:
        raise ValueError(f'Unknown orbital kind {kind!r}; use one of: {", ".join(ORBITAL_KINDS)}')
    base = ORBITAL_KINDS[text.lower()]
    fill = str(shaded).lower() if shaded is not None else 'unfilled'
    if isinstance(shaded, bool):
        fill = 'shaded' if shaded else 'unfilled'
    if fill in ('unfilled', 'none', 'open'):
        return base
    if fill == 'filled':
        return base + 'Filled'
    if fill == 'shaded':
        # ChemDraw has no shaded form of the hybrid and d orbitals; the filled form is the nearest.
        return base + ('Shaded' if base in _SHADEABLE else 'Filled')
    raise ValueError(f'orbital "shaded" must be "filled", "shaded" or "unfilled", not {shaded!r}')


def _is_cjk(ch):
    """CJK ideographs, CJK punctuation and full-width forms need the SimSun font entry."""
    return ('\u3000' <= ch <= '\u303f' or '\u3400' <= ch <= '\u9fff' or '\uff00' <= ch <= '\uffef')


CJK_CLASS = r'[\u3000-\u303f\u3400-\u9fff\uff00-\uffef]'
NON_CJK_CLASS = r'[^\u3000-\u303f\u3400-\u9fff\uff00-\uffef]'


def runs(markup, font=3, size=10, base=0, color=None):
    out, pos = [], 0
    for m in TOK.finditer(markup):
        if m.start() > pos:
            out.append((markup[pos:m.start()], base))
        out.append((m.group(2), FACE[m.group(1)] | base))
        pos = m.end()
    if pos < len(markup):
        out.append((markup[pos:], base))
    s = ''
    color_attr = f' color="{color}"' if color is not None else ''
    for t, f in out:
        # Only CJK characters use SimSun (font 5); Latin text, digits and symbols stay in `font`.
        for piece in re.findall(r'(?:%s)+|(?:%s)+' % (CJK_CLASS, NON_CJK_CLASS), t):
            fnt = 5 if _is_cjk(piece[0]) else font
            piece = piece.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
            s += f'<s font="{fnt}" size="{size}" face="{f}"{color_attr}>{piece}</s>'
    return s


def formula_markup(label):
    """C10H21 -> C{sub:10}H{sub:21}; leaves already-marked text alone"""
    if '{' in label:
        return label
    return re.sub(r'(?<=[A-Za-z\)])(\d+)', r'{sub:\1}', label)


def _fmt_rgb_component(val_255: int) -> str:
    if val_255 <= 0:
        return '0'
    if val_255 >= 255:
        return '1'
    return f'{val_255 / 255.0:.4f}'.rstrip('0').rstrip('.')


def _load_conformers_module():
    try:
        from cdxml_toolkit.templates import conformers
        return conformers
    except ImportError:
        toolkit_dir = Path(__file__).resolve().parents[3] / 'toolkit'
        if toolkit_dir.is_dir() and str(toolkit_dir) not in sys.path:
            sys.path.insert(0, str(toolkit_dir))
        from cdxml_toolkit.templates import conformers
        return conformers


def _curve_points_for_ring(ring_pts, style='polygon', inset=0.0):
    if not ring_pts:
        return ''
    n = len(ring_pts)
    rcx = sum(p[0] for p in ring_pts) / n
    rcy = sum(p[1] for p in ring_pts) / n
    adjusted = []
    for px, py in ring_pts:
        dx, dy = rcx - px, rcy - py
        dist = math.hypot(dx, dy)
        if inset and dist > 1e-6:
            step = min(float(inset), dist * 0.45)
            px += (dx / dist) * step
            py += (dy / dist) * step
        adjusted.append((px, py))

    if style == 'spline' and n >= 3:
        # Catmull-Rom to cubic Bezier control points around closed ring
        ctrl_pts = []
        for i in range(n):
            p_prev = adjusted[(i - 1) % n]
            p_curr = adjusted[i]
            p_next = adjusted[(i + 1) % n]
            tx = (p_next[0] - p_prev[0]) * 0.16
            ty = (p_next[1] - p_prev[1]) * 0.16
            c_in = (p_curr[0] - tx, p_curr[1] - ty)
            c_out = (p_curr[0] + tx, p_curr[1] + ty)
            ctrl_pts.extend([c_in, p_curr, c_out])
        return ' '.join(f'{x:.2f} {y:.2f}' for x, y in ctrl_pts)

    # Polygon: degenerate cubic handles (p, p, p) per vertex
    poly_pts = [q for p in adjusted for q in (p, p, p)]
    return ' '.join(f'{x:.2f} {y:.2f}' for x, y in poly_pts)


class Fig:
    def __init__(self):
        self.items = []
        self.page = self.items
        self.nid = 1000
        self.bbox = [1e9, 1e9, -1e9, -1e9]
        self._colortable = [('1', '1', '1'), ('0', '0', '0')]
        self._color_map = {(255, 255, 255): '2', (0, 0, 0): '3'}

    def _id(self):
        self.nid += 1
        return self.nid

    def _bb(self, x, y, pad=8):
        b = self.bbox
        b[0] = min(b[0], x - pad); b[1] = min(b[1], y - pad); b[2] = max(b[2], x + pad); b[3] = max(b[3], y + pad)

    def resolve_color(self, color):
        """Resolve a JACS_PALETTE name, #RRGGBB hex string, or integer index into a CDXML colortable index."""
        if color is None:
            return None
        if isinstance(color, int):
            return str(color)
        text = str(color).strip()
        if not text:
            return None
        if text.isdigit():
            return text
        lower = text.lower()
        if lower in JACS_PALETTE:
            text = JACS_PALETTE[lower]
        elif lower in _EXTRA_NAMED_COLORS:
            text = _EXTRA_NAMED_COLORS[lower]
        if text.startswith('#'):
            text = text[1:]
        if len(text) == 3:
            text = ''.join(ch * 2 for ch in text)
        if len(text) != 6:
            raise ValueError(f'Unknown or invalid color specification: {color!r}')
        rgb = (int(text[0:2], 16), int(text[2:4], 16), int(text[4:6], 16))
        if rgb in self._color_map:
            return self._color_map[rgb]
        idx = str(len(self._colortable) + 2)
        self._colortable.append((
            _fmt_rgb_component(rgb[0]),
            _fmt_rgb_component(rgb[1]),
            _fmt_rgb_component(rgb[2]),
        ))
        self._color_map[rgb] = idx
        return idx

    color = resolve_color

    # ------------------------------------------------------------------ molecule
    def mol(self, smiles, at=(100, 100), labels=None, coords=None, rotate=0.0, flip=False, scale=BL,
            displays=None, radicals=(), wedge=True, explicitH=None, center=True, hide_charge_label=False,
            lone_pairs=(), double_pos=None, bond_orders=None, label_text=None, ring_fills=None, atom_halos=None,
            multi_attachments=None, variable_attachments=None, carbon_labels='auto'):
        """smiles may contain [*:n] dummy atoms; labels maps n -> label text (e.g. 'C10H21').
        coords: optional list of (x,y) in drawing units (y down) per atom index (overrides layout).
        displays: dict bond_idx -> CDXML Display (WedgeBegin etc., B = bond begin atom).
        label_text: dict atom_idx -> explicit label markup.
        ring_fills: optional list of {'ring_index': 0, 'color': 'pastel_blue', 'style': 'polygon'|'spline', 'inset': 1.0}.
        atom_halos: optional list of {'atoms': [0, 1], 'color': 'pastel_yellow', 'radius': 8.0}.
        multi_attachments: optional list of {'metal_atom': 0, 'ligand_atoms': [1..5], 'bond_display': 'Dash', 'bond_order': 'dative'}.
        variable_attachments: optional list of {'label': 'R¹', 'ring_atoms': [0..5] or 'ring_index': 0,
            'side': 'left'|'right'|'top'|'bottom'|(ux,uy), 'color': '#DC3220'} emitting native ChemDraw
            NodeType="VariableAttachment" crossing an aromatic ring edge into the ring interior.
        carbon_labels: 'auto' writes CH4, H3C-, H2C= on the carbons of one- and two-atom molecules (a bare
            carbon there would render as nothing or as a dangling bond end), 'all' labels every carbon,
            'none' keeps the plain skeletal drawing."""
        if carbon_labels not in CARBON_LABELS:
            raise ValueError(f'carbon_labels must be one of: {", ".join(CARBON_LABELS)}')
        labels = labels or {}
        if isinstance(smiles, str):
            ps = Chem.SmilesParserParams(); ps.removeHs = False
            m = Chem.MolFromSmiles(smiles, ps)
            if m is None:
                raise ValueError(f'Invalid SMILES: {smiles!r}')
        else:
            m = smiles
        try:
            Chem.Kekulize(m, clearAromaticFlags=True)
        except Exception:
            pass
        if coords is None:
            rdDepictor.SetPreferCoordGen(True)
            try:
                rdDepictor.Compute2DCoords(m)
            finally:
                rdDepictor.SetPreferCoordGen(False)
            conf = m.GetConformer()
            pts = [(conf.GetAtomPosition(i).x, -conf.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]
            ds = [math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in m.GetBonds()]
            ds.sort(); med = ds[len(ds) // 2] if ds else 1.0
            if med < 1e-6:
                med = 1.0
            pts = [(x / med * scale, y / med * scale) for x, y in pts]
            if flip:
                pts = [(-x, y) for x, y in pts]
            if rotate:
                c, s = math.cos(math.radians(rotate)), math.sin(math.radians(rotate))
                pts = [(x * c + y * s, -x * s + y * c) for x, y in pts]
            if wedge and displays is None:
                for i, (x, y) in enumerate(pts):
                    conf.SetAtomPosition(i, (x, -y, 0))
                try:
                    Chem.WedgeMolBonds(m, conf)
                except Exception:
                    pass
        else:
            pts = list(coords)
        if center and pts:
            cx = (min(p[0] for p in pts) + max(p[0] for p in pts)) / 2
            cy = (min(p[1] for p in pts) + max(p[1] for p in pts)) / 2
        else:
            cx = cy = 0
        pts = [(x - cx + at[0], y - cy + at[1]) for x, y in pts]
        ids = [self._id() for _ in pts]
        nb = {i: [] for i in range(len(pts))}
        for b in m.GetBonds():
            nb[b.GetBeginAtomIdx()].append(b.GetEndAtomIdx()); nb[b.GetEndAtomIdx()].append(b.GetBeginAtomIdx())
        ring = m.GetRingInfo()
        # Carbons that need a written label: methane, methanal, bromomethane and the like have no
        # skeleton to carry them. Explicit hydrogen atoms already draw the carbon's bonds.
        heavy = [a for a in m.GetAtoms() if a.GetAtomicNum() != 1]
        show_carbon = set()
        if carbon_labels != 'none':
            for a in heavy:
                if a.GetAtomicNum() != 6 or any(n.GetAtomicNum() == 1 for n in a.GetNeighbors()):
                    continue
                if carbon_labels == 'all' or len(heavy) <= 2:
                    show_carbon.add(a.GetIdx())

        # Background decorations (inserted into <page> BEFORE <fragment> so black bonds stay crisp on top)
        bg_elements = []
        if ring_fills:
            atom_rings = list(ring.AtomRings())
            for rf in ring_fills:
                if 'atoms' in rf:
                    r_atoms = [int(idx) for idx in rf['atoms']]
                else:
                    r_idx = int(rf.get('ring_index', 0))
                    if 0 <= r_idx < len(atom_rings):
                        r_atoms = list(atom_rings[r_idx])
                    else:
                        continue
                if len(r_atoms) < 3:
                    continue
                r_pts = [pts[idx] for idx in r_atoms]
                style = str(rf.get('style', 'polygon')).lower()
                inset = float(rf.get('inset', 0.0))
                c_idx = self.resolve_color(rf.get('color', 'pastel_blue'))
                curve_pts_str = _curve_points_for_ring(r_pts, style=style, inset=inset)
                rx1 = min(p[0] for p in r_pts)
                ry1 = min(p[1] for p in r_pts)
                rx2 = max(p[0] for p in r_pts)
                ry2 = max(p[1] for p in r_pts)
                bg_z = len(bg_elements) + 1
                bg_elements.append(
                    f'<curve id="{self._id()}" Closed="yes" FillType="Solid" LineType="None" CurveType="129" '
                    f'color="{c_idx}" Z="{bg_z}" BoundingBox="{rx1:.2f} {ry1:.2f} {rx2:.2f} {ry2:.2f}" '
                    f'CurvePoints="{curve_pts_str}"/>'
                )

        if atom_halos:
            for halo in atom_halos:
                h_atoms = halo.get('atoms')
                if h_atoms is None and 'atom' in halo:
                    h_atoms = [halo['atom']]
                if not h_atoms:
                    continue
                r = float(halo.get('radius', 8.0))
                c_idx = self.resolve_color(halo.get('color', 'pastel_yellow'))
                for a_idx in h_atoms:
                    ax, ay = pts[int(a_idx)]
                    self._bb(ax, ay, r + 2)
                    bg_z = len(bg_elements) + 1
                    bg_elements.append(
                        f'<graphic id="{self._id()}" GraphicType="Oval" OvalType="Circle Filled" '
                        f'color="{c_idx}" Z="{bg_z}" '
                        f'BoundingBox="{ax - r:.2f} {ay - r:.2f} {ax + r:.2f} {ay + r:.2f}" '
                        f'Center3D="{ax:.2f} {ay:.2f} 0" '
                        f'MajorAxisEnd3D="{ax + r:.2f} {ay:.2f} 0" '
                        f'MinorAxisEnd3D="{ax:.2f} {ay + r:.2f} 0"/>'
                    )

        for bg_el in reversed(bg_elements):
            self.page.insert(0, bg_el)

        frag_id = self._id()
        xml = [f'<fragment id="{frag_id}" Z="{self._id()}">']
        for i, a in enumerate(m.GetAtoms()):
            x, y = pts[i]; self._bb(x, y)
            sym = a.GetSymbol()
            attrs = f'id="{ids[i]}" Z="{self._id()}" p="{x:.2f} {y:.2f}"'
            # direction of neighbours: label H on the side away from bonds
            dx = sum(pts[j][0] - x for j in nb[i])
            right = dx > 0.5  # bonds mostly to the right -> label text to the left
            text = None
            if a.GetAtomicNum() == 0:
                lab = labels.get(a.GetAtomMapNum(), 'R')
                attrs += f' NodeType="GenericNickname" GenericNickname="{lab}"'
                text = formula_markup(lab)
                if right and re.match(r'C\d', lab):  # reverse formula when bond on the right
                    parts = re.findall(r'[A-Z][a-z]?\d*', lab)
                    text = formula_markup(''.join(reversed(parts)))
                # reversed text "H21C10": the attachment must be the last element
            else:
                chg = a.GetFormalCharge()
                nh = a.GetTotalNumHs()
                if sym != 'C' or chg or i in show_carbon or i in radicals or (label_text and i in label_text):
                    attrs += f' Element="{ELEM.get(sym, a.GetAtomicNum())}" NumHydrogens="{nh}"'
                    if chg:
                        attrs += f' Charge="{chg}"'
                    if i in radicals:
                        attrs += ' Radical="Doublet"'
                    if label_text and i in label_text:
                        text = label_text[i]
                    elif sym != 'C' or chg or i in show_carbon or (i in radicals and len(nb[i]) == 0):
                        hpart = '' if nh == 0 else ('H' if nh == 1 else 'H{sub:%d}' % nh)
                        cs = '' if not chg or hide_charge_label else ('{sup:+}' if chg == 1 else '{sup:\u2212}' if chg == -1 else '{sup:%d%s}' % (abs(chg), '+' if chg > 0 else '\u2212'))
                        if sym == 'C' and (chg or i in radicals):
                            text = sym + hpart + cs if nh else sym + cs
                        else:
                            text = (hpart + sym + cs) if (right and hpart) else (sym + hpart + cs)
            if text is not None:
                just = 'Right' if right and (a.GetAtomicNum() == 0 or text.startswith('H')) else 'Left'
                xml.append(f'<n {attrs}><t p="{x:.2f} {y + 3.5:.2f}" LabelJustification="{just}" LabelAlignment="{just}">{runs(text)}</t></n>')
            else:
                xml.append(f'<n {attrs}/>')

        ma_bonds_xml = []
        if multi_attachments:
            for ma in multi_attachments:
                metal_idx = int(ma['metal_atom'])
                ligand_indices = [int(k) for k in ma['ligand_atoms']]
                if not ligand_indices:
                    continue
                mcx = sum(pts[k][0] for k in ligand_indices) / len(ligand_indices)
                mcy = sum(pts[k][1] for k in ligand_indices) / len(ligand_indices)
                ma_id = self._id()
                att_str = ' '.join(str(ids[k]) for k in ligand_indices)
                xml.append(
                    f'<n id="{ma_id}" Z="{self._id()}" p="{mcx:.2f} {mcy:.2f}" '
                    f'NodeType="MultiAttachment" Attachments="{att_str}"/>'
                )
                b_disp = ma.get('bond_display', 'Dash')
                b_order = ma.get('bond_order', 'dative')
                b_attrs = f'id="{self._id()}" Z="{self._id()}" B="{ids[metal_idx]}" E="{ma_id}"'
                if b_disp:
                    b_attrs += f' Display="{b_disp}"'
                if b_order:
                    b_attrs += f' Order="{b_order}"'
                ma_bonds_xml.append(f'<b {b_attrs}/>')

        if variable_attachments:
            _side_dirs = {'left': (-1.0, 0.0), 'right': (1.0, 0.0), 'top': (0.0, -1.0), 'bottom': (0.0, 1.0)}
            _sup_ascii = str.maketrans('\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079', '0123456789')
            atom_rings = list(ring.AtomRings())
            for va in variable_attachments:
                r_indices = va.get('ring_atoms')
                if r_indices is None:
                    r_idx = int(va.get('ring_index', 0))
                    if not (0 <= r_idx < len(atom_rings)):
                        continue
                    r_indices = [k for k in atom_rings[r_idx] if m.GetAtomWithIdx(k).GetAtomicNum() == 6 and len(nb[k]) == 2]
                    if len(r_indices) < 2:
                        r_indices = list(atom_rings[r_idx])
                else:
                    r_indices = [int(k) for k in r_indices]
                if not r_indices:
                    continue
                rcx = sum(pts[k][0] for k in r_indices) / len(r_indices)
                rcy = sum(pts[k][1] for k in r_indices) / len(r_indices)
                side_spec = va.get('side', 'left')
                if isinstance(side_spec, str) and side_spec.lower() in _side_dirs:
                    ux, uy = _side_dirs[side_spec.lower()]
                elif isinstance(side_spec, (tuple, list)) and len(side_spec) == 2:
                    mag = math.hypot(side_spec[0], side_spec[1]) or 1.0
                    ux, uy = side_spec[0] / mag, side_spec[1] / mag
                else:
                    ux, uy = -1.0, 0.0
                # Find outer ring edge most aligned with the requested outward direction.
                ring_set = set(atom_rings[int(va.get('ring_index', 0))]) if atom_rings and va.get('ring_atoms') is None else set(r_indices)
                cand_edges = []
                for b_obj in m.GetBonds():
                    bi, bj = b_obj.GetBeginAtomIdx(), b_obj.GetEndAtomIdx()
                    if bi in ring_set and bj in ring_set:
                        mx, my = (pts[bi][0] + pts[bj][0]) / 2.0, (pts[bi][1] + pts[bj][1]) / 2.0
                        dot = (mx - rcx) * ux + (my - rcy) * uy
                        cand_edges.append((dot, bi, bj, mx, my))
                if cand_edges:
                    _, bi, bj, ex_m, ey_m = max(cand_edges, key=lambda t: t[0])
                    edx, edy = pts[bj][0] - pts[bi][0], pts[bj][1] - pts[bi][1]
                    elen = math.hypot(edx, edy) or 1.0
                    nx, ny = -edy / elen, edx / elen
                    if nx * (ex_m - rcx) + ny * (ey_m - rcy) < 0:
                        nx, ny = -nx, -ny
                else:
                    ex_m, ey_m = rcx + ux * scale * 0.866, rcy + uy * scale * 0.866
                    nx, ny = ux, uy
                va_x, va_y = ex_m - nx * scale * 0.36, ey_m - ny * scale * 0.36
                rx, ry = ex_m + nx * scale * 0.56, ey_m + ny * scale * 0.56
                va_id, r_id = self._id(), self._id()
                att_str = ' '.join(str(ids[k]) for k in r_indices)
                label_str = str(va.get('label', 'R\u00b9'))
                nick = str(va.get('nickname') or label_str.translate(_sup_ascii))
                c_idx = self.resolve_color(va.get('color'))
                c_attr = f' color="{c_idx}"' if c_idx else ''
                align = 'Left' if nx > 0.2 else 'Right' if nx < -0.2 else 'Center'
                xml.append(
                    f'<n id="{va_id}" Z="{self._id()}" p="{va_x:.2f} {va_y:.2f}" '
                    f'NodeType="VariableAttachment" Attachments="{att_str}"/>'
                )
                from xml.sax.saxutils import escape as _xml_esc
                xml.append(
                    f'<n id="{r_id}" Z="{self._id()}" p="{rx:.2f} {ry:.2f}" '
                    f'NodeType="GenericNickname" GenericNickname="{_xml_esc(nick)}"{c_attr}>'
                    f'<t p="{rx:.2f} {ry + 3.5:.2f}" LabelJustification="{align}" InterpretChemically="no">'
                    f'<s font="3" size="10"{c_attr}>{_xml_esc(label_str)}</s></t></n>'
                )
                ma_bonds_xml.append(f'<b id="{self._id()}" Z="{self._id()}" B="{va_id}" E="{r_id}"{c_attr}/>')
                self._bb(rx, ry, pad=12)

        for b in m.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            attrs = f'id="{self._id()}" Z="{self._id()}" B="{ids[i]}" E="{ids[j]}"'
            bt = b.GetBondType()
            custom_order = bond_orders.get(b.GetIdx()) if bond_orders else None
            if custom_order is not None:
                if str(custom_order) in ('1.5', 'partial_double', 'resonance'):
                    # ChemDraw native solid+dashed partial/resonance double bond (also RDKit-safe)
                    attrs += ' Order="2" Display2="Dash"'
                else:
                    attrs += f' Order="{custom_order}"'
                pos = double_pos.get(b.GetIdx()) if double_pos else None
                if pos:
                    attrs += f' DoublePosition="{pos}"'
            elif bt == Chem.BondType.DOUBLE:
                attrs += ' Order="2"'
                pos = None
                if double_pos and b.GetIdx() in double_pos:
                    pos = double_pos[b.GetIdx()]
                elif ring.NumBondRings(b.GetIdx()):
                    # put second line toward ring centre (smallest ring)
                    rr = min((r for r in ring.BondRings() if b.GetIdx() in r), key=len)
                    atoms = set()
                    for bi in rr:
                        bb = m.GetBondWithIdx(bi); atoms |= {bb.GetBeginAtomIdx(), bb.GetEndAtomIdx()}
                    rx = sum(pts[k][0] for k in atoms) / len(atoms); ry = sum(pts[k][1] for k in atoms) / len(atoms)
                    pos = self._side(pts[i], pts[j], (rx, ry))
                else:
                    others = [k for k in nb[i] if k != j] + [k for k in nb[j] if k != i]
                    if len(nb[i]) == 1 or len(nb[j]) == 1 or not others:
                        pos = 'Center' if (len(nb[i]) == 1 or len(nb[j]) == 1) else None
                    else:
                        sx = sum(pts[k][0] for k in others) / len(others); sy = sum(pts[k][1] for k in others) / len(others)
                        pos = self._side(pts[i], pts[j], (sx, sy))
                if pos:
                    attrs += f' DoublePosition="{pos}"'
            elif bt == Chem.BondType.TRIPLE:
                attrs += ' Order="3"'
            disp = None
            if displays and b.GetIdx() in displays:
                disp = displays[b.GetIdx()]
            elif wedge:
                d = b.GetBondDir()
                if d == Chem.BondDir.BEGINWEDGE:
                    disp = 'WedgeBegin'
                elif d == Chem.BondDir.BEGINDASH:
                    disp = 'WedgedHashBegin'
            if disp:
                attrs += f' Display="{disp}"'
            xml.append(f'<b {attrs}/>')
        xml.extend(ma_bonds_xml)
        xml.append('</fragment>')
        # Native radical dots: <n Radical="Doublet"> sets chemistry semantics, and native SymbolType="Electron"
        # renders the visible dot in ChemDraw (never text bullet \u2022 or invisible Oval).
        # Placement follows textbook P1-1: prefer directly above the atom unless occupied by a bond, else free_dir.
        for i in radicals:
            x, y = pts[i]
            up_blocked = any(
                (pts[j][1] < y - 2.0 and abs(pts[j][0] - x) < 7.0)
                for j in nb[i]
            )
            if not up_blocked:
                rx, ry = x, y - 9.0
            else:
                ox, oy = self._free_dir(pts, nb, i)
                rx, ry = x + ox * 9.0, y + oy * 9.0
            self.add_symbol(rx, ry, 'Electron', size=4.5)
        for (i, side) in lone_pairs:
            x, y = pts[i]
            dx, dy = {
                'right': (9.0, 0.0),
                'left': (-9.0, 0.0),
                'up': (0.0, -9.0),
                'down': (0.0, 9.0),
            }[side]
            self.add_symbol(x + dx, y + dy, 'LonePair', size=5.0)
        self.items.append('\n'.join(xml))
        self.last_pts = pts
        self.last_fragment_id = frag_id
        return pts

    add_smiles = mol

    @staticmethod
    def _free_dir(pts, nb, i):
        x, y = pts[i]
        vx = -sum(pts[j][0] - x for j in nb[i]); vy = -sum(pts[j][1] - y for j in nb[i])
        n = math.hypot(vx, vy) or 1
        return vx / n, vy / n

    @staticmethod
    def _side(p, q, s):
        # CDXML y down; cross product sign tells which side of B->E the point s lies
        cr = (q[0] - p[0]) * (s[1] - p[1]) - (q[1] - p[1]) * (s[0] - p[0])
        return 'Left' if cr > 0 else 'Right'

    # ------------------------------------------------------------------ annotations & power-user primitives
    def text(self, x, y, markup, size=10, align='Center', bold=False, font=3, color=None):
        self._bb(x, y)
        base = 1 if bold else 0
        j = f' Justification="{align}" CaptionJustification="{align}"' if align != 'Left' else ''
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        # Captions are annotations; without this ChemDraw reads codes such as "B" as atoms on CDX conversion.
        self.items.append(f'<t id="{self._id()}" p="{x:.2f} {y:.2f}"{j}{c_attr} InterpretChemically="no">'
                          f'{runs(markup, font, size, base, color=c_idx)}</t>')

    def arrow(self, x1, y1, x2, y2, kind='forward', color=None, reverse=False):
        """Straight arrow: forward, resonance (double-headed), equilibrium (two half arrows),
        retro (open double-shaft), dashed, failed (crossed out) or line (no head).
        For ``kind='equilibrium'``, ``reverse=True`` flips the half-arrow directions (top points
        from (x2,y2)->(x1,y1) with upper barb, bottom points (x1,y1)->(x2,y2) with lower barb)."""
        if kind not in ARROW_KINDS:
            raise ValueError(f'Unknown arrow kind {kind!r}; use one of: {", ".join(ARROW_KINDS)}')
        length = math.hypot(x2 - x1, y2 - y1)
        if length < 1e-6:
            raise ValueError('An arrow needs two different points')
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''

        def emit(ax, ay, bx, by, head='Full', extra=''):
            self._bb(ax, ay); self._bb(bx, by)
            self.items.append(
                f'<arrow id="{self._id()}" FillType="None" ArrowheadHead="{head}" ArrowheadType="Solid" '
                f'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250"{extra}{c_attr} '
                f'Head3D="{bx:.2f} {by:.2f} 0" Tail3D="{ax:.2f} {ay:.2f} 0"/>')

        if kind == 'equilibrium':
            # Two half arrows, the second shifted 4 pt to the right of the (x1,y1)->(x2,y2) direction.
            sx, sy = -(y2 - y1) / length * 4.0, (x2 - x1) / length * 4.0
            if reverse:
                emit(x2, y2, x1, y1, head='HalfRight')
                emit(x1 + sx, y1 + sy, x2 + sx, y2 + sy, head='HalfRight')
            else:
                emit(x1, y1, x2, y2, head='HalfLeft')
                emit(x2 + sx, y2 + sy, x1 + sx, y1 + sy, head='HalfLeft')
        elif kind == 'retro':
            self._bb(x1, y1); self._bb(x2, y2)
            self.items.append(
                f'<arrow id="{self._id()}" FillType="None" ArrowheadHead="Full" ArrowheadType="Angle" '
                f'HeadSize="1000" ArrowheadWidth="250" ArrowShaftSpacing="300" LineType="Double"{c_attr} '
                f'Head3D="{x2:.2f} {y2:.2f} 0" Tail3D="{x1:.2f} {y1:.2f} 0"/>')
        else:
            extra = {'resonance': ' ArrowheadTail="Full"', 'dashed': ' LineType="Dashed"',
                     'failed': ' NoGo="Cross"'}.get(kind, '')
            emit(x1, y1, x2, y2, head='None' if kind == 'line' else 'Full', extra=extra)

    def line(self, x1, y1, x2, y2, dashed=False, bold=False, color=None):
        """Plain line, optionally dashed and/or bold."""
        self._bb(x1, y1, 2); self._bb(x2, y2, 2)
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        lt = ' '.join(t for t in ('Dashed' if dashed else '', 'Bold' if bold else '') if t)
        d_attr = f' LineType="{lt}"' if lt else ''
        gid = self._id()
        self.items.append(f'<graphic id="{gid}" GraphicType="Line"{d_attr}{c_attr} '
                          f'BoundingBox="{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}"/>')
        return gid

    def generic_ring(self, p1, p2, away=None, members=6, clear_a=0.0, clear_b=0.0, color=None):
        """Native ChemDraw dashed open ring arc fused across bond p1-p2 (generic unspecified ring)."""
        a, b = (float(p1[0]), float(p1[1])), (float(p2[0]), float(p2[1]))
        chord = math.dist(a, b)
        if chord < 1e-6:
            raise ValueError('generic_ring needs two distinct atom coordinates')
        r = chord / (2.0 * math.sin(math.pi / members))
        h = math.sqrt(max(r * r - chord * chord / 4.0, 0.0))
        mx, my = (a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0
        nx, ny = -(b[1] - a[1]) / chord, (b[0] - a[0]) / chord
        if away is not None and nx * (mx - away[0]) + ny * (my - away[1]) < 0:
            nx, ny = -nx, -ny
        cx, cy = mx + nx * h, my + ny * h
        ta = math.atan2(a[1] - cy, a[0] - cx)
        tb = math.atan2(b[1] - cy, b[0] - cx)
        delta = (tb - ta) % (2.0 * math.pi)
        if delta < math.pi:
            delta -= 2.0 * math.pi
        sign = 1.0 if delta > 0 else -1.0
        start = ta + sign * clear_a / r
        sweep = delta - sign * (clear_a + clear_b) / r
        steps = max(1, math.ceil(abs(sweep) / (math.pi / 4.0) - 1e-9))
        k = 4.0 / 3.0 * math.tan(sweep / steps / 4.0) * r
        pts = []
        for i in range(steps + 1):
            t = start + sweep * i / steps
            x, y = cx + r * math.cos(t), cy + r * math.sin(t)
            tx, ty = -math.sin(t) * k, math.cos(t) * k
            into = (x, y) if i == 0 else (x - tx, y - ty)
            out = (x, y) if i == steps else (x + tx, y + ty)
            pts += [into, (x, y), out]
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        self._bb(min(xs), min(ys), 3); self._bb(max(xs), max(ys), 3)
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        cp_str = ' '.join(f'{x:.2f} {y:.2f}' for x, y in pts)
        gid = self._id()
        self.items.append(
            f'<curve id="{gid}" Z="{self._id()}" LineType="Dashed" CurveType="2"{c_attr} '
            f'BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
            f'CurvePoints="{cp_str}"/>'
        )
        return (cx, cy), r

    def pi_coord(self, bond_mid, metal_pos, trim_bond=1.8, trim_metal=5.5, bold=True, color=None, style='hash'):
        """Native ChemDraw pi-coordination bond from a multiple-bond midpoint to a metal label.

        ``style='hash'`` (default) draws crisp perpendicular hash bars matching ChemDraw's Hashed Bond
        convention (e.g. alkyne-[Au] pi-complexes); ``style='dashed'`` draws a single dashed line.
        """
        bx, by = float(bond_mid[0]), float(bond_mid[1])
        mx, my = float(metal_pos[0]), float(metal_pos[1])
        dist = math.hypot(mx - bx, my - by) or 1.0
        ux, uy = (mx - bx) / dist, (my - by) / dist
        x1, y1 = bx + ux * trim_bond, by + uy * trim_bond
        x2, y2 = mx - ux * trim_metal, my - uy * trim_metal
        if style != 'hash':
            return self.line(x1, y1, x2, y2, dashed=True, bold=bold, color=color)
        span = math.hypot(x2 - x1, y2 - y1)
        if span < 1e-3:
            return None
        nx, ny = -uy, ux
        half_bar = 1.45 if bold else 1.1
        spacing = 2.0
        n_bars = max(3, int(round(span / spacing)) + 1)
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        lw = '0.95' if bold else '0.65'
        gids = []
        for k in range(n_bars):
            t = k / max(n_bars - 1, 1)
            px = x1 + (x2 - x1) * t
            py = y1 + (y2 - y1) * t
            ax, ay = px - nx * half_bar, py - ny * half_bar
            ex, ey = px + nx * half_bar, py + ny * half_bar
            self._bb(ax, ay, 2); self._bb(ex, ey, 2)
            gid = self._id()
            self.items.append(
                f'<graphic id="{gid}" GraphicType="Line" LineWidth="{lw}"{c_attr} '
                f'BoundingBox="{ax:.2f} {ay:.2f} {ex:.2f} {ey:.2f}"/>'
            )
            gids.append(gid)
        return gids[-1]

    def branch_arrow(self, main_pt, tip_pt, bend=8.0, label=None, label_pos=None, align='Left',
                     size=10, color=None):
        """Native editable curved off-arrow branching from a reaction arrow (e.g. -[Au], -N2, -[Rh])."""
        self.curved_arrow(start=main_pt, end=tip_pt, bend=bend, electrons=2, color=color)
        if label:
            lx, ly = label_pos if label_pos is not None else (tip_pt[0] + (4 if align == 'Left' else -4 if align == 'Right' else 0), tip_pt[1] + 3.0)
            self.text(lx, ly, label, size=size, align=align, color=color)

    def steric_clash(self, p1, p2, reach_a=3.5, reach_b=3.5, color='#FF0000', length=8.5, separation=1.65, double=True, line_width=0.78):
        """Classic journal steric clash mark: tight, bold opposing curved red arcs '))((' between crowding groups."""
        a, b = (float(p1[0]), float(p1[1])), (float(p2[0]), float(p2[1]))
        dx, dy = b[0] - a[0], b[1] - a[1]
        dist = math.hypot(dx, dy) or 1.0
        ux, uy = dx / dist, dy / dist
        nx, ny = -uy, ux
        gap = max(dist - reach_a - reach_b, 2.0)
        mid = reach_a + gap / 2.0
        mx, my = a[0] + ux * mid, a[1] + uy * mid
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        lw_attr = f' LineWidth="{float(line_width):.2f}"' if line_width else ''
        bulge = 1.85
        layers = ((0.0, 1.0), (1.25, 0.88)) if double else ((0.0, 1.0),)
        for side in (-1.0, 1.0):
            for offset_extra, scale_len in layers:
                # Tight back-to-back opposing arcs '))((' matching ChemDraw/BJOC steric repulsion waves.
                L = length * scale_len
                cx = mx + ux * side * (separation / 2.0 + offset_extra)
                cy = my + uy * side * (separation / 2.0 + offset_extra)
                e1 = (cx - nx * (L / 2.0) + ux * side * bulge, cy - ny * (L / 2.0) + uy * side * bulge)
                m0 = (cx, cy)
                e2 = (cx + nx * (L / 2.0) + ux * side * bulge, cy + ny * (L / 2.0) + uy * side * bulge)
                t_len = L * 0.30
                c1 = (m0[0] - nx * t_len, m0[1] - ny * t_len)
                c2 = (m0[0] + nx * t_len, m0[1] + ny * t_len)
                pts = [e1, e1, e1, c1, m0, c2, e2, e2, e2]
                xs, ys = [p[0] for p in pts], [p[1] for p in pts]
                self._bb(min(xs), min(ys), 2); self._bb(max(xs), max(ys), 2)
                cp = ' '.join(f'{x:.2f} {y:.2f}' for x, y in pts)
                self.items.append(
                    f'<curve id="{self._id()}" Z="{self._id()}"{lw_attr}{c_attr} '
                    f'BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
                    f'CurvePoints="{cp}"/>'
                )

    def newman(self, cx, cy, radius=10.0, front_angles=(90, 210, 330), rear_angles=(30, 150, 270),
               spoke_len=14.4, front_labels=None, rear_labels=None, size=10, color=None):
        """Native ChemDraw Newman projection (circle + front/rear spokes + labels).

        Angles in degrees: 0=right, 90=down, 180=left, 270=up (y-down canvas).
        Returns dict with 'center', 'radius', 'front': [(x,y)...], 'rear': [(x,y)...].
        """
        self.circle(cx, cy, radius, color=color)
        front_pts, rear_pts = [], []
        front_labels = front_labels or {}
        rear_labels = rear_labels or {}
        for idx, deg in enumerate(front_angles):
            rad = math.radians(deg)
            ux, uy = math.cos(rad), math.sin(rad)
            ex, ey = cx + ux * spoke_len, cy + uy * spoke_len
            self.line(cx, cy, ex, ey, color=color)
            front_pts.append((ex, ey))
            if idx in front_labels and front_labels[idx]:
                lbl = front_labels[idx]
                align = 'Left' if ux > 0.35 else 'Right' if ux < -0.35 else 'Center'
                off_x = ux * 3.5
                off_y = uy * 5.0 + (3.5 if uy >= 0 else 1.5)
                self.text(ex + off_x, ey + off_y, lbl, size=size, align=align, color=color)
        for idx, deg in enumerate(rear_angles):
            rad = math.radians(deg)
            ux, uy = math.cos(rad), math.sin(rad)
            sx, sy = cx + ux * radius, cy + uy * radius
            ex, ey = cx + ux * (radius + spoke_len * 0.65), cy + uy * (radius + spoke_len * 0.65)
            self.line(sx, sy, ex, ey, color=color)
            rear_pts.append((ex, ey))
            if idx in rear_labels and rear_labels[idx]:
                lbl = rear_labels[idx]
                align = 'Left' if ux > 0.35 else 'Right' if ux < -0.35 else 'Center'
                off_x = ux * 3.5
                off_y = uy * 5.0 + (3.5 if uy >= 0 else 1.5)
                self.text(ex + off_x, ey + off_y, lbl, size=size, align=align, color=color)
        return {'center': (cx, cy), 'radius': radius, 'front': front_pts, 'rear': rear_pts}

    def bifurcated_eq_arrow(self, top_pt, split_pt, left_tip, right_tip, gap=2.8, color=None):
        """Y-shaped forked equilibrium arrow splitting from a vertical stem into two diagonal branches."""
        tx, ty = float(top_pt[0]), float(top_pt[1])
        sx, sy = float(split_pt[0]), float(split_pt[1])
        lx, ly = float(left_tip[0]), float(left_tip[1])
        rx, ry = float(right_tip[0]), float(right_tip[1])
        hg = gap / 2.0
        # Left half of vertical stem -> down-left forward half-arrow; right side of down-left -> return half-arrow up stem
        # Outer edges carry the reverse arrowheads back up to top_pt; inner fork carries forward arrowheads down-left/down-right.
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''

        def _half(ax, ay, bx, by, head='HalfLeft'):
            self._bb(ax, ay); self._bb(bx, by)
            self.items.append(
                f'<arrow id="{self._id()}" FillType="None" ArrowheadHead="{head}" ArrowheadType="Solid" '
                f'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250"{c_attr} '
                f'Head3D="{bx:.2f} {by:.2f} 0" Tail3D="{ax:.2f} {ay:.2f} 0"/>'
            )

        # Left outer stem down -> bends into left outer diagonal with down-left half-barb
        self.line(tx - hg, ty, sx - hg, sy, color=color)
        ldx, ldy = lx - sx, ly - sy
        llen = math.hypot(ldx, ldy) or 1.0
        lnx, lny = -ldy / llen * hg, ldx / llen * hg
        _half(sx - hg, sy, lx + lnx, ly + lny, head='HalfRight')
        # Right outer stem with upward half-barb at top -> bends into right outer diagonal with down-right half-barb
        _half(sx + hg, sy, tx + hg, ty, head='HalfLeft')
        rdx, rdy = rx - sx, ry - sy
        rlen = math.hypot(rdx, rdy) or 1.0
        rnx, rny = -rdy / rlen * hg, rdx / rlen * hg
        _half(sx + hg, sy, rx - rnx, ry - rny, head='HalfLeft')
        # Inner inverted-V return lines meeting cleanly at the fork apex
        apex_y = sy + gap * 1.15
        self.line(lx - lnx, ly - lny, sx, apex_y, color=color)
        self.line(rx + rnx, ry + rny, sx, apex_y, color=color)

    def circle(self, x, y, radius, fill=None, color=None, dashed=False):
        """Circle outline; with ``fill`` a solid disc is drawn first, behind the outline."""
        r = float(radius)
        if r <= 0:
            raise ValueError('A circle needs a positive radius')
        self._bb(x, y, r + 2)
        geometry = (f'BoundingBox="{x - r:.2f} {y - r:.2f} {x + r:.2f} {y + r:.2f}" Center3D="{x:.2f} {y:.2f} 0" '
                    f'MajorAxisEnd3D="{x + r:.2f} {y:.2f} 0" MinorAxisEnd3D="{x:.2f} {y + r:.2f} 0"')
        if fill is not None:
            self.items.append(f'<graphic id="{self._id()}" GraphicType="Oval" OvalType="Circle Filled" '
                              f'color="{self.resolve_color(fill)}" {geometry}/>')
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        d_attr = ' LineType="Dashed"' if dashed else ''
        gid = self._id()
        self.items.append(f'<graphic id="{gid}" GraphicType="Oval" OvalType="Circle"{d_attr}{c_attr} {geometry}/>')
        return gid

    def add_symbol(self, x, y, symbol, size=6.0, color=None):
        """Native electron or charge symbol centred at (x, y): LonePair, Electron, CirclePlus, ..."""
        if symbol not in SYMBOLS:
            raise ValueError(f'Unknown symbol {symbol!r}; use one of: {", ".join(SYMBOLS)}')
        h = float(size) / 2
        if h <= 0:
            raise ValueError('A symbol needs a positive size')
        self._bb(x, y, h + 2)
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        gid = self._id()
        self.items.append(f'<graphic id="{gid}" GraphicType="Symbol" SymbolType="{symbol}"{c_attr} '
                          f'BoundingBox="{x - h:.2f} {y - h:.2f} {x + h:.2f} {y + h:.2f}"/>')
        return gid

    def curved_arrow(self, points=None, start=None, end=None, bend=None, electrons=2, color=None,
                     head_scale=1.0, uniform_head=None):
        """Curved electron-pushing arrow: a full head for an electron pair, a fishhook for one electron.

        When given ``start`` and ``end`` (with optional ``bend`` in points, positive bowing left of the
        travel direction, negative right), emits ChemDraw's native editable arc ``<arrow>`` with
        ``AngularSize`` and ``Center3D`` for standard-length arcs. Because ChemDraw proportionally
        shrinks arrowheads on short ``<arrow AngularSize>`` arcs (arc length < 21.5 pt), short arcs
        (or any call with ``uniform_head=True``) are converted to their mathematically exact
        single-segment cubic Bezier ``<curve CurveType="8">`` (2e-) / ``"32"`` (1e-), which ChemDraw
        renders with a 100% uniform, full-size ACS 1996 arrowhead matching long arrows. When given
        four explicit cubic Bezier ``points``, emits that single-segment 12-number native ``<curve>``."""
        if electrons not in (1, 2):
            raise ValueError('"electrons" is 1 (fishhook) or 2 (full arrowhead)')
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        head = 'HalfLeft' if electrons == 1 else 'Full'
        if points is None:
            if start is None or end is None:
                raise ValueError('A curved arrow needs four "points", or "from" and "to"')
            (x1, y1), (x2, y2) = (float(start[0]), float(start[1])), (float(end[0]), float(end[1]))
            dx, dy = x2 - x1, y2 - y1
            chord = math.hypot(dx, dy)
            if chord < 1e-6:
                raise ValueError('A curved arrow needs two different end points')
            sag = 0.35 * chord if bend is None else float(bend)
            if abs(sag) < 0.5:
                sag = 0.5 if sag >= 0 else -0.5
            # Left normal in y-down CDXML coordinates; sign selects which side the arc bulges toward.
            nx, ny = dy / chord, -dx / chord
            sign = 1.0 if sag >= 0 else -1.0
            bx, by = nx * sign, ny * sign
            h = min(abs(sag), chord * 0.495)  # keep subtended angle <= ~179 deg (never self-loop)
            r = chord * chord / (8.0 * h) + h / 2.0
            mx, my = (x1 + x2) / 2.0, (y1 + y2) / 2.0
            cx, cy = mx - bx * (r - h), my - by * (r - h)
            total = 4.0 * math.atan(2.0 * h / chord)
            begin = math.atan2(cy - y1, x1 - cx)
            apex = (mx + bx * h, my + by * h)

            def _at(ang):
                return (cx + r * math.cos(ang), cy - r * math.sin(ang))

            turn = 1.0 if math.hypot(_at(begin + total / 2.0)[0] - apex[0], _at(begin + total / 2.0)[1] - apex[1]) <= math.hypot(_at(begin - total / 2.0)[0] - apex[0], _at(begin - total / 2.0)[1] - apex[1]) else -1.0
            arc_len = r * total
            use_bezier = (arc_len < 21.5) if uniform_head is None else bool(uniform_head)
            if use_bezier:
                # Exact single-segment cubic Bezier matching the circular arc (error < 0.02 pt)
                # so ChemDraw renders a full, uniform ACS arrowhead without short-arc head clamping.
                end_ang = begin + turn * total
                k = (4.0 / 3.0) * math.tan(total / 4.0) * r
                t0x, t0y = -turn * math.sin(begin), -turn * math.cos(begin)
                t3x, t3y = -turn * math.sin(end_ang), -turn * math.cos(end_ang)
                points = [
                    (x1, y1),
                    (x1 + k * t0x, y1 + k * t0y),
                    (x2 - k * t3x, y2 - k * t3y),
                    (x2, y2),
                ]
            else:
                samples = [_at(begin + turn * total * k / 24.0) for k in range(25)]
                xs, ys = [q[0] for q in samples], [q[1] for q in samples]
                for px, py in samples[::4]:
                    self._bb(px, py, 3)
                hs = float(head_scale or 1.0)
                if electrons == 1:
                    shape = f'HeadSize="{int(round(600 * hs))}" ArrowheadCenterSize="{int(round(525 * hs))}" ArrowheadWidth="{int(round(150 * hs))}"'
                else:
                    shape = f'HeadSize="{int(round(1000 * hs))}" ArrowheadCenterSize="{int(round(875 * hs))}" ArrowheadWidth="{int(round(250 * hs))}"'
                if turn >= 0:
                    tail_pt, tip_pt, ends = (x1, y1), (x2, y2), f'ArrowheadHead="{head}"'
                else:
                    tail_pt, tip_pt, ends = (x2, y2), (x1, y1), f'ArrowheadTail="{head}" ArrowheadHead="None"'
                gid = self._id()
                self.items.append(
                    f'<arrow id="{gid}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
                    f'Z="{self._id()}" FillType="None" LineWidth="0.6" {ends} ArrowheadType="Solid" {shape}{c_attr} '
                    f'AngularSize="{math.degrees(total):.2f}" '
                    f'Head3D="{tip_pt[0]:.2f} {tip_pt[1]:.2f} 0" Tail3D="{tail_pt[0]:.2f} {tail_pt[1]:.2f} 0" '
                    f'Center3D="{cx:.2f} {cy:.2f} 0" MajorAxisEnd3D="{cx + r:.2f} {cy:.2f} 0" '
                    f'MinorAxisEnd3D="{cx:.2f} {cy - r:.2f} 0"/>'
                )
                return gid

        pts = [(float(px), float(py)) for px, py in points]
        if len(pts) != 4:
            raise ValueError('A curved arrow takes exactly four Bezier points')
        for px, py in pts:
            self._bb(px, py, 3)
        native = [pts[0], *pts, pts[-1]]          # (handle, point, handle) for each end
        samples = [tuple(((1 - t) ** 3 * a + 3 * (1 - t) ** 2 * t * b + 3 * (1 - t) * t ** 2 * c + t ** 3 * d)
                         for a, b, c, d in zip(*pts)) for t in (k / 24 for k in range(25))]
        xs, ys = [q[0] for q in samples], [q[1] for q in samples]
        ct_attr = '32' if electrons == 1 else '8'
        hs = float(head_scale or 1.0)
        if electrons == 1:
            shape = f'HeadSize="{int(round(600 * hs))}" ArrowheadCenterSize="{int(round(525 * hs))}" ArrowheadWidth="{int(round(150 * hs))}"'
        else:
            shape = f'HeadSize="{int(round(1000 * hs))}" ArrowheadCenterSize="{int(round(875 * hs))}" ArrowheadWidth="{int(round(250 * hs))}"'
        gid = self._id()
        self.items.append(
            f'<curve id="{gid}" BoundingBox="{min(xs):.2f} {min(ys):.2f} {max(xs):.2f} {max(ys):.2f}" '
            f'CurvePoints="{" ".join(f"{px:.2f} {py:.2f}" for px, py in native)}" FillType="None" LineWidth="0.6" '
            f'ArrowheadHead="{head}" ArrowheadType="Solid" {shape}{c_attr} CurveType="{ct_attr}"/>')
        return gid

    def add_bracket(self, box, label='n', bracket_type='Square', lip_size=5.0):
        """Bracket pair with a subscript at the lower right: a polymer repeat unit ``[...]n``.
        A visual bracket only; it does not make the enclosed atoms a machine-readable repeat unit."""
        x2, y2 = max(float(box[0]), float(box[2])), max(float(box[1]), float(box[3]))
        group = self.add_ts_bracket(box, superscript=None, bracket_type=bracket_type, lip_size=lip_size)
        if label:
            self.text(x2 + 3.0, y2 + 3.0, '{sub:%s}' % label if '{' not in str(label) else str(label), align='Left')
        return group

    def box(self, x1, y1, x2, y2, round_=True, dashed=False, color=None):
        self._bb(x1, y1, 2); self._bb(x2, y2, 2)
        rt = ' RectangleType="RoundEdge"' if round_ else ''
        if dashed:
            rt += ' LineType="Dashed"'
        c_idx = self.resolve_color(color)
        if c_idx is not None:
            rt += f' color="{c_idx}"'
        self.items.append(f'<graphic id="{self._id()}" BoundingBox="{x2:.2f} {y2:.2f} {x1:.2f} {y1:.2f}" GraphicType="Rectangle"{rt}/>')

    def label_box(self, x, y, markup, w=None):
        """bold Arial code in a rounded box centred at (x,y)"""
        n = len(re.sub(r'\{[a-z]+:|\}', '', markup))
        w = w or max(16, 7.5 * n + 8)
        self.box(x - w / 2, y - 9, x + w / 2, y + 7)
        if n == 1:
            self.text(x - 3.6, y + 3.5, markup, bold=True, align='Left')
        else:
            self.text(x, y + 3.5, markup, bold=True)

    def add_ts_bracket(self, box, superscript='\u2021', bracket_type='Square', lip_size=5.0, object_ids=None):
        """Emit left and right Square bracket graphics, <bracketedgroup>, and top-right superscript (e.g. double dagger)."""
        x1, y1, x2, y2 = float(box[0]), float(box[1]), float(box[2]), float(box[3])
        bx1, bx2 = min(x1, x2), max(x1, x2)
        by1, by2 = min(y1, y2), max(y1, y2)
        lip = float(lip_size)
        self._bb(bx1, by1, 6); self._bb(bx2 + 8, by2, 6)

        left_id = self._id()
        right_id = self._id()
        bg_id = self._id()
        att1_id = self._id()
        att2_id = self._id()

        # ChemDraw vertical brackets require equal x in BoundingBox (y2->y1 opens right '[', y1->y2 opens left ']').
        self.items.append(
            f'<graphic id="{left_id}" BoundingBox="{bx1:.2f} {by2:.2f} {bx1:.2f} {by1:.2f}" '
            f'GraphicType="Bracket" BracketType="{bracket_type}" LipSize="{lip:g}"/>'
        )
        self.items.append(
            f'<graphic id="{right_id}" BoundingBox="{bx2:.2f} {by1:.2f} {bx2:.2f} {by2:.2f}" '
            f'GraphicType="Bracket" BracketType="{bracket_type}" LipSize="{lip:g}"/>'
        )
        obj_attr = f' BracketedObjectIDs="{" ".join(str(i) for i in object_ids)}"' if object_ids else ''
        self.items.append(
            f'<bracketedgroup id="{bg_id}"{obj_attr} BracketType="{bracket_type}">'
            f'<bracketattachment id="{att1_id}" GraphicID="{left_id}"/>'
            f'<bracketattachment id="{att2_id}" GraphicID="{right_id}"/>'
            f'</bracketedgroup>'
        )
        if superscript:
            self.text(bx2 + 3.5, by1 + 4.0, str(superscript), size=10, align='Left')
        return bg_id

    def add_orbital(self, cx, cy, orbital_type='pShaded', angle_deg=-90.0, length=18.0, width=7.5, color='jacs_blue'):
        """Emit a native CDXML <graphic GraphicType="Orbital"> lobe at (cx, cy)."""
        cx, cy = float(cx), float(cy)
        length, width = float(length), float(width)
        rad = math.radians(float(angle_deg))
        tip_x = cx + length * math.cos(rad)
        tip_y = cy + length * math.sin(rad)
        perp_rad = rad + math.pi / 2.0
        side_x = cx + width * math.cos(perp_rad)
        side_y = cy + width * math.sin(perp_rad)
        self._bb(cx, cy, max(length, width) + 2)
        self._bb(tip_x, tip_y, width + 2)
        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        oid = self._id()
        self.items.append(
            f'<graphic id="{oid}" GraphicType="Orbital" OrbitalType="{orbital_type}" '
            f'BoundingBox="{cx:.2f} {cy:.2f} {tip_x:.2f} {tip_y:.2f}" '
            f'Center3D="{cx:.2f} {cy:.2f} 0" '
            f'MajorAxisEnd3D="{tip_x:.2f} {tip_y:.2f} 0" '
            f'MinorAxisEnd3D="{side_x:.2f} {side_y:.2f} 0"{c_attr}/>'
        )
        return oid

    def add_interaction(self, p1, p2, style='dashed', color='jacs_blue', label=None, clip_margin=3.5):
        """Draw an endpoint-clipped dashed line for H-bonds, pi-stacking, or TS partial bonds."""
        x1, y1 = float(p1[0]), float(p1[1])
        x2, y2 = float(p2[0]), float(p2[1])
        dist = math.hypot(x2 - x1, y2 - y1)
        if dist > 1e-6:
            ux, uy = (x2 - x1) / dist, (y2 - y1) / dist
            clip = min(float(clip_margin), dist * 0.4)
        else:
            ux, uy, clip = 1.0, 0.0, 0.0
        cx1, cy1 = x1 + ux * clip, y1 + uy * clip
        cx2, cy2 = x2 - ux * clip, y2 - uy * clip
        self._bb(cx1, cy1, 4); self._bb(cx2, cy2, 4)

        c_idx = self.resolve_color(color)
        c_attr = f' color="{c_idx}"' if c_idx is not None else ''
        line_type = 'Solid' if str(style).lower() == 'solid' else 'Dashed'
        gid = self._id()
        self.items.append(
            f'<graphic id="{gid}" GraphicType="Line" LineType="{line_type}" '
            f'BoundingBox="{min(cx1, cx2):.2f} {min(cy1, cy2):.2f} {max(cx1, cx2):.2f} {max(cy1, cy2):.2f}" '
            f'Head3D="{cx2:.2f} {cy2:.2f} 0" Tail3D="{cx1:.2f} {cy1:.2f} 0"{c_attr}/>'
        )
        if label:
            mx = (cx1 + cx2) / 2.0 - uy * 6.0
            my = (cy1 + cy2) / 2.0 + ux * 6.0 + 3.0
            self.text(mx, my, str(label), size=9, align='Center', color=color)
        return gid

    def add_conformer(self, spec_or_template, **kwargs):
        """Insert a 3D conformer or projection template from cdxml_toolkit.templates.conformers."""
        conformers = _load_conformers_module()
        if isinstance(spec_or_template, Mapping):
            conf_spec = dict(spec_or_template)
            conf_spec.update(kwargs)
        else:
            conf_spec = {'template': str(spec_or_template), **kwargs}

        tmpl = str(conf_spec.get('template') or conf_spec.get('scaffold') or 'chair').strip().lower()
        at = conf_spec.get('at') or conf_spec.get('center')
        cx = float(at[0] if isinstance(at, (list, tuple)) and len(at) >= 2 else conf_spec.get('cx', 180.0))
        cy = float(at[1] if isinstance(at, (list, tuple)) and len(at) >= 2 else conf_spec.get('cy', 160.0))

        if tmpl in ('chair', 'chair_cyclohexane'):
            res = conformers.chair_cyclohexane(
                flip=bool(conf_spec.get('flip', False)),
                substituents=conf_spec.get('substituents'),
                cx=cx, cy=cy,
                bond_length=float(conf_spec.get('bond_length', BL)),
            )
        elif tmpl in ('newman', 'newman_projection'):
            res = conformers.newman_projection(
                conformation=str(conf_spec.get('conformation', 'staggered')),
                dihedral_offset=(float(conf_spec['dihedral_offset']) if conf_spec.get('dihedral_offset') is not None else None),
                front=tuple(conf_spec.get('front', ('Me', 'H', 'H'))),
                rear=tuple(conf_spec.get('rear', ('Br', 'H', 'Me'))),
                cx=cx, cy=cy,
                bond_length=float(conf_spec.get('bond_length', 24.0)),
            )
        elif tmpl in ('haworth', 'haworth_pyranose'):
            res = conformers.haworth_pyranose(
                anomer=str(conf_spec.get('anomer', 'beta')),
                substituents=conf_spec.get('substituents'),
                cx=cx, cy=cy,
                bond_length=float(conf_spec.get('bond_length', 18.0)),
            )
        elif tmpl in ('fischer', 'fischer_projection'):
            res = conformers.fischer_projection(
                centers=tuple(conf_spec.get('centers', ({'left': 'H', 'right': 'OH'},))),
                top=str(conf_spec.get('top', 'CHO')),
                bottom=str(conf_spec.get('bottom', 'CH2OH')),
                cx=cx,
                cy=float(at[1] if isinstance(at, (list, tuple)) and len(at) >= 2 else conf_spec.get('cy', 120.0)),
                bond_length=float(conf_spec.get('bond_length', 18.0)),
            )
        elif tmpl in ('norbornane', 'bicyclo_222', 'adamantane', 'bicyclic_cage', 'cage'):
            scaffold_name = str(conf_spec.get('scaffold', 'norbornane' if tmpl in ('bicyclic_cage', 'cage') else tmpl))
            res = conformers.bicyclic_cage(
                scaffold=scaffold_name,
                substituents=conf_spec.get('substituents'),
                cx=cx, cy=cy,
                bond_length=float(conf_spec.get('bond_length', 16.0)),
            )
        else:
            raise ValueError(f'Unknown conformer template {tmpl!r}')

        for a in res.get('atoms', ()):
            self._bb(float(a['x']), float(a['y']), 12)
        # Template XML numbers its objects from 1001; give them this figure's ids so that a conformer
        # next to other objects never shares an id with them.
        graphics, fragment = self._renumber(list(res.get('graphics_xml', ())), res['fragment_xml'])
        for g_xml in reversed(graphics):
            self.page.insert(0, g_xml)
        self.items.append(fragment)
        res = {**res, 'graphics_xml': graphics, 'fragment_xml': fragment}
        return res

    _REF_ATTRS = ('B', 'E', 'Attachments', 'BracketedObjectIDs', 'GraphicID', 'CrossingBonds', 'BondOrdering',
                  'SupersededBy', 'BasisObjects')

    def _renumber(self, graphics, fragment):
        """Fresh ids for template XML strings, with every reference to them updated."""
        chunks = graphics + [fragment]
        mapping = {}
        for chunk in chunks:
            for old in re.findall(r'\bid="(\d+)"', chunk):
                if old not in mapping:
                    mapping[old] = str(self._id())
        refs = '|'.join(('id',) + self._REF_ATTRS)

        def swap(match):
            values = ' '.join(mapping.get(v, v) for v in match.group(2).split())
            return f'{match.group(1)}="{values}"'

        out = [re.sub(rf'\b({refs})="([^"]*)"', swap, chunk) for chunk in chunks]
        return out[:-1], out[-1]

    def to_cdxml(self):
        b = self.bbox
        # Root BoundingBox: ChemDraw writes one, and Office embedding sizes the OLE object from it.
        box = f' BoundingBox="{b[0]:.2f} {b[1]:.2f} {b[2]:.2f} {b[3]:.2f}"' if b[0] < b[2] and b[1] < b[3] else ''
        colors_xml = ''.join(f'<color r="{r}" g="{g}" b="{bl}"/>' for r, g, bl in self._colortable)
        head = ('<?xml version="1.0" encoding="UTF-8"?>\n<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">\n'
                f'<CDXML{box} BondLength="14.4" LabelFont="3" LabelSize="10" LabelFace="96" CaptionFont="3" CaptionSize="10" '
                'LineWidth="0.6" BoldWidth="2" HashSpacing="2.5" MarginWidth="1.6" BondSpacing="18" ChainAngle="120" '
                'LabelJustification="Auto" CaptionJustification="Left" color="0" bgcolor="1">'
                f'<colortable>{colors_xml}</colortable>'
                '<fonttable><font id="3" charset="iso-8859-1" name="Arial"/><font id="5" charset="Unicode" name="SimSun"/></fonttable>'
                '<page id="1">\n')
        return head + '\n'.join(self.items) + '\n</page></CDXML>\n'

    def write(self, path):
        Path(path).write_text(self.to_cdxml(), encoding='utf-8')
        return Path(path)


Doc = Fig


class _ScientificCanvas:
    """Adapter letting the toolkit's orbital primitives write through :class:`Fig`."""
    def __init__(self, fig):
        self.fig = fig

    def _resolve_color(self, color):
        return self.fig.resolve_color(color)

    def add(self, kind, attrs, parent=None):
        if parent is not None:
            raise ValueError('ACS orbital panels do not use nested parents')
        oid = self.fig._id()
        node = ET.Element(kind, {'id': str(oid), 'Z': str(oid),
                                 **{key: str(value) for key, value in attrs.items()}})
        self.fig.items.append(ET.tostring(node, encoding='unicode'))
        return node

    def see(self, x, y, pad=0.0):
        self.fig._bb(x, y, pad)

    def segment(self, a, b, color=None, dashed=False, parent=None):
        return self.fig.line(*a, *b, dashed=dashed, color=color)

    def label(self, xy, markup, size=None, align='Left', valign='baseline', color=None, bold=False, parent=None):
        size = float(size or 10)
        x, y = xy
        if valign == 'middle':
            y += size * 0.36
        elif valign == 'top':
            y += size * 0.8
        elif valign != 'baseline':
            raise ValueError("valign must be 'baseline', 'middle' or 'top'")
        return self.fig.text(x, y, str(markup), size=size, align=align, bold=bold, color=color)


_COMMON_KEYS = {'type', 'id', 'note', '_note'}
_CONFORMER_KEYS = {'template', 'scaffold', 'at', 'center', 'cx', 'cy', 'flip', 'substituents', 'bond_length',
                   'conformation', 'dihedral_offset', 'front', 'rear', 'anomer', 'centers', 'top', 'bottom'}
# Keys each object type reads. A key outside its list used to be ignored without a word (a
# conformer "kind", an orbital "angle"): it is now an error, so a figure never differs from its spec
# in silence.
SPEC_KEYS = {
    'molecule': {'smiles', 'at', 'labels', 'coords', 'rotate', 'flip', 'displays', 'radicals', 'lone_pairs',
                 'hide_charge_label', 'ring_fills', 'atom_halos', 'multi_attachments', 'carbon_labels',
                 'aromatic_circles'},
    'text': {'at', 'text', 'size', 'align', 'bold', 'color'},
    'arrow': {'from', 'to', 'kind', 'color'},
    'curved_arrow': {'points', 'from', 'to', 'bend', 'electrons', 'color'},
    'line': {'from', 'to', 'dashed', 'color'},
    'circle': {'at', 'radius', 'fill', 'color', 'dashed'},
    'symbol': {'at', 'symbol', 'size', 'color'},
    'box': {'from', 'to', 'round', 'dashed', 'color'},
    'label_box': {'at', 'text', 'width'},
    'ts_bracket': {'box', 'from', 'to', 'superscript', 'bracket_type', 'lip_size', 'object_ids'},
    'polymer_bracket': {'box', 'from', 'to', 'label', 'bracket_type', 'lip_size'},
    'orbital': {'at', 'cx', 'cy', 'orbital_type', 'kind', 'shaded', 'angle_deg', 'length', 'width', 'color'},
    'lobe': {'at', 'angle_deg', 'size', 'width', 'coefficient', 'phase', 'fill', 'color'},
    'orbital_shapes': {'at', 'hybridisation', 'size', 'width', 'lobe_sizes', 'fill',
                       'positive_color', 'negative_color', 'show_axes', 'show_angle', 'title'},
    'orbital_overlap': {'at', 'kind', 'size', 'width', 'separation', 'fill', 'positive_color', 'negative_color'},
    'interaction': {'from', 'to', 'p1', 'p2', 'style', 'color', 'label', 'clip_margin'},
    'conformer': _CONFORMER_KEYS,
}
for _name in ('chair', 'newman', 'haworth', 'fischer', 'norbornane', 'bicyclo_222', 'adamantane'):
    SPEC_KEYS[_name] = _CONFORMER_KEYS
# Names people reach for -> the key the builder reads.
SPEC_ALIASES = {
    'orbital': {'angle': 'angle_deg', 'center': 'at', 'position': 'at', 'size': 'length'},
    'lobe': {'angle': 'angle_deg', 'center': 'at', 'position': 'at', 'length': 'size'},
    'orbital_shapes': {'center': 'at', 'position': 'at', 'kind': 'hybridisation', 'sizes': 'lobe_sizes'},
    'orbital_overlap': {'center': 'at', 'position': 'at', 'overlap': 'kind'},
    'conformer': {'kind': 'template', 'name': 'template', 'back': 'rear', 'dihedral_deg': 'dihedral_offset',
                  'anomeric': 'anomer', 'chiral_centers': 'centers'},
    'ts_bracket': {'bbox': 'box', 'label': 'superscript'},
    'text': {'position': 'at', 'justification': 'align'},
    'arrow': {'start': 'from', 'end': 'to', 'tail': 'from', 'head': 'to', 'style': 'kind'},
    'curved_arrow': {'start': 'from', 'end': 'to', 'tail': 'from', 'head': 'to'},
    'line': {'start': 'from', 'end': 'to'},
    'circle': {'center': 'at', 'r': 'radius'},
    'symbol': {'center': 'at', 'kind': 'symbol'},
    'polymer_bracket': {'subscript': 'label'},
}


def normalize_object(obj):
    """Spec object with aliases renamed; raises ValueError on an unknown type or key."""
    if not isinstance(obj, Mapping) or 'type' not in obj:
        raise ValueError('every object needs a "type"')
    kind = obj['type']
    if kind not in SPEC_KEYS:
        raise ValueError(f'Unknown object type {kind!r}; available: {", ".join(sorted(SPEC_KEYS))}')
    aliases = SPEC_ALIASES.get('conformer' if SPEC_KEYS[kind] is _CONFORMER_KEYS else kind, {})
    out, source = {}, {}
    for key, value in obj.items():
        target = aliases.get(key, key)
        if target in out:
            raise ValueError(f'{kind}: "{source[target]}" and "{key}" both set "{target}"; give one')
        out[target], source[target] = value, key
    unknown = sorted(set(out) - SPEC_KEYS[kind] - _COMMON_KEYS)
    if unknown:
        raise ValueError(f'{kind}: unknown key(s) {", ".join(unknown)}; {kind} reads '
                         f'{", ".join(sorted(SPEC_KEYS[kind]))}')
    return out


def build_from_spec(spec_path, output_path=None):
    """Build a CDXML from a JSON spec (or dict); coordinates are points, x right, y down.

    {"objects": [
      {"type": "molecule", "smiles": "[*:1]CC(=O)O", "at": [100, 80], "labels": {"1": "C10H21"},
       "rotate": 0, "flip": false, "displays": {"0": "WedgeBegin"}, "radicals": [], "lone_pairs": [[2, "right"]],
       "ring_fills": [{"ring_index": 0, "color": "pastel_blue", "style": "polygon", "inset": 1.0}],
       "atom_halos": [{"atoms": [0, 1], "color": "pastel_yellow", "radius": 8.0}],
       "multi_attachments": [{"metal_atom": 0, "ligand_atoms": [1, 2, 3, 4, 5], "bond_display": "Dash", "bond_order": "dative"}]},
      {"type": "ts_bracket", "box": [60, 40, 140, 120], "superscript": "\u2021"},
      {"type": "orbital", "cx": 100, "cy": 80, "kind": "p", "shaded": "shaded", "angle_deg": -90, "color": "#336699"},
      {"type": "interaction", "from": [120, 80], "to": [170, 80], "style": "dashed", "color": "#336699", "label": "2.1 A"},
      {"type": "conformer", "template": "chair", "flip": false, "at": [180, 160]},
      {"type": "text", "at": [100, 130], "text": "{b:A} (note)", "size": 10, "align": "Center", "bold": false},
      {"type": "arrow", "from": [150, 80], "to": [200, 80], "kind": "forward"},
         (kind: forward, resonance, equilibrium, retro, dashed, failed, line)
      {"type": "curved_arrow", "from": [100, 70], "to": [130, 70], "bend": 12, "electrons": 2},
      {"type": "line", "from": [10, 10], "to": [60, 10], "dashed": true},
      {"type": "circle", "at": [80, 80], "radius": 6, "fill": "black"},
      {"type": "symbol", "at": [90, 70], "symbol": "CirclePlus"},
      {"type": "polymer_bracket", "box": [60, 40, 140, 90], "label": "n"},
      {"type": "box", "from": [10, 10], "to": [60, 40], "round": true},
      {"type": "label_box", "at": [100, 150], "text": "B"}
    ], "style": "acs1996"}

    Unknown keys are an error (see SPEC_KEYS); a few common names are accepted as aliases
    (SPEC_ALIASES: an orbital "angle", a conformer "kind").

    The optional "style" names a built-in journal preset from ChemDraw's stock style
    sheets (acs1996, wiley, rsc, nature, ...; `cdx.py styles` lists them).  The figure
    is built at ACS geometry and then rescaled to the preset's bond length.
    """
    if isinstance(spec_path, Mapping):
        spec = dict(spec_path)
    else:
        spec = json.loads(Path(spec_path).read_text(encoding='utf-8-sig'))
    if not isinstance(spec, dict) or not isinstance(spec.get('objects'), list):
        raise ValueError('a spec is a JSON object with an "objects" list')
    style = spec.get('style')
    if style is not None:
        from cdxml_toolkit.chemdraw.style_presets import style_preset_slug
        style = style_preset_slug(str(style))  # refuse an unknown preset before building
    fig = Fig()
    circled = []
    for index, raw in enumerate(spec['objects'], start=1):
        try:
            o = normalize_object(raw)
        except ValueError as exc:
            raise ValueError(f'object {index}: {exc}') from None
        kind = o['type']
        if kind == 'molecule':
            fig.mol(o['smiles'], at=tuple(o.get('at', (100, 100))),
                    labels={int(k): v for k, v in (o.get('labels') or {}).items()},
                    coords=[tuple(pt) for pt in o['coords']] if 'coords' in o else None,
                    rotate=o.get('rotate', 0.0), flip=o.get('flip', False),
                    displays={int(k): v for k, v in o['displays'].items()} if 'displays' in o else None,
                    radicals=tuple(o.get('radicals', ())), lone_pairs=[tuple(x) for x in o.get('lone_pairs', ())],
                    hide_charge_label=o.get('hide_charge_label', False),
                    ring_fills=o.get('ring_fills'),
                    atom_halos=o.get('atom_halos'),
                    multi_attachments=o.get('multi_attachments'),
                    carbon_labels=o.get('carbon_labels', 'auto'))
            if o.get('aromatic_circles'):
                circled.append(fig.last_fragment_id)
        elif kind == 'text':
            fig.text(*o['at'], o['text'], size=o.get('size', 10), align=o.get('align', 'Center'),
                     bold=o.get('bold', False), color=o.get('color'))
        elif kind == 'arrow':
            fig.arrow(*o['from'], *o['to'], kind=o.get('kind', 'forward'), color=o.get('color'))
        elif kind == 'curved_arrow':
            fig.curved_arrow(points=o.get('points'), start=o.get('from'), end=o.get('to'), bend=o.get('bend'),
                             electrons=int(o.get('electrons', 2)), color=o.get('color'))
        elif kind == 'line':
            fig.line(*o['from'], *o['to'], dashed=o.get('dashed', False), color=o.get('color'))
        elif kind == 'circle':
            fig.circle(*o['at'], o.get('radius', 3.0), fill=o.get('fill'), color=o.get('color'),
                       dashed=o.get('dashed', False))
        elif kind == 'symbol':
            fig.add_symbol(*o['at'], o['symbol'], size=o.get('size', 6.0), color=o.get('color'))
        elif kind == 'polymer_bracket':
            box = o.get('box') or (*o['from'], *o['to'])
            fig.add_bracket(box, label=o.get('label', 'n'), bracket_type=o.get('bracket_type', 'Square'),
                            lip_size=o.get('lip_size', 5.0))
        elif kind == 'box':
            fig.box(*o['from'], *o['to'], round_=o.get('round', True), dashed=o.get('dashed', False),
                    color=o.get('color'))
        elif kind == 'label_box':
            fig.label_box(*o['at'], o['text'], w=o.get('width'))
        elif kind == 'ts_bracket':
            box = o.get('box') or (*o['from'], *o['to'])
            fig.add_ts_bracket(
                box,
                superscript=o.get('superscript', '\u2021'),
                bracket_type=o.get('bracket_type', 'Square'),
                lip_size=o.get('lip_size', 5.0),
                object_ids=o.get('object_ids'),
            )
        elif kind == 'orbital':
            at = o.get('at', (o.get('cx', 100.0), o.get('cy', 100.0)))
            if 'orbital_type' in o and ('kind' in o or 'shaded' in o):
                raise ValueError(f'object {index}: give "orbital_type" or "kind"/"shaded", not both')
            native = (orbital_type(o['orbital_type'], 'shaded') if 'orbital_type' in o
                      else orbital_type(o.get('kind', 'p'), o.get('shaded', 'shaded')))
            fig.add_orbital(
                at[0], at[1],
                orbital_type=native,
                angle_deg=o.get('angle_deg', -90.0),
                length=o.get('length', 18.0),
                width=o.get('width', 7.5),
                color=o.get('color', HOUSE_BLUE),
            )
        elif kind == 'lobe':
            from cdxml_toolkit.scientific.orbital_lobes import lobe
            lobe(_ScientificCanvas(fig), o.get('at', (100.0, 100.0)),
                 angle_deg=o.get('angle_deg', -90.0), size=o.get('size', 36.0),
                 width=o.get('width', 16.0), coefficient=o.get('coefficient', 1.0),
                 phase=o.get('phase', 1), fill=o.get('fill', 'filled'), color=o.get('color'))
        elif kind == 'orbital_shapes':
            from cdxml_toolkit.scientific.orbital_lobes import draw_orbital_shapes
            draw_orbital_shapes(_ScientificCanvas(fig), o)
        elif kind == 'orbital_overlap':
            from cdxml_toolkit.scientific.orbital_lobes import draw_orbital_overlap
            draw_orbital_overlap(_ScientificCanvas(fig), o)
        elif kind == 'interaction':
            p1 = o.get('from') or o['p1']
            p2 = o.get('to') or o['p2']
            fig.add_interaction(
                p1, p2,
                style=o.get('style', 'dashed'),
                color=o.get('color', HOUSE_BLUE),
                label=o.get('label'),
                clip_margin=o.get('clip_margin', 3.5),
            )
        elif kind in ('conformer', 'chair', 'newman', 'haworth', 'fischer', 'norbornane', 'bicyclo_222', 'adamantane'):
            conf_spec = dict(o)
            if kind != 'conformer' and 'template' not in conf_spec:
                conf_spec['template'] = kind
            fig.add_conformer(conf_spec)
    text = fig.to_cdxml()
    if circled:
        # Kekule rings of these molecules are redrawn with circles (a depiction: see cdxml_compose).
        from cdxml_toolkit.cdxml_compose import add_ring_circles
        text = add_ring_circles(text, fragment_ids=[str(f) for f in circled])['cdxml']
    if style not in (None, 'acs1996'):
        from cdxml_toolkit.chemdraw.style_presets import apply_style_preset
        text = apply_style_preset(text, style, rescale=True)
    if output_path is not None:
        Path(output_path).write_text(text, encoding='utf-8')
        return Path(output_path)
    return text
