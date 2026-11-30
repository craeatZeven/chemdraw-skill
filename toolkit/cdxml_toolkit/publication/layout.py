"""Measured page layout and native editable compound groups."""
from collections import Counter
from copy import deepcopy
from pathlib import Path
import math
import re
from xml.etree import ElementTree as ET
from PIL import ImageFont
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdFMCS
from ..chemistry_semantics import inventory_keys, read_molecules, semantic_key, document_inventory
from ..mcp_runtime.figure_tools import compose_chemical_figure, _move
from ..text_formatting import _ELEMENTS, is_formula_label, subscript_matches
from .data import field_text, write_json


def style_settings(spec):
    # 10 pt is the ACS 1996 label and caption size: a panel that runs out of room grows or
    # paginates, it never shrinks the type.
    style = {'width_mm':180, 'height_mm':240, 'font_size':10, 'bond_length':14.4,
             'font':'Arial', **spec.get('style',{})}
    if not 60 <= float(style['width_mm']) <= 400 or not 60 <= float(style['height_mm']) <= 650:
        raise ValueError('Figure width/height must be 60..400 / 60..650 mm')
    if not 6 <= float(style['font_size']) <= 24 or not 10 <= float(style['bond_length']) <= 40:
        raise ValueError('Use 6..24 pt text and 10..40 pt bonds')
    return style


def font_for(style, size=None, bold=False):
    size = size or style['font_size']
    name = style.get('font','Arial')
    plain = (name+'.ttf', name.lower()+'.ttf', 'LiberationSans-Regular.ttf', 'DejaVuSans.ttf')
    heavy = (name+' Bold.ttf', name.lower()+'bd.ttf', name+'-Bold.ttf', 'LiberationSans-Bold.ttf', 'DejaVuSans-Bold.ttf')
    for candidate in (heavy + plain if bold else plain):
        try:
            return ImageFont.truetype(candidate, round(float(size)*8))
        except OSError:
            pass
    return ImageFont.load_default()


def text_width(value, style, size=None, bold=False):
    font = font_for(style,size,bold)
    return max((font.getlength(line)/8 for line in str(value).splitlines()), default=0)


def wrap(value, width, style):
    lines=[]
    for paragraph in str(value).split('\n'):
        line=''
        for char in paragraph:
            if line and text_width(line+char,style)>width:
                lines.append(line.rstrip()); line=''
            line+=char
        lines.append(line)
    return '\n'.join(lines)


def fragment_mol(fragment):
    molecules=read_molecules('<CDXML><page>'+ET.tostring(fragment,encoding='unicode')+'</page></CDXML>')
    mol=molecules[0]
    for other in molecules[1:]: mol=Chem.CombineMols(mol,other)
    return mol


def node_text(node):
    return ''.join(s.text or '' for s in node.iter('s')) if node is not None else ''


def _kabsch_align_2d(pts, match_indices, ref_pts, allow_reflection=True):
    """Exact closed-form 2D Kabsch alignment of ``pts`` so ``pts[match_indices]`` lands on ``ref_pts``.

    Pivots strictly on the matched core centroids (never the whole-molecule centroid), solves the
    exact optimal rotation angle in closed form, and optionally checks reflection (det = -1) so a
    mirrored RDKit depiction aligns to the reference orientation.
    Returns ``(aligned_pts, reflected, rmsd)``.
    """
    m = len(match_indices)
    if m < 2 or m != len(ref_pts):
        return list(pts), False, 0.0
    mx = sum(pts[i][0] for i in match_indices) / m
    my = sum(pts[i][1] for i in match_indices) / m
    rx = sum(p[0] for p in ref_pts) / m
    ry = sum(p[1] for p in ref_pts) / m
    centered_src = [(pts[i][0] - mx, pts[i][1] - my) for i in match_indices]
    centered_ref = [(p[0] - rx, p[1] - ry) for p in ref_pts]

    best = None
    for reflect in ((False, True) if allow_reflection else (False,)):
        eff = [(-px, py) if reflect else (px, py) for px, py in centered_src]
        dot_sum = sum(px * qx + py * qy for (px, py), (qx, qy) in zip(eff, centered_ref))
        cross_sum = sum(px * qy - py * qx for (px, py), (qx, qy) in zip(eff, centered_ref))
        theta = math.atan2(cross_sum, dot_sum)
        c, s = math.cos(theta), math.sin(theta)
        moved = []
        for x, y in pts:
            dx = -(x - mx) if reflect else (x - mx)
            dy = y - my
            moved.append((dx * c - dy * s + rx, dx * s + dy * c + ry))
        sq = sum(
            (moved[match_indices[k]][0] - ref_pts[k][0]) ** 2
            + (moved[match_indices[k]][1] - ref_pts[k][1]) ** 2
            for k in range(m)
        )
        rmsd = math.sqrt(sq / m)
        if best is None or rmsd < best[2] - 1e-6:
            best = (moved, reflect, rmsd)
    return best


def _find_contractable_groups(mol, named=None, abbr_groups=None, protected_atoms=None):
    """Identify non-overlapping terminal substituent groups that will be contracted to labels.

    Returns a list of dicts ``{'atoms': tuple[int, ...], 'outside': int, 'left_label': str, 'right_label': str}``.
    """
    groups = []
    used = set(protected_atoms or ())
    if named and named.get('atoms'):
        atoms = tuple(named['atoms'])
        if not (set(atoms) & used):
            used |= set(atoms)
            groups.append({
                'atoms': atoms,
                'outside': named['outside'],
                'left_label': named['label'],
                'right_label': named['label'],
            })
    if abbr_groups:
        from .house_styles import group_name, resolve_abbreviation
        resolved_abbr = {}
        for g in abbr_groups:
            key = group_name(str(g))
            if key not in resolved_abbr:
                spec_def = resolve_abbreviation(str(g))
                if spec_def is not None:
                    resolved_abbr[key] = spec_def
        if resolved_abbr:
            order = sorted(resolved_abbr, key=lambda g: -Chem.MolFromSmarts(resolved_abbr[g][0]).GetNumAtoms())
            for gname in order:
                smarts, _exp, left_lbl, right_lbl = resolved_abbr[gname]
                pat = Chem.MolFromSmarts(smarts)
                if pat is None:
                    continue
                for match in mol.GetSubstructMatches(pat):
                    gset = set(match)
                    if gset & used:
                        continue
                    ext = [(a, nb.GetIdx()) for a in match for nb in mol.GetAtomWithIdx(a).GetNeighbors()
                           if nb.GetIdx() not in gset]
                    if len(ext) != 1 or ext[0][0] != match[0]:
                        continue
                    used |= gset
                    groups.append({
                        'atoms': tuple(match),
                        'outside': ext[0][1],
                        'left_label': left_lbl,
                        'right_label': right_lbl,
                    })
    return groups


def _skeletonize_for_depiction(mol, contracted_groups):
    """Replace each contracted substituent's tail atoms with its single attachment stub atom.

    Depicting and aligning the skeleton prevents bulky groups (Ph, OTMS, Boc, C7H15) from
    folding onto crowded cores (e.g. 4-membered beta-lactams) before contraction.
    Returns ``(skel_mol, orig_to_skel, skel_to_orig)``.
    """
    tail_atoms = set()
    root_atoms = set()
    for grp in contracted_groups:
        if len(grp['atoms']) > 1:
            root_atoms.add(grp['atoms'][0])
            tail_atoms.update(grp['atoms'][1:])
    if not tail_atoms:
        identity = {i: i for i in range(mol.GetNumAtoms())}
        return Chem.Mol(mol), identity, identity

    rw = Chem.RWMol(mol)
    stub_label_lens = {
        grp['atoms'][0]: max(len(grp['left_label']), len(grp['right_label']))
        for grp in contracted_groups
        if len(grp['atoms']) > 1
    }
    stub_label_texts = {
        grp['atoms'][0]: str(grp['left_label'])
        for grp in contracted_groups
        if len(grp['atoms']) > 1
    }
    for root in root_atoms:
        a = rw.GetAtomWithIdx(root)
        a.SetIsAromatic(False)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        if a.GetAtomicNum() == 6:
            a.SetFormalCharge(0)
            a.SetNoImplicit(False)
            a.SetNumExplicitHs(0)
        a.SetIntProp('_cdx_stub_len', stub_label_lens.get(root, 2))
        if root in stub_label_texts:
            a.SetProp('_cdx_stub_text', stub_label_texts[root])
    # Remove tail atoms in descending index order while tracking original indices.
    kept_orig = [i for i in range(mol.GetNumAtoms()) if i not in tail_atoms]
    for idx in sorted(tail_atoms, reverse=True):
        rw.RemoveAtom(idx)
    skel = rw.GetMol()
    try:
        Chem.SanitizeMol(skel)
    except Exception:
        identity = {i: i for i in range(mol.GetNumAtoms())}
        return Chem.Mol(mol), identity, identity
    orig_to_skel = {orig: new for new, orig in enumerate(kept_orig)}
    skel_to_orig = {new: orig for new, orig in enumerate(kept_orig)}
    return skel, orig_to_skel, skel_to_orig


def molecule_coordinates(mol, bond_length, reference=None, any_bond_order=False):
    base_mol = Chem.Mol(mol)
    scale = float(bond_length) / 1.5

    def _to_points(m):
        conf = m.GetConformer()
        return [(conf.GetAtomPosition(i).x * scale, -conf.GetAtomPosition(i).y * scale) for i in range(m.GetNumAtoms())]

    def _evaluate_mapping(cand_mol, rmatch, mm):
        pairs = list(zip(rmatch, mm))
        rset, mset = set(rmatch), set(mm)
        # Lock a 1-bond single-bond exit vector across a matched boundary atom (e.g. amide NH -> CH2/Alk).
        for ri, mi in list(pairs):
            if cand_mol.GetAtomWithIdx(mi).GetDegree() < 2 or reference.GetAtomWithIdx(ri).GetDegree() < 2:
                continue
            rb = [
                nb.GetIdx() for nb in reference.GetAtomWithIdx(ri).GetNeighbors()
                if nb.GetIdx() not in rset and nb.GetAtomicNum() > 1
                and reference.GetBondBetweenAtoms(ri, nb.GetIdx()).GetBondType() == Chem.BondType.SINGLE
            ]
            mb = [
                nb.GetIdx() for nb in cand_mol.GetAtomWithIdx(mi).GetNeighbors()
                if nb.GetIdx() not in mset and nb.GetAtomicNum() > 1
                and cand_mol.GetBondBetweenAtoms(mi, nb.GetIdx()).GetBondType() == Chem.BondType.SINGLE
            ]
            if len(rb) == 1 and len(mb) == 1:
                pairs.append((rb[0], mb[0]))
                rset.add(rb[0])
                mset.add(mb[0])
        rdDepictor.GenerateDepictionMatching2DStructure(cand_mol, reference, atomMap=pairs)
        xy = _to_points(cand_mol)
        warning = None
        folded = 0
        # Aligning to a reference can fold two atoms onto one point when the common core is small:
        # a biaryl matched by one ring puts the second ring on top of the first. Independent
        # depiction is honest about the shape, so fall back to it rather than drawing a knot.
        floor = 0.35 * float(bond_length)
        bonded = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                  for b in cand_mol.GetBonds()}
        n = len(xy)
        closest = min([math.hypot(xy[i][0] - xy[j][0], xy[i][1] - xy[j][1])
                       for i in range(n) for j in range(i + 1, n) if (i, j) not in bonded] or [floor])
        if closest < floor:
            folded = 1
            # Independent depiction, then exact 2D Kabsch alignment (allowing reflection) onto the
            # reference's matched core atoms so orientation stays locked without folding atoms.
            _depict_2d_best(cand_mol)
            xy = _to_points(cand_mol)
            here, there = list(mm), list(rmatch)
            if len(here) >= 2 and len(here) == len(there):
                # Lock rigid central core ring system first so a flexible pendant ring (e.g. rotatable
                # N-Ar 6-ring) never outvotes the central scaffold (e.g. 4-ring beta-lactam) in Kabsch fit.
                ring_pairs = [(h, t) for h, t in zip(here, there) if cand_mol.GetAtomWithIdx(h).IsInRing()]
                if len(ring_pairs) >= 3:
                    rp_map = dict(ring_pairs)
                    h_ring_set = set(rp_map)
                    here_set = set(here)
                    # Group matched ring atoms into ring-bonded connected components (fused/spiro systems)
                    ring_adj = {h: [] for h in h_ring_set}
                    for b in cand_mol.GetBonds():
                        if b.IsInRing():
                            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                            if u in h_ring_set and v in h_ring_set:
                                ring_adj[u].append(v)
                                ring_adj[v].append(u)
                    comps = []
                    seen_r = set()
                    for h in h_ring_set:
                        if h in seen_r:
                            continue
                        comp = []
                        st = [h]
                        seen_r.add(h)
                        while st:
                            cur = st.pop()
                            comp.append(cur)
                            for nb in ring_adj[cur]:
                                if nb not in seen_r:
                                    seen_r.add(nb)
                                    st.append(nb)
                        comps.append(comp)
                    if len(comps) > 1:
                        # Score each ring system by matched exocyclic attachments (central scaffold has many;
                        # pendant aryl ring has only 1), breaking ties by heteroatoms + ring size.
                        def _comp_score(comp):
                            cset = set(comp)
                            exo_matched = sum(
                                1 for idx in comp
                                for nb in cand_mol.GetAtomWithIdx(idx).GetNeighbors()
                                if nb.GetIdx() not in cset and nb.GetIdx() in here_set
                            )
                            hets = sum(1 for idx in comp if cand_mol.GetAtomWithIdx(idx).GetAtomicNum() != 6)
                            return (exo_matched, hets, len(comp))
                        best_comp = set(max(comps, key=_comp_score))
                        core_pairs = [(h, t) for h, t in ring_pairs if h in best_comp]
                        # Also include rigid double-bonded exocyclic atoms (e.g. C=O) directly attached to core
                        for h, t in zip(here, there):
                            if h in best_comp:
                                continue
                            for nb in cand_mol.GetAtomWithIdx(h).GetNeighbors():
                                if nb.GetIdx() in best_comp:
                                    bo = cand_mol.GetBondBetweenAtoms(h, nb.GetIdx())
                                    if bo is not None and bo.GetBondType() != Chem.BondType.SINGLE:
                                        core_pairs.append((h, t))
                                        break
                        fit_here, fit_there = [p[0] for p in core_pairs], [p[1] for p in core_pairs]
                    else:
                        # If the single matched ring is only a terminal 1-exo-bond ring (e.g. cyclohexane on an
                        # acyclic backbone), fit the entire matched core so the acyclic chain orientation is preserved.
                        c0 = set(comps[0])
                        c0_exo = sum(
                            1 for idx in c0
                            for nb in cand_mol.GetAtomWithIdx(idx).GetNeighbors()
                            if nb.GetIdx() not in c0 and nb.GetIdx() in here_set
                        )
                        if c0_exo <= 1 and len(here) > len(ring_pairs) + 2:
                            fit_here, fit_there = here, there
                        else:
                            fit_here, fit_there = [p[0] for p in ring_pairs], [p[1] for p in ring_pairs]
                else:
                    fit_here, fit_there = here, there
                rconf = reference.GetConformer()
                rpts = [(rconf.GetAtomPosition(k).x * scale, -rconf.GetAtomPosition(k).y * scale) for k in fit_there]
                xy, reflected, _rmsd = _kabsch_align_2d(xy, fit_here, rpts, allow_reflection=True)
                conf = cand_mol.GetConformer()
                for idx, (px, py) in enumerate(xy):
                    conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
                if reflected:
                    Chem.WedgeMolBonds(cand_mol, conf)
            warning = f'Alignment folded two atoms {closest:.1f} pt apart; depicted independently and turned onto the core'
        xy = _regularize_fused_4_5_rings(cand_mol, xy, float(bond_length), scale=scale)
        xy = _resolve_2d_rotatable_clashes(cand_mol, xy, float(bond_length))
        xy = _resolve_2d_geminal_and_pendant_clashes(cand_mol, xy, float(bond_length), scale=scale)
        xy = _resolve_2d_pendant_zigzags(cand_mol, xy, float(bond_length))
        xy = _resolve_2d_crowded_terminal_leaves(cand_mol, xy, float(bond_length))
        xy = _regularize_acyclic_quaternary_and_y_hubs(cand_mol, xy, float(bond_length), scale=scale)
        conf = cand_mol.GetConformer()
        for idx, (px, py) in enumerate(xy):
            conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
        min_d = min([math.hypot(xy[i][0] - xy[j][0], xy[i][1] - xy[j][1])
                     for i in range(n) for j in range(i + 1, n) if (i, j) not in bonded] or [float(bond_length) * 2])
        clash_pen = 0.0 if min_d >= 0.85 * float(bond_length) else (0.85 * float(bond_length) - min_d) * 100.0
        unmatched = [i for i in range(n) if i not in mset]
        mean_unmatched_y = (sum(xy[i][1] for i in unmatched) / len(unmatched)) if unmatched else 0.0
        # When matching a vertical pendant aryl/heteroaryl ring hanging straight down from an acyclic hub,
        # prefer the symmetric ring mapping that puts ortho substituents on the RIGHT (away from left alkyl/Me)
        # so an entire scope keeps consistent ortho-right placement.
        ortho_left_pen = 0.0
        for h_i in mset:
            ah = cand_mol.GetAtomWithIdx(h_i)
            if ah.IsInRing():
                continue
            for nb_a in ah.GetNeighbors():
                r_i = nb_a.GetIdx()
                if not nb_a.IsInRing():
                    continue
                if xy[r_i][1] > xy[h_i][1] + 0.5 * float(bond_length) and abs(xy[r_i][0] - xy[h_i][0]) < 0.45 * float(bond_length):
                    for ortho_a in nb_a.GetNeighbors():
                        oi = ortho_a.GetIdx()
                        if oi == h_i:
                            continue
                        for exo_a in ortho_a.GetNeighbors():
                            ei = exo_a.GetIdx()
                            if ei != r_i and not exo_a.IsInRing():
                                if xy[ei][0] < xy[r_i][0] - 0.25 * float(bond_length):
                                    ortho_left_pen += 1.0
        return (folded, clash_pen, ortho_left_pen, mean_unmatched_y), cand_mol, xy, warning

    if reference is not None:
        mcs_kw = {'timeout': 3, 'ringMatchesRingOnly': True, 'completeRingsOnly': True}
        if any_bond_order:
            mcs_kw['bondCompare'] = rdFMCS.BondCompare.CompareAny
        mcs = rdFMCS.FindMCS([reference, base_mol], **mcs_kw)
        if mcs.canceled or mcs.numAtoms < 3:
            _depict_2d_best(base_mol)
            xy = _orient_canonical_pose(base_mol, _to_points(base_mol), scale)
            xy = _regularize_fused_4_5_rings(base_mol, xy, float(bond_length), scale=scale)
            xy = _resolve_2d_rotatable_clashes(base_mol, xy, float(bond_length))
            xy = _resolve_2d_geminal_and_pendant_clashes(base_mol, xy, float(bond_length), scale=scale)
            xy = _resolve_2d_pendant_zigzags(base_mol, xy, float(bond_length))
            xy = _resolve_2d_crowded_terminal_leaves(base_mol, xy, float(bond_length))
            xy = _regularize_acyclic_quaternary_and_y_hubs(base_mol, xy, float(bond_length), scale=scale)
            conf = base_mol.GetConformer()
            for idx, (px, py) in enumerate(xy):
                conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
            return base_mol, xy, 'No usable common core; independently depicted'
        query = Chem.MolFromSmarts(mcs.smartsString)
        rmatch = reference.GetSubstructMatch(query)
        mmatches = list(base_mol.GetSubstructMatches(query, uniquify=False))[:16]
        best = None
        for mm in mmatches:
            sc, cand_mol, cand_xy, cand_warn = _evaluate_mapping(Chem.Mol(base_mol), rmatch, mm)
            if best is None or sc < best[0]:
                best = (sc, cand_mol, cand_xy, cand_warn)
        _, mol, xy, warning = best
        return mol, xy, warning

    _depict_2d_best(base_mol)
    xy = _orient_canonical_pose(base_mol, _to_points(base_mol), scale)
    xy = _regularize_fused_4_5_rings(base_mol, xy, float(bond_length), scale=scale)
    xy = _resolve_2d_rotatable_clashes(base_mol, xy, float(bond_length))
    xy = _resolve_2d_geminal_and_pendant_clashes(base_mol, xy, float(bond_length), scale=scale)
    xy = _resolve_2d_pendant_zigzags(base_mol, xy, float(bond_length))
    xy = _resolve_2d_crowded_terminal_leaves(base_mol, xy, float(bond_length))
    xy = _regularize_acyclic_quaternary_and_y_hubs(base_mol, xy, float(bond_length), scale=scale)
    conf = base_mol.GetConformer()
    for idx, (px, py) in enumerate(xy):
        conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
    return base_mol, xy, None


def _depict_2d_best(mol):
    """Run RDKit Compute2DCoords; if atoms crowd (< 0.90 bond lengths), also test Schrödinger CoordGen
    and keep whichever gives wider minimum non-bonded clearance."""
    def _clearance(m):
        if not m.GetNumConformers():
            return 0.0
        conf = m.GetConformer()
        n = m.GetNumAtoms()
        if n < 3:
            return 2.0
        bonded = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                  for b in m.GetBonds()}
        pts = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(n)]
        blens = [math.hypot(pts[u][0] - pts[v][0], pts[u][1] - pts[v][1]) for u, v in bonded]
        avg = (sum(blens) / len(blens)) if blens else 1.5
        if avg < 1e-6:
            return 0.0
        return min(
            (math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1]) / avg
             for i in range(n) for j in range(i + 1, n) if (i, j) not in bonded),
            default=2.0,
        )

    rdDepictor.Compute2DCoords(mol)
    c1 = _clearance(mol)
    if c1 >= 0.90:
        return
    try:
        from rdkit.Chem import rdCoordGen
    except Exception:
        return
    alt = Chem.Mol(mol)
    try:
        rdCoordGen.AddCoords(alt)
    except Exception:
        return
    c2 = _clearance(alt)
    if c2 > c1 + 0.04:
        conf_alt = alt.GetConformer()
        # Normalize CoordGen bond length to ~1.5 (RDKit standard) so downstream scale matches.
        n = alt.GetNumAtoms()
        pts = [(conf_alt.GetAtomPosition(i).x, conf_alt.GetAtomPosition(i).y) for i in range(n)]
        blens = [math.hypot(pts[b.GetBeginAtomIdx()][0] - pts[b.GetEndAtomIdx()][0],
                            pts[b.GetBeginAtomIdx()][1] - pts[b.GetEndAtomIdx()][1]) for b in alt.GetBonds()]
        avg = (sum(blens) / len(blens)) if blens else 1.5
        ratio = 1.5 / avg if avg > 1e-6 else 1.0
        conf = mol.GetConformer()
        for i, (px, py) in enumerate(pts):
            conf.SetAtomPosition(i, (px * ratio, py * ratio, 0.0))
        Chem.WedgeMolBonds(mol, conf)


def _orient_canonical_pose(mol, xy, scale):
    """Apply canonical organic-chemistry 2D posing on independent depictions:
    - 4-membered rings (beta-lactams, lactones, cyclobutanes): snap edges horizontal/vertical;
      for lactams/lactones C2(=O)-N1/O1, place C2=O top-right and N1/O1 bottom-right (chirality-preserving).
    - Simple acyclic carbonyls (0 rings, single C=O ketone/aldehyde/acylsilane): point C=O straight up (V-shape).
    """
    pts = list(xy)
    if len(pts) < 3:
        return pts
    cx = sum(p[0] for p in pts) / len(pts)
    cy = sum(p[1] for p in pts) / len(pts)

    def _rot(points, deg):
        if abs(deg) < 1e-6:
            return points
        rad = math.radians(deg)
        c, s = math.cos(rad), math.sin(rad)
        return [((x - cx) * c - (y - cy) * s + cx, (x - cx) * s + (y - cy) * c + cy) for x, y in points]

    ring_info = mol.GetRingInfo()
    four_rings = [r for r in ring_info.AtomRings() if len(r) == 4]
    if four_rings:
        chosen = four_rings[0]
        chosen_co = None
        chosen_het = None
        for ring in four_rings:
            rset = set(ring)
            for idx in ring:
                a = mol.GetAtomWithIdx(idx)
                if a.GetAtomicNum() != 6:
                    continue
                for b in a.GetBonds():
                    if b.GetBondType() == Chem.BondType.DOUBLE:
                        nb = b.GetOtherAtom(a)
                        if nb.GetAtomicNum() == 8 and nb.GetIdx() not in rset:
                            chosen = ring
                            chosen_co = (idx, nb.GetIdx())
                            # Check for ring heteroatom (N or O) adjacent to C2 (beta-lactam / beta-lactone)
                            for rb in a.GetBonds():
                                rnb = rb.GetOtherAtom(a)
                                if rnb.GetIdx() in rset and rnb.GetAtomicNum() in (7, 8):
                                    chosen_het = rnb.GetIdx()
                                    break
                            break
                if chosen_co is not None:
                    break
            if chosen_co is not None:
                break
        u, v = chosen[0], chosen[1]
        ang = math.degrees(math.atan2(pts[v][1] - pts[u][1], pts[v][0] - pts[u][0]))
        snap = (-ang) % 90.0
        if snap > 45.0:
            snap -= 90.0
        pts = _rot(pts, snap)
        if chosen_co is not None:
            c_idx, o_idx = chosen_co
            if chosen_het is not None:
                # Standard beta-lactam/lactone convention: N1/O1 is clockwise from C2 around ring center
                # (so when C2=O is top-right, N1/O1 sits at bottom-right, C3 top-left, C4 bottom-left).
                rcx = sum(pts[i][0] for i in chosen) / 4.0
                rcy = sum(pts[i][1] for i in chosen) / 4.0
                cross = ((pts[c_idx][0] - rcx) * (pts[chosen_het][1] - rcy)
                         - (pts[c_idx][1] - rcy) * (pts[chosen_het][0] - rcx))
                if cross < 0:
                    pts = [(2.0 * cx - x, y) for x, y in pts]
                    conf = mol.GetConformer()
                    for idx, (px, py) in enumerate(pts):
                        conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
                    Chem.WedgeMolBonds(mol, conf)
            best_pts = pts
            best_score = -1e18
            for k in (0.0, 90.0, 180.0, 270.0):
                cand = _rot(pts, k)
                rcx = sum(cand[i][0] for i in chosen) / 4.0
                rcy = sum(cand[i][1] for i in chosen) / 4.0
                ox, oy = cand[o_idx]
                ccx, ccy = cand[c_idx]
                score = (ox - rcx) - 1.5 * (oy - rcy) + 0.5 * ((ccx - rcx) - (ccy - rcy))
                if score > best_score:
                    best_score = score
                    best_pts = cand
            pts = best_pts
        return pts

    # Acyclic chiral quaternary sp3 center bonded to an aryl/heteroaryl ring and polar/carbonyl groups
    # (e.g. Ar-C*(Me)(CO2R)(CN)): pose the primary ring straight DOWN (+90 deg) with ortho groups on RIGHT
    # so the quaternary tetrahedral projection sits cleanly at the top.
    if ring_info.NumRings() >= 1:
        n_at = mol.GetNumAtoms()
        adj_q = [[] for _ in range(n_at)]
        for b in mol.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj_q[u].append(v)
            adj_q[v].append(u)

        def _comp_q(start, blocked):
            seen = {start}
            st = [start]
            while st:
                cur = st.pop()
                for nb in adj_q[cur]:
                    if nb != blocked and nb not in seen:
                        seen.add(nb)
                        st.append(nb)
            return seen

        quat_hits = []
        for a in mol.GetAtoms():
            if (a.GetAtomicNum() != 6 or a.IsInRing() or a.GetDegree() != 4
                    or a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED):
                continue
            hub = a.GetIdx()
            if not all((not b.IsInRing()) and b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds()):
                continue
            r_nbs = [nb for nb in adj_q[hub] if mol.GetAtomWithIdx(nb).IsInRing()]
            non_r = [nb for nb in adj_q[hub] if nb not in r_nbs]
            if not r_nbs or len(non_r) < 2:
                continue
            # Require at least one polar/carbonyl/heteroatom non-ring branch (exclude pure alkyl centers)
            has_polar = False
            for nb in non_r:
                nba = mol.GetAtomWithIdx(nb)
                stxt = nba.GetProp('_cdx_stub_text') if nba.HasProp('_cdx_stub_text') else ''
                if nba.GetAtomicNum() != 6 or stxt.startswith(('CO2', 'COO', 'CON', 'CN', 'NC', 'CF3', 'NO2', 'Ac', 'SO2')):
                    has_polar = True
                    break
                sub = _comp_q(nb, hub)
                if any(mol.GetAtomWithIdx(k).GetAtomicNum() != 6 for k in sub):
                    has_polar = True
                    break
            if not has_polar:
                continue
            # Pick the primary ring neighbor (most substituted / largest component) as the downward ring
            r_down = max(r_nbs, key=lambda r: (len(_comp_q(r, hub)), mol.GetAtomWithIdx(r).GetDegree()))
            quat_hits.append((hub, r_down))
        if len(quat_hits) == 1:
            hub, r_down = quat_hits[0]
            hx, hy = pts[hub]
            rx, ry = pts[r_down]
            cur_a = math.atan2(ry - hy, rx - hx)
            delta = math.pi / 2.0 - cur_a
            ca, sa = math.cos(delta), math.sin(delta)
            pts = [(hx + (px - hx) * ca - (py - hy) * sa, hy + (px - hx) * sa + (py - hy) * ca) for px, py in pts]
            # Place ortho substituents of an achiral downward ring consistently on the RIGHT
            r_comp = _comp_q(r_down, hub)
            if all(mol.GetAtomWithIdx(k).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for k in r_comp):
                ortho_dxs = []
                for nb_r in adj_q[r_down]:
                    if nb_r == hub:
                        continue
                    for exo in adj_q[nb_r]:
                        if exo != r_down and not mol.GetAtomWithIdx(exo).IsInRing():
                            ortho_dxs.append(pts[exo][0] - hx)
                if ortho_dxs and all(dx < -0.25 * (1.5 * scale) for dx in ortho_dxs):
                    for k in r_comp:
                        pts[k] = (2.0 * hx - pts[k][0], pts[k][1])
            return pts

    # Acyclic single C=O carbonyl (ketone / aldehyde / acylsilane): point C=O straight up (V-shape),
    # and for achiral R-C(=O)-X (carbon + heteroatom/silyl), place carbon on the left and heteroatom on the right.
    if ring_info.NumRings() == 0:
        carbonyls = []
        imines = []
        for b in mol.GetBonds():
            if b.GetBondType() != Chem.BondType.DOUBLE:
                continue
            a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
            if a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 8 and a1.GetDegree() == 3:
                carbonyls.append((a1.GetIdx(), a2.GetIdx()))
            elif a2.GetAtomicNum() == 6 and a1.GetAtomicNum() == 8 and a2.GetDegree() == 3:
                carbonyls.append((a2.GetIdx(), a1.GetIdx()))
            elif a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 7 and a1.GetDegree() == 3:
                imines.append((a1.GetIdx(), a2.GetIdx()))
            elif a2.GetAtomicNum() == 6 and a1.GetAtomicNum() == 7 and a2.GetDegree() == 3:
                imines.append((a2.GetIdx(), a1.GetIdx()))
        if len(carbonyls) == 1:
            c_idx, o_idx = carbonyls[0]
            vx, vy = pts[o_idx][0] - pts[c_idx][0], pts[o_idx][1] - pts[c_idx][1]
            cur_ang = math.degrees(math.atan2(vy, vx))
            # Target angle is -90 deg (straight upward in y-down screen coordinates)
            turn = (-90.0 - cur_ang) % 360.0
            if turn > 180.0:
                turn -= 360.0
            pts = _rot(pts, turn)
            other_nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(c_idx).GetNeighbors() if nb.GetIdx() != o_idx]
            if len(other_nbs) == 2 and not any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms()):
                c_nbs = [k for k in other_nbs if mol.GetAtomWithIdx(k).GetAtomicNum() == 6]
                h_nbs = [k for k in other_nbs if mol.GetAtomWithIdx(k).GetAtomicNum() != 6]
                if len(c_nbs) == 1 and len(h_nbs) == 1 and pts[h_nbs[0]][0] < pts[c_nbs[0]][0]:
                    mcx = sum(p[0] for p in pts) / len(pts)
                    pts = [(2.0 * mcx - x, y) for x, y in pts]
        elif len(carbonyls) == 0 and len(imines) == 1:
            # Acyclic C=N imine: snap C=N horizontal (C on left, N on right).
            c_idx, n_idx = imines[0]
            vx, vy = pts[n_idx][0] - pts[c_idx][0], pts[n_idx][1] - pts[c_idx][1]
            cur_ang = math.degrees(math.atan2(vy, vx))
            turn = (0.0 - cur_ang) % 360.0
            if turn > 180.0:
                turn -= 360.0
            pts = _rot(pts, turn)
        elif len(carbonyls) == 0 and len(imines) == 0:
            # Compact acyclic sp3 Y-hub (e.g. Me-CH(CO2Et)(CN)): pose as a clean upright 120-deg Y
            # with hydrocarbon/Me up-left (-150 deg), carbonyl/ester up-right (-30 deg, forward reading),
            # and remaining polar/nitrile straight down (+90 deg).
            sp3_hubs = [
                a.GetIdx() for a in mol.GetAtoms()
                if a.GetAtomicNum() == 6 and a.GetDegree() == 3
                and all(b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds())
            ]
            if len(sp3_hubs) == 1 and mol.GetNumAtoms() <= 6:
                hub = sp3_hubs[0]
                nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(hub).GetNeighbors()]
                def _y_is_carb(idx):
                    at = mol.GetAtomWithIdx(idx)
                    stxt = at.GetProp('_cdx_stub_text') if at.HasProp('_cdx_stub_text') else ''
                    return stxt.startswith(('CO2', 'COO', 'CON', 'Ac', 'COMe', 'Bz', 'Piv', 'Boc', 'Cbz', 'CHO'))
                def _y_is_hc(idx):
                    at = mol.GetAtomWithIdx(idx)
                    stxt = at.GetProp('_cdx_stub_text') if at.HasProp('_cdx_stub_text') else ''
                    return at.GetAtomicNum() == 6 and (not stxt or stxt in ('Me', 'Et', 'iPr', 'tBu', 'Ph', 'Bn', 'nBu'))
                def _y_rank(idx):
                    at = mol.GetAtomWithIdx(idx)
                    slen = int(at.GetIntProp('_cdx_stub_len')) if at.HasProp('_cdx_stub_len') else 0
                    return (1 if _y_is_carb(idx) else 0, 0 if _y_is_hc(idx) else 1, slen)
                if any(not _y_is_hc(k) for k in nbs) and all(mol.GetAtomWithIdx(k).GetDegree() == 1 for k in nbs):
                    rem = list(nbs)
                    ur = max(rem, key=_y_rank)
                    rem.remove(ur)
                    ul = min(rem, key=_y_rank)
                    rem.remove(ul)
                    dn = rem[0]
                    hx, hy = pts[hub]
                    bl_y = sum(math.hypot(pts[k][0] - hx, pts[k][1] - hy) for k in nbs) / 3.0 or (1.5 * scale)
                    pts[ul] = (hx + bl_y * math.cos(math.radians(-150.0)), hy + bl_y * math.sin(math.radians(-150.0)))
                    pts[ur] = (hx + bl_y * math.cos(math.radians(-30.0)), hy + bl_y * math.sin(math.radians(-30.0)))
                    pts[dn] = (hx + bl_y * math.cos(math.radians(90.0)), hy + bl_y * math.sin(math.radians(90.0)))
    return pts


def _regularize_fused_4_5_rings(mol, xy, bond_length, scale=None):
    """Snap any 5-membered ring fused along one edge to a 4-membered ring (e.g. [3.2.0] beta-lactam/pyrrolidine
    and carbapenem scaffolds like 3an and Thienamycin) into a true symmetric regular pentagon (108-deg angles)
    with exocyclic substituents rotated cleanly onto exterior bisectors, matching ChemDraw Clean Up Structure."""
    ring_info = mol.GetRingInfo()
    rings = [list(r) for r in ring_info.AtomRings()]
    r4s = [r for r in rings if len(r) == 4]
    r5s = [r for r in rings if len(r) == 5]
    if not r4s or not r5s:
        return xy
    n = mol.GetNumAtoms()
    adj = [[] for _ in range(n)]
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[u].append(v)
        adj[v].append(u)
    pts = list(xy)
    changed = False

    def _subtree(root, blocked_set):
        seen = {root}
        stack = [root]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb in blocked_set or nb in seen:
                    continue
                seen.add(nb)
                stack.append(nb)
        return seen

    for r4 in r4s:
        s4 = set(r4)
        r4_cx = sum(pts[k][0] for k in r4) / 4.0
        r4_cy = sum(pts[k][1] for k in r4) / 4.0
        for r5 in r5s:
            s5 = set(r5)
            shared = list(s4 & s5)
            if len(shared) != 2 or mol.GetBondBetweenAtoms(shared[0], shared[1]) is None:
                continue
            u, v = shared[0], shared[1]
            pu, pv = pts[u], pts[v]
            edge_l = math.hypot(pv[0] - pu[0], pv[1] - pu[1])
            if edge_l < 1e-6:
                continue
            ex, ey = (pv[0] - pu[0]) / edge_l, (pv[1] - pu[1]) / edge_l
            nx, ny = -ey, ex
            mid_x, mid_y = (pu[0] + pv[0]) / 2.0, (pu[1] + pv[1]) / 2.0
            if (mid_x - r4_cx) * nx + (mid_y - r4_cy) * ny < 0:
                nx, ny = -nx, -ny
            others = [k for k in r5 if k not in shared]
            w1 = next((k for k in others if u in adj[k]), None)
            w2 = next((k for k in others if v in adj[k]), None)
            wm = next((k for k in others if k != w1 and k != w2), None)
            if w1 is None or w2 is None or wm is None:
                continue
            # Regular pentagon sharing edge (u, v): cos(72°)=0.309017, sin(72°)=0.951057, height=1.538842
            w1_new = (pu[0] - 0.309017 * edge_l * ex + 0.951057 * edge_l * nx,
                      pu[1] - 0.309017 * edge_l * ey + 0.951057 * edge_l * ny)
            w2_new = (pv[0] + 0.309017 * edge_l * ex + 0.951057 * edge_l * nx,
                      pv[1] + 0.309017 * edge_l * ey + 0.951057 * edge_l * ny)
            wm_new = (mid_x + 1.538842 * edge_l * nx,
                      mid_y + 1.538842 * edge_l * ny)
            old_pos = {w1: pts[w1], w2: pts[w2], wm: pts[wm]}
            new_pos = {w1: w1_new, w2: w2_new, wm: wm_new}
            r5_cx = (pu[0] + pv[0] + w1_new[0] + w2_new[0] + wm_new[0]) / 5.0
            r5_cy = (pu[1] + pv[1] + w1_new[1] + w2_new[1] + wm_new[1]) / 5.0
            core_set = s4 | s5
            for w_idx in (w1, w2, wm):
                wo = old_pos[w_idx]
                wn = new_pos[w_idx]
                dx_w, dy_w = wn[0] - wo[0], wn[1] - wo[1]
                exo = [nb for nb in adj[w_idx] if nb not in core_set]
                if len(exo) == 1:
                    nb = exo[0]
                    sub = _subtree(nb, core_set)
                    if not (sub & core_set):
                        cur_a = math.atan2(pts[nb][1] - wo[1], pts[nb][0] - wo[0])
                        des_a = math.atan2(wn[1] - r5_cy, wn[0] - r5_cx)
                        da = des_a - cur_a
                        ca, sa = math.cos(da), math.sin(da)
                        for k in sub:
                            rx, ry = pts[k][0] - wo[0], pts[k][1] - wo[1]
                            pts[k] = (wn[0] + rx * ca - ry * sa, wn[1] + rx * sa + ry * ca)
                elif len(exo) > 1:
                    for nb in exo:
                        sub = _subtree(nb, core_set)
                        if not (sub & core_set):
                            for k in sub:
                                pts[k] = (pts[k][0] + dx_w, pts[k][1] + dy_w)
                pts[w_idx] = wn
            changed = True
    if changed and mol.GetNumConformers():
        sc_f = scale if scale is not None else (bond_length / 1.5)
        conf = mol.GetConformer()
        for idx, (px, py) in enumerate(pts):
            conf.SetAtomPosition(idx, (px / sc_f, -py / sc_f, 0.0))
        Chem.WedgeMolBonds(mol, conf)
    return pts


def _regularize_acyclic_quaternary_and_y_hubs(mol, xy, bond_length, scale=None):
    """Snap acyclic quaternary sp3 hubs and tertiary Y-hubs sitting directly above a downward ring
    into ChemDraw Clean-Up-Structure tetrahedral / trigonal geometry:
    - Quaternary hub (degree 4, chiral or polar-functionalized):
      downward ring stays at +90 deg; hydrocarbon/R' snaps to -150 deg (120-deg in-plane V-backbone);
      carbonyl/ester/amide snaps to -68 deg (up-right exterior); remaining polar/CN snaps to -5 deg (right exterior).
      Explicit C(=O)-X carbonyls place =O up-left (-128 deg) and -X up-right (-8 deg) above CN.
    - Tertiary achiral Y-hub (degree 3, e.g. decarboxylated by-product Me-CH(CN)-Ar):
      downward ring stays at +90 deg; hydrocarbon snaps to -150 deg; polar/CN snaps to -30 deg (clean 120-deg Y).
    """
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    ring_info = mol.GetRingInfo()
    if ring_info.NumRings() == 0:
        return xy
    adj = [[] for _ in range(n)]
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[u].append(v)
        adj[v].append(u)
    pts = list(xy)
    bl = float(bond_length)
    changed = False

    def _subtree(root, blocked):
        seen = {root}
        stack = [root]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb == blocked or nb in seen:
                    continue
                seen.add(nb)
                stack.append(nb)
        return seen

    def _rotate_branch(hub, nb, sub, target_rad):
        hx, hy = pts[hub]
        nx, ny = pts[nb]
        cur_len = math.hypot(nx - hx, ny - hy)
        if cur_len < 1e-6:
            return
        cur_a = math.atan2(ny - hy, nx - hx)
        da = target_rad - cur_a
        ca, sa = math.cos(da), math.sin(da)
        for k in sub:
            rx, ry = pts[k][0] - hx, pts[k][1] - hy
            pts[k] = (hx + rx * ca - ry * sa, hy + rx * sa + ry * ca)
        # Normalize hub -> nb bond length if constrained alignment stretched or compressed it
        if abs(cur_len - bl) > 0.04 * bl:
            dx = (bl - cur_len) * math.cos(target_rad)
            dy = (bl - cur_len) * math.sin(target_rad)
            for k in sub:
                pts[k] = (pts[k][0] + dx, pts[k][1] + dy)

    def _reflect_across_ray(p0, p1, indices):
        dx, dy = p1[0] - p0[0], p1[1] - p0[1]
        d2 = dx * dx + dy * dy
        if d2 < 1e-6:
            return
        for k in indices:
            px, py = pts[k]
            t = ((px - p0[0]) * dx + (py - p0[1]) * dy) / d2
            qx, qy = p0[0] + t * dx, p0[1] + t * dy
            pts[k] = (2.0 * qx - px, 2.0 * qy - py)

    def _is_carbonyl_branch(nb):
        a = mol.GetAtomWithIdx(nb)
        stxt = a.GetProp('_cdx_stub_text') if a.HasProp('_cdx_stub_text') else ''
        if stxt.startswith(('CO2', 'COO', 'CON', 'Ac', 'COMe', 'Bz', 'Piv', 'Boc', 'Cbz', 'CHO')):
            return True
        if a.GetAtomicNum() == 6:
            for b in a.GetBonds():
                if b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetAtomicNum() == 8:
                    return True
        return False

    def _is_hydrocarbon_branch(nb, sub):
        a = mol.GetAtomWithIdx(nb)
        stxt = a.GetProp('_cdx_stub_text') if a.HasProp('_cdx_stub_text') else ''
        if stxt and stxt not in ('Me', 'Et', 'iPr', 'tBu', 'Ph', 'Bn', 'nBu'):
            return False
        return all(mol.GetAtomWithIdx(k).GetAtomicNum() == 6 for k in sub)

    def _branch_polarity_rank(nb, sub):
        a = mol.GetAtomWithIdx(nb)
        slen = int(a.GetIntProp('_cdx_stub_len')) if a.HasProp('_cdx_stub_len') else 0
        has_het = (not _is_hydrocarbon_branch(nb, sub))
        return (1 if _is_carbonyl_branch(nb) else 0, 1 if has_het else 0, slen, len(sub))

    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            continue
        deg = atom.GetDegree()
        if deg not in (3, 4):
            continue
        if not all((not b.IsInRing()) and b.GetBondType() == Chem.BondType.SINGLE for b in atom.GetBonds()):
            continue
        hub = atom.GetIdx()
        hx, hy = pts[hub]
        down_rings = [
            nb for nb in adj[hub]
            if mol.GetAtomWithIdx(nb).IsInRing()
            and pts[nb][1] > hy + 0.50 * bl
            and abs(pts[nb][0] - hx) < 0.45 * bl
        ]
        if len(down_rings) != 1:
            continue
        r_down = down_rings[0]
        r_ring_atoms = set()
        for r in ring_info.AtomRings():
            if r_down in r:
                r_ring_atoms.update(r)
        others = [nb for nb in adj[hub] if nb != r_down]
        subs = {nb: _subtree(nb, hub) for nb in others}
        # Require pairwise disjoint subtrees that do not re-enter the downward ring
        if any(subs[nb] & r_ring_atoms for nb in others):
            continue
        disjoint = True
        for i_o in range(len(others)):
            for j_o in range(i_o + 1, len(others)):
                if subs[others[i_o]] & subs[others[j_o]]:
                    disjoint = False
                    break
            if not disjoint:
                break
        if not disjoint:
            continue

        if deg == 4:
            # Skip achiral all-hydrocarbon centers (e.g. uncontracted tBu)
            is_chiral = (atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
            has_polar = any(not _is_hydrocarbon_branch(nb, subs[nb]) for nb in others)
            if not is_chiral and not has_polar:
                continue
            # Assign the 3 branches deterministically to (-150 deg up-left, -68 deg up-right, -5 deg right)
            rem = list(others)
            carb_cands = [nb for nb in rem if _is_carbonyl_branch(nb)]
            if carb_cands:
                ur = max(carb_cands, key=lambda nb: _branch_polarity_rank(nb, subs[nb]))
            else:
                ur = max(rem, key=lambda nb: _branch_polarity_rank(nb, subs[nb]))
            rem.remove(ur)
            hc_cands = [nb for nb in rem if _is_hydrocarbon_branch(nb, subs[nb])]
            if hc_cands:
                ul = min(hc_cands, key=lambda nb: (len(subs[nb]), nb))
            else:
                ul = min(rem, key=lambda nb: _branch_polarity_rank(nb, subs[nb]))
            rem.remove(ul)
            rt = rem[0]

            _rotate_branch(hub, ul, subs[ul], math.radians(-150.0))
            _rotate_branch(hub, ur, subs[ur], math.radians(-68.0))
            _rotate_branch(hub, rt, subs[rt], math.radians(-5.0))

            # For an explicit C(=O)-X carbonyl at -68 deg (e.g. CONHEt), place =O up-left (-128 deg)
            # and -X up-right (-8 deg) so the amide/ester tail extends cleanly into open space above CN.
            ur_atom = mol.GetAtomWithIdx(ur)
            if ur_atom.GetAtomicNum() == 6 and len(subs[ur]) > 1:
                o_dbl = next(
                    (nb for nb in adj[ur] if nb != hub and mol.GetAtomWithIdx(nb).GetAtomicNum() == 8
                     and mol.GetBondBetweenAtoms(ur, nb).GetBondType() == Chem.BondType.DOUBLE),
                    None,
                )
                if o_dbl is not None and pts[o_dbl][0] > pts[ur][0]:
                    _reflect_across_ray(pts[hub], pts[ur], subs[ur] - {ur})

            # For an acyclic multi-atom chain at -150 deg (e.g. allyl -CH2-CH=CH2), reflect outward if
            # its next atom bends back down-right toward the downward aryl ring.
            if len(subs[ul]) > 1 and not mol.GetAtomWithIdx(ul).IsInRing():
                next_ul = [nb for nb in adj[ul] if nb != hub]
                if len(next_ul) == 1:
                    k_next = next_ul[0]
                    if pts[k_next][0] > pts[ul][0] + 0.15 * bl and pts[k_next][1] > pts[ul][1]:
                        _reflect_across_ray(pts[hub], pts[ul], subs[ul] - {ul})

            # Keep achiral downward aryl ortho substituents consistently on the RIGHT (away from left R'/Ph)
            r_comp = _subtree(r_down, hub)
            if all(mol.GetAtomWithIdx(k).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for k in r_comp):
                ortho_dxs = []
                for nb_r in adj[r_down]:
                    if nb_r == hub:
                        continue
                    for exo in adj[nb_r]:
                        if exo != r_down and not mol.GetAtomWithIdx(exo).IsInRing():
                            ortho_dxs.append(pts[exo][0] - hx)
                if ortho_dxs and all(dx < -0.25 * bl for dx in ortho_dxs):
                    for k in r_comp:
                        pts[k] = (2.0 * hx - pts[k][0], pts[k][1])
            changed = True

        elif deg == 3:
            # Clean 120-deg symmetric Y-junction above a downward ring (e.g. Me at -150 deg, CN at -30 deg)
            a_nb, b_nb = others
            if _branch_polarity_rank(a_nb, subs[a_nb]) <= _branch_polarity_rank(b_nb, subs[b_nb]):
                ul, ur = a_nb, b_nb
            else:
                ul, ur = b_nb, a_nb
            _rotate_branch(hub, ul, subs[ul], math.radians(-150.0))
            _rotate_branch(hub, ur, subs[ur], math.radians(-30.0))
            changed = True

    if changed and mol.GetNumConformers():
        sc_f = scale if scale is not None else (bl / 1.5)
        conf = mol.GetConformer()
        for idx, (px, py) in enumerate(pts):
            conf.SetAtomPosition(idx, (px / sc_f, -py / sc_f, 0.0))
        Chem.WedgeMolBonds(mol, conf)
    return pts


def _tetrahedral_quaternary_bond_displays(full_mol, xy, bond_length):
    """Compute exact ChemDraw wedge + hash bond_displays for chiral acyclic quaternary sp3 centers
    posed in tetrahedral Clean-Up-Structure geometry (down +90 deg & up-left -150 deg in-plane;
    up-right ~-68 deg & right ~-5 deg carrying opposite wedge/hash stereo bonds verified by RDKit
    MolBlock roundtrip against full_mol's true CIP configuration)."""
    bl = float(bond_length)
    scale = bl / 1.5
    if full_mol is None or len(xy) != full_mol.GetNumAtoms():
        return {}
    chiral_map = dict(Chem.FindMolChiralCenters(full_mol, includeUnassigned=False))
    # Also include explicitly marked chiral generic quaternary centers (e.g. [*:2][C@]([*:3])([*:4])Ar)
    # whose symmetric dummy neighbors leave CIP unassigned but still depict tetrahedral wedge+hash stereo.
    generic_chiral = [
        a.GetIdx() for a in full_mol.GetAtoms()
        if a.GetIdx() not in chiral_map
        and a.GetAtomicNum() == 6 and not a.IsInRing() and a.GetDegree() == 4
        and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        and any(nb.GetAtomicNum() == 0 for nb in a.GetNeighbors())
    ]
    if not chiral_map and not generic_chiral:
        return {}

    def _ang_diff(a, b):
        return abs((a - b + 180.0) % 360.0 - 180.0)

    displays = {}
    targets = list(chiral_map.items()) + [(idx, None) for idx in generic_chiral]
    for hub, orig_cip in targets:
        atom = full_mol.GetAtomWithIdx(hub)
        if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 4:
            continue
        bonds = list(atom.GetBonds())
        if not all((not b.IsInRing()) and b.GetBondType() == Chem.BondType.SINGLE for b in bonds):
            continue
        hx, hy = xy[hub]
        slots = {'down': [], 'ul': [], 'ur': [], 'rt': []}
        for b in bonds:
            nb = b.GetOtherAtomIdx(hub)
            ang = math.degrees(math.atan2(xy[nb][1] - hy, xy[nb][0] - hx))
            if _ang_diff(ang, 90.0) <= 15.0 and full_mol.GetAtomWithIdx(nb).IsInRing():
                slots['down'].append((b, nb))
            elif _ang_diff(ang, -150.0) <= 18.0:
                slots['ul'].append((b, nb))
            elif _ang_diff(ang, -68.0) <= 18.0:
                slots['ur'].append((b, nb))
            elif _ang_diff(ang, -5.0) <= 18.0:
                slots['rt'].append((b, nb))
        if not all(len(v) == 1 for v in slots.values()):
            continue
        b_down, _ = slots['down'][0]
        b_ul, _ = slots['ul'][0]
        b_ur, nb_ur = slots['ur'][0]
        b_rt, nb_rt = slots['rt'][0]

        if orig_cip is None:
            chosen_ur_hash = True
        else:
            # Verify which exterior stereo pairing reproduces orig_cip via exact MolBlock roundtrip
            chosen_ur_hash = None
            for ur_is_hash in (True, False):
                rw = Chem.RWMol(full_mol)
                rw.RemoveAllConformers()
                conf = Chem.Conformer(rw.GetNumAtoms())
                for i, (px, py) in enumerate(xy):
                    conf.SetAtomPosition(i, (px / scale, -py / scale, 0.0))
                rw.AddConformer(conf, assignId=True)
                for b in rw.GetBonds():
                    if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH):
                        b.SetBondDir(Chem.BondDir.NONE)
                for target_nb, target_dir in (
                    (nb_ur, Chem.BondDir.BEGINDASH if ur_is_hash else Chem.BondDir.BEGINWEDGE),
                    (nb_rt, Chem.BondDir.BEGINWEDGE if ur_is_hash else Chem.BondDir.BEGINDASH),
                ):
                    rb = rw.GetBondBetweenAtoms(hub, target_nb)
                    if rb.GetBeginAtomIdx() != hub:
                        rw.RemoveBond(hub, target_nb)
                        rw.AddBond(hub, target_nb, Chem.BondType.SINGLE)
                        rb = rw.GetBondBetweenAtoms(hub, target_nb)
                    rb.SetBondDir(target_dir)
                probe = rw.GetMol()
                try:
                    mb = Chem.MolToMolBlock(probe, kekulize=False)
                    rt_mol = Chem.MolFromMolBlock(mb, sanitize=True, removeHs=False)
                    if rt_mol is not None:
                        rt_cip = dict(Chem.FindMolChiralCenters(rt_mol, includeUnassigned=False)).get(hub)
                        if rt_cip == orig_cip:
                            chosen_ur_hash = ur_is_hash
                            break
                except Exception:
                    continue
        if chosen_ur_hash is None:
            continue

        displays[str(b_down.GetIdx())] = 'None'
        displays[str(b_ul.GetIdx())] = 'None'
        ur_kind = 'WedgedHash' if chosen_ur_hash else 'Wedge'
        rt_kind = 'Wedge' if chosen_ur_hash else 'WedgedHash'
        displays[str(b_ur.GetIdx())] = ur_kind + ('Begin' if b_ur.GetBeginAtomIdx() == hub else 'End')
        displays[str(b_rt.GetIdx())] = rt_kind + ('Begin' if b_rt.GetBeginAtomIdx() == hub else 'End')
    return displays


def _resolve_2d_geminal_and_pendant_clashes(mol, xy, bond_length, scale=None):
    """Fan out crowded geminal substituents on 4-membered rings (e.g. C3(Me3SiO)(Ph), C4(Me)(Ar))
    and pivot any colliding rigid pendant subtree around its hub to eliminate atom/label overlaps
    while preserving bond lengths and non-degenerate chirality."""
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    points = list(xy)
    ring_info = mol.GetRingInfo()
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    bonded_set = {(min(u, v), max(u, v)) for u, v in bonds}
    adj = [[] for _ in range(n)]
    for u, v in bonds:
        adj[u].append(v)
        adj[v].append(u)

    def _pt_seg_dist(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)

    def _subtree(root, blocked):
        seen = {root}
        stack = [root]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb == blocked or nb in seen:
                    continue
                seen.add(nb)
                stack.append(nb)
        return seen

    def _rotate_sub(pts_in, hub, sub, delta_rad):
        hx, hy = pts_in[hub]
        c, s = math.cos(delta_rad), math.sin(delta_rad)
        out = list(pts_in)
        for idx in sub:
            dx, dy = pts_in[idx][0] - hx, pts_in[idx][1] - hy
            out[idx] = (hx + dx * c - dy * s, hy + dx * s + dy * c)
        return out

    def _stub_pad(idx):
        a = mol.GetAtomWithIdx(idx)
        slen = int(a.GetIntProp('_cdx_stub_len')) if a.HasProp('_cdx_stub_len') else 0
        if slen >= 3 or a.GetAtomicNum() != 6:
            return 0.12 * bond_length
        if slen >= 2:
            return 0.06 * bond_length
        return 0.0

    def _sub_clearance(pts_in, sub, rest):
        min_d = bond_length * 3.0
        for i in sub:
            pi = pts_in[i]
            pad_i = _stub_pad(i)
            for j in rest:
                if (min(i, j), max(i, j)) in bonded_set:
                    continue
                d = math.hypot(pi[0] - pts_in[j][0], pi[1] - pts_in[j][1]) - pad_i - _stub_pad(j)
                if d < min_d:
                    min_d = d
            for u, v in bonds:
                if i in (u, v) or (u in sub and v in sub):
                    continue
                if (min(i, u), max(i, u)) in bonded_set or (min(i, v), max(i, v)) in bonded_set:
                    continue
                db = _pt_seg_dist(pi, pts_in[u], pts_in[v]) - pad_i * 0.5
                if db < min_d:
                    min_d = db
        return min_d

    def _label_graze_penalty(pts_in, sub, rest):
        """Penalize when a wide contracted label's actual text-flow corridor grazes a nearby atom (e.g. OSiMe3 hitting C=O)."""
        pen = 0.0
        for i in sub:
            a_i = mol.GetAtomWithIdx(i)
            slen_i = int(a_i.GetIntProp('_cdx_stub_len')) if a_i.HasProp('_cdx_stub_len') else 0
            if slen_i < 4 or len(adj[i]) != 1:
                continue
            pi = pts_in[i]
            hub_i = adj[i][0]
            nb_x, nb_y = pts_in[hub_i]
            bl_i = math.hypot(pi[0] - nb_x, pi[1] - nb_y) or bond_length
            if pi[1] < nb_y and abs(pi[0] - nb_x) <= 0.65 * bl_i:
                l_blk = any(
                    pts_in[j][0] < pi[0] - 0.35 * bl_i and abs(pts_in[j][1] - pi[1]) <= 0.65 * bl_i
                    for j in rest if j != hub_i
                )
                r_blk = any(
                    pts_in[j][0] > pi[0] + 0.35 * bl_i and abs(pts_in[j][1] - pi[1]) <= 0.65 * bl_i
                    for j in rest if j != hub_i
                )
                if l_blk:
                    flow_dir = 1.0
                elif r_blk:
                    flow_dir = -1.0
                else:
                    flow_dir = 1.0 if (pi[0] > nb_x + 0.15 * bl_i) else -1.0
            else:
                flow_dir = 1.0 if nb_x <= pi[0] else -1.0
            reach_px = min(1.85 * bond_length, slen_i * 0.30 * bond_length)
            x_lo = min(pi[0], pi[0] + flow_dir * reach_px) - 0.12 * bond_length
            x_hi = max(pi[0], pi[0] + flow_dir * reach_px) + 0.12 * bond_length
            for j in rest:
                if (min(i, j), max(i, j)) in bonded_set or j == hub_i:
                    continue
                pj = pts_in[j]
                if abs(pi[1] - pj[1]) < 0.62 * bond_length and x_lo <= pj[0] <= x_hi:
                    pen += 0.55 * bond_length
                    break
        return pen

    def _ang_diff(a, b):
        d = (a - b + math.pi) % (2.0 * math.pi) - math.pi
        return abs(d)

    # Pass 1: 4-ring geminal exterior fan-out (2 passes so adjacent C3/C4 corners converge cleanly)
    for _gem_pass in range(2):
        for ring in ring_info.AtomRings():
            if len(ring) != 4:
                continue
            rset = set(ring)
            for hub in ring:
                ring_nbs = [nb for nb in adj[hub] if nb in rset]
                exo_nbs = [nb for nb in adj[hub] if nb not in rset]
                if len(ring_nbs) != 2 or len(exo_nbs) != 2:
                    continue
                a, b = exo_nbs
                # Require acyclic single bonds with disjoint subtrees not re-entering the 4-ring
                ba = mol.GetBondBetweenAtoms(hub, a)
                bb = mol.GetBondBetweenAtoms(hub, b)
                if (ba is None or bb is None or ba.IsInRing() or bb.IsInRing()
                        or ba.GetBondType() != Chem.BondType.SINGLE or bb.GetBondType() != Chem.BondType.SINGLE):
                    continue
                sub_a = _subtree(a, hub)
                sub_b = _subtree(b, hub)
                if (sub_a & sub_b) or (sub_a & rset) or (sub_b & rset):
                    continue
                rest = set(range(n)) - sub_a - sub_b
                ab_dist = math.hypot(points[a][0] - points[b][0], points[a][1] - points[b][1])
                ca_cur = _sub_clearance(points, sub_a, rest | sub_b)
                cb_cur = _sub_clearance(points, sub_b, rest | sub_a)
                hx, hy = points[hub]
                cur_a = math.atan2(points[a][1] - hy, points[a][0] - hx)
                cur_b = math.atan2(points[b][1] - hy, points[b][0] - hx)
                rcx = sum(points[k][0] for k in ring) / 4.0
                rcy = sum(points[k][1] for k in ring) / 4.0
                bis = math.atan2(hy - rcy, hx - rcx)
                achiral_hub = mol.GetAtomWithIdx(hub).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
                vertical_antenna = achiral_hub and (
                    (len(sub_a) >= 4 and len(sub_b) <= 2 and abs(math.sin(cur_a)) > 0.80)
                    or (len(sub_b) >= 4 and len(sub_a) <= 2 and abs(math.sin(cur_b)) > 0.80)
                )
                upper_left_corner = (math.cos(bis) < -0.35 and math.sin(bis) < -0.35)
                lower_left_corner = (math.cos(bis) < -0.35 and math.sin(bis) > 0.35)

                def _is_heavy_or_het_stub(idx):
                    at = mol.GetAtomWithIdx(idx)
                    slen = int(at.GetIntProp('_cdx_stub_len')) if at.HasProp('_cdx_stub_len') else 0
                    return (at.GetAtomicNum() != 6) or (slen >= 4)

                def _stub_size_rank(idx, sub_set):
                    at = mol.GetAtomWithIdx(idx)
                    slen = int(at.GetIntProp('_cdx_stub_len')) if at.HasProp('_cdx_stub_len') else 0
                    return (len(sub_set), slen, 0 if at.GetAtomicNum() == 6 else 1)

                canonical_c3_pair = None  # (upper_het_idx, horiz_carb_idx)
                if upper_left_corner and len(sub_a) <= 2 and len(sub_b) <= 2:
                    ha, hb = _is_heavy_or_het_stub(a), _is_heavy_or_het_stub(b)
                    if ha and not hb:
                        canonical_c3_pair = (a, b)
                    elif hb and not ha:
                        canonical_c3_pair = (b, a)
                canonical_c4_pair = None  # (horiz_left_idx, vert_down_idx) matching Header 3 flat-left + straight-down
                if lower_left_corner:
                    if len(sub_a) <= 2 and len(sub_b) <= 2:
                        ra, rb = _stub_size_rank(a, sub_a), _stub_size_rank(b, sub_b)
                        if ra < rb:
                            canonical_c4_pair = (a, b)
                        elif rb < ra:
                            canonical_c4_pair = (b, a)
                        else:
                            # Identical stubs (e.g. Ph2 on C4): keep whichever is already closer to horizontal at 180°
                            if _ang_diff(cur_a, math.pi) <= _ang_diff(cur_b, math.pi):
                                canonical_c4_pair = (a, b)
                            else:
                                canonical_c4_pair = (b, a)
                    elif len(sub_a) <= 2 and len(sub_b) >= 4:
                        canonical_c4_pair = (a, b)
                    elif len(sub_b) <= 2 and len(sub_a) >= 4:
                        canonical_c4_pair = (b, a)
                wants_c3_pose = False
                if canonical_c3_pair is not None:
                    hi_i, lo_i = canonical_c3_pair
                    hi_ang = cur_a if hi_i == a else cur_b
                    lo_ang = cur_b if hi_i == a else cur_a
                    if (points[hi_i][1] >= points[lo_i][1] - 0.35 * bond_length
                            or _ang_diff(hi_ang, math.radians(-120.0)) > math.radians(12)
                            or _ang_diff(lo_ang, math.pi) > math.radians(10)):
                        wants_c3_pose = True
                wants_c4_pose = False
                if canonical_c4_pair is not None:
                    hl_i, vd_i = canonical_c4_pair
                    hl_ang = cur_a if hl_i == a else cur_b
                    vd_ang = cur_b if hl_i == a else cur_a
                    vd_target = math.radians(90.0) if len(sub_a if vd_i == a else sub_b) <= 2 else math.radians(105.0)
                    if _ang_diff(hl_ang, math.pi) > math.radians(10) or _ang_diff(vd_ang, vd_target) > math.radians(12):
                        wants_c4_pose = True
                wants_big_ring_tilt = upper_left_corner and (
                    (len(sub_a) >= 4 and len(sub_b) <= 2) or (len(sub_b) >= 4 and len(sub_a) <= 2)
                )
                if (not vertical_antenna and not wants_c3_pose and not wants_c4_pose and not wants_big_ring_tilt
                        and ab_dist >= 1.15 * bond_length and min(ca_cur, cb_cur) >= 0.88 * bond_length):
                    continue
                ang_r1 = math.atan2(points[ring_nbs[0]][1] - hy, points[ring_nbs[0]][0] - hx)
                ang_r2 = math.atan2(points[ring_nbs[1]][1] - hy, points[ring_nbs[1]][0] - hx)
                # Keep original relative ordering around bisector on chiral hubs unless applying canonical C3/C4 posing
                rel_a = (cur_a - bis + math.pi) % (2.0 * math.pi) - math.pi
                rel_b = (cur_b - bis + math.pi) % (2.0 * math.pi) - math.pi

                def _gem_score(cand_pts, ca_v, cb_v, dab_v, da_d, db_d):
                    ys_sub = [cand_pts[k][1] for k in (sub_a | sub_b)]
                    y_span = (max(ys_sub) - min(ys_sub)) if ys_sub else 0.0
                    # Cap clearance reward at 0.95 bond lengths: parallel flat 180° bonds on adjacent C3/C4
                    # corners of a square 4-ring sit cleanly 1.00 L apart without needing awkward skewing.
                    clear_term = min(min(ca_v, cb_v), 0.95 * bond_length)
                    # Penalize any sub-0.88 clash heavily
                    if min(ca_v, cb_v) < 0.88 * bond_length:
                        clear_term -= (0.88 * bond_length - min(ca_v, cb_v)) * 4.0
                    ta_v = bis + math.radians(da_d)
                    tb_v = bis + math.radians(db_d)
                    # Prefer big ring pointing dead-flat horizontally (180°) over vertically; on upper-left corners
                    # tilt the accompanying small stub to -120 deg (away from C2=O) rather than -90 deg.
                    horiz_bonus = 0.0
                    if achiral_hub:
                        if len(sub_a) >= 4 and len(sub_b) <= 2:
                            horiz_bonus -= 0.70 * bond_length * _ang_diff(ta_v, math.pi)
                            if upper_left_corner:
                                horiz_bonus -= 0.65 * bond_length * _ang_diff(tb_v, math.radians(-120.0))
                        elif len(sub_b) >= 4 and len(sub_a) <= 2:
                            horiz_bonus -= 0.70 * bond_length * _ang_diff(tb_v, math.pi)
                            if upper_left_corner:
                                horiz_bonus -= 0.65 * bond_length * _ang_diff(ta_v, math.radians(-120.0))
                    # Canonical upper-left C3 posing: heteroatom/heavy stub (Me3SiO, SiO) at -120 deg upper-left,
                    # shorter carbon stub (Ph, Ar) dead-flat at 180 deg horizontal left.
                    c3_bonus = 0.0
                    if canonical_c3_pair is not None:
                        hi_i, _lo_i = canonical_c3_pair
                        t_hi, t_lo = (ta_v, tb_v) if hi_i == a else (tb_v, ta_v)
                        c3_bonus -= 0.75 * bond_length * _ang_diff(t_hi, math.radians(-120.0))
                        c3_bonus -= 0.85 * bond_length * _ang_diff(t_lo, math.pi)
                    # Canonical lower-left C4 posing (matching Header 3): smaller/left group dead-flat 180°,
                    # second group straight down +90° (or +105° when carrying a full ring).
                    c4_bonus = 0.0
                    if canonical_c4_pair is not None:
                        hl_i, vd_i = canonical_c4_pair
                        t_hl, t_vd = (ta_v, tb_v) if hl_i == a else (tb_v, ta_v)
                        vd_target = math.radians(90.0) if len(sub_a if vd_i == a else sub_b) <= 2 else math.radians(105.0)
                        c4_bonus -= 0.80 * bond_length * _ang_diff(t_hl, math.pi)
                        c4_bonus -= 0.75 * bond_length * _ang_diff(t_vd, vd_target)
                    return (
                        clear_term
                        + 0.12 * min(dab_v, 1.22 * bond_length)
                        + horiz_bonus
                        + c3_bonus
                        + c4_bonus
                        - (0.12 * y_span if vertical_antenna else 0.0)
                        - _label_graze_penalty(cand_pts, sub_a, rest | sub_b)
                        - _label_graze_penalty(cand_pts, sub_b, rest | sub_a)
                        - 0.012 * (abs(da_d) + abs(db_d))
                    )

                best_score = _gem_score(points, ca_cur, cb_cur, ab_dist, math.degrees(rel_a), math.degrees(rel_b))
                best_pts = points
                best_swapped = False
                allow_swap = vertical_antenna or (canonical_c3_pair is not None) or (canonical_c4_pair is not None)
                # Crisp 15-degree ChemDraw grid offsets relative to the 4-ring exterior bisector
                offsets_deg = (-60, -45, -30, -15, 0, 15, 30, 45, 60)
                for da in offsets_deg:
                    for db in offsets_deg:
                        if abs(da - db) < 42:
                            continue
                        # Preserve cyclic ordering on chiral hubs unless explicitly recomputing wedges for canonical C3/C4 posing
                        swapped = (rel_a - rel_b) * (da - db) < 0 and abs(rel_a - rel_b) > 0.25
                        if not allow_swap and swapped:
                            continue
                        ta = bis + math.radians(da)
                        tb = bis + math.radians(db)
                        if (min(_ang_diff(ta, ang_r1), _ang_diff(ta, ang_r2)) < math.radians(35)
                                or min(_ang_diff(tb, ang_r1), _ang_diff(tb, ang_r2)) < math.radians(35)):
                            continue
                        cand = _rotate_sub(points, hub, sub_a, ta - cur_a)
                        cand = _rotate_sub(cand, hub, sub_b, tb - cur_b)
                        ca = _sub_clearance(cand, sub_a, rest | sub_b)
                        cb = _sub_clearance(cand, sub_b, rest | sub_a)
                        dab = math.hypot(cand[a][0] - cand[b][0], cand[a][1] - cand[b][1])
                        sc = _gem_score(cand, ca, cb, dab, da, db)
                        if sc > best_score + 0.04 * bond_length:
                            best_score = sc
                            best_pts = cand
                            best_swapped = swapped
                if best_pts is not points:
                    points = best_pts
                    if best_swapped and not achiral_hub and mol.GetNumConformers():
                        sc_f = scale if scale is not None else (bond_length / 1.5)
                        conf = mol.GetConformer()
                        for idx, (px, py) in enumerate(points):
                            conf.SetAtomPosition(idx, (px / sc_f, -py / sc_f, 0.0))
                        Chem.WedgeMolBonds(mol, conf)

    # Pass 2: General pendant subtree clash pivot (any ring/chain attachment with non-bonded collision)
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        for hub, root in ((u, v), (v, u)):
            if len(adj[hub]) < 3:
                continue
            sub = _subtree(root, hub)
            if len(sub) > n // 2:
                continue
            rest = set(range(n)) - sub
            cur_clear = _sub_clearance(points, sub, rest)
            if cur_clear >= 0.88 * bond_length:
                continue
            hx, hy = points[hub]
            cur_ang = math.atan2(points[root][1] - hy, points[root][0] - hx)
            other_angs = [
                math.atan2(points[nb][1] - hy, points[nb][0] - hx)
                for nb in adj[hub] if nb != root
            ]
            best_clear = cur_clear
            best_pts = points
            for deg in (-60, -45, -30, -15, 15, 30, 45, 60):
                d_rad = math.radians(deg)
                new_ang = cur_ang + d_rad
                if any(_ang_diff(new_ang, oa) < math.radians(32) for oa in other_angs):
                    continue
                cand = _rotate_sub(points, hub, sub, d_rad)
                cl = _sub_clearance(cand, sub, rest)
                if cl > best_clear + 0.06 * bond_length:
                    best_clear = cl
                    best_pts = cand
            points = best_pts
    return points


def _resolve_2d_pendant_zigzags(mol, xy, bond_length):
    """Fold acyclic 2-bond terminal chains (hub - CH2 - stub, e.g. N-Bn) laterally outward at a clean
    120-deg tetrahedral zigzag instead of letting the terminal stub droop vertically below the row."""
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    points = list(xy)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    cx_all = sum(p[0] for p in points) / n

    def _pt_seg_dist(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)

    for mid_atom in mol.GetAtoms():
        if mid_atom.GetAtomicNum() != 6 or mid_atom.IsInRing() or mid_atom.GetDegree() != 2:
            continue
        if mid_atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        mid = mid_atom.GetIdx()
        nbs = list(mid_atom.GetNeighbors())
        b0 = mol.GetBondBetweenAtoms(mid, nbs[0].GetIdx())
        b1 = mol.GetBondBetweenAtoms(mid, nbs[1].GetIdx())
        if (b0 is None or b1 is None
                or b0.GetBondType() != Chem.BondType.SINGLE or b1.GetBondType() != Chem.BondType.SINGLE
                or b0.GetBondDir() != Chem.BondDir.NONE or b1.GetBondDir() != Chem.BondDir.NONE):
            continue
        if nbs[0].GetDegree() == 1 and nbs[1].GetDegree() >= 3:
            tip, hub = nbs[0].GetIdx(), nbs[1].GetIdx()
        elif nbs[1].GetDegree() == 1 and nbs[0].GetDegree() >= 3:
            tip, hub = nbs[1].GetIdx(), nbs[0].GetIdx()
        else:
            continue
        hx, hy = points[hub]
        mx, my = points[mid]
        tx, ty = points[tip]
        a1 = math.atan2(my - hy, mx - hx)
        cur_ang = math.atan2(ty - my, tx - mx)
        # Only adjust when the current terminal bond is drooping noticeably vertically (|sin| > 0.65)
        if abs(math.sin(cur_ang)) <= 0.65:
            continue
        other_ys = [points[k][1] for k in range(n) if k != tip]
        min_oy, max_oy = min(other_ys), max(other_ys)
        outward_sign = 1.0 if mx >= cx_all else -1.0

        def _cand_score(pt, ang):
            px, py = pt
            d_atoms = min(
                (math.hypot(px - points[k][0], py - points[k][1]) for k in range(n) if k not in (tip, mid)),
                default=bond_length * 2.0,
            )
            d_bonds = min(
                (_pt_seg_dist(pt, points[u], points[v]) for u, v in bonds if tip not in (u, v) and mid not in (u, v)),
                default=bond_length * 2.0,
            )
            if min(d_atoms, d_bonds) < 0.88 * bond_length:
                return -1e9
            y_bloat = max(0.0, py - max_oy) + max(0.0, min_oy - py)
            return abs(math.cos(ang)) + 0.35 * outward_sign * math.cos(ang) - 0.04 * y_bloat

        best_sc = _cand_score((tx, ty), cur_ang)
        best_pt = (tx, ty)
        for delta_deg in (-60.0, 60.0):
            ang = a1 + math.radians(delta_deg)
            cand = (mx + bond_length * math.cos(ang), my + bond_length * math.sin(ang))
            sc = _cand_score(cand, ang)
            if sc > best_sc + 0.20:
                best_sc = sc
                best_pt = cand
        points[tip] = best_pt
    return points


def _resolve_2d_crowded_terminal_leaves(mol, xy, bond_length):
    """Reposition any degree-1 terminal substituent (e.g. quaternary alpha-Me in 5d) whose
    2D template alignment compressed its bond (< 0.78 * bond_length) or folded it on top of
    a non-bonded atom or bond (< 0.72 * bond_length) into the widest open angular gap."""
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    points = list(xy)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]

    def _pt_seg_dist(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)

    for atom in mol.GetAtoms():
        if atom.GetDegree() != 1:
            continue
        leaf = atom.GetIdx()
        hub = atom.GetNeighbors()[0].GetIdx()
        if mol.GetAtomWithIdx(hub).GetDegree() < 3:
            continue
        # Skip stereogenic wedged/hashed leaves and double-bonded carbonyls (=O/=S/=N)
        b_obj = mol.GetBondBetweenAtoms(leaf, hub)
        if b_obj is not None and (b_obj.GetBondDir() != Chem.BondDir.NONE or b_obj.GetBondType() != Chem.BondType.SINGLE):
            continue
        hx, hy = points[hub]
        lx, ly = points[leaf]
        blen = math.hypot(lx - hx, ly - hy)
        min_atom_d = min(
            (math.hypot(lx - points[k][0], ly - points[k][1]) for k in range(n) if k not in (leaf, hub)),
            default=bond_length * 2.0,
        )
        min_bond_d = min(
            (_pt_seg_dist((lx, ly), points[u], points[v]) for u, v in bonds if leaf not in (u, v) and hub not in (u, v)),
            default=bond_length * 2.0,
        )
        if blen >= 0.78 * bond_length and min_atom_d >= 0.72 * bond_length and min_bond_d >= 0.45 * bond_length:
            continue
        # Sweep 36 candidate directions at exact bond_length around hub and pick maximum clearance
        best_score = -1.0
        best_pt = (lx, ly)
        for deg in range(0, 360, 10):
            rad = math.radians(deg)
            cx, cy = hx + bond_length * math.cos(rad), hy + bond_length * math.sin(rad)
            # Check both leaf tip and bond midpoint clearance against all other atoms & non-incident bonds
            mx, my = (hx + cx) / 2.0, (hy + cy) / 2.0
            d_atoms = min(
                (math.hypot(cx - points[k][0], cy - points[k][1]) for k in range(n) if k not in (leaf, hub)),
                default=bond_length * 2.0,
            )
            d_mid_atoms = min(
                (math.hypot(mx - points[k][0], my - points[k][1]) for k in range(n) if k not in (leaf, hub)),
                default=bond_length * 2.0,
            )
            d_bonds = min(
                (_pt_seg_dist((cx, cy), points[u], points[v]) for u, v in bonds if leaf not in (u, v) and hub not in (u, v)),
                default=bond_length * 2.0,
            )
            # Also require angular separation from hub's other bonds
            d_hub_bonds = min(
                (_pt_seg_dist((cx, cy), points[u], points[v]) for u, v in bonds if hub in (u, v) and leaf not in (u, v)),
                default=bond_length * 2.0,
            )
            score = min(d_atoms, d_bonds, d_hub_bonds, d_mid_atoms * 1.15)
            if score > best_score:
                best_score = score
                best_pt = (cx, cy)
        if best_score > min(min_atom_d, min_bond_d) + 0.15 * bond_length or blen < 0.78 * bond_length:
            points[leaf] = best_pt
    return points


def _resolve_2d_rotatable_clashes(mol, xy, bond_length):
    """Flip achiral terminal/pendant ring systems 180 deg around their attaching single bond
    when an ortho substituent crowds a non-bonded atom (e.g. ortho-CF3 colliding with an amide C=O).

    Reflecting a planar, achiral pendant ring across its attaching single bond preserves the ring's
    aligned polygon footprint while moving the bulky ortho substituent to the open side.
    """
    n = mol.GetNumAtoms()
    if n < 6:
        return xy
    points = list(xy)
    ring_info = mol.GetRingInfo()
    bonded = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
              for b in mol.GetBonds()}
    # Build adjacency for fast split-component checks
    adj = [[] for _ in range(n)]
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[u].append(v)
        adj[v].append(u)

    def _component_excluding(start, blocked):
        seen = {start}
        stack = [start]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb == blocked or nb in seen:
                    continue
                seen.add(nb)
                stack.append(nb)
        return seen

    def _is_achiral_planar_sub(sub):
        for idx in sub:
            a = mol.GetAtomWithIdx(idx)
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                return False
        for b in mol.GetBonds():
            bi, bj = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if bi in sub and bj in sub and b.GetStereo() not in (
                Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY
            ):
                return False
        return True

    def _min_clearance(pts, sub, rest, u, v):
        # Penalize heteroatom/heavy-group and multi-atom contracted stub labels because printed labels occupy width.
        best = float('inf')
        for i in sub:
            if i == v:
                continue
            xi, yi = pts[i]
            ai = mol.GetAtomWithIdx(i)
            ai_stub = ai.GetIntProp('_cdx_stub_len') if ai.HasProp('_cdx_stub_len') else 0
            ai_heavy = max(1 if ai.GetAtomicNum() != 6 else 0, 3 if ai_stub >= 3 else 0)
            for j in rest:
                if j == u or (min(i, j), max(i, j)) in bonded:
                    continue
                xj, yj = pts[j]
                d = math.hypot(xi - xj, yi - yj)
                aj = mol.GetAtomWithIdx(j)
                aj_stub = aj.GetIntProp('_cdx_stub_len') if aj.HasProp('_cdx_stub_len') else 0
                aj_heavy = max(1 if aj.GetAtomicNum() != 6 else 0, 3 if aj_stub >= 3 else 0)
                eff = d - 0.12 * bond_length * (ai_heavy + aj_heavy)
                if eff < best:
                    best = eff
        return best

    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        for u, v in ((a1, a2), (a2, a1)):
            if not ring_info.NumAtomRings(v):
                continue
            sub = _component_excluding(v, u)
            if len(sub) >= n - 2 or len(sub) < 6:
                continue
            # Only flip terminal pendant ring groups (smaller side of the molecule) with no stereocenters.
            if len(sub) > n // 2 + 2 or not _is_achiral_planar_sub(sub):
                continue
            rest = set(range(n)) - sub
            cur_clear = _min_clearance(points, sub, rest, u, v)
            if cur_clear >= 0.95 * bond_length:
                continue
            ux, uy = points[u]
            vx, vy = points[v]
            dx, dy = vx - ux, vy - uy
            d2 = dx * dx + dy * dy
            if d2 < 1e-6:
                continue
            flipped = list(points)
            for idx in sub:
                px, py = points[idx]
                t = ((px - ux) * dx + (py - uy) * dy) / d2
                proj_x, proj_y = ux + t * dx, uy + t * dy
                flipped[idx] = (2.0 * proj_x - px, 2.0 * proj_y - py)
            new_clear = _min_clearance(flipped, sub, rest, u, v)
            if new_clear > cur_clear + 0.25 * bond_length:
                points = flipped
    return points


# Cell geometry, in multiples of the text size (10 pt by default). Journal scope tables hold
# 18 to 22 compounds on a page at body-text size, so a cell spends its height on the structure
# and its lines rather than on padding. Each value is the least that keeps check_pages' boxes
# apart: it pads a structure by 1.2 sizes and draws a caption from 1 size above its baseline to
# 0.3 below.
CELL = {
    'pad': 1.2,               # around the structure's atoms
    'caption_baseline': 2.3,  # from the lowest atom to the first caption baseline
    'line_advance': 1.25,     # from one caption line to the next, plus line_gap points
    'line_gap': 2.0,
    'wrapped_line': 1.5,      # extra advance for each wrapped line inside one caption
    'foot': 0.3,              # below the last baseline, plus foot_gap points
    'foot_gap': 4.0,
}


def _cell_metrics(spec):
    density = spec.get('density')
    if density == 'compact':
        return {
            'pad': 0.72,
            'caption_baseline': 1.85,
            'foot_gap': 3.0,
            'margin': 10.0,
            'gap': 11.0,
            'row_gap': 10.0,
            'min_cell_w': 56.0,
            'compact': True,
        }
    if density == 'balanced':
        return {
            'pad': 1.00,
            'caption_baseline': 2.05,
            'foot_gap': 4.5,
            'margin': 16.0,
            'gap': 24.0,
            'row_gap': 24.0,
            'min_cell_w': 64.0,
            'compact': True,
        }
    return {
        'pad': CELL['pad'],
        'caption_baseline': CELL['caption_baseline'],
        'foot_gap': CELL['foot_gap'],
        'margin': 16.0,
        'gap': 12.0,
        'row_gap': 12.0,
        'min_cell_w': 76.0 if spec.get('columns') else 100.0,
        'compact': False,
    }


# A secondary product shares its main product's cell, "+" between them, its structure grey and
# its number and yield black (Nature Communications PMC13594109, fig. 4: 14a + 14b).
SECONDARY_GAP = 18.0
SECONDARY_COLOR = '#808080'
# A group's name sits on its rule, a short piece before it and the rest after it (fig. 4).
BAND_LEAD = 12.0
BAND_GAP = 4.0
LINE_JOIN = ', '   # "3a, 64%": the number and the values that share its line


_FOOTNOTE = re.compile(r'\^([+-]|[A-Za-z0-9*\u2020\u2021\u00a7]+(?:,[A-Za-z0-9*\u2020\u2021\u00a7]+)*)')
_ITALIC_SPAN = re.compile(r'\*([^*\s][^*\n]*?[^*\s]|[^*\s])\*')
_COLOR_SPAN = re.compile(r'\{(#[0-9A-Fa-f]{6}):([^{}\n]+)\}')


_OPEN_COLOR_TAG = re.compile(r'\{(#[0-9A-Fa-f]{6}):')


def _close_open_color(text):
    active = []
    pos = 0
    while pos < len(text):
        m = _OPEN_COLOR_TAG.match(text, pos)
        if m:
            active.append(m.group(1))
            pos = m.end()
        elif text[pos] == '}' and active:
            active.pop()
            pos += 1
        else:
            pos += 1
    return text + ('}' * len(active)) if active else text


def _balance_color_lines(lines):
    out = []
    active = []
    for ln in lines:
        prefix = ''.join(f'{{{c}:' for c in active)
        pos = 0
        while pos < len(ln):
            m = _OPEN_COLOR_TAG.match(ln, pos)
            if m:
                active.append(m.group(1))
                pos = m.end()
            elif ln[pos] == '}' and active:
                active.pop()
                pos += 1
            else:
                pos += 1
        suffix = '}' * len(active)
        out.append(f'{prefix}{ln}{suffix}')
    return out


def _wrap_caption(value, max_width, style):
    """Wrap caption text by rendered plain width while preserving *italic*, {#RRGGBB:...}, and ^sup markup."""
    s = str(value)
    plain, _ = caption_runs(s)
    if text_width(plain, style) <= max_width:
        return s
    if s.startswith('*') and s.endswith('*') and s.count('*') == 2 and len(s) >= 2:
        wrapped = _wrap_caption(s[1:-1], max_width, style)
        return '\n'.join(f'*{ln}*' if ln else '' for ln in wrapped.splitlines())
    lines = []
    for para in s.split('\n'):
        words = para.split(' ')
        cur = ''
        for word in words:
            cand = f'{cur} {word}'.strip() if cur else word
            cand_plain, _ = caption_runs(_close_open_color(cand))
            if cur and text_width(cand_plain, style) > max_width:
                lines.append(cur)
                cur = word
            else:
                cur = cand
        cur_plain, _ = caption_runs(_close_open_color(cur))
        if ' ' not in cur and text_width(cur_plain, style) > max_width and '^' not in cur and '*' not in cur and '{' not in cur:
            lines.extend(wrap(cur, max_width, style).splitlines())
        else:
            lines.append(cur)
    return '\n'.join(_balance_color_lines(lines))
_FOOTNOTE_LEAD = re.compile(r'^(?:\^([A-Za-z0-9*\u2020\u2021\u00a7]+)|([a-z])(?=\s+[A-Z0-9(\[]))(\s+.*)$')
_LOCANT = re.compile(r'(?:(?<=^)|(?<=[\s(]))(?:(ortho|meta|para|ipso|cis|trans|syn|anti|endo|exo|tert|sec)(?=[-\s])'
                     r'|([NOSCPRZE])(?=-))')
_STEREO_PREFIX = re.compile(r'^(cis|trans|rac|syn|anti|endo|exo|ent|epi|meso|E|Z)(-\s*)(.+)$')


_SUBSCRIPT_SPAN = re.compile(r'_\{([^{}\n]+)\}')


def _chemical_and_sub_runs(text):
    """Expand explicit _{...} subscripts and automatic chemical-formula digit subscripts."""
    out = []
    plain_parts = []
    offset = 0
    for m in _SUBSCRIPT_SPAN.finditer(text):
        if m.start() > offset:
            chunk = text[offset:m.start()]
            plain_parts.append(chunk)
            out += chemical_runs(chunk) or [{'text': chunk}]
        sub_txt = m.group(1)
        plain_parts.append(sub_txt)
        out.append({'text': sub_txt, 'subscript': True})
        offset = m.end()
    if offset < len(text):
        tail = text[offset:]
        plain_parts.append(tail)
        out += chemical_runs(tail) or [{'text': tail}]
    return ''.join(plain_parts), out


def _plain_chemical_and_italic_runs(piece):
    """Expand *italic* spans, explicit _{...} subscripts, and chemical formula subscripts inside a single uncolored piece."""
    out = []
    plain_parts = []
    offset = 0
    for m in _ITALIC_SPAN.finditer(piece):
        if m.start() > offset:
            p, r = _chemical_and_sub_runs(piece[offset:m.start()])
            plain_parts.append(p)
            out += r
        inner = m.group(1)
        p_in, r_in = _chemical_and_sub_runs(inner)
        plain_parts.append(p_in)
        for r in r_in:
            out.append({**r, 'italic': True})
        offset = m.end()
    if offset < len(piece):
        p, r = _chemical_and_sub_runs(piece[offset:])
        plain_parts.append(p)
        out += r
    return ''.join(plain_parts), out


def _italic_and_chemical_runs(piece):
    """Expand {#RRGGBB:...} color spans, *italic* spans, and chemical formula subscripts."""
    out = []
    plain_parts = []
    offset = 0
    for m in _COLOR_SPAN.finditer(piece):
        if m.start() > offset:
            p, runs = _plain_chemical_and_italic_runs(piece[offset:m.start()])
            plain_parts.append(p)
            out += runs
        col = m.group(1).upper()
        p_in, r_in = _plain_chemical_and_italic_runs(m.group(2))
        plain_parts.append(p_in)
        for r in r_in:
            out.append({**r, 'color': col})
        offset = m.end()
    if offset < len(piece):
        p, runs = _plain_chemical_and_italic_runs(piece[offset:])
        plain_parts.append(p)
        out += runs
    return ''.join(plain_parts), out


def caption_runs(text, bold=False):
    """(the text as it reads, runs or None) for a caption line.

    ``^b`` marks a footnote letter: it is drawn as an italic superscript and reads back as the
    letter alone ("40%^b" reads "40%b"). ``*text*`` marks an italic span (e.g. "*from thymol*").
    ``{#RRGGBB:text}`` colours an inline span (including nested formulas, italics, or ``^b`` markers).
    The compound label (``bold``) is drawn bold, with leading stereochemical prefixes
    (``cis-3a``, ``rac-2a``, ``E-1a``) in italic and subscripts only when it is a formula
    (``is_formula_label``: PhB(OH)2, not TS2); other lines get formula subscripts (``chemical_runs``).
    """
    color_segs, c_off = [], 0
    for cm in _COLOR_SPAN.finditer(text):
        if cm.start() > c_off:
            color_segs.append((text[c_off:cm.start()], None))
        color_segs.append((cm.group(2), cm.group(1).upper()))
        c_off = cm.end()
    if c_off < len(text):
        color_segs.append((text[c_off:], None))

    runs = []
    plain_parts = []
    for seg, seg_color in color_segs:
        pieces, offset = [], 0
        for m in _FOOTNOTE.finditer(seg):
            pieces += [(seg[offset:m.start()], False), (m.group(1), True)]
            offset = m.end()
        pieces.append((seg[offset:], False))
        for piece, mark in pieces:
            if not piece:
                continue
            seg_runs = []
            if mark:
                if piece in ('+', '-'):
                    sym = '+' if piece == '+' else '\u2212'
                    plain_parts.append(sym)
                    seg_runs.append({'text': sym, 'superscript': True})
                else:
                    plain_parts.append(piece)
                    seg_runs.append({'text': piece, 'superscript': True, 'italic': True})
            elif bold and is_formula_label(piece):
                plain_parts.append(piece)
                seg_runs += [{**r, 'bold': True} for r in chemical_runs(piece)]
            elif bold:
                plain_parts.append(piece)
                sm = _STEREO_PREFIX.match(piece)
                if sm:
                    seg_runs.append({'text': sm.group(1), 'italic': True})
                    seg_runs.append({'text': sm.group(2)})
                    seg_runs.append({'text': sm.group(3), 'bold': True})
                else:
                    seg_runs.append({'text': piece, 'bold': True})
            else:
                p_text, p_runs = _plain_chemical_and_italic_runs(piece)
                plain_parts.append(p_text)
                seg_runs += p_runs
            if seg_color:
                runs += [{**r, 'color': seg_color} for r in seg_runs]
            else:
                runs += seg_runs
    plain = ''.join(plain_parts)
    if not bold and all(set(r) == {'text'} for r in runs):
        return plain, None
    return plain, runs


def footnote_runs(footer):
    """Format multi-line footnotes with italic superscript leading markers and chemical subscripts."""
    lines = footer.splitlines()
    all_runs = []
    plain_lines = []
    for idx, line in enumerate(lines):
        if idx:
            all_runs.append({'text': '\n'})
        m = _FOOTNOTE_LEAD.match(line)
        if m:
            marker = m.group(1) or m.group(2)
            rest = m.group(3)
            rest_plain, rest_runs = caption_runs(rest, bold=False)
            plain_lines.append(marker + rest_plain)
            all_runs.append({'text': marker, 'superscript': True, 'italic': True})
            all_runs += rest_runs or [{'text': rest_plain}]
        else:
            p, r = caption_runs(line, bold=False)
            plain_lines.append(p)
            all_runs += r or [{'text': p}]
    plain = '\n'.join(plain_lines)
    if all(set(r) == {'text'} for r in all_runs):
        return plain, None
    return plain, all_runs


def heading_runs(text):
    """A group's name with only its locants in italic: *para* substituents, *N*-heterocycles."""
    runs, offset = [], 0
    for m in _LOCANT.finditer(text):
        if m.start() > offset:
            runs.append({'text': text[offset:m.start()]})
        runs.append({'text': m.group(0), 'italic': True})
        offset = m.end()
    if offset < len(text):
        runs.append({'text': text[offset:]})
    return runs


SCRIPT_SCALE = 0.75  # a sub- or superscript is drawn this much smaller than its line


def _runs_width(runs, style):
    size = style['font_size']
    return sum(text_width(r['text'], style, size * SCRIPT_SCALE if r.get('subscript') or r.get('superscript') else None,
                          bold=bool(r.get('bold'))) for r in runs)


def _line_width(keys, texts, style, runs=None, line_join=LINE_JOIN):
    """Width of a shared caption line: each piece as drawn (its subscripts smaller), joined by line_join."""
    runs = runs or {}
    return (sum(_runs_width(runs[k], style) if runs.get(k) else text_width(texts[k], style, bold=k == 'label')
                for k in keys)
            + text_width(line_join, style) * (len(keys) - 1))


def chemical_runs(text):
    """Runs for a caption or conditions line whose formula digits are subscripts.

    The same rule as the scheme conditions (``text_formatting.subscript_matches``): digits
    after a letter or ")" are counts ("C7H15", "Pd2(dba)3"); yields, ratios and compound
    labels such as "L1" are left alone. None when nothing needs a subscript.
    """
    matches = subscript_matches(text)
    if not matches:
        return None
    runs, offset = [], 0
    for m in matches:
        start, end = m.start(2), m.end(2)
        if start > offset:
            runs.append({'text': text[offset:start]})
        runs.append({'text': text[start:end], 'subscript': True})
        offset = end
    if offset < len(text):
        runs.append({'text': text[offset:]})
    return runs


_DEFINITION = re.compile(r"^\s*([A-Za-z][A-Za-z']*)\s*=\s*((?:[A-Z][a-z]?\d*)+)\s*$")
_SHORTHAND_DEF = re.compile(r"^\s*([A-Za-z][A-Za-z']*)\s*=\s*([A-Za-z0-9-]+)\s*$")
_SIMPLE_SHORTHAND_COUNTS = {
    'F': {'F': 1}, 'Cl': {'Cl': 1}, 'Br': {'Br': 1}, 'I': {'I': 1},
    'OH': {'O': 1, 'H': 1}, 'HO': {'O': 1, 'H': 1},
    'NH2': {'N': 1, 'H': 2}, 'H2N': {'N': 1, 'H': 2},
    'SH': {'S': 1, 'H': 1}, 'HS': {'S': 1, 'H': 1},
}
_DEF_SYNONYMS = {
    'COMe': 'Ac', 'COOMe': 'CO2Me', 'COOEt': 'CO2Et',
    'MeO': 'OMe', 'EtO': 'OEt', 'tBuO': 'OtBu',
    'AcHN': 'NHAc', 'TsHN': 'NHTs', 'MeS': 'SMe',
    'F3C': 'CF3', 'F3CO': 'OCF3', 'O2N': 'NO2', 'NC': 'CN',
}


def parse_definition(text):
    """(label, {element: count}) for a definition such as "Alk = C7H15", else None."""
    cleaned = _COLOR_SPAN.sub(r'\2', text or '')
    m = _DEFINITION.match(cleaned)
    if not m:
        return None
    counts = {}
    for symbol, number in re.findall(r'([A-Z][a-z]?)(\d*)', m.group(2)):
        if symbol not in _ELEMENTS:
            return None
        counts[symbol] = counts.get(symbol, 0) + int(number or 1)
    return m.group(1), counts


def _parse_group_definition(text):
    """(label, {element: count}) from a molecular formula or standard substituent shorthand."""
    cleaned = _COLOR_SPAN.sub(r'\2', text or '')
    parsed = parse_definition(cleaned)
    if parsed is not None:
        return parsed
    m = _SHORTHAND_DEF.match(cleaned)
    if not m:
        return None
    label, rhs = m.group(1), m.group(2)
    if rhs in _SIMPLE_SHORTHAND_COUNTS:
        return label, dict(_SIMPLE_SHORTHAND_COUNTS[rhs])
    from .house_styles import resolve_abbreviation
    spec_def = resolve_abbreviation(_DEF_SYNONYMS.get(rhs, rhs))
    if spec_def is None:
        return None
    mol = Chem.MolFromSmiles('*' + spec_def[1])
    if mol is None:
        return None
    counts = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            continue
        sym = atom.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        nh = atom.GetTotalNumHs()
        if nh:
            counts['H'] = counts.get('H', 0) + nh
    return label, counts


def label_group(mol, definition, siblings=None):
    """The substituent a definition names, to be drawn as its label: {label, atoms, outside}.

    The group is the far side of a single, non-ring bond whose atoms (with their hydrogens)
    make exactly the defined formula: "Alk = C7H15" finds the heptyl group. ``atoms`` starts
    with the atom bonded to the rest (``outside``). When multiple sites share the same
    formula (e.g. R = Me alongside an OMe), optional ``siblings`` disambiguate the site
    whose remaining core is present in every sibling.
    """
    parsed = _parse_group_definition(definition)
    if parsed is None or mol is None:
        return None
    label, want = parsed
    if want == {'H': 1}:
        # Markush lead where the varying group is H (e.g. "G = H" alongside "G = OMe", "G = CF3"):
        # infer the exact substitution atom on mol where every sibling carries an extra heavy substituent.
        valid_sibs = [s for s in (siblings or ()) if s is not None]
        if not valid_sibs:
            return None
        candidate_sets = []
        for sib in valid_sibs:
            matches = sib.GetSubstructMatches(mol)
            if not matches:
                continue
            sites = set()
            for m in matches:
                if len(m) != mol.GetNumAtoms():
                    continue
                extra_sites = [
                    i for i in range(mol.GetNumAtoms())
                    if sib.GetAtomWithIdx(m[i]).GetDegree() > mol.GetAtomWithIdx(i).GetDegree()
                ]
                if len(extra_sites) == 1:
                    sites.add(extra_sites[0])
            if sites:
                candidate_sets.append(sites)
        if not candidate_sets:
            return None
        common = set.intersection(*candidate_sets)
        if len(common) == 1:
            site = next(iter(common))
            return {'label': label, 'atoms': (), 'outside': site, 'is_hydrogen': True}
        return None
    found = []
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        for root, outside in ((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
                              (bond.GetEndAtomIdx(), bond.GetBeginAtomIdx())):
            side, queue = [root], [root]
            while queue:
                for nb in mol.GetAtomWithIdx(queue.pop()).GetNeighbors():
                    k = nb.GetIdx()
                    if k != outside and k not in side:
                        side.append(k); queue.append(k)
            if len(side) >= mol.GetNumAtoms():
                continue
            counts = {}
            for k in side:
                atom = mol.GetAtomWithIdx(k)
                counts[atom.GetSymbol()] = counts.get(atom.GetSymbol(), 0) + 1
                if atom.GetTotalNumHs():
                    counts['H'] = counts.get('H', 0) + atom.GetTotalNumHs()
            if counts == want:
                found.append({'label': label, 'atoms': tuple(side), 'outside': outside})
    if len(found) == 1:
        return found[0]
    if len(found) > 1 and siblings:
        valid_sibs = [s for s in siblings if s is not None]
        if valid_sibs:
            compatible = []
            for cand in found:
                rw = Chem.RWMol(mol)
                for idx in sorted(cand['atoms'], reverse=True):
                    rw.RemoveAtom(idx)
                core = rw.GetMol()
                if all(sib.HasSubstructMatch(core) for sib in valid_sibs):
                    compatible.append(cand)
            if len(compatible) == 1:
                return compatible[0]
            if len(compatible) > 1:
                ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
                if len({ranks[c['outside']] for c in compatible}) == 1:
                    return compatible[0]
    if not found and siblings:
        # Endocyclic single-heteroatom Markush (e.g. "X = S" lead with "X = O" sibling on a fused ring):
        # match a single ring atom whose symbol+H matches `want` and whose wildcard graph matches every sibling.
        heavy_syms = [k for k, v in want.items() if k != 'H' and v == 1]
        want_h = want.get('H', 0)
        if len(heavy_syms) == 1 and sum(v for k, v in want.items() if k != 'H') == 1:
            target_sym = heavy_syms[0]
            valid_sibs = [s for s in siblings if s is not None and s.GetNumAtoms() == mol.GetNumAtoms()]
            if valid_sibs:
                ring_cands = []
                for atom in mol.GetAtoms():
                    if not atom.IsInRing():
                        continue
                    if atom.GetSymbol() != target_sym or atom.GetTotalNumHs() != want_h:
                        continue
                    k = atom.GetIdx()
                    rw = Chem.RWMol(mol)
                    rw.ReplaceAtom(k, Chem.AtomFromSmarts('*'))
                    for b_obj in list(rw.GetAtomWithIdx(k).GetBonds()):
                        rw.ReplaceBond(b_obj.GetIdx(), Chem.BondFromSmarts('~'))
                    q = rw.GetMol()
                    if q is None:
                        continue
                    ok_all = True
                    diff_any = False
                    for sib in valid_sibs:
                        ms = sib.GetSubstructMatches(q)
                        if not ms:
                            ok_all = False
                            break
                        if any(sib.GetAtomWithIdx(m[k]).GetSymbol() != target_sym for m in ms):
                            diff_any = True
                    if ok_all and diff_any:
                        ring_cands.append(k)
                if len(ring_cands) == 1:
                    k = ring_cands[0]
                    return {'label': label, 'atoms': (k,), 'outside': k, 'is_ring_atom': True}
    return None


def _scheme_identities(scheme):
    found = []
    for item in [*scheme.get('substrates', []), *scheme.get('products', []), *scheme.get('alongside', [])]:
        if not item.get('smiles'):
            continue  # a reagent written as its abbreviation carries no structure
        mol = Chem.MolFromSmiles(item['smiles'])
        atom_labels = item.get('atom_labels') or {}
        if atom_labels:
            rw = Chem.RWMol(mol)
            for k_str in atom_labels:
                if str(k_str).isdigit():
                    idx = int(k_str)
                    if 0 <= idx < rw.GetNumAtoms():
                        rw.ReplaceAtom(idx, Chem.Atom(0))
            mol = rw.GetMol()
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        found += [semantic_key(m) for m in Chem.GetMolFrags(mol, asMols=True)]
    return found


def header_identities(spec):
    """What the header scheme draws, as the page check counts structures (R numbers removed)."""
    return _scheme_identities(spec.get('header') or {})


def sub_scheme_identities(spec):
    """What all bottom sub_schemes draw, as the page check counts structures."""
    found = []
    for sub in spec.get('sub_schemes') or []:
        found += _scheme_identities(sub)
    return found


def _shorten_ring_r_bonds(xy, mol, bond_length):
    """Keep a short real attachment for each R group bonded to a ring vertex."""
    rings = mol.GetRingInfo().AtomRings()
    points = list(xy)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 0:
            continue
        neighbours = [n.GetIdx() for n in atom.GetNeighbors()]
        if len(neighbours) != 1:
            continue
        anchor = neighbours[0]
        ring = next((set(r) for r in rings if anchor in r), None)
        if not ring:
            continue
        cx = sum(points[k][0] for k in ring) / len(ring)
        cy = sum(points[k][1] for k in ring) / len(ring)
        ax, ay = points[anchor]
        # Out of the ring, the way a general scheme has it: the mark sits outside the vertex, and the
        # short bond between them stays visible.
        dx, dy = ax - cx, ay - cy
        length = math.hypot(dx, dy) or 1.0
        stub = 0.75 * float(bond_length)
        points[atom.GetIdx()] = (ax + dx / length * stub, ay + dy / length * stub)
    return points


def _upright_ring(xy, marks):
    """Turn the drawing the little it takes to put a hexagon edge upright.

    A six-ring's edges sit 60 degrees apart, so making one of them vertical is never more than a 30
    degree turn: the angle is reduced modulo 60 and taken on the short side. Anything bigger (which is
    what turning by an edge's own angle produced) tips the rest of the molecule, and that is why a
    product ended up upside down.
    """
    if not marks:
        return xy
    _nickname, _start, _end, _position, _align, _label, edge, *_rest = next(iter(marks.values()))
    ax, ay, bx, by = edge[:4]
    angle = math.degrees(math.atan2(by - ay, bx - ax))
    turn = (90.0 - angle) % 60.0
    if turn > 30.0:
        turn -= 60.0
    if abs(turn) < 1e-6:
        return xy
    xs = [p[0] for p in xy]
    ys = [p[1] for p in xy]
    cx = (min(xs) + max(xs)) / 2
    cy = (min(ys) + max(ys)) / 2
    radians = math.radians(turn)
    c, s = math.cos(radians), math.sin(radians)
    return [((x - cx) * c - (y - cy) * s + cx, (x - cx) * s + (y - cy) * c + cy) for x, y in xy]


def _ring_edge_marks(xy, mol, bond_length, style):
    """Lay out numbered, terminal R marks across an outer aromatic ring edge."""
    from ..render.renderer import _SUPERSCRIPT

    ring_info = mol.GetRingInfo()
    size = style['font_size']
    kekule = Chem.Mol(mol)
    Chem.Kekulize(kekule)
    marks = {}
    used_edges = set()
    for atom in mol.GetAtoms():
        number = atom.GetAtomMapNum()
        if atom.GetAtomicNum() != 0 or not number or atom.GetDegree() != 1:
            continue
        attachment, = atom.GetBonds()
        anchor = attachment.GetOtherAtom(atom)
        index = anchor.GetIdx()
        rings = [ring for ring in ring_info.AtomRings() if index in ring]
        if attachment.GetBondType() != Chem.BondType.SINGLE or len(rings) != 1 or not anchor.GetIsAromatic():
            continue
        edges = [bond for bond in anchor.GetBonds() if bond.GetIsAromatic()
                 and ring_info.NumBondRings(bond.GetIdx()) == 1 and bond.GetIdx() not in used_edges]
        if not edges:
            continue
        ax, ay = xy[index]
        mx, my = xy[atom.GetIdx()]
        axis = 0 if abs(mx - ax) >= abs(my - ay) else 1
        # Which way the R atom lay from its ring atom, used only to prefer the edge on that side.
        sign = math.copysign(1.0, (mx - ax, my - ay)[axis] or 1.0)
        # Prefer a double bond if the stroke can cross both its lines at a clear angle.
        def edge_score(bond):
            other = xy[bond.GetOtherAtomIdx(index)]
            transverse = abs(other[1 - axis] - xy[index][1 - axis])
            double = kekule.GetBondWithIdx(bond.GetIdx()).GetBondType() == Chem.BondType.DOUBLE
            return (double and transverse >= 0.6 * math.dist(other, xy[index]), sign * other[axis])

        edge = max(edges, key=edge_score)
        used_edges.add(edge.GetIdx())
        bx, by = xy[edge.GetOtherAtomIdx(index)]
        x, y = (ax + bx) / 2, (ay + by) / 2
        # The stroke is the normal of the edge it crosses, so it stays square to that edge whatever
        # angle the ring was depicted at: an axis-aligned stroke would cross a slanted edge askew.
        ex, ey = bx - ax, by - ay
        length = math.hypot(ex, ey) or 1.0
        ux, uy = -ey / length, ex / length
        # Point it out of the ring, towards where the R atom was drawn.
        if ux * (mx - x) + uy * (my - y) < 0:
            ux, uy = -ux, -uy
        outside, inside = bond_length * 0.48, bond_length * 0.36
        # Native ChemDraw VariableAttachment sits inside the ring, with the editable
        # GenericNickname R node outside so the bond cleanly crosses the ring edge.
        va_pos = (x - ux * inside, y - uy * inside)
        r_pos = (x + ux * outside, y + uy * outside)
        align = 'Left' if ux > 0.2 else 'Right' if ux < -0.2 else 'Center'
        label = 'R' + _SUPERSCRIPT.get(number, str(number))
        ring_atom_indices = list(rings[0])
        # Collect unsubstituted ring carbons + the source anchor (placed FIRST for semantic readback).
        attach_indices = [index]
        for ridx in ring_atom_indices:
            if ridx == index:
                continue
            ratom = mol.GetAtomWithIdx(ridx)
            if ratom.GetAtomicNum() == 6 and ratom.GetDegree() == 2:
                attach_indices.append(ridx)
        if len(attach_indices) < 2:
            attach_indices = [index] + [ridx for ridx in ring_atom_indices if ridx != index]
        marks[atom.GetIdx()] = (
            f'R{number}', r_pos, va_pos, r_pos, align, label, (ax, ay, bx, by), attach_indices
        )
    return marks


def _shift_obj_x(obj, dx):
    """Translate a manifest object horizontally by dx points."""
    if not dx:
        return
    t = obj.get('type')
    if t == 'molecule':
        obj['coordinates'] = [[px + dx, py] for px, py in obj['coordinates']]
    elif t == 'text':
        obj['position'] = [obj['position'][0] + dx, obj['position'][1]]
    elif t in ('arrow', 'line', 'rectangle'):
        obj['start'] = [obj['start'][0] + dx, obj['start'][1]]
        obj['end'] = [obj['end'][0] + dx, obj['end'][1]]


def _template_mol(tpl):
    """Build an RDKit Mol carrying a 2D conformer from unit-bond y-down template coords."""
    mol = Chem.MolFromSmiles(tpl['smiles'])
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, (px, py) in enumerate(tpl['coords']):
        conf.SetAtomPosition(i, (float(px) * 1.5, -float(py) * 1.5, 0.0))
    mol.AddConformer(conf, assignId=True)
    return mol


def _spread_crowded_header_labels(mol, xy, custom_labels, bond_length, style, size):
    """Fan out colliding degree-1 custom-labeled atoms (e.g. SiO vs R' on a 4-ring header product)
    so their label strings never overlap each other."""
    if not custom_labels:
        return xy
    n = mol.GetNumAtoms()
    points = list(xy)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]

    def _pt_seg_dist(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)

    label_widths = {idx: text_width(lbl, style, size) for idx, lbl in custom_labels.items() if 0 <= idx < n}
    for _pass in range(2):
        for leaf in sorted(label_widths):
            atom = mol.GetAtomWithIdx(leaf)
            if atom.GetDegree() != 1:
                continue
            b_obj = atom.GetBonds()[0]
            if b_obj.GetBondDir() != Chem.BondDir.NONE:
                continue
            hub = b_obj.GetOtherAtomIdx(leaf)
            hx, hy = points[hub]
            lx, ly = points[leaf]
            # Check if leaf collides with any other custom-labeled atom
            lw_leaf = label_widths[leaf]
            crowded = False
            for other, lw_other in label_widths.items():
                if other == leaf:
                    continue
                need_d = max(bond_length * 0.95, 0.5 * (lw_leaf + lw_other) + 2.0)
                if math.hypot(lx - points[other][0], ly - points[other][1]) < need_d:
                    crowded = True
                    break
            if not crowded:
                continue
            best_score = -1e18
            best_pt = (lx, ly)
            for deg in range(0, 360, 10):
                rad = math.radians(deg)
                cx, cy = hx + bond_length * math.cos(rad), hy + bond_length * math.sin(rad)
                d_atoms = min(
                    (math.hypot(cx - points[k][0], cy - points[k][1]) for k in range(n) if k not in (leaf, hub)),
                    default=bond_length * 2.0,
                )
                d_lbls = min(
                    (math.hypot(cx - points[k][0], cy - points[k][1]) - 0.35 * (lw_leaf + label_widths[k])
                     for k in label_widths if k != leaf),
                    default=bond_length * 2.0,
                )
                d_bonds = min(
                    (_pt_seg_dist((cx, cy), points[u], points[v])
                     for u, v in bonds if leaf not in (u, v)),
                    default=bond_length * 2.0,
                )
                score = min(d_atoms, d_bonds, d_lbls)
                if score > best_score:
                    best_score = score
                    best_pt = (cx, cy)
            points[leaf] = best_pt
    return points


def header_objects(spec, style, left, top, *, bond_scale=1.7, header_dict=None, key_prefix='header_',
                   ref_mol=None, contracts_out=None):
    """The general reaction drawn over a scope grid (BJOC 22-127 scheme 2) or a bottom sub_scheme:
    substrates joined by "+", the arrow with its conditions, products, and optional alongside
    reference molecules with their labels."""
    header = spec['header'] if header_dict is None else header_dict
    size = style['font_size']; gap = size * 1.2
    tpl_mol = _template_mol(spec['core_template']) if spec.get('core_template') else None
    def shape(item, side='substrates', fallback_ref=None):
        lbl_text = item.get('label') or ''
        lbl_lines = lbl_text.splitlines() if lbl_text else []
        lbl_w = max(
            (text_width(caption_runs(ln, bold=(i == 0))[0], style, bold=(i == 0))
             for i, ln in enumerate(lbl_lines)),
            default=0.0,
        )
        if item.get('text') and not item.get('smiles'):
            return {'item': item, 'text': True, 'w': max(text_width(item['text'], style), lbl_w),
                    'h': size * 1.6, 'x0': 0.0, 'y0': -size * 0.8, 'dropped': [], 'contracted': [], 'dep_skel': None}
        # The general reaction is drawn larger than the grid below it unless coords/bond_scale specify otherwise.
        header_bond = float(style['bond_length']) * bond_scale
        contracted = []
        dropped_tail = set()
        extra_pts = []
        dep_skel = None
        if item.get('coords') is not None:
            mol = Chem.MolFromSmiles(item['smiles'])
            xy = [(float(px) * header_bond, float(py) * header_bond) for px, py in item['coords']]
        else:
            full_mol = Chem.MolFromSmiles(item['smiles'])
            abbr_groups = item.get('abbreviate')
            ref = (tpl_mol if (side == 'products' and tpl_mol is not None)
                   else (ref_mol if (side == 'products' and ref_mol is not None
                                     and item.get('rotation') is None and not item.get('atom_labels')) else None))
            if abbr_groups:
                contracted = _find_contractable_groups(full_mol, abbr_groups=abbr_groups)
                skel_mol, _o2s, s2o = _skeletonize_for_depiction(full_mol, contracted)
                if ref is None and fallback_ref is not None and side in ('substrates', 'alongside') and skel_mol.GetRingInfo().NumRings() > 0:
                    try:
                        xmcs = rdFMCS.FindMCS(
                            [fallback_ref, skel_mol], timeout=2,
                            ringMatchesRingOnly=True, completeRingsOnly=True,
                            bondCompare=rdFMCS.BondCompare.CompareAny,
                        )
                        if not xmcs.canceled and xmcs.numAtoms >= 4:
                            xq = Chem.MolFromSmarts(xmcs.smartsString)
                            if xq is not None:
                                xm = skel_mol.GetSubstructMatch(xq)
                                if sum(1 for idx in xm if skel_mol.GetAtomWithIdx(idx).IsInRing()) >= 3:
                                    ref = fallback_ref
                    except Exception:
                        pass
                dep_skel, skel_xy, _ = molecule_coordinates(
                    skel_mol, header_bond, ref, any_bond_order=(ref is fallback_ref and fallback_ref is not None),
                )
                xy = [(0.0, 0.0)] * full_mol.GetNumAtoms()
                for s_idx, o_idx in s2o.items():
                    xy[o_idx] = skel_xy[s_idx]
                for grp in contracted:
                    match = grp['atoms']
                    if len(match) <= 1:
                        continue
                    rx, ry = xy[match[0]]
                    ox, oy = xy[grp['outside']]
                    d = math.hypot(rx - ox, ry - oy) or 1.0
                    ux, uy = (rx - ox) / d, (ry - oy) / d
                    for step_n, k in enumerate(match[1:], 1):
                        xy[k] = (rx + ux * 0.6 * step_n, ry + uy * 0.6 * step_n)
                        dropped_tail.add(k)
                    rest_on_left = ox <= rx
                    lbl = grp['left_label'] if rest_on_left else grp['right_label']
                    reach = text_width(lbl, style, size) + 2
                    extra_pts.append((rx + (reach if rest_on_left else -reach), ry))
                mol = full_mol
            else:
                if ref is None and fallback_ref is not None and side in ('substrates', 'alongside') and full_mol.GetRingInfo().NumRings() > 0:
                    try:
                        xmcs = rdFMCS.FindMCS(
                            [fallback_ref, full_mol], timeout=2,
                            ringMatchesRingOnly=True, completeRingsOnly=True,
                            bondCompare=rdFMCS.BondCompare.CompareAny,
                        )
                        if not xmcs.canceled and xmcs.numAtoms >= 4:
                            xq = Chem.MolFromSmarts(xmcs.smartsString)
                            if xq is not None:
                                xm = full_mol.GetSubstructMatch(xq)
                                if sum(1 for idx in xm if full_mol.GetAtomWithIdx(idx).IsInRing()) >= 3:
                                    ref = fallback_ref
                    except Exception:
                        pass
                mol, xy, _ = molecule_coordinates(
                    full_mol, header_bond, ref, any_bond_order=(ref is fallback_ref and fallback_ref is not None),
                )
                dep_skel = mol
        if spec.get('rmark_in_ring') and header_dict is None:
            xy = _shorten_ring_r_bonds(xy, mol, header_bond)
        if item.get('flip_x'):
            hx = sum(x for x, _ in xy) / len(xy)
            xy = [(2 * hx - x, y) for x, y in xy]
        if item.get('flip_y'):
            hy = sum(y for _, y in xy) / len(xy)
            xy = [(x, 2 * hy - y) for x, y in xy]
        # A header item may ask for its own turn (a reagent drawn the other way round in the source
        # figure); otherwise products follow core_template or depiction_rotation.
        turn = item.get('rotation')
        if turn is None and side == 'products' and tpl_mol is None and ref_mol is None and item.get('coords') is None:
            turn = spec.get('depiction_rotation')
        if float(turn or 0):
            # The general reaction above the grid must face the same way as the cells below it.
            angle=math.radians(float(turn))
            c,sn=math.cos(angle),math.sin(angle)
            hx=sum(x for x,_ in xy)/len(xy); hy=sum(y for _,y in xy)/len(xy)
            xy=[((x-hx)*c-(y-hy)*sn+hx, (x-hx)*sn+(y-hy)*c+hy) for x,y in xy]
        custom_labels = {int(k): str(v) for k, v in (item.get('atom_labels') or {}).items() if str(k).isdigit()}
        if custom_labels and item.get('coords') is None:
            xy = _spread_crowded_header_labels(mol, xy, custom_labels, header_bond, style, size)
        marks = _ring_edge_marks(xy, mol, header_bond, style) if (spec.get('rmark_in_ring') and header_dict is None) else {}
        if marks:
            xy = _upright_ring(xy, marks)
            marks = _ring_edge_marks(xy, mol, header_bond, style)
        kept_pts = [xy[k] for k in range(len(xy)) if k not in dropped_tail]
        xs = [p[0] for p in kept_pts] + [p[0] for p in extra_pts]
        ys = [p[1] for p in kept_pts] + [p[1] for p in extra_pts]
        use_dot_ph = (item.get('placeholder_style') or header.get('placeholder_style') or 'label') == 'dot'
        dot_pad = max(3.5, 0.22 * header_bond)
        for atom in mol.GetAtoms():
            idx = atom.GetIdx()
            if idx in marks or idx in dropped_tail:
                continue
            anum = atom.GetAtomicNum()
            if idx not in custom_labels and anum == 6 and not atom.GetFormalCharge():
                continue
            px, py = xy[idx]
            if idx not in custom_labels and anum == 0 and use_dot_ph:
                xs.extend([px - dot_pad, px + dot_pad])
                ys.extend([py - dot_pad, py + dot_pad])
                continue
            if idx in custom_labels:
                lbl = custom_labels[idx]
            elif anum == 0:
                num = atom.GetAtomMapNum()
                lbl = f'R{num}' if num else 'R'
            else:
                nh = atom.GetTotalNumHs()
                lbl = atom.GetSymbol() + ('H' if nh == 1 else f'H{nh}' if nh > 1 else '')
            lw = text_width(lbl, style, size)
            nbs = [xy[nb.GetIdx()][0] for nb in atom.GetNeighbors()]
            mean_nb_x = (sum(nbs) / len(nbs)) if nbs else px
            if mean_nb_x <= px:
                xs.extend([px - size * 0.35, px + max(size * 0.35, lw - size * 0.2)])
            else:
                xs.extend([px - max(size * 0.35, lw - size * 0.2), px + size * 0.35])
            ys.extend([py - size * 0.5, py + size * 0.5])
        for _, start, end, (tx, ty), align, label, _edge, _att, *_extra in marks.values():
            if use_dot_ph:
                xs.extend([start[0] - dot_pad, start[0] + dot_pad, end[0]])
                ys.extend([start[1] - dot_pad, start[1] + dot_pad, end[1]])
            else:
                label_width = text_width(label, style)
                lx = tx - {'Right': label_width, 'Center': label_width / 2, 'Left': 0}[align]
                xs.extend([start[0], end[0], lx, lx + label_width]); ys.extend([start[1], end[1], ty - size, ty])
        w_mol = max(xs) - min(xs)
        slot_w = max(w_mol, lbl_w)
        pad_x = (slot_w - w_mol) / 2.0
        b_displays = _tetrahedral_quaternary_bond_displays(mol, xy, header_bond) if item.get('coords') is None else {}
        return {'item': item, 'mol': mol, 'xy': xy, 'marks': marks, 'w': slot_w, 'h': max(ys) - min(ys),
                'x0': min(xs) - pad_x, 'y0': min(ys), 'contracted': contracted, 'dep_skel': dep_skel,
                'bond_displays': b_displays}
    prods = [shape(i, 'products') for i in header.get('products', [])]
    prod_ref = next(
        (p['dep_skel'] for p in prods if p.get('dep_skel') is not None and p['dep_skel'].GetRingInfo().NumRings() > 0),
        ref_mol,
    )
    subs = [shape(i, 'substrates', fallback_ref=prod_ref) for i in header.get('substrates', [])]
    alongs = [shape(i, 'alongside', fallback_ref=prod_ref) for i in header.get('alongside', [])]
    above = [caption_runs(t) for t in header.get('above', [])]
    below = [caption_runs(t) for t in header.get('below', [])]
    line = size * 1.48
    above_h = len(above) * line + 6
    tallest = max(s['h'] for s in subs + prods + alongs)
    rxn_tallest = max((s['h'] for s in subs + prods), default=tallest)
    mid = top + max(tallest / 2 + gap, above_h + 6)
    # Share one straight horizontal label baseline across substrates, products, and normal-height
    # alongside targets (e.g. Thienamycin beside 3an); decouple only when an alongside target is >2.2x taller.
    unified_labels = (not alongs) or (tallest <= 2.20 * rxn_tallest)
    rxn_label_y = mid + (tallest if unified_labels else rxn_tallest) / 2 + gap * (0.65 if alongs and unified_labels else 0.90) + size
    arrow_len = max([text_width(p, style) for p, _ in above + below] + [6 * style['bond_length']]) + 18
    objects = []; x = left; bottom = mid
    hidden_marks = {}

    def _emit_label_lines(label_text, cx, lbl_y=None):
        nonlocal bottom
        base_y = rxn_label_y if lbl_y is None else lbl_y
        for ln_i, ln in enumerate(label_text.splitlines()):
            plain, runs = caption_runs(ln, bold=(ln_i == 0))
            ly = base_y + ln_i * size * 1.38
            objects.append({'type': 'text', 'text': plain, 'align': 'Center', 'size': size,
                            'position': [cx, ly], **({'runs': runs} if runs else {})})
            bottom = max(bottom, ly + size * 0.35)

    def molecule(s, key, lbl_y=None):
        nonlocal x, bottom
        dx = x + gap - s['x0']; dy = mid - s['y0'] - s['h'] / 2
        if s.get('text'):
            plain = s['item']['text']
            runs = chemical_runs(plain)
            objects.append({'type': 'text', 'id': key, 'text': plain, 'align': 'Center',
                            'size': size, 'position': [x + gap + s['w'] / 2, mid + size * 0.35],
                            **({'runs': runs} if runs else {})})
            bottom = max(bottom, mid + size)
            if s['item'].get('label'):
                _emit_label_lines(s['item']['label'], x + gap + s['w'] / 2, lbl_y=lbl_y)
            x += s['w'] + 2 * gap
            return
        mol_obj = {'type': 'molecule', 'id': key, 'smiles': s['item']['smiles'],
                   'coordinates': [[px + dx, py + dy] for px, py in s['xy']]}
        if s.get('bond_displays'):
            mol_obj['bond_displays'] = s['bond_displays']
        if s['item'].get('color'):
            mol_obj['color'] = s['item']['color']
        objects.append(mol_obj)
        if contracts_out is not None and s.get('contracted'):
            contracts_out[key] = {'smiles': s['item']['smiles'], 'groups': s['contracted'],
                                  'abbreviate': s['item'].get('abbreviate') or []}
        for index, (nickname, r_pos, va_pos, _pos, align, label, edge_coords, attach_indices) in s['marks'].items():
            anchor_idx = attach_indices[0]
            anchor_x, anchor_y = s['xy'][anchor_idx]
            ring_indices = None
            edge_indices = None
            smol = s.get('mol')
            if smol is not None:
                ring_info = smol.GetRingInfo()
                rings = [list(r) for r in ring_info.AtomRings() if anchor_idx in r]
                if len(rings) == 1 and len(rings[0]) == 6 and all(smol.GetAtomWithIdx(k).GetIsAromatic() for k in rings[0]):
                    ring_indices = rings[0]
                    bx, by = edge_coords[2], edge_coords[3]
                    other_idx = min(
                        (k for k in ring_indices if k != anchor_idx),
                        key=lambda k: math.hypot(s['xy'][k][0] - bx, s['xy'][k][1] - by),
                    )
                    edge_indices = (anchor_idx, other_idx)
            mark_color = spec.get('header_mark_color') or s['item'].get('color')
            if not mark_color:
                for ac in s['item'].get('atom_colors') or []:
                    if index in (ac.get('atoms') or []):
                        mark_color = ac.get('color')
                        break
            hidden_marks.setdefault(key, {})[index] = {
                'nickname': nickname,
                'label': label,
                'align': align,
                'r_off': (r_pos[0] - anchor_x, r_pos[1] - anchor_y),
                'va_off': (va_pos[0] - anchor_x, va_pos[1] - anchor_y),
                'attach_indices': attach_indices,
                'ring_indices': ring_indices,
                'edge_indices': edge_indices,
                'size': size,
                'color': mark_color,
            }
        bottom = max(bottom, mid + s['h'] / 2 + gap)
        if s['item'].get('label'):
            _emit_label_lines(s['item']['label'], x + gap + s['w'] / 2, lbl_y=lbl_y)
        x += s['w'] + 2 * gap
    plus_size = round(max(size * 1.45, 12.0), 1)
    for i, s in enumerate(subs):
        if i:
            objects.append({'type': 'text', 'text': '+', 'align': 'Center', 'size': plus_size,
                            'position': [x + gap * 0.5, mid + plus_size * 0.34]})
            x += gap
        molecule(s, f'{key_prefix}{i}')
    start = x; end = x + arrow_len
    objects.append({'type': 'arrow', 'start': [start, mid], 'end': [end, mid]})
    for n, (plain, runs) in enumerate(reversed(above)):
        objects.append({'type': 'text', 'text': plain, 'align': 'Center', 'size': size,
                        'position': [(start + end) / 2, mid - 6 - n * line - size * 0.25], **({'runs': runs} if runs else {})})
    for n, (plain, runs) in enumerate(below):
        by_pos = mid + 6 + size * 0.90 + n * line
        objects.append({'type': 'text', 'text': plain, 'align': 'Center', 'size': size,
                        'position': [(start + end) / 2, by_pos], **({'runs': runs} if runs else {})})
        bottom = max(bottom, by_pos + size * 0.35)
    x = end + gap * 0.5
    for i, s in enumerate(prods):
        molecule(s, f'{key_prefix}p{i}')
    if alongs:
        x += gap * 2.2
        for i, s in enumerate(alongs):
            along_lbl_y = rxn_label_y if unified_labels else max(rxn_label_y, mid + s['h'] / 2 + gap * 0.75 + size)
            molecule(s, f'{key_prefix}a{i}', lbl_y=along_lbl_y)
    return objects, bottom, x, hidden_marks


def _ensure_cdxml_color(root, hex_color):
    """Return the 1-based+2 CDXML color index for a #RRGGBB hex string, adding it to <colortable> if needed."""
    if not hex_color or not isinstance(hex_color, str):
        return None
    h = hex_color.strip().lstrip('#')
    if len(h) != 6:
        return None
    rgb = (int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0)
    ct = root.find('colortable')
    if ct is None:
        ct = ET.SubElement(root, 'colortable')
        ET.SubElement(ct, 'color', {'r': '1', 'g': '1', 'b': '1'})
        ET.SubElement(ct, 'color', {'r': '0', 'g': '0', 'b': '0'})
    entries = list(ct.findall('color'))
    for idx, c in enumerate(entries):
        cr, cg, cb = float(c.get('r', 0)), float(c.get('g', 0)), float(c.get('b', 0))
        if abs(cr - rgb[0]) < 0.01 and abs(cg - rgb[1]) < 0.01 and abs(cb - rgb[2]) < 0.01:
            return str(idx + 2)
    ET.SubElement(ct, 'color', {'r': f'{rgb[0]:.4f}', 'g': f'{rgb[1]:.4f}', 'b': f'{rgb[2]:.4f}'})
    return str(len(entries) + 2)


def _ensure_crossed_ring_edge_double(fragment, atoms, ring_indices, edge_indices):
    """Flip a 6-membered aromatic ring's Kekule alternation when a VariableAttachment crosses a single bond.

    Flipping strictly alternating (1, 2, 1, 2, 1, 2) ring bonds preserves every ring atom's valence
    (1 + 2 = 3 on every vertex, fused or unfused) and puts the double bond directly under the R mark.
    """
    if not ring_indices or len(ring_indices) != 6 or not edge_indices or len(edge_indices) != 2:
        return
    bond_by_pair = {frozenset((b.get('B'), b.get('E'))): b for b in fragment.findall('b')}
    edge_key = frozenset((atoms[edge_indices[0]].get('id'), atoms[edge_indices[1]].get('id')))
    crossed = bond_by_pair.get(edge_key)
    if crossed is None or crossed.get('Order') == '2':
        return
    ring_bonds = []
    for i in range(6):
        u_id = atoms[ring_indices[i]].get('id')
        v_id = atoms[ring_indices[(i + 1) % 6]].get('id')
        b = bond_by_pair.get(frozenset((u_id, v_id)))
        if b is None:
            return
        ring_bonds.append(b)
    orders = [2 if b.get('Order') == '2' else 1 for b in ring_bonds]
    if orders not in ([1, 2, 1, 2, 1, 2], [2, 1, 2, 1, 2, 1]):
        return
    pts = {n.get('id'): tuple(map(float, n.get('p').split()[:2])) for n in atoms if n.get('p')}
    ring_pts = [pts[atoms[i].get('id')] for i in ring_indices if atoms[i].get('id') in pts]
    if len(ring_pts) != 6:
        return
    cx = sum(p[0] for p in ring_pts) / 6.0
    cy = sum(p[1] for p in ring_pts) / 6.0
    for b, order in zip(ring_bonds, orders):
        if order == 2:
            b.attrib.pop('Order', None)
            b.attrib.pop('DoublePosition', None)
        else:
            b.set('Order', '2')
            bp = pts.get(b.get('B'))
            ep = pts.get(b.get('E'))
            if bp is not None and ep is not None:
                cross = (ep[0] - bp[0]) * (cy - bp[1]) - (ep[1] - bp[1]) * (cx - bp[0])
                b.set('DoublePosition', 'Left' if cross > 0 else 'Right')


def _hide_header_attachments(page, object_ids, hidden_marks, root=None, next_id=None, paint_bond=True):
    """Convert aromatic ring header R marks into native ChemDraw VariableAttachment nodes.

    Each R atom stays visible and editable as a GenericNickname bonded to a native
    <n NodeType="VariableAttachment" Attachments="..."/> node inside the ring, so the
    bond cleanly crosses the ring edge (with ChemDraw's native bond-crossing break) and
    moves with the ring when dragged. No fake overlay lines or white-patch masks are used.
    """
    if not hidden_marks:
        return next_id
    if next_id is None:
        next_id = max((int(n.get('id', '0')) for n in (root if root is not None else page).iter()
                       if str(n.get('id', '')).isdigit()), default=1000) + 1
    next_z = max((int(n.get('Z', '0')) for n in (root if root is not None else page).iter()
                  if str(n.get('Z', '')).isdigit()), default=0) + 1
    for key, marks in hidden_marks.items():
        fragment = page.find(f"fragment[@id='{object_ids[key]}']")
        # The renderer writes these explicit-coordinate fragments in input atom order.
        atoms = fragment.findall('n')
        for index, info in marks.items():
            atom = atoms[index]
            nickname = info['nickname'] if isinstance(info, dict) else info
            if atom.get('NodeType') != 'GenericNickname' or atom.get('GenericNickname') != nickname:
                raise ValueError('Could not bind a ring-edge mark to its R atom')
            atom_id = atom.get('id')
            bond, = (b for b in fragment.findall('b') if atom_id in (b.get('B'), b.get('E')))
            va_id = str(next_id); next_id += 1
            anchor_atom = atoms[info['attach_indices'][0]]
            ax, ay = map(float, anchor_atom.get('p').split()[:2])
            if 'va_off' in info:
                va_x, va_y = ax + info['va_off'][0], ay + info['va_off'][1]
                r_x, r_y = ax + info['r_off'][0], ay + info['r_off'][1]
            else:
                va_x, va_y = info['va_pos']
                r_x, r_y = info['r_pos']
            att_ids = ' '.join(atoms[i].get('id') for i in info['attach_indices'])
            # Insert VariableAttachment node inside the same fragment before the bonds,
            # and give the VariableAttachment node, R bond, and R label the highest Z-order
            # so ChemDraw always draws the R bond in front of the crossed ring bond.
            va_z = str(next_z); next_z += 1
            bond_z = str(next_z); next_z += 1
            atom_z = str(next_z); next_z += 1
            va_node = ET.Element('n', {
                'id': va_id,
                'p': f'{va_x:.2f} {va_y:.2f}',
                'Z': va_z,
                'NodeType': 'VariableAttachment',
                'Attachments': att_ids,
            })
            first_bond_pos = next((i for i, ch in enumerate(list(fragment)) if ch.tag == 'b'), len(fragment))
            fragment.insert(first_bond_pos, va_node)
            # Reposition visible GenericNickname R node outside the crossed ring edge.
            atom.set('p', f'{r_x:.2f} {r_y:.2f}')
            atom.set('Z', atom_z)
            atom.attrib.pop('Visible', None)
            color_idx = _ensure_cdxml_color(root, info.get('color')) if root is not None else None
            if color_idx:
                atom.set('color', color_idx)
                if paint_bond:
                    bond.set('color', color_idx)
            # Rewire the bond from the single ring carbon to the VariableAttachment node
            # and move it last in XML + Z-order so it stays on top of every ring bond.
            if bond.get('B') == atom_id:
                bond.set('E', va_id)
            else:
                bond.set('B', va_id)
            bond.set('Z', bond_z)
            bond.attrib.pop('Visible', None)
            fragment.remove(bond)
            fragment.append(bond)
            _ensure_crossed_ring_edge_double(
                fragment, atoms, info.get('ring_indices'), info.get('edge_indices')
            )
            label_el = atom.find('t')
            if label_el is None:
                label_el = ET.SubElement(atom, 't')
            old_runs = list(label_el.findall('s'))
            # Match sibling atom-label font size in the same fragment (e.g. I, NH2, O, N, S, R2)
            # so R1 has identical visual cap height to the rest of the header structure.
            sibling_sizes = [
                s.get('size')
                for n in fragment.findall('n')
                if n is not atom
                for t in n.findall('t')
                for s in t.iter('s')
                if s.get('size')
            ]
            existing_size = (
                max(set(sibling_sizes), key=sibling_sizes.count)
                if sibling_sizes
                else next((s.get('size') for s in old_runs if s.get('size')), None)
            )
            size = float(existing_size) if existing_size else float(info.get('size', 10.0))
            size_str = existing_size if existing_size else f'{size:g}'
            label_el.set('p', f'{r_x:.2f} {r_y + size * 0.35:.2f}')
            label_el.set('LabelJustification', info.get('align', 'Auto'))
            label_el.set('InterpretChemically', 'no')
            label_el.attrib.pop('BoundingBox', None)
            label_el.attrib.pop('Visible', None)
            for s in old_runs:
                label_el.remove(s)
            s_attrs = {'font': '3', 'size': size_str}
            if color_idx:
                s_attrs['color'] = color_idx
            s_el = ET.SubElement(label_el, 's', s_attrs)
            s_el.text = info.get('label', nickname)
    return next_id


def _apply_header_styling(page, object_ids, header, root, next_id, *, key_prefix='header_', contracts=None):
    """Apply optional color, atom_labels, atom_colors/bond_colors, and abbreviations on header/sub-scheme structures."""
    if not isinstance(header, dict):
        return next_id
    items = [
        *((f'{key_prefix}{i}', item) for i, item in enumerate(header.get('substrates') or [])),
        *((f'{key_prefix}p{i}', item) for i, item in enumerate(header.get('products') or [])),
        *((f'{key_prefix}a{i}', item) for i, item in enumerate(header.get('alongside') or [])),
    ]
    contracts = contracts or {}
    for key, item in items:
        if not isinstance(item, dict) or key not in object_ids:
            continue
        eff_ps = item.get('placeholder_style') or header.get('placeholder_style') or 'label'
        has_contract = key in contracts and bool(contracts[key].get('abbreviate'))
        if eff_ps != 'dot' and not has_contract and not any(item.get(k) for k in ('color', 'atom_labels', 'atom_colors', 'bond_colors')):
            continue
        fragment = page.find(f"fragment[@id='{object_ids[key]}']")
        if fragment is None:
            continue
        atoms = [n for n in fragment.findall('n') if n.get('NodeType') != 'VariableAttachment']
        n_atoms = len(atoms)
        bonds_by_pair = {frozenset((b.get('B'), b.get('E'))): b for b in fragment.findall('b')}

        def _paint_el(el, cidx):
            el.set('color', cidx)
            for s in el.iter('s'):
                s.set('color', cidx)

        if item.get('color'):
            base_cidx = _ensure_cdxml_color(root, item.get('color'))
            if base_cidx:
                for n in atoms:
                    if not n.get('color') or n.get('color') == '0':
                        _paint_el(n, base_cidx)
                for b in fragment.findall('b'):
                    if not b.get('color') or b.get('color') == '0':
                        _paint_el(b, base_cidx)

        for spec_col in item.get('atom_colors') or []:
            cidx = _ensure_cdxml_color(root, spec_col.get('color'))
            if not cidx:
                continue
            chosen_ids = set()
            for idx in spec_col.get('atoms') or []:
                if 0 <= idx < n_atoms:
                    _paint_el(atoms[idx], cidx)
                    chosen_ids.add(atoms[idx].get('id'))
            for pair, b in bonds_by_pair.items():
                if pair <= chosen_ids and len(pair) == 2:
                    _paint_el(b, cidx)

        for spec_col in item.get('bond_colors') or []:
            cidx = _ensure_cdxml_color(root, spec_col.get('color'))
            if not cidx:
                continue
            for pair_idx in spec_col.get('bonds') or []:
                if len(pair_idx) == 2 and 0 <= pair_idx[0] < n_atoms and 0 <= pair_idx[1] < n_atoms:
                    b = bonds_by_pair.get(frozenset((atoms[pair_idx[0]].get('id'), atoms[pair_idx[1]].get('id'))))
                    if b is not None:
                        _paint_el(b, cidx)

        atom_labels = item.get('atom_labels') or {}
        if atom_labels:
            sibling_sizes = [
                s.get('size')
                for n in atoms
                for t in n.findall('t')
                for s in t.iter('s')
                if s.get('size')
            ]
            size_str = max(set(sibling_sizes), key=sibling_sizes.count) if sibling_sizes else str(root.get('LabelSize') or '10')
            size_val = float(size_str)
            pts = {n.get('id'): tuple(map(float, n.get('p').split()[:2])) for n in atoms if n.get('p')}
            adj = {}
            for b in fragment.findall('b'):
                u, v = b.get('B'), b.get('E')
                adj.setdefault(u, []).append(v)
                adj.setdefault(v, []).append(u)
            for k_str, lbl_text in atom_labels.items():
                if not str(k_str).isdigit():
                    continue
                idx = int(k_str)
                if not (0 <= idx < n_atoms):
                    continue
                node = atoms[idx]
                nid = node.get('id')
                px, py = pts.get(nid, (0.0, 0.0))
                nbs = [pts[nb] for nb in adj.get(nid, []) if nb in pts]
                mean_nb_x = (sum(p[0] for p in nbs) / len(nbs)) if nbs else px
                rest_on_left = mean_nb_x <= px
                for attr in ('Element', 'NumHydrogens', 'NeedsClean', 'Charge', 'Isotope', 'Radical'):
                    node.attrib.pop(attr, None)
                for old_ch in list(node):
                    node.remove(old_ch)
                if len(nbs) == 1:
                    node.set('NodeType', 'Fragment')
                    node.attrib.pop('GenericNickname', None)
                    nbx, nby = nbs[0]
                    in_frag_id = str(next_id); next_id += 1
                    ecp_id = str(next_id); next_id += 1
                    dum_id = str(next_id); next_id += 1
                    in_b_id = str(next_id); next_id += 1
                    in_frag = ET.SubElement(node, 'fragment', {'id': in_frag_id})
                    ET.SubElement(in_frag, 'n', {'id': ecp_id, 'p': f'{nbx:.2f} {nby:.2f}', 'NodeType': 'ExternalConnectionPoint'})
                    ET.SubElement(in_frag, 'n', {'id': dum_id, 'p': f'{px:.2f} {py:.2f}', 'Element': '0'})
                    ET.SubElement(in_frag, 'b', {'id': in_b_id, 'B': ecp_id, 'E': dum_id})
                else:
                    node.set('Element', '0')
                    node.set('NodeType', 'GenericNickname')
                    node.set('GenericNickname', str(lbl_text))
                is_vertical_short = (len(nbs) == 1 and abs(mean_nb_x - px) < 1.5 and len(str(lbl_text)) <= 2)
                if is_vertical_short:
                    node.attrib.pop('LabelDisplay', None)
                    just = 'Center'
                elif not rest_on_left:
                    node.set('LabelDisplay', 'Right')
                    just = 'Right'
                else:
                    node.attrib.pop('LabelDisplay', None)
                    just = 'Left'
                t_el = ET.SubElement(node, 't', {
                    'id': str(next_id),
                    'p': f'{px:.2f} {py + size_val * 0.35:.2f}',
                    'LabelJustification': just,
                    'LabelAlignment': just,
                    'InterpretChemically': 'no',
                })
                next_id += 1
                s_attrs = {'font': '3', 'size': size_str}
                if node.get('color'):
                    s_attrs['color'] = node.get('color')
                s_el = ET.SubElement(t_el, 's', s_attrs)
                s_el.text = str(lbl_text)

        if has_contract:
            from ..mcp_runtime.figure_house import _abbreviate, _atom_nodes, _Colors, _new_ids
            src_mol = Chem.MolFromSmiles(contracts[key]['smiles'])
            frag_mol = fragment_mol(fragment)
            nodes = _atom_nodes(fragment, frag_mol, src_mol)
            if nodes is not None:
                ids_gen = _new_ids(root)
                _abbreviate(fragment, src_mol, nodes, contracts[key]['abbreviate'], ids_gen, colors=_Colors(root))
                next_id = max(
                    next_id,
                    max((int(n.get('id')) for n in fragment.iter() if n.get('id') and n.get('id').isdigit()), default=next_id) + 1,
                )

        if eff_ps == 'dot':
            # Nature-style schematic colored dot placeholders: suppress generic R-atom text labels
            # while keeping Element="0" for exact semantic readback, and cap each bond tip with a
            # crisp native CDXML solid circle matching the node/bond color.
            custom_idx_set = {int(k) for k in (item.get('atom_labels') or {}) if str(k).isdigit()}
            pts_f = {n.get('id'): tuple(map(float, n.get('p').split()[:2])) for n in fragment.findall('n') if n.get('p')}
            blens_f = [
                math.hypot(pts_f[b.get('E')][0] - pts_f[b.get('B')][0], pts_f[b.get('E')][1] - pts_f[b.get('B')][1])
                for b in fragment.findall('b')
                if b.get('B') in pts_f and b.get('E') in pts_f
            ]
            avg_bl = (sum(blens_f) / len(blens_f)) if blens_f else float(root.get('BondLength') or 14.4)
            dot_r = round(max(2.6, 0.175 * avg_bl), 2)
            max_z = max((int(el.get('Z', '0')) for el in page.iter() if str(el.get('Z', '')).isdigit()), default=0)
            bond_col_by_node = {}
            for b in fragment.findall('b'):
                bc = b.get('color')
                if bc and bc != '0':
                    bond_col_by_node.setdefault(b.get('B'), bc)
                    bond_col_by_node.setdefault(b.get('E'), bc)
            for idx_n, n in enumerate(atoms):
                if idx_n in custom_idx_set:
                    continue
                is_generic = (n.get('NodeType') == 'GenericNickname') or (n.get('Element') == '0' and n.get('NodeType') != 'Fragment')
                if not is_generic or not n.get('p'):
                    continue
                px, py = map(float, n.get('p').split()[:2])
                cidx = n.get('color')
                if not cidx or cidx == '0':
                    cidx = bond_col_by_node.get(n.get('id')) or fragment.get('color') or '3'
                for old_t in list(n.findall('t')):
                    n.remove(old_t)
                n.attrib.pop('NodeType', None)
                n.attrib.pop('GenericNickname', None)
                n.set('Element', '0')
                n.set('Visible', 'no')
                max_z += 1
                x1, y1, x2, y2 = px - dot_r, py - dot_r, px + dot_r, py + dot_r
                ET.SubElement(page, 'graphic', {
                    'id': str(next_id),
                    'Z': str(max_z),
                    'GraphicType': 'Oval',
                    'OvalType': 'Circle Filled',
                    'FillType': 'Solid',
                    'BoundingBox': f'{x1:.2f} {y1:.2f} {x2:.2f} {y2:.2f}',
                    'Center3D': f'{px:.2f} {py:.2f} 0',
                    'MajorAxisEnd3D': f'{x2:.2f} {py:.2f} 0',
                    'MinorAxisEnd3D': f'{px:.2f} {y2:.2f} 0',
                    'color': cidx,
                })
                next_id += 1
    return next_id


def _caption_advance(value, size):
    return value.count('\n')*size*CELL['wrapped_line']+size*CELL['line_advance']+CELL['line_gap']


def _orient_by_varying_site(dep_skel, skel_xy, records, record, spec, bond_length):
    """For an acyclic conserved-core scope with a single varying attachment bond (e.g. Cy-CH2-CH(Ar)-CO2tBu),
    orient the first reference compound canonically:
    1) Varying substituent rises straight UP (-90 deg) from its acyclic branching anchor;
    2) Cyclic / carbon-rich conserved flank sits LEFT and carbonyl / heteroatom flank sits RIGHT;
    3) Right-flank ester/carbonyl C=O points straight DOWN (+90 deg) so -OR/-OtBu points up-RIGHT;
    4) Left-flank achiral -CH2-R zigzag folds up-LEFT rather than hanging straight down.
    Always synchronizes dep_skel's conformer and recomputes Chem.WedgeMolBonds."""
    if any(len(r) == 4 for r in dep_skel.GetRingInfo().AtomRings()):
        return skel_xy
    # Sample up to 8 diverse primary compounds across groups sharing the same accent colour cluster
    # (or across ALL groups when there is only one colour), so multi-partner dual-colour scopes
    # keep each partner's conserved core intact while multi-band single-colour scopes avoid benzene traps.
    gcolors_spec = spec.get('group_colors') or {}
    cur_grp = record.get('group') or ''
    cur_gcol = gcolors_spec.get(cur_grp)
    distinct_gcols = {gcolors_spec.get(r.get('group') or '') for r in records if gcolors_spec.get(r.get('group') or '')}
    same_color_cluster = (len(distinct_gcols) >= 2 and cur_gcol is not None)
    primaries = [
        r for r in records
        if r.get('smiles') and not r.get('secondary_of') and not r.get('drawn_with')
        and r['compound_id'] != record['compound_id']
        and (not same_color_cluster or gcolors_spec.get(r.get('group') or '') == cur_gcol)
    ]
    by_grp = {}
    for r in primaries:
        by_grp.setdefault(r.get('group') or '', []).append(r)
    pool = []
    # Prefer other groups first (most informative for distinguishing global core vs varying substituent),
    # then diverse entries (last, middle, first) from the same group.
    cur_grp = record.get('group') or ''
    other_grps = [g for g in by_grp if g != cur_grp]
    for g in other_grps:
        lst = by_grp[g]
        pool.append(lst[0])
        if len(lst) > 1:
            pool.append(lst[-1])
    if cur_grp in by_grp:
        lst = by_grp[cur_grp]
        for idx_pick in (len(lst) - 1, len(lst) // 2, 0):
            if 0 <= idx_pick < len(lst) and lst[idx_pick] not in pool:
                pool.append(lst[idx_pick])
        for r in lst:
            if r not in pool:
                pool.append(r)
    sample_skels = [dep_skel]
    seen_smi = {record.get('smiles')}
    for r in pool:
        if len(sample_skels) >= 8:
            break
        smi = r.get('smiles')
        if smi in seen_smi:
            continue
        seen_smi.add(smi)
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        abbr_g = (spec.get('abbreviate_by_id') or {}).get(r['compound_id'])
        c_grps = _find_contractable_groups(m, abbr_groups=abbr_g)
        sm, _, _ = _skeletonize_for_depiction(m, c_grps)
        sample_skels.append(sm)
    if len(sample_skels) < 2:
        return skel_xy
    try:
        mcs = rdFMCS.FindMCS(sample_skels, timeout=2, ringMatchesRingOnly=True, completeRingsOnly=True)
        if mcs.canceled or mcs.numAtoms < 4:
            return skel_xy
        q = Chem.MolFromSmarts(mcs.smartsString)
        if q is None:
            return skel_xy
        match = dep_skel.GetSubstructMatch(q)
        if not match:
            return skel_xy
    except Exception:
        return skel_xy

    core_set = set(match)
    # Prune any dangling partial-ring atoms (e.g. a single ipso ring carbon matched by completeRingsOnly)
    # so the attachment bond is cleanly (acyclic_anchor, ring_var_root).
    for ring_t in dep_skel.GetRingInfo().AtomRings():
        rset = set(ring_t)
        if (rset & core_set) and not (rset <= core_set):
            core_set -= rset
    n = dep_skel.GetNumAtoms()
    adj = [[] for _ in range(n)]
    for b in dep_skel.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[u].append(v)
        adj[v].append(u)

    attach_bonds = []
    for u in core_set:
        for v in adj[u]:
            if v not in core_set and dep_skel.GetAtomWithIdx(v).GetAtomicNum() > 0:
                attach_bonds.append((u, v))
    if len(attach_bonds) != 1:
        return skel_xy
    anchor, var_root = attach_bonds[0]
    if dep_skel.GetAtomWithIdx(anchor).IsInRing():
        return skel_xy
    ab = dep_skel.GetBondBetweenAtoms(anchor, var_root)
    if ab is None or ab.GetBondType() != Chem.BondType.SINGLE:
        return skel_xy

    def _comp_in(start, allowed):
        seen = {start}
        stack = [start]
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb in allowed and nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        return seen

    core_nbs = [nb for nb in adj[anchor] if nb in core_set]
    if len(core_nbs) < 2:
        return skel_xy
    flanks = [(nb, _comp_in(nb, core_set - {anchor})) for nb in core_nbs]
    pts = list(skel_xy)

    # Case B: Compact acyclic quaternary/tertiary cap (all conserved flanks are 1-atom stubs, e.g. Me/CO2Et/CN)
    # attached to a varying ring (e.g. Nat. Commun. 2025 Fig. 4). Pose anchor -> var_root straight DOWN (+90 deg)
    # with methyl/alkyl on LEFT, ester/heteroatom stubs on RIGHT, and any ortho ring substituent on RIGHT.
    if all(len(comp) == 1 for _, comp in flanks) and dep_skel.GetAtomWithIdx(var_root).IsInRing():
        ax, ay = pts[anchor]
        vx, vy = pts[var_root]
        cur_a = math.atan2(vy - ay, vx - ax)
        delta = math.pi / 2.0 - cur_a
        ca, sa = math.cos(delta), math.sin(delta)
        pts = [(ax + (px - ax) * ca - (py - ay) * sa, ay + (px - ax) * sa + (py - ay) * ca) for px, py in pts]
        # Mirror horizontally if the simple alkyl/methyl stub sits to the right of heavier/heteroatom stubs
        def _stub_weight(idx):
            a = dep_skel.GetAtomWithIdx(idx)
            slen = int(a.GetIntProp('_cdx_stub_len')) if a.HasProp('_cdx_stub_len') else 0
            return (0 if (a.GetAtomicNum() == 6 and slen == 0) else 1, slen, a.GetAtomicNum())
        lightest = min((nb for nb, _ in flanks), key=_stub_weight)
        heavies = [nb for nb, _ in flanks if nb != lightest]
        ax, ay = pts[anchor]
        mean_hx = sum(pts[k][0] for k in heavies) / len(heavies)
        if pts[lightest][0] > mean_hx:
            pts = [(2.0 * ax - px, py) for px, py in pts]
        # If the varying ring is achiral and carries an ortho substituent on the LEFT (with none on the RIGHT),
        # reflect the varying ring across the vertical anchor -> var_root axis so ortho groups clear left Me.
        var_comp = _comp_in(var_root, set(range(n)) - {anchor})
        if all(dep_skel.GetAtomWithIdx(k).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for k in var_comp):
            ring_exo_xs = []
            for nb_r in adj[var_root]:
                if nb_r == anchor:
                    continue
                for exo in adj[nb_r]:
                    if exo != var_root and not dep_skel.GetAtomWithIdx(exo).IsInRing():
                        ring_exo_xs.append(pts[exo][0] - ax)
            if ring_exo_xs and all(dx < -0.25 * float(bond_length) for dx in ring_exo_xs):
                for k in var_comp:
                    pts[k] = (2.0 * ax - pts[k][0], pts[k][1])
        scale = float(bond_length) / 1.5
        pts = _regularize_acyclic_quaternary_and_y_hubs(dep_skel, pts, float(bond_length), scale=scale)
        conf = dep_skel.GetConformer()
        for idx, (px, py) in enumerate(pts):
            conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
        Chem.WedgeMolBonds(dep_skel, conf)
        return pts

    # 1) Rotate around anchor so anchor -> var_root points straight UP (-90 deg in y-down coords)
    ax, ay = pts[anchor]
    vx, vy = pts[var_root]
    cur_a = math.atan2(vy - ay, vx - ax)
    delta = -math.pi / 2.0 - cur_a
    ca, sa = math.cos(delta), math.sin(delta)
    pts = [(ax + (px - ax) * ca - (py - ay) * sa, ay + (px - ax) * sa + (py - ay) * ca) for px, py in pts]

    # 2) Place cyclic/carbon-rich flank LEFT and carbonyl/heteroatom flank RIGHT
    def _has_carbonyl(comp):
        for k in comp:
            a = dep_skel.GetAtomWithIdx(k)
            if a.GetAtomicNum() == 6:
                for b in a.GetBonds():
                    if b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetAtomicNum() == 8:
                        return True
        return False

    def _left_score(flank):
        nb, comp = flank
        has_ring = any(dep_skel.GetAtomWithIdx(k).IsInRing() for k in comp)
        has_carb = _has_carbonyl(comp)
        is_c_root = dep_skel.GetAtomWithIdx(nb).GetAtomicNum() == 6
        return (1 if has_ring else 0, 0 if has_carb else 1, 1 if is_c_root else 0, len(comp))

    left_flank = max(flanks, key=_left_score)
    right_candidates = [f for f in flanks if f[0] != left_flank[0]]
    right_flank = min(right_candidates, key=_left_score)
    ax, ay = pts[anchor]
    lx = sum(pts[k][0] for k in left_flank[1]) / len(left_flank[1])
    rx = sum(pts[k][0] for k in right_flank[1]) / len(right_flank[1])
    if lx > rx:
        pts = [(2.0 * ax - px, py) for px, py in pts]

    def _reflect_across_ray(points, p0, p1, indices):
        dx, dy = p1[0] - p0[0], p1[1] - p0[1]
        d2 = dx * dx + dy * dy
        if d2 < 1e-6:
            return points
        out = list(points)
        for k in indices:
            px, py = points[k]
            t = ((px - p0[0]) * dx + (py - p0[1]) * dy) / d2
            qx, qy = p0[0] + t * dx, p0[1] + t * dy
            out[k] = (2.0 * qx - px, 2.0 * qy - py)
        return out

    # 3) Canonical right-flank ester/carbonyl posing: C=O straight DOWN (+90 deg), -X up-RIGHT
    r_root, r_comp = right_flank
    r_atom = dep_skel.GetAtomWithIdx(r_root)
    if r_atom.GetAtomicNum() == 6 and not r_atom.IsInRing() and len(adj[r_root]) == 3:
        o_dbl = None
        x_sub = None
        for nb in adj[r_root]:
            if nb == anchor:
                continue
            bo = dep_skel.GetBondBetweenAtoms(r_root, nb)
            if bo is not None and bo.GetBondType() == Chem.BondType.DOUBLE and dep_skel.GetAtomWithIdx(nb).GetAtomicNum() == 8:
                o_dbl = nb
            elif bo is not None and bo.GetBondType() == Chem.BondType.SINGLE:
                x_sub = nb
        if o_dbl is not None and x_sub is not None and pts[o_dbl][1] < pts[r_root][1]:
            cand = _reflect_across_ray(pts, pts[anchor], pts[r_root], r_comp - {r_root})
            if cand[o_dbl][1] > pts[r_root][1] and cand[x_sub][0] > cand[r_root][0] + 0.25 * float(bond_length):
                pts = cand

    # 4) Canonical left-flank achiral -CH2-R horizontal zigzag (lift up-LEFT instead of hanging straight down)
    l_root, l_comp = left_flank
    l_atom = dep_skel.GetAtomWithIdx(l_root)
    if (l_atom.GetAtomicNum() == 6 and not l_atom.IsInRing() and len(adj[l_root]) == 2
            and l_atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED):
        next_l = next((nb for nb in adj[l_root] if nb != anchor), None)
        if next_l is not None and dep_skel.GetAtomWithIdx(next_l).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            if pts[next_l][1] > pts[l_root][1] + 0.25 * float(bond_length):
                cand = _reflect_across_ray(pts, pts[anchor], pts[l_root], l_comp - {l_root})
                if cand[next_l][1] < pts[next_l][1] and cand[next_l][0] < cand[l_root][0]:
                    pts = cand

    scale = float(bond_length) / 1.5
    conf = dep_skel.GetConformer()
    for idx, (px, py) in enumerate(pts):
        conf.SetAtomPosition(idx, (px / scale, -py / scale, 0.0))
    Chem.WedgeMolBonds(dep_skel, conf)
    return pts


def prepare(records,spec):
    style=style_settings(spec); size=style['font_size']
    cm=_cell_metrics(spec)
    line_join=spec.get('line_join', LINE_JOIN)
    usable=style['width_mm']*72/25.4-2*cm['margin']
    refs={}; global_ref=None; prepared=[]; warnings=[]
    tpl_mol=_template_mol(spec['core_template']) if spec.get('core_template') else None
    by_id={r['compound_id']:r for r in records}
    siblings_by_lead={}
    for r in records:
        lead=r.get('drawn_with')
        if lead and r.get('smiles'):
            smol=Chem.MolFromSmiles(r['smiles'])
            if smol is not None:
                siblings_by_lead.setdefault(lead,[]).append(smol)
    for record in records:
        group=record['group']; ref_id=spec.get('core_by_group',{}).get(group)
        full_mol = Chem.MolFromSmiles(record['smiles'])
        # Resolve named definition group (including G = H) and abbreviated groups BEFORE 2D depiction
        # so bulky substituents (Ph, OTMS, Boc, C7H15) are contracted to 1-atom stubs during alignment.
        named = None
        source = spec.get('label_groups_from')
        if source and record['values'].get(source):
            try:
                named = label_group(full_mol, record['values'][source], siblings=siblings_by_lead.get(record['compound_id']))
            except Exception:
                named = None
        protected_atoms = set()
        if named and (named.get('is_hydrogen') or named.get('is_ring_atom')):
            site_idx = named['outside']
            protected_atoms.add(site_idx)
            for ring in full_mol.GetRingInfo().AtomRings():
                if site_idx in ring:
                    protected_atoms.update(ring)
        abbr_groups = (spec.get('abbreviate_by_id') or {}).get(record['compound_id'])
        contracted = _find_contractable_groups(
            full_mol,
            named=(None if (named and (named.get('is_hydrogen') or named.get('is_ring_atom'))) else named),
            abbr_groups=abbr_groups,
            protected_atoms=protected_atoms,
        )
        skel_mol, orig_to_skel, skel_to_orig = _skeletonize_for_depiction(full_mol, contracted)

        if group not in refs and tpl_mol is not None:
            refs[group]=tpl_mol
        elif group not in refs and ref_id:
            if ref_id not in by_id: raise ValueError(f'Unknown reference compound: {ref_id}')
            ref_full = Chem.MolFromSmiles(by_id[ref_id]['smiles'])
            ref_abbr = (spec.get('abbreviate_by_id') or {}).get(ref_id)
            ref_contracted = _find_contractable_groups(ref_full, abbr_groups=ref_abbr)
            ref_skel, _, _ = _skeletonize_for_depiction(ref_full, ref_contracted)
            rdDepictor.Compute2DCoords(ref_skel)
            refs[group] = ref_skel
        elif group not in refs and global_ref is not None:
            # Share orientation across groups when they share a common cyclic core (e.g. Imine scope + Acylsilane scope).
            try:
                xmcs = rdFMCS.FindMCS([global_ref, skel_mol], timeout=2, ringMatchesRingOnly=True, completeRingsOnly=True)
                if not xmcs.canceled and xmcs.numAtoms >= 4:
                    xq = Chem.MolFromSmarts(xmcs.smartsString)
                    if xq is not None:
                        xm = skel_mol.GetSubstructMatch(xq)
                        if any(skel_mol.GetAtomWithIdx(i).IsInRing() for i in xm):
                            cand_ref = global_ref
                            # If a secondary band's elongated derivatives (e.g. bioactive steroids/sugars) stand
                            # upright as tall vertical skyscrapers under global_ref, rotate this band's core copy
                            # +60 deg clockwise so the bulky varying substituent extends horizontally to the right.
                            grp_prim = [
                                r for r in records
                                if r['group'] == group and r.get('smiles')
                                and not r.get('secondary_of') and not r.get('drawn_with')
                            ][:5]
                            if grp_prim and not spec.get('depiction_rotation'):
                                bl_f = float(style['bond_length'])
                                def _grp_max_dims(ref_try):
                                    max_h, max_w, tall_cnt = 0.0, 0.0, 0
                                    for gr in grp_prim:
                                        gm = Chem.MolFromSmiles(gr['smiles'])
                                        if gm is None:
                                            continue
                                        ga = (spec.get('abbreviate_by_id') or {}).get(gr['compound_id'])
                                        gc = _find_contractable_groups(gm, abbr_groups=ga)
                                        gs, _, _ = _skeletonize_for_depiction(gm, gc)
                                        _, gxy, _ = molecule_coordinates(gs, bl_f, ref_try)
                                        gxs = [p[0] for p in gxy]; gys = [p[1] for p in gxy]
                                        gw = max(gxs) - min(gxs); gh = max(gys) - min(gys)
                                        max_w = max(max_w, gw); max_h = max(max_h, gh)
                                        if gh > 1.25 * max(gw, 1.0) and gh > 9.0 * bl_f:
                                            tall_cnt += 1
                                    return max_w, max_h, tall_cnt
                                orig_w, orig_h, orig_tall = _grp_max_dims(global_ref)
                                if orig_tall >= 1 and orig_h > 9.0 * bl_f:
                                    rot_ref = Chem.Mol(global_ref)
                                    rconf = rot_ref.GetConformer()
                                    # +60 deg clockwise in y-down screen coords = -60 deg in y-up RDKit coords
                                    ang = math.radians(-60.0)
                                    ca, sa = math.cos(ang), math.sin(ang)
                                    rpts = [(rconf.GetAtomPosition(i).x, rconf.GetAtomPosition(i).y)
                                            for i in range(rot_ref.GetNumAtoms())]
                                    rcx = sum(x for x, _ in rpts) / len(rpts)
                                    rcy = sum(y for _, y in rpts) / len(rpts)
                                    for i, (px, py) in enumerate(rpts):
                                        rconf.SetAtomPosition(i, (rcx + (px - rcx) * ca - (py - rcy) * sa,
                                                                  rcy + (px - rcx) * sa + (py - rcy) * ca, 0.0))
                                    Chem.WedgeMolBonds(rot_ref, rconf)
                                    rot_w, rot_h, _ = _grp_max_dims(rot_ref)
                                    if rot_h < 0.85 * orig_h and rot_w <= usable - 2.0 * size * cm['pad']:
                                        cand_ref = rot_ref
                            refs[group] = cand_ref
            except Exception:
                pass

        dep_skel, skel_xy, warning = molecule_coordinates(skel_mol, style['bond_length'], refs.get(group))
        if (group not in refs and tpl_mol is None and not ref_id
                and not spec.get('core_mirror') and not float(spec.get('depiction_rotation') or 0)):
            skel_xy = _orient_by_varying_site(dep_skel, skel_xy, records, record, spec, style['bond_length'])
        if group not in refs and spec.get('core_mirror'):
            cx = sum(x for x, _ in skel_xy) / len(skel_xy)
            skel_xy = [(2.0 * cx - x, y) for x, y in skel_xy]
            conf = dep_skel.GetConformer()
            inner = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(dep_skel.GetNumAtoms())]
            icx = sum(x for x, _ in inner) / len(inner)
            for i, (x, y) in enumerate(inner):
                conf.SetAtomPosition(i, (2.0 * icx - x, y, 0.0))
            Chem.WedgeMolBonds(dep_skel, conf)
        if group not in refs and float(spec.get('depiction_rotation') or 0):
            # The first compound of a table fixes the orientation every later cell is aligned to, so
            # turning it turns the whole table: 180 puts a benzothiazole on the left where the source
            # figure has it, instead of the right where RDKit's own depiction does. Both the points
            # and the conformer are turned, each in its own units.
            angle=math.radians(float(spec.get('depiction_rotation')))
            c,sn=math.cos(angle),math.sin(angle)
            cx=sum(x for x,_ in skel_xy)/len(skel_xy); cy=sum(y for _,y in skel_xy)/len(skel_xy)
            skel_xy=[((x-cx)*c-(y-cy)*sn+cx, (x-cx)*sn+(y-cy)*c+cy) for x,y in skel_xy]
            conf=dep_skel.GetConformer()
            inner=[(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(dep_skel.GetNumAtoms())]
            icx=sum(x for x,_ in inner)/len(inner); icy=sum(y for _,y in inner)/len(inner)
            for i,(x,y) in enumerate(inner):
                conf.SetAtomPosition(i, ((x-icx)*c-(y-icy)*sn+icx, (x-icx)*sn+(y-icy)*c+icy, 0.0))
        refs.setdefault(group, dep_skel)
        if global_ref is None:
            global_ref = dep_skel
        if warning: warnings.append({'compound_id':record['compound_id'],'message':warning})

        # Map skeleton coordinates back to full_mol, placing hidden tail atoms neatly along the outward bond.
        xy = [(0.0, 0.0)] * full_mol.GetNumAtoms()
        for s_idx, o_idx in skel_to_orig.items():
            xy[o_idx] = skel_xy[s_idx]
        dropped_tail = set()
        extra_pts = []
        for grp in contracted:
            match = grp['atoms']
            if len(match) <= 1:
                continue
            rx, ry = xy[match[0]]
            ox, oy = xy[grp['outside']]
            d = math.hypot(rx - ox, ry - oy) or 1.0
            ux, uy = (rx - ox) / d, (ry - oy) / d
            for step_n, k in enumerate(match[1:], 1):
                xy[k] = (rx + ux * 0.6 * step_n, ry + uy * 0.6 * step_n)
                dropped_tail.add(k)
            rest_on_left = ox <= rx
            lbl = grp['left_label'] if rest_on_left else grp['right_label']
            reach = text_width(lbl, style, ACS_LABEL_SIZE_FALLBACK) + 2
            extra_pts.append((rx + (reach if rest_on_left else -reach), ry))
        if named and named.get('is_hydrogen'):
            site_idx = named['outside']
            sx, sy = xy[site_idx]
            nbs = [xy[nb.GetIdx()] for nb in full_mol.GetAtomWithIdx(site_idx).GetNeighbors()]
            mx = sum(p[0] for p in nbs) / len(nbs) if nbs else sx - 1.0
            my = sum(p[1] for p in nbs) / len(nbs) if nbs else sy
            dx, dy = sx - mx, sy - my
            dn = math.hypot(dx, dy) or 1.0
            ux, uy = dx / dn, dy / dn
            gx, gy = sx + ux * style['bond_length'], sy + uy * style['bond_length']
            reach = text_width(named['label'], style, ACS_LABEL_SIZE_FALLBACK) + 2
            extra_pts.extend([(gx, gy), (gx + (reach if ux >= 0 else -reach), gy)])
        kept_pts = [xy[k] for k in range(len(xy)) if k not in dropped_tail]
        if dropped_tail:
            # Cap shrunk extent to never exceed the kept skeleton + pad, while adding label width for long groups
            cand_extent = kept_pts + extra_pts
            kept_xs = [p[0] for p in kept_pts]
            kept_ys = [p[1] for p in kept_pts]
            cand_xs = [p[0] for p in cand_extent]
            cand_ys = [p[1] for p in cand_extent]
            # For short abbreviations (<= 3 chars like OMe/CF3), standard cell pad already accommodates the label;
            # only widen beyond kept_pts when the label is longer than 3 chars (e.g. Me3SiO, CO2Me, Alk) or G = H.
            long_extra = [
                pt for pt in extra_pts
            ]
            has_long = any(
                max(len(g['left_label']), len(g['right_label'])) > 3
                for g in contracted if len(g['atoms']) > 1
            ) or bool(named and named.get('is_hydrogen'))
            final_xs = cand_xs if has_long else kept_xs
            final_ys = cand_ys if has_long else kept_ys
            extent = [(min(final_xs), min(final_ys)), (max(final_xs), max(final_ys))]
        else:
            extent = kept_pts + extra_pts
        xs,ys=zip(*extent); pad=size*cm['pad']; molecule_width=max(xs)-min(xs)+2*pad
        if molecule_width>usable:
            raise ValueError(f"Structure {record['compound_id']} exceeds figure width at requested bond length")
        raw={'label':record['label'],**{f['column']:field_text(record,f) for f in spec.get('fields',[])}}
        raw={k:v for k,v in raw.items() if k=='label' or v!=''}  # an empty optional line is not drawn
        plain={k:caption_runs(v,bold=k=='label')[0] for k,v in raw.items()}
        first_runs={k:caption_runs(v,bold=k=='label')[1] for k,v in raw.items()}
        # The number and the values marked inline share one line ("3a, 64%"); the rest, one each.
        inline=['label']+[f['column'] for f in spec.get('fields',[]) if f.get('inline') and f['column'] in raw]
        # The cell is as wide as the structure, or as the widest single value. A shared line may
        # widen it by half again; longer, it breaks after the number instead.
        min_cell_w = cm['min_cell_w']
        pieces=[text_width(v,style,bold=k=='label') for k,v in plain.items()]
        cap_pad = 8 if cm['compact'] else 16
        width=min(max(min_cell_w,molecule_width,min(usable,max(pieces)+cap_pad)),usable)
        shared=_line_width(inline,plain,style,first_runs,line_join=line_join)+cap_pad
        if len(inline)>1 and shared<=min(usable,1.5*width):
            width=max(width,shared)
        elif len(inline)>1:
            inline=['label']  # too long for one line: each value on its own line
        joined=inline if len(inline)>1 else []
        raw={k:(v if k in joined else _wrap_caption(v,width-12,style)) for k,v in raw.items()}
        texts={k:caption_runs(v,bold=k=='label')[0] for k,v in raw.items()}
        runs={k:caption_runs(v,bold=k=='label')[1] for k,v in raw.items()}
        lines=((_caption_advance('',size) if joined else 0)
               +sum(_caption_advance(v,size) for k,v in texts.items() if k not in joined)
               -size*CELL['line_advance']-CELL['line_gap'])
        height=(pad+max(ys)-min(ys)+size*cm['caption_baseline']+lines
                +size*CELL['foot']+cm['foot_gap'])
        # The structure stands in the middle of its cell, over its centred caption.
        shift=pad+(width-molecule_width)/2
        coords=[[x-min(xs)+shift,y-min(ys)+pad] for x,y in xy]
        caption=((_caption_advance('',size) if joined else 0)
                 +sum(_caption_advance(v,size) for k,v in texts.items() if k not in joined))
        bond_displays = _tetrahedral_quaternary_bond_displays(full_mol, coords, style['bond_length'])
        prepared.append({'input':record,'coords':coords,'texts':texts,'runs':runs,'inline':joined,'named':named,
                         'dep_skel':dep_skel,'skel_to_orig':skel_to_orig,'bond_displays':bond_displays,
                         'caption':caption,'caption_width':max([_line_width(joined,texts,style,runs,line_join=line_join)]+
                                                              [text_width(v,style) for k,v in texts.items() if k not in joined]),
                         'width':width,'height':height,'molecule_bottom':max(y for x,y in coords)})
    return prepared,warnings


def create_pages(records,spec,stage,start_index=0):
    style=style_settings(spec); prepared,warnings=prepare(records,spec)
    cm=_cell_metrics(spec)
    line_join=spec.get('line_join', LINE_JOIN)
    first_ref=prepared[0].get('dep_skel') if prepared else None
    width=style['width_mm']*72/25.4; height=style['height_mm']*72/25.4
    margin=cm['margin']; gap=cm['gap']; row_gap=cm['row_gap']; size=style['font_size']; pages=[]; compounds={}
    columns_limit=spec.get('columns')
    row_align=spec.get('row_align','left')
    band_style=spec.get('band_style','rule')
    # Keep first-occurrence group order, and preserve row order within each group.
    groups=list(dict.fromkeys(p['input']['group'] for p in prepared))
    # A secondary product (a minor isomer, a by-product) shares its main product's cell, drawn
    # beside it in grey (Nature Communications PMC13594109, fig. 4: 14b beside 14a).
    minors={}
    for p in prepared:
        if p['input'].get('secondary_of'): minors.setdefault(p['input']['secondary_of'],[]).append(p)
    # Compounds drawn with another's structure (BJOC 22-127: 3q under 3p's NH-Alk) add their
    # caption lines under that structure's and draw nothing of their own.
    family={}
    for p in prepared:
        if p['input'].get('drawn_with'): family.setdefault(p['input']['drawn_with'],[]).append(p)
    family_layout = spec.get('family_layout', 'below')
    family_layout_by_id = spec.get('family_layout_by_id') or {}
    for p in prepared:
        cid_p = p['input']['compound_id']
        extra = family.get(cid_p, [])
        eff_fl = family_layout_by_id.get(cid_p, family_layout)
        use_beside = bool(extra) and (eff_fl == 'beside' or (eff_fl == 'auto' and (len(extra) + 1) >= 4))
        if use_beside:
            fam_items = [p] + extra
            # Align beside R-table into crisp vertical columns: definition | label | value fields
            all_keys = []
            for candidate in ('definition', 'label', *[f['column'] for f in spec.get('fields', []) if f['column'] != 'definition']):
                if any(candidate in q['texts'] for q in fam_items) and candidate not in all_keys:
                    all_keys.append(candidate)
            is_bal = (spec.get('density') == 'balanced')
            col_gap = size * (1.35 if is_bal else 0.95)
            col_widths = {}
            for col_k in all_keys:
                col_widths[col_k] = max(
                    (_line_width([col_k], q['texts'], style, q['runs']) if col_k in q['texts'] else 0.0)
                    for q in fam_items
                )
            fam_w = sum(col_widths.values()) + col_gap * max(0, len(all_keys) - 1)
            row_adv = max(_caption_advance('', size), size * (1.45 if len(fam_items) >= 7 else (1.85 if is_bal else 1.48)))
            fam_h = len(fam_items) * row_adv
            mol_right_local = max(cx for cx, _ in p['coords'])
            beside_pad = 14.0 if is_bal else 6.0
            beside_tx_off = max(p['width'], mol_right_local + size * (1.45 if is_bal else 1.35) + beside_pad) + beside_pad
            p['family'] = extra
            p['family_beside'] = True
            p['beside_cols'] = all_keys
            p['beside_col_widths'] = col_widths
            p['beside_col_gap'] = col_gap
            p['beside_row_adv'] = row_adv
            p['mol_only_width'] = p['width']
            p['beside_tx_off'] = beside_tx_off
            p['fam_block_h'] = fam_h
            p['width'] = min(width - 2 * margin, beside_tx_off + fam_w + 8.0)
            mol_h = p['molecule_bottom'] + size * CELL['foot'] + CELL['foot_gap']
            p['height'] = max(mol_h, fam_h + size * 1.2)
        elif extra:
            p['height']+=sum(q['caption'] for q in extra)
            p['width']=min(width-2*margin,max([p['width']]+[q['caption_width']+16 for q in extra]))
            p['family']=extra
    sidebar_group = spec.get('sidebar_group')
    has_sidebar = bool(
        sidebar_group
        and any(p['input']['group'] == sidebar_group and not p['input'].get('secondary_of') and not p['input'].get('drawn_with') for p in prepared)
        and any(p['input']['group'] != sidebar_group and not p['input'].get('secondary_of') and not p['input'].get('drawn_with') for p in prepared)
    )
    if has_sidebar:
        sidebar_items = [p for p in prepared if p['input']['group'] == sidebar_group and not p['input'].get('secondary_of') and not p['input'].get('drawn_with')]
        arranged = [p for group in groups if group != sidebar_group for p in prepared
                    if p['input']['group'] == group and not p['input'].get('secondary_of') and not p['input'].get('drawn_with')]
        s_plain = caption_runs(sidebar_group)[0]
        sidebar_w = max([text_width(s_plain, style) + 14.0] + [p['width'] for p in sidebar_items])
        sep_x = margin + sidebar_w + gap
        main_left = sep_x + gap
    else:
        sidebar_items = []
        sidebar_w = 0.0
        sep_x = 0.0
        main_left = margin
        arranged=[p for group in groups for p in prepared
                  if p['input']['group']==group and not p['input'].get('secondary_of') and not p['input'].get('drawn_with')]
    manifests=[]; current=None; y=0
    footer='\n'.join(spec.get('footnotes',[]))
    footer=wrap(footer,width-2*margin,style) if footer else ''
    foot_top_pad = 18 if band_style == 'overline' else 14
    bottom=height-margin-((footer.count('\n')+1)*size*1.50+foot_top_pad if footer else 0)
    def new_page():
        index=start_index+len(manifests)
        raw_title=spec['title'] if 'title' in spec else ('Substrate scope' if spec.get('mode','scope')=='scope' else 'Structure–activity relationships')
        title=wrap(raw_title,width-2*margin,style) if raw_title else ''
        conditions=wrap(spec.get('conditions',''),width-2*margin,style)
        objects=[]
        top=margin
        right=margin
        if title:
            objects.append({'type':'text','id':'title','text':title,'position':[margin,top+size],'size':size})
            top+=(title.count('\n')+1)*size*1.5+8
            right=max(right,margin+max((text_width(line,style) for line in title.splitlines()),default=0))
        if conditions:
            runs=caption_runs(conditions)[1]
            objects.append({'type':'text','id':'conditions','text':conditions,'position':[margin,top+size],'size':size,
                            **({'runs':runs} if runs else {})})
            top+=(conditions.count('\n')+1)*size*1.5+8
            right=max(right,margin+max((text_width(line,style) for line in conditions.splitlines()),default=0))
        rules=[]
        header_info=None
        hidden_marks={}
        header_contracts={}
        if index==0 and spec.get('header'):
            # The general reaction stands over the first page's grid, a rule under it;
            # step down header bond scale if the default would overrun the target width.
            req_bs = spec['header'].get('bond_scale')
            scales = (float(req_bs),) if req_bs is not None else (1.7, 1.45, 1.25, 1.0)
            hdr_ref = first_ref if (not spec.get('depiction_rotation') and not spec.get('core_template')) else None
            for bs in scales:
                hdr_c = {}
                drawn,header_bottom,header_right,hidden_marks=header_objects(
                    spec,style,margin,top,bond_scale=bs,ref_mol=hdr_ref,contracts_out=hdr_c
                )
                if header_right <= width - margin or bs == scales[-1]:
                    header_contracts.update(hdr_c)
                    break
            objects+=drawn; right=max(right,header_right)
            header_info=(drawn,header_right)
            if band_style == 'boxed' and any(p['input']['group'] for p in prepared):
                top = header_bottom + size * 0.9 + 4
            else:
                rule={'type':'line','start':[margin,header_bottom+4],'end':[width-margin,header_bottom+4],'style':'line'}
                objects.append(rule); rules.append(rule)
                top=header_bottom+4+size+4
        current={'index':index,'objects':objects,'entries':[],'top':top,'bottom':top,'rules':rules,
                 'right':right,'header':header_info,'hidden_marks':hidden_marks,'header_contracts':header_contracts,
                 'sub_schemes':[],'rows':[],'group':None,
                 'boxed_bands':[],'content_top':top}
        manifests.append(current)
        return current,margin,top
    group_colors = spec.get('group_colors') or {}
    band_subtitles = spec.get('band_subtitles') or {}
    band_divider = spec.get('band_divider') or 'none'
    def band(current,y,name,left_x=None):
        """Open a group: its name on a rule (or soft pill / border box) across the panel."""
        lx = margin if left_x is None else left_x
        base_name = name[:-len(' (continued)')] if name.endswith(' (continued)') else name
        bcolor = group_colors.get(base_name) or group_colors.get(name)
        color_opt = {'color': bcolor} if bcolor else {}
        if band_divider in ('solid', 'dashed') and current['rows']:
            div = {'type': 'line', 'start': [lx, y + 2.0], 'end': [width - margin, y + 2.0],
                   'style': 'dashed' if band_divider == 'dashed' else 'line', 'color': '#888888'}
            current['objects'].append(div)
            current['rules'].append(div)
            y += 10.0
        if band_style == 'overline':
            # Nature-portfolio style: crisp full-width horizontal rule above a flush-left bold heading.
            # When opening the very first band right under a header, reuse the header's bottom rule.
            is_first_under_header = (not current['rows']) and bool(current.get('header')) and (current['group'] is None)
            if is_first_under_header:
                rule_y = y - size - 4.0
                baseline = rule_y + size + 6.0
            else:
                rule_y = y + (12.0 if spec.get('density') == 'balanced' else 8.0)
                use_accent = bool(bcolor) and str(bcolor).upper() not in ('#000000', '#111111', '#222222', '#333333', '#444444')
                ov_rule = {'type': 'line', 'start': [lx, rule_y], 'end': [width - margin, rule_y],
                           'style': 'line', 'line_width': 2.4,
                           'color': (bcolor if use_accent else '#C8C8C8')}
                current['objects'].append(ov_rule)
                current['rules'].append(ov_rule)
                baseline = rule_y + size + 8.0
            heading = wrap(name, width - lx - margin, style)
            runs = [{**r, 'bold': True, **color_opt} for r in heading_runs(heading)]
            current['objects'].append({'type': 'text', 'text': heading, 'runs': runs,
                                       'position': [lx, baseline], 'size': size})
            subtitle = band_subtitles.get(base_name) or band_subtitles.get(name)
            right_edge = lx + text_width(heading.split('\n')[0], style, bold=True)
            if subtitle:
                sub_plain, sub_runs = caption_runs(subtitle)
                sub_x = right_edge + 8.0
                current['objects'].append({
                    'type': 'text', 'text': sub_plain, 'position': [sub_x, baseline], 'size': size,
                    **({'runs': sub_runs} if sub_runs else {}),
                })
                right_edge = sub_x + text_width(sub_plain, style)
            current['right'] = max(current['right'], right_edge)
            return baseline + heading.count('\n') * size * 1.45 + size * 0.45 + (13.0 if spec.get('density') == 'balanced' else 10.0)
        if band_style == 'boxed':
            if current['rows']:
                y += 8.0
            band_top = y + size * 0.65
            baseline = band_top + size * 0.35
            heading = wrap(name, max(80.0, width - lx - margin - 24.0), style).splitlines()[0]
            current['boxed_bands'].append({
                'name': heading, 'base_name': base_name, 'color': bcolor,
                'top': band_top, 'baseline': baseline, 'first_row_idx': len(current['rows']), 'left': lx,
            })
            current['right'] = max(current['right'], lx + text_width(heading, style) + 24.0)
            return band_top + size * 1.1 + 8.0
        if band_style == 'pill':
            label_x = lx + 6.0
            heading = wrap(name, width - label_x - margin - 12.0, style)
            baseline = y + size + 2.0
            rule_y = baseline - size * 0.35
            tw = text_width(heading.split('\n')[0], style)
            pill_right = label_x + tw + 6.0
            after = pill_right + BAND_GAP
            pill_color = bcolor or '#4A6FA5'
            runs = [{**r, **color_opt} for r in heading_runs(heading)]
            pill = {'type': 'rectangle', 'start': [lx, baseline - size * 1.05],
                    'end': [pill_right, baseline + size * 0.35],
                    'color': pill_color, 'fill_type': 'faded', 'round_edge': True, 'background': True}
            current['objects'].extend([
                pill,
                {'type': 'text', 'text': heading, 'runs': runs, 'position': [label_x, baseline], 'size': size},
            ])
            subtitle = band_subtitles.get(base_name) or band_subtitles.get(name)
            if subtitle:
                sub_plain, sub_runs = caption_runs(subtitle)
                sub_x = pill_right + 8.0
                current['objects'].append({
                    'type': 'text', 'text': sub_plain, 'position': [sub_x, baseline], 'size': size,
                    **({'runs': sub_runs} if sub_runs else {}),
                })
                after = sub_x + text_width(sub_plain, style) + BAND_GAP
            if band_divider != 'dashed':
                tail = {'type': 'line', 'start': [after, rule_y], 'end': [width - margin, rule_y],
                        'style': 'line', **color_opt}
                current['objects'].append(tail)
                current['rules'].append(tail)
            current['right'] = max(current['right'], after)
            return baseline + heading.count('\n') * size * 1.5 + size * 0.45 + 8
        label_x=lx+BAND_LEAD+BAND_GAP
        heading=wrap(name,width-label_x-margin-BAND_GAP,style)
        baseline=y+size; rule_y=baseline-size*0.35   # through the middle of the lower-case letters
        after=label_x+text_width(heading.split('\n')[0],style)+BAND_GAP
        runs = [{**r, **color_opt} for r in heading_runs(heading)]
        tail={'type':'line','start':[after,rule_y],'end':[width-margin,rule_y],'style':'line',**color_opt}
        current['objects'] += [{'type':'line','start':[lx,rule_y],'end':[lx+BAND_LEAD,rule_y],'style':'line',**color_opt},
                               tail,
                               {'type':'text','text':heading,'runs':runs,
                                'position':[label_x,baseline],'size':size}]
        current['rules'].append(tail)
        current['right']=max(current['right'],after)
        return baseline+heading.count('\n')*size*1.5+size*0.3+8
    keys=[]   # one per placed compound; a family member is placed inside its main compound's call
    note_pos = spec.get('note_position', 'below')
    note_color = spec.get('note_color')
    def place(current,p,x,y,color=None,ty=None,cx=None,row_mol_bottom=None,row_height=None,collector=None,left_align=False,beside_spec=None,dy_override=None,core_y_override=None):
        key=f'c{len(keys)}'; keys.append(key); cid=p['input']['compound_id']
        text_only=ty is not None   # a compound drawn with another's structure: its caption alone
        dy_mol = 0.0
        if not text_only:
            if dy_override is not None:
                dy_mol = dy_override
            elif row_mol_bottom is not None:
                dy_mol = row_mol_bottom - p['molecule_bottom']
                if not columns:
                    dy_mol /= 2
        objects=[] if text_only else [{'type':'molecule','id':key+'_mol','smiles':p['input']['smiles'],
                  'coordinates':[[a+x,b+y+dy_mol] for a,b in p['coords']],
                  **({'bond_displays':p['bond_displays']} if p.get('bond_displays') else {}),
                  **({'color':color} if color else {})}]
        cell_h=row_height if row_height is not None else p['height']
        beside_main = bool(not text_only and p.get('family_beside'))
        if beside_main and beside_spec is None:
            beside_spec = {
                'cols': p['beside_cols'],
                'widths': p['beside_col_widths'],
                'gap': p['beside_col_gap'],
                'row_adv': p.get('beside_row_adv', max(_caption_advance('', size), size * (1.85 if spec.get('density') == 'balanced' else 1.48))),
            }
        top=ty
        if ty is None:
            if beside_main:
                if core_y_override is not None:
                    # Center the beside R-table vertically against the row's shared core horizontal line
                    ideal_ty = y + core_y_override - p['fam_block_h'] / 2 + size * 0.85
                    ty = max(y + size * 1.1, min(ideal_ty, y + cell_h - p['fam_block_h'] + size))
                else:
                    ty = y + max(size * 1.2, (cell_h - p['fam_block_h']) / 2 + size)
            else:
                mol_bot=row_mol_bottom if row_mol_bottom is not None else p['molecule_bottom']
                ty=y+mol_bot+size*cm['caption_baseline']
        if beside_main:
            cx = x + p['beside_tx_off']
            cap_align = 'Left'
        else:
            cx = x + p['width'] / 2 if cx is None else cx
            cap_align = 'Left' if left_align else 'Center'
        def line(field,at,align):
            runs=p['runs'].get(field)
            extra_color = {}
            if field == 'note' and note_color:
                extra_color['color'] = note_color
                if runs:
                    runs = [{**r, 'color': note_color} for r in runs]
            return {'type':'text','id':key+'_'+field,'text':p['texts'][field],'position':[at,ty],'size':size,
                    'align':align,**extra_color,**({'runs':runs} if runs else {})}
        def emit_captions(start_x):
            nonlocal ty
            if beside_spec is not None:
                lx = start_x
                emitted = set()
                for col_k in beside_spec['cols']:
                    if col_k in p['texts']:
                        objects.append(line(col_k, lx, 'Left'))
                        emitted.add(col_k)
                    lx += beside_spec['widths'][col_k] + beside_spec['gap']
                ty += beside_spec['row_adv']
                for field, value in p['texts'].items():
                    if field in emitted:
                        continue
                    objects.append(line(field, start_x, 'Left'))
                    ty += _caption_advance(value, size)
                return
            if note_pos == 'above' and 'note' in p['texts'] and 'note' not in p['inline']:
                objects.append(line('note', start_x, cap_align))
                ty += _caption_advance(p['texts']['note'], size)
            if p['inline']:
                # One line from separate objects, so each value stays bound to its column.
                lx = start_x if cap_align == 'Left' else start_x - _line_width(p['inline'], p['texts'], style, p['runs'], line_join=line_join) / 2
                for i,field in enumerate(p['inline']):
                    if i:
                        if line_join.strip():
                            objects.append({'type':'text','id':f'{key}_join{i}','text':line_join,'position':[lx,ty],'size':size})
                        lx+=text_width(line_join,style)
                    objects.append(line(field,lx,'Left'))
                    lx+=_line_width([field],p['texts'],style,p['runs'],line_join=line_join)
                ty+=_caption_advance('',size)
            for field,value in p['texts'].items():
                if field in p['inline']: continue
                if note_pos == 'above' and field == 'note': continue
                objects.append(line(field, start_x, cap_align))
                ty+=_caption_advance(value,size)
        emit_captions(cx)
        current['objects'].extend(objects)
        if collector is not None:
            collector['objects'].extend(objects)
        if text_only:
            if left_align:
                entry={'key':key,'cid':cid,'bbox':[cx,top-size,cx+p['caption_width'],ty-size],'text_only':True}
            else:
                half=p['caption_width']/2
                entry={'key':key,'cid':cid,'bbox':[cx-half,top-size,cx+half,ty-size],'text_only':True}
            current['entries'].append(entry)
            compounds[cid]={'input':p['input'],'page':current['index'],'bbox':entry['bbox'],
                            'display':p['texts'],'locked':False}
            if collector is not None:
                collector['entries'].append(entry)
            return ty
        for member in p.get('family',[]):
            ty=place(current,member,x,y,ty=ty,cx=cx,collector=collector,left_align=beside_main,beside_spec=beside_spec)
        entry={'key':key,'cid':cid,'bbox':[x,y,x+p['width'],y+cell_h],'named':p.get('named')}
        current['entries'].append(entry)
        current['bottom']=max(current['bottom'],y+cell_h); current['right']=max(current['right'],x+p['width'])
        compounds[cid]={'input':p['input'],'page':current['index'],'bbox':entry['bbox'],
                        'display':p['texts'],'locked':False}
        if collector is not None:
            collector['entries'].append(entry)

    cells = []
    for main in arranged:
        cell = [main, *minors.get(main['input']['compound_id'], [])]
        cell_width = sum(item['width'] for item in cell) + SECONDARY_GAP * (len(cell) - 1)
        cells.append((cell, cell_width))

    # Without row_align, columns requests a fixed grid. An explicit alignment uses flow
    # layout, where columns caps the number of cells and a wide cell can occupy more space.
    columns = columns_limit if 'row_align' not in spec else None
    column_width = None
    main_usable_p0 = max(120.0, width - main_left - margin) if has_sidebar else width - 2 * margin
    cell_spans = {}
    if columns:
        # A grid of equal columns (BJOC 22-127 scheme 2: four to a row). Wide composite cells
        # (beside R-table families or secondary-product pairs) span 2+ columns automatically;
        # single structures that cannot fit raise an error with the exact arithmetic.
        usable = main_usable_p0
        max_col_w=(usable-gap*(columns-1))/columns
        column_width=max_col_w
        single_cws = sorted(cw for cell, cw in cells if len(cell) == 1 and not cell[0].get('family_beside'))
        median_cw = single_cws[len(single_cws) // 2] if single_cws else column_width
        fit_ratio = (sum(1 for w in single_cws if w <= column_width + 0.01) / len(single_cws)) if single_cws else 0.0
        for idx_c, (cell, cw) in enumerate(cells):
            is_wide_outlier = (
                columns >= 2
                and len(single_cws) >= 3
                and median_cw <= column_width + 0.01
                and fit_ratio >= 0.6
                and cw > 1.25 * median_cw
            )
            if cw <= column_width + 0.01:
                cell_spans[idx_c] = 1
            elif (cell[0].get('family_beside') or len(cell) > 1 or is_wide_outlier) and cw <= usable + 0.01:
                need_span = max(2, math.ceil((cw + gap - 0.01) / (column_width + gap)))
                cell_spans[idx_c] = min(columns, need_span)
            else:
                need=cw*columns+gap*(columns-1)
                need_mm=(need+2*margin+(main_left-margin if has_sidebar else 0))/72*25.4
                raise ValueError(
                    f"{columns} columns do not fit: the widest cell ({cell[0]['input']['compound_id']}) is "
                    f"{cw:.1f} pt at {size:g} pt type and {style['bond_length']:g} pt bonds, so "
                    f"{columns} cells and {columns-1} gaps of {gap} pt need {need:.1f} pt; the page has "
                    f"{usable:.1f} pt ({float(style['width_mm']):g} mm less {margin} pt margins each side, "
                    f"{column_width:.1f} pt a column). Set width_mm to at least {math.ceil(need_mm)}: reduced "
                    f"to {float(style['width_mm']):g} mm for print, the type would be "
                    f"{size*float(style['width_mm'])/need_mm:.1f} pt. Or ask for fewer columns.")
        if cm['compact']:
            # Shrink-wrap column_width to actual content so wide width_mm budgets never stretch dead air.
            fit_col = max((cw for idx_c, (_cell, cw) in enumerate(cells) if cell_spans.get(idx_c, 1) == 1), default=56.0)
            for idx_c, (_cell, cw) in enumerate(cells):
                sp = cell_spans.get(idx_c, 1)
                if sp > 1:
                    fit_col = max(fit_col, (cw - (sp - 1) * gap) / sp)
            column_width = min(max_col_w, max(56.0, fit_col))

    row_buffer = []
    row_group = None
    remaining_width = main_usable_p0

    def _row_left_for(page_obj):
        return main_left if (has_sidebar and page_obj['index'] == 0) else margin

    def _row_usable_for(page_obj):
        return max(120.0, width - _row_left_for(page_obj) - margin)

    def _row_core_ys(members):
        """Return {id(m): core_center_y} when all row members share a cyclic MCS core (>= 3 ring atoms),
        so every shared core ring across the row sits on one razor-straight horizontal line."""
        if len(members) < 2:
            return None
        skels = [m.get('dep_skel') for m in members]
        if any(s is None or m.get('skel_to_orig') is None for s, m in zip(skels, members)):
            return None
        try:
            mcs = rdFMCS.FindMCS(skels, timeout=2, ringMatchesRingOnly=True, completeRingsOnly=True)
            if mcs.canceled or mcs.numAtoms < 3:
                return None
            q = Chem.MolFromSmarts(mcs.smartsString)
            if q is None:
                return None
            out = {}
            for m, s in zip(members, skels):
                match = s.GetSubstructMatch(q)
                if not match:
                    return None
                ring_match = [i for i in match if s.GetAtomWithIdx(i).IsInRing()]
                if len(ring_match) < 3:
                    return None
                s2o = m['skel_to_orig']
                coords = m['coords']
                orig_ys = [coords[s2o[i]][1] for i in ring_match if i in s2o]
                if not orig_ys:
                    return None
                out[id(m)] = sum(orig_ys) / len(orig_ys)
            return out
        except Exception:
            return None

    def flush_row():
        nonlocal current, y
        if not row_buffer:
            return
        all_members = [item for cell, _, _ in row_buffer for item in cell]
        core_ys = _row_core_ys(all_members)
        dy_by_id = None
        target_core_y = None
        if core_ys is not None:
            target_core_y = max(core_ys.values())
            dy_by_id = {id(m): target_core_y - core_ys[id(m)] for m in all_members}
            row_mol_bottom = max(m['molecule_bottom'] + dy_by_id[id(m)] for m in all_members)
            row_height = max(
                (row_mol_bottom + (m['height'] - m['molecule_bottom'])) if not m.get('family_beside')
                else max(row_mol_bottom + size * CELL['foot'] + cm['foot_gap'], m['fam_block_h'] + size * 1.2)
                for m in all_members
            )
        else:
            row_mol_bottom = max(item['molecule_bottom'] for item in all_members)
            row_height = max(item['height'] + row_mol_bottom - item['molecule_bottom'] for item in all_members)
        group_top = y
        row_left = _row_left_for(current)
        opened_band = row_group != current['group']
        if opened_band and row_group:
            band_objects = len(current['objects'])
            band_rules = len(current['rules'])
            band_boxes = len(current['boxed_bands'])
            band_right = current['right']
            group_top = band(current, y, row_group, left_x=row_left)
        if group_top + row_height > bottom:
            # Remove the band if the first row of its group has to start on the next page.
            if opened_band and row_group:
                del current['objects'][band_objects:]
                del current['rules'][band_rules:]
                del current['boxed_bands'][band_boxes:]
                current['right'] = band_right
            continued = current['group'] == row_group
            current, _, group_top = new_page()
            row_left = _row_left_for(current)
            if row_group:
                heading = row_group + ' (continued)' if continued else row_group
                group_top = band(current, group_top, heading, left_x=row_left)
        if group_top + row_height > bottom:
            raise ValueError(f"Compound {all_members[0]['input']['compound_id']} exceeds page height")
        current['group'] = row_group
        y = group_top
        rx = row_left
        if columns:
            # Short rows are centered in the fixed grid, even on a page with no full row.
            used_span = sum(sp for _, _, sp in row_buffer)
            rx += (columns - used_span) * (column_width + gap) / 2
            grid_right = row_left + columns * column_width + (columns - 1) * gap
            current['right'] = max(current['right'], grid_right if cm['compact'] else (width - margin))
        placed_cells = []
        for cell, cell_width, span in row_buffer:
            slot_width = (span * column_width + (span - 1) * gap) if columns else cell_width
            collector = {'objects': [], 'entries': []}
            qx = rx + (slot_width - cell_width) / 2
            for index, item in enumerate(cell):
                if index:
                    previous = cell[index - 1]
                    previous_x = qx - SECONDARY_GAP - previous['width']
                    gap_mid = (previous_x + max(x for x, _ in previous['coords']) +
                               qx + min(x for x, _ in item['coords'])) / 2
                    ys = [pos[1] for pos in previous['coords']]
                    if dy_by_id is not None:
                        dy = dy_by_id[id(previous)]
                    else:
                        dy = row_mol_bottom - previous['molecule_bottom']
                        if not columns:
                            dy /= 2
                    plus_size = round(max(size * 1.45, 12.0), 1)
                    plus = {'type': 'text', 'text': '+', 'align': 'Center', 'size': plus_size,
                            'position': [gap_mid, y + dy + (min(ys) + max(ys)) / 2 + plus_size * 0.34]}
                    current['objects'].append(plus)
                    collector['objects'].append(plus)
                place(current, item, qx, y, None if index == 0 else SECONDARY_COLOR,
                      row_mol_bottom=row_mol_bottom, row_height=row_height, collector=collector,
                      dy_override=(dy_by_id[id(item)] if dy_by_id is not None else None),
                      core_y_override=target_core_y)
                qx += item['width'] + SECONDARY_GAP
            placed_cells.append(collector)
            rx += slot_width + gap
        current['rows'].append({'cells': placed_cells, 'width': rx - gap - row_left,
                                'top': y, 'bottom': y + row_height, 'left': row_left, 'group': row_group})
        y += row_height + row_gap
        row_buffer.clear()
    band_layout = spec.get('band_layout', 'stacked')
    use_tiled_boxes = bool(columns and band_style == 'boxed' and band_layout == 'tiled' and not has_sidebar)

    def _balance_band_rows(row_list, max_cols):
        """Eliminate single-item orphan bottom rows inside a multi-row band when shifting 1 cell down fits."""
        while len(row_list) >= 2 and len(row_list[-1]) == 1 and len(row_list[-2]) >= 2:
            cand = row_list[-2][-1]
            if sum(x[2] for x in row_list[-1]) + cand[2] <= max_cols:
                row_list[-1].insert(0, row_list[-2].pop())
            else:
                break
        return row_list

    if use_tiled_boxes:
        # Group cells into contiguous bands and pack into shared-row tiled grid segments
        # (Nature Catalysis 2024 Fig. 3 style: trailing columns of Band A share a row with Band B's start).
        band_runs = []
        for idx_c, (cell, cw) in enumerate(cells):
            grp = cell[0]['input']['group']
            sp = cell_spans.get(idx_c, 1)
            if band_runs and band_runs[-1][0] == grp:
                band_runs[-1][1].append((cell, cw, sp))
            else:
                band_runs.append((grp, [(cell, cw, sp)]))

        def _pack_greedy(items_in):
            out = []
            buf = []
            s_cur = 0
            for it in items_in:
                if buf and s_cur + it[2] > columns:
                    out.append(buf)
                    buf = []
                    s_cur = 0
                buf.append(it)
                s_cur += it[2]
            if buf:
                out.append(buf)
            return _balance_band_rows(out, columns)

        grid_rows = []  # list of lists of segments: {'group','band_id','col_start','col_end','items','band_opens'}
        for b_id, (grp, grp_items) in enumerate(band_runs):
            has_wide_single = any(sp >= 2 and not cell[0].get('family_beside') for cell, _cw, sp in grp_items)
            shared_placed = False
            if grid_rows and not has_wide_single:
                prev_row = grid_rows[-1]
                used_cols = prev_row[-1]['col_end']
                rem_cols = columns - used_cols
                if rem_cols >= 2:
                    # Check if at least min(len(grp_items), 2) leading cells fit in rem_cols
                    seg_items = []
                    seg_span = 0
                    for it in grp_items:
                        if seg_span + it[2] <= rem_cols:
                            seg_items.append(it)
                            seg_span += it[2]
                        else:
                            break
                    if len(seg_items) >= min(len(grp_items), 2):
                        prev_row.append({
                            'group': grp, 'band_id': b_id,
                            'col_start': used_cols, 'col_end': used_cols + seg_span,
                            'items': seg_items, 'band_opens': True,
                        })
                        rest = grp_items[len(seg_items):]
                        for r_items in _pack_greedy(rest):
                            r_span = sum(x[2] for x in r_items)
                            grid_rows.append([{
                                'group': grp, 'band_id': b_id,
                                'col_start': 0, 'col_end': r_span,
                                'items': r_items, 'band_opens': False,
                            }])
                        shared_placed = True
            if not shared_placed:
                packed_rows = _pack_greedy(grp_items)
                for ri, r_items in enumerate(packed_rows):
                    r_span = sum(x[2] for x in r_items)
                    # Full-width single-band rows containing wide outliers expand evenly across all columns.
                    expand_full = (r_span < columns) and (has_wide_single or (len(packed_rows) == 1 and b_id == len(band_runs) - 1 and r_span > columns // 2))
                    grid_rows.append([{
                        'group': grp, 'band_id': b_id,
                        'col_start': 0, 'col_end': (columns if expand_full else r_span),
                        'items': r_items, 'band_opens': (ri == 0),
                        'expand_full': expand_full,
                    }])

        seen_band_ids = set()
        for g_row in grid_rows:
            if current is None:
                current, _, y = new_page()
            all_members = [item for seg in g_row for cell, _, _ in seg['items'] for item in cell]
            core_ys = _row_core_ys(all_members)
            dy_by_id = None
            target_core_y = None
            if core_ys is not None:
                target_core_y = max(core_ys.values())
                dy_by_id = {id(m): target_core_y - core_ys[id(m)] for m in all_members}
                row_mol_bottom = max(m['molecule_bottom'] + dy_by_id[id(m)] for m in all_members)
                row_height = max(
                    (row_mol_bottom + (m['height'] - m['molecule_bottom'])) if not m.get('family_beside')
                    else max(row_mol_bottom + size * CELL['foot'] + cm['foot_gap'], m['fam_block_h'] + size * 1.2)
                    for m in all_members
                )
            else:
                row_mol_bottom = max(item['molecule_bottom'] for item in all_members)
                row_height = max(item['height'] + row_mol_bottom - item['molecule_bottom'] for item in all_members)
            if any(m.get('family_beside') for m in all_members):
                mol_only_h = max(
                    ((row_mol_bottom + (m['height'] - m['molecule_bottom'])) if not m.get('family_beside')
                     else (row_mol_bottom + size * CELL['foot'] + cm['foot_gap']))
                    for m in all_members
                )
                if row_height > mol_only_h + 12.0:
                    v_shift = (row_height - mol_only_h) / 2.0
                    if dy_by_id is not None:
                        dy_by_id = {k: v + v_shift for k, v in dy_by_id.items()}
                    else:
                        dy_by_id = {id(m): (row_mol_bottom - m['molecule_bottom']) + v_shift for m in all_members}
                    row_mol_bottom += v_shift
                    if target_core_y is not None:
                        target_core_y += v_shift

            opens_full = g_row[0]['band_opens']
            opens_mid = any(seg['band_opens'] for seg in g_row[1:])
            is_comp = (spec.get('density') == 'compact')
            if not current['rows']:
                row_top = y + size * 1.1 + (6.0 if is_comp else 8.0)
            elif opens_full:
                row_top = y + size * 1.15 + (10.0 if is_comp else 16.0)
            elif opens_mid:
                row_top = y + size * 1.15 + (6.0 if is_comp else 10.0)
            else:
                row_top = y

            if row_top + row_height > bottom and current['rows']:
                current, _, y = new_page()
                row_top = y + size * 1.1 + 8.0
                for seg in g_row:
                    if seg['band_id'] in seen_band_ids:
                        seg['continued'] = True
                    seg['band_opens'] = True

            if row_top + row_height > bottom:
                raise ValueError(f"Compound {all_members[0]['input']['compound_id']} exceeds page height")

            row_left = _row_left_for(current)
            grid_right = row_left + columns * column_width + (columns - 1) * gap
            current['right'] = max(current['right'], grid_right if cm['compact'] else (width - margin))
            y = row_top
            placed_cells = []
            seg_records = []
            for seg in g_row:
                seen_band_ids.add(seg['band_id'])
                seg_items = seg['items']
                col_cursor = seg['col_start']
                seg_col_span = seg['col_end'] - seg['col_start']
                seg_used_span = sum(sp for _, _, sp in seg_items)
                if seg.get('expand_full') and seg_used_span < seg_col_span and len(seg_items) >= 1:
                    seg_total_w = seg_col_span * column_width + (seg_col_span - 1) * gap
                    raw_slots = [sp * column_width + (sp - 1) * gap for _, _, sp in seg_items]
                    extra_w = seg_total_w - sum(raw_slots) - gap * (len(seg_items) - 1)
                    slot_widths = [rs + extra_w / len(seg_items) for rs in raw_slots]
                    rx = row_left + seg['col_start'] * (column_width + gap)
                else:
                    slot_widths = [sp * column_width + (sp - 1) * gap for _, _, sp in seg_items]
                    rx = row_left + col_cursor * (column_width + gap)
                    # Center a lone partial full-width non-shared band row
                    if len(g_row) == 1 and seg['col_start'] == 0 and seg['col_end'] < columns and not any(
                        seg['band_id'] == s2['band_id'] for r2 in grid_rows for s2 in r2 if r2 is not g_row
                    ):
                        rx += (columns - seg_used_span) * (column_width + gap) / 2.0
                        seg['col_end'] = columns
                for (cell, cell_width, span), slot_width in zip(seg_items, slot_widths):
                    collector = {'objects': [], 'entries': []}
                    qx = rx + (slot_width - cell_width) / 2.0
                    for index, item in enumerate(cell):
                        if index:
                            previous = cell[index - 1]
                            previous_x = qx - SECONDARY_GAP - previous['width']
                            gap_mid = (previous_x + max(x for x, _ in previous['coords']) +
                                       qx + min(x for x, _ in item['coords'])) / 2
                            ys = [pos[1] for pos in previous['coords']]
                            dy = dy_by_id[id(previous)] if dy_by_id is not None else (row_mol_bottom - previous['molecule_bottom'])
                            plus_size = round(max(size * 1.45, 12.0), 1)
                            plus = {'type': 'text', 'text': '+', 'align': 'Center', 'size': plus_size,
                                    'position': [gap_mid, y + dy + (min(ys) + max(ys)) / 2 + plus_size * 0.34]}
                            current['objects'].append(plus)
                            collector['objects'].append(plus)
                        place(current, item, qx, y, None if index == 0 else SECONDARY_COLOR,
                              row_mol_bottom=row_mol_bottom, row_height=row_height, collector=collector,
                              dy_override=(dy_by_id[id(item)] if dy_by_id is not None else None),
                              core_y_override=target_core_y)
                        qx += item['width'] + SECONDARY_GAP
                    placed_cells.append(collector)
                    rx += slot_width + gap
                seg_records.append({
                    'group': seg['group'],
                    'band_id': seg['band_id'],
                    'col_start': seg['col_start'],
                    'col_end': seg['col_end'],
                    'band_opens': seg['band_opens'],
                    'continued': seg.get('continued', False),
                })
            current['rows'].append({
                'cells': placed_cells, 'width': grid_right - row_left,
                'top': y, 'bottom': y + row_height, 'left': row_left,
                'tiled_segments': seg_records,
            })
            current['tiled_boxed'] = True
            y += row_height + row_gap
    else:
        for idx_c, (cell, cell_width) in enumerate(cells):
            group = cell[0]['input']['group']
            span = cell_spans.get(idx_c, 1)
            if current is None:
                current, _, y = new_page()
                remaining_width = _row_usable_for(current)
            cur_span = sum(sp for _, _, sp in row_buffer)
            if row_buffer and (group != row_group
                               or (columns and cur_span + span > columns)
                               or (not columns and (len(row_buffer) == columns_limit or cell_width > remaining_width))):
                flush_row()
                remaining_width = _row_usable_for(current)
            row_group = group
            row_buffer.append((cell, cell_width, span))
            remaining_width -= cell_width + gap
        flush_row()
    # Bottom synthetic-application / derivatization sub_schemes (same band style & chemistry readback).
    for si, sub in enumerate(spec.get('sub_schemes') or []):
        if current is None:
            current, _, y = new_page()
        sub_y = y + 4.0
        band_objs_n = len(current['objects'])
        band_rules_n = len(current['rules'])
        band_boxes_n = len(current['boxed_bands'])
        band_right_prev = current['right']
        if sub.get('title'):
            sub_y = band(current, sub_y, sub['title'], left_x=margin)
        req_bs = sub.get('bond_scale')
        scales = (float(req_bs),) if req_bs is not None else (1.0, 0.9, 0.8)
        sub_drawn = []
        sub_bottom = sub_y
        sub_right = margin
        sub_contracts = {}
        for bs in scales:
            cand_c = {}
            sub_drawn, sub_bottom, sub_right, _hm = header_objects(
                spec, style, margin, sub_y, bond_scale=bs,
                header_dict=sub, key_prefix=f'sub{si}_', ref_mol=first_ref, contracts_out=cand_c,
            )
            if sub_right <= width - margin or bs == scales[-1]:
                sub_contracts = cand_c
                break
        if sub_bottom > bottom and current['rows']:
            del current['objects'][band_objs_n:]
            del current['rules'][band_rules_n:]
            del current['boxed_bands'][band_boxes_n:]
            current['right'] = band_right_prev
            current, _, sub_y = new_page()
            if sub.get('title'):
                sub_y = band(current, sub_y, sub['title'], left_x=margin)
            sub_contracts = {}
            for bs in scales:
                cand_c = {}
                sub_drawn, sub_bottom, sub_right, _hm = header_objects(
                    spec, style, margin, sub_y, bond_scale=bs,
                    header_dict=sub, key_prefix=f'sub{si}_', ref_mol=first_ref, contracts_out=cand_c,
                )
                if sub_right <= width - margin or bs == scales[-1]:
                    sub_contracts = cand_c
                    break
        current['objects'] += sub_drawn
        current['header_contracts'].update(sub_contracts)
        current['sub_schemes'].append((si, sub, sub_drawn, sub_right))
        current['right'] = max(current['right'], sub_right)
        current['bottom'] = max(current['bottom'], sub_bottom)
        y = sub_bottom + gap
    sidebar_sep_line = None
    if has_sidebar and manifests:
        page0 = manifests[0]
        sy = page0['content_top']
        s_plain, s_runs = caption_runs(sidebar_group)
        s_head_y = sy + size
        page0['objects'].append({'type': 'text', 'text': s_plain, 'position': [margin + sidebar_w / 2, s_head_y],
                                 'size': size, 'align': 'Center', **({'runs': s_runs} if s_runs else {})})
        sy += (s_plain.count('\n') + 1) * size * 1.4 + 6.0
        for item in sidebar_items:
            ix = margin + (sidebar_w - item['width']) / 2
            place(page0, item, ix, sy)
            sy += item['height'] + gap
        sidebar_bottom = sy - gap
        page0['bottom'] = max(page0['bottom'], sidebar_bottom)
        sidebar_sep_line = {'type': 'line', 'start': [sep_x, page0['content_top']],
                            'end': [sep_x, page0['bottom']], 'style': 'dashed', 'color': '#888888'}
        page0['objects'].append(sidebar_sep_line)
    # Crop pages to their actual rows, headers and footnotes.
    for page in manifests:
        if columns:
            page['grid']={'columns':columns,'cell_width':round(column_width,2),'gap':gap,
                          'row_pitch':[round(b['top']-a['top'],2) for a,b in zip(page['rows'],page['rows'][1:])]}
        page_bottom=page['bottom']
        foot_lines = []
        if footer:
            for fline in footer.splitlines():
                fp, fr = footnote_runs(fline)
                foot_lines.append((fp, fr))
            page['right']=max(page['right'],margin+max((text_width(fp,style) for fp,_ in foot_lines),default=0))
        content_w=page['right']-margin
        # Center the general reaction header and any bottom sub_schemes over the panel content width.
        if page.get('header'):
            drawn,header_right=page['header']
            dx=(page['right']-header_right)/2.0
            if dx>0.5:
                for obj in drawn:
                    _shift_obj_x(obj,dx)
        for _si, _sub, sub_drawn, sub_right in page.get('sub_schemes') or []:
            dx = (page['right'] - sub_right) / 2.0
            if dx > 0.5:
                for obj in sub_drawn:
                    _shift_obj_x(obj, dx)
        # Apply horizontal row alignment (center or justify) across rows on this page.
        if row_align in ('center','justify') and page['rows']:
            max_cols=max(len(r['cells']) for r in page['rows'])
            grp_row_counts = Counter(r.get('group') for r in page['rows'])
            for row in page['rows']:
                r_left = row.get('left', margin)
                extra = (page['right'] - r_left) - row['width']
                if extra<=0.5:
                    continue
                ncells=len(row['cells'])
                is_single_row_band = bool(row.get('group')) and grp_row_counts.get(row.get('group'), 0) == 1
                if row_align=='justify' and ncells>=2 and (ncells==max_cols or is_single_row_band):
                    step=extra/(ncells-1)
                    for idx,cinfo in enumerate(row['cells']):
                        dx=idx*step
                        for obj in cinfo['objects']:
                            _shift_obj_x(obj,dx)
                        for entry in cinfo['entries']:
                            entry['bbox'][0]+=dx; entry['bbox'][2]+=dx
                else:
                    dx=extra/2.0
                    for cinfo in row['cells']:
                        for obj in cinfo['objects']:
                            _shift_obj_x(obj,dx)
                        for entry in cinfo['entries']:
                            entry['bbox'][0]+=dx; entry['bbox'][2]+=dx
        page['width']=math.ceil(page['right']+margin)
        for rule in page['rules']:
            rule['end'][0]=page['right']  # each band's rule spans the panel as laid out
        boxed = page.get('boxed_bands') or []
        if page.get('tiled_boxed') and page['rows'] and columns:
            # Draw exact orthogonal stepped/tiled box perimeters and centered soft-grey rounded pills.
            t_rows = page['rows']
            n_rows = len(t_rows)
            row_left = t_rows[0]['left']
            bx_left = max(margin / 2.0, row_left - margin / 2.0)
            bx_right = page['width'] - margin / 2.0
            col_x = [bx_left] + [row_left + c * (column_width + gap) - gap / 2.0 for c in range(1, columns)] + [bx_right]

            # Build per-cell band ownership matrix owner[r][c] = (band_id, group_name, continued)
            owner = [[None] * columns for _ in range(n_rows)]
            band_meta = {}
            for r_idx, row_obj in enumerate(t_rows):
                for seg in row_obj.get('tiled_segments') or []:
                    bid = seg['band_id']
                    if bid not in band_meta:
                        gname = seg['group']
                        disp = (gname + ' (continued)') if seg.get('continued') else gname
                        band_meta[bid] = {
                            'name': disp, 'base_name': gname,
                            'color': group_colors.get(gname) or group_colors.get(disp),
                            'cells': set(),
                        }
                    for c_idx in range(seg['col_start'], min(columns, seg['col_end'])):
                        owner[r_idx][c_idx] = bid
                        band_meta[bid]['cells'].add((r_idx, c_idx))

            # Vertical row boundary y coordinates: shared mid-line when a band spans across r-1 -> r,
            # separate clean gap when a full-width box boundary lies between r-1 and r.
            y_top = [0.0] * n_rows
            y_bot = [0.0] * n_rows
            y_top[0] = t_rows[0]['top'] - size * 1.0 - 6.0
            for r_idx in range(1, n_rows):
                spans_across = any(
                    owner[r_idx - 1][c] is not None and owner[r_idx - 1][c] == owner[r_idx][c]
                    for c in range(columns)
                )
                if spans_across:
                    y_mid = (t_rows[r_idx - 1]['bottom'] + t_rows[r_idx]['top']) / 2.0
                    y_bot[r_idx - 1] = y_mid
                    y_top[r_idx] = y_mid
                else:
                    y_bot[r_idx - 1] = t_rows[r_idx - 1]['bottom'] + 6.0
                    y_top[r_idx] = t_rows[r_idx]['top'] - size * 1.0 - 6.0
            y_bot[n_rows - 1] = t_rows[n_rows - 1]['bottom'] + 6.0
            page_bottom = max(page_bottom, y_bot[n_rows - 1] + 2.0)

            bcol = '#CCCCCC'
            # Collect horizontal and vertical boundary segments; deduplicate shared internal walls.
            h_edges = set()  # (round_y, c_start, c_end)
            v_edges = set()  # (c_line, r_idx)
            pill_cuts = []   # (y_val, pill_x1, pill_x2, cx, baseline, meta)

            for bid, meta in band_meta.items():
                bcells = meta['cells']
                if not bcells:
                    continue
                min_r = min(r for r, _ in bcells)
                top_cols = sorted(c for r, c in bcells if r == min_r)
                # Pill sits centered on the band's topmost horizontal run
                px_start = col_x[top_cols[0]]
                px_end = col_x[top_cols[-1] + 1]
                py = y_top[min_r]
                cx = (px_start + px_end) / 2.0
                heading = wrap(meta['name'], max(80.0, px_end - px_start - 20.0), style).splitlines()[0]
                tw = text_width(heading, style, bold=True)
                pill_pad_x = 10.0
                pill_x1 = max(px_start + 6.0, cx - tw / 2.0 - pill_pad_x)
                pill_x2 = min(px_end - 6.0, cx + tw / 2.0 + pill_pad_x)
                baseline = py + size * 0.35
                pill_cuts.append((py, pill_x1, pill_x2, cx, baseline, heading, meta['color']))

                for r, c in bcells:
                    if (r - 1, c) not in bcells:
                        h_edges.add((round(y_top[r], 2), c))
                    if (r + 1, c) not in bcells:
                        h_edges.add((round(y_bot[r], 2), c))
                    if (r, c - 1) not in bcells:
                        v_edges.add((c, r))
                    if (r, c + 1) not in bcells:
                        v_edges.add((c + 1, r))

            # Merge collinear horizontal edges and split around any pill on the same y line.
            h_by_y = {}
            for y_r, c in h_edges:
                h_by_y.setdefault(y_r, set()).add(c)
            for y_r, cset in h_by_y.items():
                cols_sorted = sorted(cset)
                runs_c = []
                for c in cols_sorted:
                    if runs_c and runs_c[-1][1] == c:
                        runs_c[-1][1] = c + 1
                    else:
                        runs_c.append([c, c + 1])
                pills_here = [(px1, px2) for py, px1, px2, *_ in pill_cuts if abs(round(py, 2) - y_r) <= 0.1]
                for c0, c1 in runs_c:
                    segs_x = [(col_x[c0], col_x[c1])]
                    for px1, px2 in sorted(pills_here):
                        nxt = []
                        for sx1, sx2 in segs_x:
                            if px2 <= sx1 + 0.5 or px1 >= sx2 - 0.5:
                                nxt.append((sx1, sx2))
                            else:
                                if px1 > sx1 + 0.5:
                                    nxt.append((sx1, px1))
                                if px2 < sx2 - 0.5:
                                    nxt.append((px2, sx2))
                        segs_x = nxt
                    for sx1, sx2 in segs_x:
                        page['objects'].append({'type': 'line', 'start': [sx1, y_r], 'end': [sx2, y_r], 'style': 'line', 'color': bcol})

            # Merge collinear vertical edges along each column divider c_line
            v_by_c = {}
            for c_line, r in v_edges:
                v_by_c.setdefault(c_line, []).append((y_top[r], y_bot[r]))
            for c_line, segs_y in v_by_c.items():
                segs_y.sort()
                merged_y = []
                for sy1, sy2 in segs_y:
                    if merged_y and abs(merged_y[-1][1] - sy1) <= 0.5:
                        merged_y[-1][1] = sy2
                    else:
                        merged_y.append([sy1, sy2])
                vx = col_x[c_line]
                for sy1, sy2 in merged_y:
                    page['objects'].append({'type': 'line', 'start': [vx, sy1], 'end': [vx, sy2], 'style': 'line', 'color': bcol})

            # Emit soft-grey rounded pills + bold headings
            for py, pill_x1, pill_x2, cx, baseline, heading, bcolor in pill_cuts:
                pill_y1 = baseline - size * 1.05
                pill_y2 = baseline + size * 0.38
                t_runs = [{**r, 'bold': True, **({'color': bcolor} if bcolor else {})} for r in heading_runs(heading)]
                page['objects'].extend([
                    {'type': 'rectangle', 'start': [pill_x1, pill_y1], 'end': [pill_x2, pill_y2],
                     'color': '#E6E8EC', 'fill_type': 'solid', 'round_edge': True, 'background': True},
                    {'type': 'text', 'text': heading, 'runs': t_runs,
                     'position': [cx, baseline], 'size': size, 'align': 'Center'},
                ])
        elif boxed:
            for bi, bb in enumerate(boxed):
                next_idx = boxed[bi + 1]['first_row_idx'] if bi + 1 < len(boxed) else len(page['rows'])
                band_rows = page['rows'][bb['first_row_idx']:next_idx]
                bx1 = max(margin / 2, bb['left'] - margin / 2)
                bx2 = page['width'] - margin / 2
                by1 = bb['top']
                by2 = max((r['bottom'] for r in band_rows), default=bb['baseline'] + size * 1.2) + 6.0
                cx = (bx1 + bx2) / 2.0
                tw = text_width(bb['name'], style, bold=True)
                pill_pad_x = 10.0
                pill_x1 = max(bx1 + 6.0, cx - tw / 2.0 - pill_pad_x)
                pill_x2 = min(bx2 - 6.0, cx + tw / 2.0 + pill_pad_x)
                pill_y1 = bb['baseline'] - size * 1.05
                pill_y2 = bb['baseline'] + size * 0.38
                gap_l = pill_x1
                gap_r = pill_x2
                bcol = '#CCCCCC'
                t_runs = [{**r, 'bold': True, **({'color': bb['color']} if bb.get('color') else {})}
                          for r in heading_runs(bb['name'])]
                page['objects'].extend([
                    {'type': 'line', 'start': [bx1, by1], 'end': [gap_l, by1], 'style': 'line', 'color': bcol},
                    {'type': 'line', 'start': [gap_r, by1], 'end': [bx2, by1], 'style': 'line', 'color': bcol},
                    {'type': 'line', 'start': [bx1, by1], 'end': [bx1, by2], 'style': 'line', 'color': bcol},
                    {'type': 'line', 'start': [bx2, by1], 'end': [bx2, by2], 'style': 'line', 'color': bcol},
                    {'type': 'line', 'start': [bx1, by2], 'end': [bx2, by2], 'style': 'line', 'color': bcol},
                    {'type': 'rectangle', 'start': [pill_x1, pill_y1], 'end': [pill_x2, pill_y2],
                     'color': '#E6E8EC', 'fill_type': 'solid', 'round_edge': True, 'background': True},
                    {'type': 'text', 'text': bb['name'], 'runs': t_runs,
                     'position': [cx, bb['baseline']], 'size': size, 'align': 'Center'},
                ])
                page_bottom = max(page_bottom, by2 + 2.0)
        if page['index'] == 0 and sidebar_sep_line is not None:
            sidebar_sep_line['end'][1] = page_bottom
        if foot_lines:
            if band_style == 'overline':
                page['objects'].append({
                    'type': 'line',
                    'start': [margin, page_bottom + 8.0],
                    'end': [page['right'], page_bottom + 8.0],
                    'style': 'line',
                    'line_width': 0.8,
                    'color': '#CCCCCC',
                })
            foot_top = page_bottom + foot_top_pad + size
            for fi, (fp, fr) in enumerate(foot_lines):
                page['objects'].append({
                    'type': 'text',
                    'id': ('footnotes' if fi == 0 else f'footnotes_{fi}'),
                    'text': fp,
                    'position': [margin, foot_top + fi * size * 1.50],
                    'size': size,
                    **({'runs': fr} if fr else {}),
                })
            page_bottom += foot_top_pad + len(foot_lines) * size * 1.50
        page['height']=math.ceil(page_bottom+margin)
        if spec.get('border'):
            bcol=spec['border'] if isinstance(spec['border'],str) else '#CCCCCC'
            page['objects'].insert(0,{'type':'rectangle','start':[margin/2,margin/2],
                                      'end':[page['width']-margin/2,page['height']-margin/2],
                                      'color':bcol,'fill_type':'none','round_edge':True,'background':True})
    stage=Path(stage)
    for page in manifests:
        name=f"page-{page['index']+1:03d}.cdxml"
        manifest=stage/f"page-{page['index']+1:03d}.manifest.json"
        write_json(manifest,{'style':{k:style[k] for k in ('font','font_size','bond_length','line_width','bold_width','hash_spacing','margin_width') if k in style},'objects':page['objects']})
        result=compose_chemical_figure(str(manifest),str(stage/name))
        tree=ET.parse(stage/name); root=tree.getroot(); native_page=root.find('page')
        root.set('BoundingBox',f"0 0 {page['width']:g} {page['height']:g}")
        native_page.set('BoundingBox',f"0 0 {page['width']:g} {page['height']:g}")
        native_page.set('WidthPages',str(max(1, math.ceil(page['width'] / 500.0))))
        native_page.set('HeightPages',str(max(1, math.ceil(page['height'] / 700.0))))
        ids=result['metadata']['object_ids']
        next_id=max(int(n.get('id','0')) for n in root.iter() if str(n.get('id','')).isdigit())+1
        next_id=_hide_header_attachments(
            native_page, ids, page['hidden_marks'], root=root, next_id=next_id,
            paint_bond=spec.get('highlight_attaching_bond', True) is not False,
        )
        next_id=_apply_header_styling(
            native_page, ids, spec.get('header'), root, next_id,
            key_prefix='header_', contracts=page.get('header_contracts'),
        )
        for si, sub, _sd, _sr in page.get('sub_schemes') or []:
            next_id=_apply_header_styling(
                native_page, ids, sub, root, next_id,
                key_prefix=f'sub{si}_', contracts=page.get('header_contracts'),
            )
        # Render superscript digits on numbered GenericNickname labels (R2 -> R²) without formula-mode subscripting.
        for gnode in native_page.iter('n'):
            if gnode.get('NodeType') != 'GenericNickname':
                continue
            gt = gnode.find('t')
            if gt is None or not any(ch in '\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079' for ch in ''.join(gt.itertext())):
                continue
            gt.set('InterpretChemically', 'no')
            for gs in gt.findall('s'):
                gface = gs.get('face')
                if gface == '96':
                    gs.attrib.pop('face', None)
                elif gface == '97':
                    gs.set('face', '1')
        for entry in page['entries']:
            record=compounds[entry['cid']]; key=entry['key']
            group=ET.SubElement(native_page,'group',{'id':str(next_id)});next_id+=1
            object_ids={'group':group.get('id'),'fragment':ids.get(key+'_mol'),'label':ids[key+'_label'],
                        'fields':{f['column']:ids[key+'_'+f['column']] for f in spec.get('fields',[])
                                  if key+'_'+f['column'] in ids}}
            joins=[ids[k] for k in ids if k.startswith(key+'_join')]  # the ", " of a shared line
            for oid in [o for o in [object_ids['fragment'],object_ids['label'],*object_ids['fields'].values(),*joins] if o]:
                node=next(n for n in native_page if n.get('id')==oid)
                native_page.remove(node);group.append(node)
            if entry.get('named'):
                next_id=_draw_as_label(
                    group.find('fragment'), record['input']['smiles'], entry['named'], next_id,
                    bond_length=float(style['bond_length']),
                )
            record['objects']=object_ids
            # A compound drawn with another's structure has none of its own to read back.
            record['displayed_identity']=None if entry.get('text_only') else semantic_key(fragment_mol(group.find('fragment')))
        tree.write(stage/name,encoding='utf-8',xml_declaration=True)
        pages.append({'file':name,'width_pt':page['width'],'height_pt':page['height'],
                      **({'grid':page['grid']} if page.get('grid') else {})})
    return pages,compounds,warnings


ACS_LABEL_SIZE_FALLBACK = 10.0


def _draw_as_label(fragment, smiles, named, next_id, bond_length=14.4):
    """Contract a named substituent into one labelled node that keeps it whole (ChemDraw's
    NodeType="Fragment" abbreviation), as house-style abbreviations are drawn.

    When ``named['is_hydrogen']`` is True (e.g. ``G = H`` on a Markush family lead), appends a
    visible ``NodeType="Fragment"`` marker bonded to the inferred substitution site whose hidden
    inner fragment is a single hydrogen so semantic readback stays identical to the parent molecule.
    """
    from ..mcp_runtime.figure_house import _atom_nodes, _contract, _char_width, _label_width
    from ..constants import ACS_LABEL_FACE, ACS_LABEL_FONT, ACS_LABEL_SIZE
    from ..render.renderer import _IDGen
    src = Chem.MolFromSmiles(smiles)
    nodes = _atom_nodes(fragment, fragment_mol(fragment), src)
    if nodes is None:
        return next_id
    ids = _IDGen(next_id)
    if named.get('is_ring_atom'):
        site_node = nodes[named['outside']]
        sx, sy = map(float, site_node.get('p').split()[:2])
        sibling_sizes = [
            s.get('size')
            for n in fragment.findall('n')
            if n is not site_node and n.get('NodeType') not in ('Fragment', 'GenericNickname')
            for t in n.findall('t')
            for s in t.iter('s')
            if s.get('size')
        ]
        size_str = max(set(sibling_sizes), key=sibling_sizes.count) if sibling_sizes else str(ACS_LABEL_SIZE)
        size_val = float(size_str)
        for old_t in list(site_node.findall('t')):
            site_node.remove(old_t)
        site_node.attrib.pop('LabelDisplay', None)
        label_text = str(named['label'])
        w = _label_width(label_text) * (size_val / 10.0)
        t_el = ET.SubElement(site_node, 't', {
            'id': str(ids.next()),
            'p': f'{sx:.2f} {sy + 0.352 * size_val:.2f}',
            'BoundingBox': f'{sx - w / 2:.2f} {sy - 0.752 * size_val:.2f} {sx + w / 2:.2f} {sy:.2f}',
            'LabelJustification': 'Center',
            'LabelAlignment': 'Center',
            'InterpretChemically': 'no',
        })
        s_attrs = {'font': ACS_LABEL_FONT, 'size': size_str, 'color': site_node.get('color') or '0', 'face': ACS_LABEL_FACE}
        ET.SubElement(t_el, 's', s_attrs).text = label_text
        return max(int(n.get('id')) for n in fragment.iter() if n.get('id') and n.get('id').isdigit()) + 1

    if named.get('is_hydrogen'):
        site_node = nodes[named['outside']]
        site_id = site_node.get('id')
        sx, sy = map(float, site_node.get('p').split()[:2])
        pts = {n.get('id'): tuple(map(float, n.get('p').split()[:2])) for n in fragment.findall('n') if n.get('p')}
        nbs = []
        for b in fragment.findall('b'):
            if b.get('B') == site_id and b.get('E') in pts:
                nbs.append(pts[b.get('E')])
            elif b.get('E') == site_id and b.get('B') in pts:
                nbs.append(pts[b.get('B')])
        mx = sum(p[0] for p in nbs) / len(nbs) if nbs else sx - 1.0
        my = sum(p[1] for p in nbs) / len(nbs) if nbs else sy
        dx, dy = sx - mx, sy - my
        dn = math.hypot(dx, dy) or 1.0
        ux, uy = dx / dn, dy / dn
        gx, gy = sx + ux * bond_length, sy + uy * bond_length
        max_z = max((int(el.get('Z', '0')) for el in fragment.iter() if str(el.get('Z', '')).isdigit()), default=0)
        g_id = str(ids.next())
        ecp_id = str(ids.next())
        h_id = str(ids.next())
        in_frag_id = str(ids.next())
        in_bond_id = str(ids.next())
        t_id = str(ids.next())
        out_bond_id = str(ids.next())
        label_text = str(named['label'])
        rest_on_left = sx <= gx
        g_attrs = {'id': g_id, 'p': f'{gx:.2f} {gy:.2f}', 'Z': str(max_z + 1), 'NodeType': 'Fragment'}
        if site_node.get('color'):
            g_attrs['color'] = site_node.get('color')
        if not rest_on_left:
            g_attrs['LabelDisplay'] = 'Right'
        g_node = ET.Element('n', g_attrs)
        in_frag = ET.SubElement(g_node, 'fragment', {'id': in_frag_id})
        ET.SubElement(in_frag, 'n', {'id': ecp_id, 'p': f'{sx:.2f} {sy:.2f}', 'NodeType': 'ExternalConnectionPoint'})
        ET.SubElement(in_frag, 'n', {'id': h_id, 'p': f'{gx:.2f} {gy:.2f}', 'Element': '1', 'NumHydrogens': '0'})
        ET.SubElement(in_frag, 'b', {'id': in_bond_id, 'B': ecp_id, 'E': h_id})
        w = _label_width(label_text)
        if rest_on_left:
            tx = gx - _char_width(label_text[0]) / 2
            t_attrs = {
                'id': t_id, 'p': f'{tx:.2f} {gy + 3.52:.2f}',
                'BoundingBox': f'{tx:.2f} {gy - 7.52:.2f} {tx + w:.2f} {gy:.2f}',
                'LabelJustification': 'Left', 'LabelAlignment': 'Left',
                'InterpretChemically': 'no',
            }
        else:
            bx = gx + _char_width(label_text[-1]) / 2 - w
            t_attrs = {
                'id': t_id, 'p': f'{gx:.2f} {gy + 3.52:.2f}',
                'BoundingBox': f'{bx:.2f} {gy - 7.52:.2f} {bx + w:.2f} {gy:.2f}',
                'LabelJustification': 'Right', 'LabelAlignment': 'Right',
                'InterpretChemically': 'no',
            }
        t_el = ET.SubElement(g_node, 't', t_attrs)
        s_attrs = {'font': ACS_LABEL_FONT, 'size': str(ACS_LABEL_SIZE), 'color': site_node.get('color') or '0'}
        ET.SubElement(t_el, 's', s_attrs).text = label_text
        first_bond_pos = next((i for i, ch in enumerate(list(fragment)) if ch.tag == 'b'), len(fragment))
        fragment.insert(first_bond_pos, g_node)
        b_attrs = {'id': out_bond_id, 'Z': str(max_z + 2), 'B': site_id, 'E': g_id}
        if site_node.get('color'):
            b_attrs['color'] = site_node.get('color')
        fragment.append(ET.Element('b', b_attrs))
        return max(int(n.get('id')) for n in fragment.iter() if n.get('id') and n.get('id').isdigit()) + 1

    root = named['atoms'][0]
    expansion = Chem.MolFragmentToSmiles(src, atomsToUse=list(named['atoms']), rootedAtAtom=root, canonical=False)
    _contract(fragment, nodes, named['atoms'], named['outside'], expansion, named['label'], named['label'], ids)
    return max(int(n.get('id')) for n in fragment.iter() if n.get('id') and n.get('id').isdigit()) + 1


def bounds(node, style, pad_scale=1.2):
    if node.tag=='t':
        coords=list(map(float,node.get('p','0 0').split()))
        size=max([float(s.get('size',style['font_size'])) for s in node.findall('s')]+[style['font_size']])
        text=node_text(node)
        def run_width(run):
            # As drawn: sub- and superscripts smaller, bold runs wider (face bits 32, 64, 1).
            face=int(run.get('face','0') or 0) if (run.get('face') or '0').isdigit() else 0
            run_size=float(run.get('size',size))*(SCRIPT_SCALE if face&96 and face&96!=96 else 1.0)
            return text_width(run.text or '',style,run_size,bold=bool(face&1))
        runs=node.findall('s')
        width=(max(text_width(line,style,size) for line in text.splitlines()) if '\n' in text or not runs
               else sum(run_width(r) for r in runs))
        left=coords[0]
        if node.get('Justification')=='Center': left-=width/2
        elif node.get('Justification')=='Right':left-=width
        return [left,coords[1]-size,left+width,coords[1]+max(0,text.count('\n'))*size*1.5+size*.3]
    points=[]
    for n in node.findall('n'):   # an abbreviation's inner fragment is not drawn
        if n.get('p'): points.append(list(map(float,n.get('p').split()))[:2])
    if not points: return None
    pad=style['font_size']*pad_scale
    return [min(p[0] for p in points)-pad,min(p[1] for p in points)-pad,
            max(p[0] for p in points)+pad,max(p[1] for p in points)+pad]


def overlap(a,b):
    return min(a[2],b[2])-max(a[0],b[0])>1 and min(a[3],b[3])-max(a[1],b[1])>1


def check_pages(project, roots, spec):
    style=style_settings(spec); cm=_cell_metrics(spec); issues=[]; errors=[]
    expected=[Counter() for _ in roots]; boxes=[[] for _ in roots]
    if roots and spec.get('header'):
        expected[0].update(header_identities(spec))  # the general reaction over the first grid
    if roots and spec.get('sub_schemes'):
        expected[-1].update(sub_scheme_identities(spec))  # synthetic application sub_schemes on the last page
    for cid,record in project['compounds'].items():
        index=record['page']; root=roots[index]; ids=record['objects']
        group=root.find(f".//group[@id='{ids['group']}']")
        if group is None:
            errors.append({'page':index+1,'compound_id':cid,'error':'missing_group'});continue
        if ids.get('fragment') is None and record['input'].get('drawn_with'):
            # Its structure is the one it is drawn with; only its own lines are bound here.
            for field,oid in {'label':ids['label'],**ids['fields']}.items():
                node=group.find(f"t[@id='{oid}']")
                if node is None or node_text(node)!=record['display'][field]:
                    errors.append({'page':index+1,'compound_id':cid,'error':'label_binding_changed','field':field})
            for element in group.findall('t'):
                box=bounds(element,style,pad_scale=cm['pad'])
                if box: boxes[index].append((cid,element.get('id'),box))
            continue
        fragment=group.find(f"fragment[@id='{ids['fragment']}']")
        if fragment is None:
            errors.append({'page':index+1,'compound_id':cid,'error':'missing_structure'});continue
        mol=fragment_mol(fragment)
        if semantic_key(mol)!=record['displayed_identity']:
            errors.append({'page':index+1,'compound_id':cid,'error':'structure_changed'})
        expected[index].update(semantic_key(m) for m in Chem.GetMolFrags(Chem.MolFromSmiles(record['displayed_identity']),asMols=True))
        for field,oid in {'label':ids['label'],**ids['fields']}.items():
            node=group.find(f"t[@id='{oid}']")
            if node is None or node_text(node)!=record['display'][field]:
                errors.append({'page':index+1,'compound_id':cid,'error':'label_binding_changed','field':field})
        elements=[fragment,*group.findall('t')]
        for element in elements:
            box=bounds(element,style,pad_scale=cm['pad'])
            if box:
                boxes[index].append((cid,element.get('id'),box))
        for run in group.iter('s'):
            if float(run.get('size',style['font_size']))<7:
                issues.append({'page':index+1,'compound_id':cid,'issue':'text_below_7pt'})
    for index,root in enumerate(roots):
        managed={oid for cid,oid,box in boxes[index]}
        parents={child:parent for parent in root.iter() for child in parent}
        for node in root.iter('t'):
            if node.get('id') in managed:continue
            parent=parents.get(node)
            in_structure=False
            while parent is not None:
                if parent.tag in {'fragment','n'}:in_structure=True;break
                parent=parents.get(parent)
            if in_structure:continue
            box=bounds(node,style)
            if box:boxes[index].append(('annotation',node.get('id'),box))
            if any(float(run.get('size',style['font_size']))<7 for run in node.findall('s')):
                issues.append({'page':index+1,'object_id':node.get('id'),'issue':'text_below_7pt'})
        actual=(inventory_keys(read_molecules(ET.tostring(root,encoding='unicode')),expected[index])
                if root.find('.//fragment') is not None else Counter())
        if actual!=expected[index]: errors.append({'page':index+1,'error':'document_inventory_changed'})
        page=project['pages'][index]
        for cid,oid,box in boxes[index]:
            if box[0]<0 or box[1]<0 or box[2]>page['width_pt'] or box[3]>page['height_pt']:
                issues.append({'page':index+1,'compound_id':cid,'object_id':oid,'issue':'outside_page'})
        for i,(cid,oid,box) in enumerate(boxes[index]):
            for other,oid2,box2 in boxes[index][i+1:]:
                if overlap(box,box2): issues.append({'page':index+1,'compound_id':cid,'other_compound_id':other,
                                                   'objects':[oid,oid2],'issue':'overlap'})
    return {'data_binding':{'status':'failed' if errors else 'passed','errors':errors},
            'chemistry':{'status':'failed' if errors else 'passed','scope':'rdkit_readback_consistency'},
            'layout':{'status':'review_required' if issues else 'passed','issues':issues,
                      'measurement':'font_metrics_and_structure_bounds; confirm native pixels'},
            'native_preview':{'status':'not_run'}}
