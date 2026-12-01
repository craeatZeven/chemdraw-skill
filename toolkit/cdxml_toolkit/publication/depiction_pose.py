"""2D molecular depiction, scaffold pose policies, clash resolution, and tetrahedral stereo display.

Split from ``publication.layout`` so single-molecule 2D geometry rules remain cohesive and guarded
by an explicit, mutually exclusive ``classify_scaffold_policy`` precedence hierarchy:
  1. ``allene``                   -- acyclic cumulated allene C=C=C (strictly horizontal backbone)
  2. ``four_ring``                -- 4-membered rings (beta-lactams/lactones/cyclobutanes) + fused 4-5 rings
  3. ``acyclic_quaternary_aryl``  -- chiral/polar acyclic sp3 quaternary center above a downward aryl ring
  4. ``acyclic_carbonyl_or_imine``-- 0-ring single acyclic C=O (V-shape) or C=N (horizontal)
  5. ``acyclic_y_hub``            -- 0-ring compact acyclic sp3 Y-hub (upright 120-deg Y)
  6. ``general``                  -- standard RDKit/CoordGen + generic rotatable/zigzag/leaf clash cleanup
"""
from __future__ import annotations

import math
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdFMCS


def _find_linear_allene(mol):
    """Return ``(c_mid, c1, c2)`` if ``mol`` has a single acyclic cumulated allene C=C=C, else ``None``."""
    hits = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() != 6 or a.IsInRing() or a.GetDegree() != 2:
            continue
        dbl_c = []
        for b in a.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE and not b.IsInRing():
                nb = b.GetOtherAtom(a)
                if nb.GetAtomicNum() == 6 and not nb.IsInRing():
                    dbl_c.append(nb.GetIdx())
        if len(dbl_c) == 2:
            hits.append((a.GetIdx(), dbl_c[0], dbl_c[1]))
    return hits[0] if len(hits) == 1 else None


def classify_scaffold_policy(mol) -> str:
    """Return the mutually exclusive canonical 2D scaffold pose policy for ``mol``."""
    if _find_linear_allene(mol) is not None:
        return 'allene'
    ring_info = mol.GetRingInfo()
    rings = ring_info.AtomRings()
    if any(len(r) == 4 for r in rings):
        return 'four_ring'
    if ring_info.NumRings() >= 1:
        n_at = mol.GetNumAtoms()
        adj = [[] for _ in range(n_at)]
        for b in mol.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            adj[u].append(v)
            adj[v].append(u)

        def _comp(start, blocked):
            seen = {start}
            st = [start]
            while st:
                cur = st.pop()
                for nb in adj[cur]:
                    if nb != blocked and nb not in seen:
                        seen.add(nb)
                        st.append(nb)
            return seen

        quat_hits = 0
        for a in mol.GetAtoms():
            if (a.GetAtomicNum() != 6 or a.IsInRing() or a.GetDegree() != 4
                    or a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED):
                continue
            hub = a.GetIdx()
            if not all((not b.IsInRing()) and b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds()):
                continue
            r_nbs = [nb for nb in adj[hub] if mol.GetAtomWithIdx(nb).IsInRing()]
            non_r = [nb for nb in adj[hub] if nb not in r_nbs]
            if not r_nbs or len(non_r) < 2:
                continue
            has_polar = False
            for nb in non_r:
                nba = mol.GetAtomWithIdx(nb)
                stxt = nba.GetProp('_cdx_stub_text') if nba.HasProp('_cdx_stub_text') else ''
                if nba.GetAtomicNum() != 6 or stxt.startswith(('CO2', 'COO', 'CON', 'CN', 'NC', 'CF3', 'NO2', 'Ac', 'SO2')):
                    has_polar = True
                    break
                if any(mol.GetAtomWithIdx(k).GetAtomicNum() != 6 for k in _comp(nb, hub)):
                    has_polar = True
                    break
            if has_polar:
                quat_hits += 1
        if quat_hits == 1:
            return 'acyclic_quaternary_aryl'
        return 'general'

    # 0-ring acyclic molecules
    carbonyls = 0
    imines = 0
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE:
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        if (a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 8 and a1.GetDegree() == 3) or (
            a2.GetAtomicNum() == 6 and a1.GetAtomicNum() == 8 and a2.GetDegree() == 3
        ):
            carbonyls += 1
        elif (a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 7 and a1.GetDegree() == 3) or (
            a2.GetAtomicNum() == 6 and a1.GetAtomicNum() == 7 and a2.GetDegree() == 3
        ):
            imines += 1
    if carbonyls == 1 or (carbonyls == 0 and imines == 1):
        return 'acyclic_carbonyl_or_imine'
    if carbonyls == 0 and imines == 0:
        sp3_hubs = [
            a.GetIdx() for a in mol.GetAtoms()
            if a.GetAtomicNum() == 6 and a.GetDegree() == 3
            and all(b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds())
        ]
        if len(sp3_hubs) == 1 and mol.GetNumAtoms() <= 6:
            hub = sp3_hubs[0]
            nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(hub).GetNeighbors()]
            if all(mol.GetAtomWithIdx(k).GetDegree() == 1 for k in nbs):
                return 'acyclic_y_hub'
    return 'general'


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


def molecule_coordinates(mol, bond_length, reference=None, any_bond_order=False, exit_dir=None):
    base_mol = Chem.Mol(mol)
    scale = float(bond_length) / 1.5

    def _to_points(m):
        conf = m.GetConformer()
        return [(conf.GetAtomPosition(i).x * scale, -conf.GetAtomPosition(i).y * scale) for i in range(m.GetNumAtoms())]

    def _evaluate_mapping(cand_mol, rmatch, mm):
        pairs = list(zip(rmatch, mm))
        rset, mset = set(rmatch), set(mm)
        core_locked = set(mm)
        # Lock a 1-bond single-bond exit vector across a matched boundary atom (e.g. amide NH -> CH2/Alk,
        # or header [*:1] exit bond -> pendant aryl/alkenyl substituent). Skip fused bridgeheads (NumAtomRings >= 2)
        # and ring bonds on candidate side so fused rings never fold an exocyclic Ph/Me onto the second ring.
        cand_ri = cand_mol.GetRingInfo()
        for ri, mi in list(pairs):
            if (cand_mol.GetAtomWithIdx(mi).GetDegree() < 2 or reference.GetAtomWithIdx(ri).GetDegree() < 2
                    or cand_ri.NumAtomRings(mi) >= 2):
                continue
            rb = [
                nb.GetIdx() for nb in reference.GetAtomWithIdx(ri).GetNeighbors()
                if nb.GetIdx() not in rset and nb.GetAtomicNum() != 1
                and reference.GetBondBetweenAtoms(ri, nb.GetIdx()).GetBondType() == Chem.BondType.SINGLE
                and not reference.GetBondBetweenAtoms(ri, nb.GetIdx()).IsInRing()
            ]
            mb = [
                nb.GetIdx() for nb in cand_mol.GetAtomWithIdx(mi).GetNeighbors()
                if nb.GetIdx() not in mset and nb.GetAtomicNum() != 1
                and cand_mol.GetBondBetweenAtoms(mi, nb.GetIdx()).GetBondType() == Chem.BondType.SINGLE
                and not cand_mol.GetBondBetweenAtoms(mi, nb.GetIdx()).IsInRing()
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
        xy = _regularize_macrocycles(cand_mol, xy, float(bond_length), locked_atoms=core_locked)
        xy = _regularize_bridged_bicyclo221(cand_mol, xy, float(bond_length), locked_atoms=core_locked)
        xy = _resolve_2d_geminal_and_pendant_clashes(cand_mol, xy, float(bond_length), scale=scale, locked_atoms=core_locked)
        if exit_dir:
            xy = _horizontalize_long_substituents(cand_mol, xy, float(bond_length), exit_dir, locked_atoms=core_locked)
        xy = _regularize_ring_geminal_and_label_clashes(cand_mol, xy, float(bond_length), locked_atoms=core_locked)
        xy = _resolve_2d_rotatable_clashes(cand_mol, xy, float(bond_length), locked_atoms=core_locked)
        xy = _resolve_2d_pendant_zigzags(cand_mol, xy, float(bond_length), locked_atoms=core_locked)
        xy = _resolve_2d_crowded_terminal_leaves(cand_mol, xy, float(bond_length), locked_atoms=core_locked)
        xy = _regularize_acyclic_quaternary_and_y_hubs(cand_mol, xy, float(bond_length), scale=scale)
        xy = _regularize_linear_allenes(cand_mol, xy, float(bond_length), scale=scale)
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
            xy = _regularize_linear_allenes(base_mol, xy, float(bond_length), scale=scale)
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
    xy = _regularize_linear_allenes(base_mol, xy, float(bond_length), scale=scale)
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
    - 2-atom / 3-atom dummy aldehydes (e.g. R-CHO): snap R LEFT -> group RIGHT horizontally (0 deg).
    - Linear cumulated allenes C=C=C: pose strictly horizontal (0 deg) with canonical branch placement.
    - 4-membered rings (beta-lactams, lactones, cyclobutanes): snap edges horizontal/vertical;
      for lactams/lactones C2(=O)-N1/O1, place C2=O top-right and N1/O1 bottom-right (chirality-preserving).
    - Simple acyclic carbonyls (0 rings, single C=O ketone/aldehyde/acylsilane): point C=O straight up (V-shape).
    """
    pts = list(xy)
    if len(pts) == 2:
        dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
        if len(dummies) == 1:
            d_i = dummies[0]
            o_i = 1 - d_i
            bl = math.hypot(pts[o_i][0] - pts[d_i][0], pts[o_i][1] - pts[d_i][1]) or (1.5 * scale)
            mx = (pts[0][0] + pts[1][0]) / 2.0
            my = (pts[0][1] + pts[1][1]) / 2.0
            pts[d_i] = (mx - bl / 2.0, my)
            pts[o_i] = (mx + bl / 2.0, my)
        return pts
    if len(pts) < 3:
        return pts
    if len(pts) == 3:
        dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
        if len(dummies) == 1:
            d_i = dummies[0]
            d_nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(d_i).GetNeighbors()]
            if len(d_nbs) == 1:
                c_i = d_nbs[0]
                rest = [k for k in range(3) if k not in (d_i, c_i)]
                if len(rest) == 1:
                    o_i = rest[0]
                    vx, vy = pts[c_i][0] - pts[d_i][0], pts[c_i][1] - pts[d_i][1]
                    cur_a = math.atan2(vy, vx)
                    ca, sa = math.cos(-cur_a), math.sin(-cur_a)
                    dx0, dy0 = pts[d_i]
                    pts = [(dx0 + (px - dx0) * ca - (py - dy0) * sa, dy0 + (px - dx0) * sa + (py - dy0) * ca) for px, py in pts]
                    if pts[o_i][1] > pts[c_i][1]:
                        pts[o_i] = (pts[o_i][0], 2.0 * pts[c_i][1] - pts[o_i][1])
                    return pts
    if _find_linear_allene(mol) is not None:
        return _regularize_linear_allenes(mol, pts, 1.5 * scale, scale=scale)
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
    if ring_info.NumRings() == 0 or any(len(r) == 4 for r in ring_info.AtomRings()):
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


def _regularize_linear_allenes(mol, xy, bond_length, scale=None):
    """Pose acyclic cumulated allenes C=C=C in publication-standard organic chemistry orientation:
    - C_left=C_mid=C_right strictly horizontal (0 deg, exact bond_length spacing), with the more
      substituted / chiral-carbinol-bearing terminus on the LEFT and the lower-degree terminus on the RIGHT.
    - At C_left (degree 3): carbon/chiral/carbinol branch up-left (-120 deg), silyl/lighter branch down-left (+120 deg).
    - On a secondary carbinol CH(OH)-R at up-left: OH points up-right (-60 deg) and R extends horizontally LEFT (180 deg),
      steering acyclic CH2-X linkers up-left (-120 deg) so they never crowd the down-left branch (e.g. TIPS).
    - At C_right (degree 2): substituent extends down-right (+60 deg); if it is an acyclic -CH2-X linker,
      its next bond turns horizontally RIGHT (0 deg).
    """
    found = _find_linear_allene(mol)
    if found is None:
        return xy
    c_mid, c1, c2 = found
    n = mol.GetNumAtoms()
    if len(xy) != n:
        return xy
    bl = float(bond_length)
    pts = list(xy)
    adj = [[] for _ in range(n)]
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[u].append(v)
        adj[v].append(u)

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

    def _has_carbinol_or_chiral(sub):
        for k in sub:
            ak = mol.GetAtomWithIdx(k)
            if ak.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                return True
            if ak.GetAtomicNum() == 6 and not ak.IsInRing():
                if any(mol.GetAtomWithIdx(nb).GetAtomicNum() in (7, 8) and mol.GetAtomWithIdx(nb).GetDegree() == 1 for nb in adj[k]):
                    return True
        return False

    sub1 = _subtree(c1, c_mid)
    sub2 = _subtree(c2, c_mid)
    score1 = (mol.GetAtomWithIdx(c1).GetDegree(), int(_has_carbinol_or_chiral(sub1)), len(sub1))
    score2 = (mol.GetAtomWithIdx(c2).GetDegree(), int(_has_carbinol_or_chiral(sub2)), len(sub2))
    if score1 >= score2:
        c_left, c_right, sub_l, sub_r = c1, c2, sub1, sub2
    else:
        c_left, c_right, sub_l, sub_r = c2, c1, sub2, sub1

    # 1) Rotate whole molecule around c_mid so c_left -> c_right points strictly +x (0 deg)
    mx, my = pts[c_mid]
    cur_ang = math.atan2(pts[c_right][1] - pts[c_left][1], pts[c_right][0] - pts[c_left][0])
    ca, sa = math.cos(-cur_ang), math.sin(-cur_ang)
    pts = [(mx + (px - mx) * ca - (py - my) * sa, my + (px - mx) * sa + (py - my) * ca) for px, py in pts]

    # Enforce exact collinearity and bond_length on c_left = c_mid = c_right via rigid branch translation
    dlx, dly = (mx - bl) - pts[c_left][0], my - pts[c_left][1]
    drx, dry = (mx + bl) - pts[c_right][0], my - pts[c_right][1]
    for k in sub_l:
        pts[k] = (pts[k][0] + dlx, pts[k][1] + dly)
    for k in sub_r:
        pts[k] = (pts[k][0] + drx, pts[k][1] + dry)

    def _rot_sub(pivot, sub, child, target_rad):
        px0, py0 = pts[pivot]
        vx, vy = pts[child][0] - px0, pts[child][1] - py0
        d = math.hypot(vx, vy)
        if d < 1e-6:
            return
        rot = target_rad - math.atan2(vy, vx)
        rc, rs = math.cos(rot), math.sin(rot)
        for idx in sub:
            dx, dy = pts[idx][0] - px0, pts[idx][1] - py0
            pts[idx] = (px0 + dx * rc - dy * rs, py0 + dx * rs + dy * rc)

    def _left_branch_rank(nb):
        a = mol.GetAtomWithIdx(nb)
        sub = _subtree(nb, c_left)
        is_silyl = (a.GetAtomicNum() == 14) or (a.HasProp('_cdx_stub_text') and 'Si' in a.GetProp('_cdx_stub_text'))
        is_carb = (a.GetAtomicNum() == 6 and not a.IsInRing() and (
            a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            or any(mol.GetAtomWithIdx(k).GetAtomicNum() in (7, 8) and mol.GetAtomWithIdx(k).GetDegree() == 1 for k in adj[nb])
        ))
        return (1 if is_carb else 0, 0 if is_silyl else 1, 1 if a.GetAtomicNum() == 6 else 0, len(sub))

    # 2) Left terminus c_left (degree 3: c_mid + 2 branches -> up-left -120 deg & down-left +120 deg)
    left_nbs = [nb for nb in adj[c_left] if nb != c_mid]
    if len(left_nbs) == 2:
        a_nb, b_nb = left_nbs
        if _left_branch_rank(a_nb) >= _left_branch_rank(b_nb):
            ul_nb, dl_nb = a_nb, b_nb
        else:
            ul_nb, dl_nb = b_nb, a_nb
        sub_ul = _subtree(ul_nb, c_left)
        sub_dl = _subtree(dl_nb, c_left)
        _rot_sub(c_left, sub_ul, ul_nb, math.radians(-120.0))
        _rot_sub(c_left, sub_dl, dl_nb, math.radians(120.0))

        # Secondary carbinol / amine CH(OH)-R at ul_nb: OH up-right (-60 deg), R horizontally LEFT (180 deg)
        ul_atom = mol.GetAtomWithIdx(ul_nb)
        if ul_atom.GetAtomicNum() == 6 and not ul_atom.IsInRing() and ul_atom.GetDegree() == 3:
            ul_others = [nb for nb in adj[ul_nb] if nb != c_left]
            het_leaves = [nb for nb in ul_others if mol.GetAtomWithIdx(nb).GetAtomicNum() in (7, 8) and mol.GetAtomWithIdx(nb).GetDegree() == 1]
            if len(het_leaves) == 1:
                oh_nb = het_leaves[0]
                r_nb = ul_others[0] if ul_others[1] == oh_nb else ul_others[1]
                sub_oh = _subtree(oh_nb, ul_nb)
                sub_r = _subtree(r_nb, ul_nb)
                _rot_sub(ul_nb, sub_oh, oh_nb, math.radians(-60.0))
                _rot_sub(ul_nb, sub_r, r_nb, math.radians(180.0))
                # If r_nb is an acyclic -CH2-X linker bending back right toward TIPS, steer it up-left (-120 deg)
                ra = mol.GetAtomWithIdx(r_nb)
                if ra.GetAtomicNum() == 6 and not ra.IsInRing() and ra.GetDegree() == 2:
                    r_next = [nb for nb in adj[r_nb] if nb != ul_nb][0]
                    sub_rn = _subtree(r_next, r_nb)
                    ang_rn = math.degrees(math.atan2(pts[r_next][1] - pts[r_nb][1], pts[r_next][0] - pts[r_nb][0]))
                    # Bend upward-left (-120 deg) when pointing right or downward toward TIPS
                    if ang_rn > -90.0:
                        _rot_sub(r_nb, sub_rn, r_next, math.radians(-120.0))
                # If r_nb is a ring with exocyclic substituent(s) hanging down toward TIPS (e.g. o-Me or N-Boc proline),
                # flip sub_r vertically across y(r_nb) so bulky groups sit UP; Chem.WedgeMolBonds below preserves chirality.
                elif ra.IsInRing():
                    ry0 = pts[r_nb][1]
                    exo_dys = [
                        pts[k][1] - ry0 for k in sub_r
                        if not mol.GetAtomWithIdx(k).IsInRing() and abs(pts[k][0] - pts[r_nb][0]) < 1.8 * bl
                    ]
                    if exo_dys and (sum(exo_dys) / len(exo_dys)) > 0.25 * bl:
                        for k in sub_r:
                            pts[k] = (pts[k][0], 2.0 * ry0 - pts[k][1])
    elif len(left_nbs) == 1:
        sub_l0 = _subtree(left_nbs[0], c_left)
        _rot_sub(c_left, sub_l0, left_nbs[0], math.radians(-120.0))

    # 3) Right terminus c_right (degree 2: c_mid + 1 tail -> down-right +60 deg; CH2-X continues horizontally right 0 deg)
    right_nbs = [nb for nb in adj[c_right] if nb != c_mid]
    if len(right_nbs) == 1:
        r_tail = right_nbs[0]
        sub_tail = _subtree(r_tail, c_right)
        _rot_sub(c_right, sub_tail, r_tail, math.radians(60.0))
        ta = mol.GetAtomWithIdx(r_tail)
        if ta.GetAtomicNum() == 6 and not ta.IsInRing() and ta.GetDegree() == 2:
            t_next = [nb for nb in adj[r_tail] if nb != c_right][0]
            sub_tn = _subtree(t_next, r_tail)
            _rot_sub(r_tail, sub_tn, t_next, 0.0)

    if mol.GetNumConformers():
        sc_f = scale if scale is not None else (bl / 1.5)
        conf = mol.GetConformer()
        for idx, (px, py) in enumerate(pts):
            conf.SetAtomPosition(idx, (px / sc_f, -py / sc_f, 0.0))
        Chem.WedgeMolBonds(mol, conf)
    return pts


def _tetrahedral_quaternary_bond_displays(full_mol, xy, bond_length):
    """Compute exact ChemDraw wedge + hash bond_displays for:
    1) Chiral acyclic quaternary sp3 centers posed in tetrahedral Clean-Up-Structure geometry
       (down +90 deg & up-left -150 deg in-plane; up-right ~-68 deg & right ~-5 deg carrying opposite
       wedge/hash stereo bonds verified by RDKit MolBlock roundtrip against full_mol's true CIP);
    2) Chiral secondary carbinol/amine CH(OH/NH2) centers in canonical allene-carbinol pose
       (R at 180 deg & C_allene at +60 deg in-plane; OH/NH2 leaf at -60 deg carrying the MolBlock-verified
       hash or wedge stereo bond).
    """
    bl = float(bond_length)
    scale = bl / 1.5
    if full_mol is None or len(xy) != full_mol.GetNumAtoms():
        return {}
    chiral_map = dict(Chem.FindMolChiralCenters(full_mol, includeUnassigned=False))
    # Also include explicitly marked chiral generic centers (e.g. [*:2][C@]([*:3])([*:4])Ar or [*:1][C@@H](O)...)
    # whose dummy neighbors may leave CIP unassigned.
    generic_chiral = [
        a.GetIdx() for a in full_mol.GetAtoms()
        if a.GetIdx() not in chiral_map
        and a.GetAtomicNum() == 6 and not a.IsInRing() and a.GetDegree() in (3, 4)
        and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        and any(nb.GetAtomicNum() == 0 for nb in a.GetNeighbors())
    ]
    if not chiral_map and not generic_chiral:
        return {}

    def _ang_diff(a, b):
        return abs((a - b + 180.0) % 360.0 - 180.0)

    def _verify_single_bond_stereo(hub, target_nb, orig_cip):
        if orig_cip is None:
            return True
        for is_hash in (True, False):
            rw = Chem.RWMol(full_mol)
            rw.RemoveAllConformers()
            conf = Chem.Conformer(rw.GetNumAtoms())
            for i, (px, py) in enumerate(xy):
                conf.SetAtomPosition(i, (px / scale, -py / scale, 0.0))
            rw.AddConformer(conf, assignId=True)
            for b in rw.GetBonds():
                if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH):
                    b.SetBondDir(Chem.BondDir.NONE)
            rb = rw.GetBondBetweenAtoms(hub, target_nb)
            if rb.GetBeginAtomIdx() != hub:
                rw.RemoveBond(hub, target_nb)
                rw.AddBond(hub, target_nb, Chem.BondType.SINGLE)
                rb = rw.GetBondBetweenAtoms(hub, target_nb)
            rb.SetBondDir(Chem.BondDir.BEGINDASH if is_hash else Chem.BondDir.BEGINWEDGE)
            probe = rw.GetMol()
            try:
                mb = Chem.MolToMolBlock(probe, kekulize=False)
                rt_mol = Chem.MolFromMolBlock(mb, sanitize=True, removeHs=False)
                if rt_mol is not None:
                    rt_cip = dict(Chem.FindMolChiralCenters(rt_mol, includeUnassigned=False)).get(hub)
                    if rt_cip == orig_cip:
                        return is_hash
            except Exception:
                continue
        return None

    displays = {}
    targets = list(chiral_map.items()) + [(idx, None) for idx in generic_chiral]
    for hub, orig_cip in targets:
        atom = full_mol.GetAtomWithIdx(hub)
        if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() not in (3, 4):
            continue
        bonds = list(atom.GetBonds())
        if not all((not b.IsInRing()) and b.GetBondType() == Chem.BondType.SINGLE for b in bonds):
            continue
        hx, hy = xy[hub]
        if atom.GetDegree() == 3:
            # 1) Canonical secondary carbinol/amine pose: R at 180 deg, allene/sp2 at +60 deg, OH/NH2 leaf at -60 deg
            c_slots = {'het': [], 'left': [], 'dr': []}
            for b in bonds:
                nb = b.GetOtherAtomIdx(hub)
                nba = full_mol.GetAtomWithIdx(nb)
                ang = math.degrees(math.atan2(xy[nb][1] - hy, xy[nb][0] - hx))
                if _ang_diff(ang, -60.0) <= 22.0 and nba.GetAtomicNum() in (7, 8) and nba.GetDegree() == 1:
                    c_slots['het'].append((b, nb))
                elif _ang_diff(ang, 180.0) <= 22.0:
                    c_slots['left'].append((b, nb))
                elif _ang_diff(ang, 60.0) <= 22.0 and any(
                    bb.GetBondType() == Chem.BondType.DOUBLE for bb in nba.GetBonds()
                ):
                    c_slots['dr'].append((b, nb))
            if all(len(v) == 1 for v in c_slots.values()):
                b_het, nb_het = c_slots['het'][0]
                b_left, _ = c_slots['left'][0]
                b_dr, _ = c_slots['dr'][0]
                het_is_hash = _verify_single_bond_stereo(hub, nb_het, orig_cip)
                if het_is_hash is not None:
                    displays[str(b_left.GetIdx())] = 'None'
                    displays[str(b_dr.GetIdx())] = 'None'
                    het_kind = 'WedgedHash' if het_is_hash else 'Wedge'
                    displays[str(b_het.GetIdx())] = het_kind + ('Begin' if b_het.GetBeginAtomIdx() == hub else 'End')
                continue
            # 2) General chiral acyclic CH(Het)(R1)(R2) (e.g. alpha-amino CH(NHBoc)Bn): place verified stereo
            #    wedge/hash on the acyclic C-O/C-N bond so the carbon backbone stays clean in-plane.
            het_bs = [
                (b, b.GetOtherAtomIdx(hub)) for b in bonds
                if full_mol.GetAtomWithIdx(b.GetOtherAtomIdx(hub)).GetAtomicNum() in (7, 8)
                and not full_mol.GetAtomWithIdx(b.GetOtherAtomIdx(hub)).IsInRing()
            ]
            c_bs = [
                (b, b.GetOtherAtomIdx(hub)) for b in bonds
                if full_mol.GetAtomWithIdx(b.GetOtherAtomIdx(hub)).GetAtomicNum() in (0, 6)
            ]
            if len(het_bs) == 1 and len(c_bs) == 2:
                b_het, nb_het = het_bs[0]
                het_is_hash = _verify_single_bond_stereo(hub, nb_het, orig_cip)
                if het_is_hash is not None:
                    for cb, _ in c_bs:
                        displays[str(cb.GetIdx())] = 'None'
                    het_kind = 'WedgedHash' if het_is_hash else 'Wedge'
                    displays[str(b_het.GetIdx())] = het_kind + ('Begin' if b_het.GetBeginAtomIdx() == hub else 'End')
            continue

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
    fused_disp = _preferred_fused_ring_bond_displays(full_mol, xy, bond_length)
    for k, v in fused_disp.items():
        displays.setdefault(k, v)
    return displays


def _resolve_2d_geminal_and_pendant_clashes(mol, xy, bond_length, scale=None, locked_atoms=None):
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
    locked = set(locked_atoms or ())
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        for hub, root in ((u, v), (v, u)):
            if len(adj[hub]) < 3:
                continue
            sub = _subtree(root, hub)
            if locked and (sub & locked):
                continue
            if not (locked and hub in locked) and len(sub) > n // 2:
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


def _resolve_2d_pendant_zigzags(mol, xy, bond_length, locked_atoms=None):
    """Fold acyclic 2-bond terminal chains (hub - CH2 - stub, e.g. N-Bn) laterally outward at a clean
    120-deg tetrahedral zigzag instead of letting the terminal stub droop vertically below the row."""
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    locked = set(locked_atoms or ())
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
        if tip in locked:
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


def _resolve_2d_crowded_terminal_leaves(mol, xy, bond_length, locked_atoms=None):
    """Reposition any degree-1 terminal substituent (e.g. quaternary alpha-Me in 5d) whose
    2D template alignment compressed its bond (< 0.78 * bond_length) or folded it on top of
    a non-bonded atom or bond (< 0.72 * bond_length) into the widest open angular gap."""
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    locked = set(locked_atoms or ())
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
        if leaf in locked:
            continue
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


def _resolve_2d_rotatable_clashes(mol, xy, bond_length, locked_atoms=None):
    """Flip achiral terminal/pendant ring systems 180 deg around their attaching single bond
    when an ortho substituent crowds a non-bonded atom (e.g. ortho-CF3 colliding with an amide C=O).

    Reflecting a planar, achiral pendant ring across its attaching single bond preserves the ring's
    aligned polygon footprint while moving the bulky ortho substituent to the open side.
    Never flips or rotates any atom belonging to ``locked_atoms`` (the matched scope MCS core).
    """
    n = mol.GetNumAtoms()
    if n < 6:
        return xy
    locked = set(locked_atoms or ())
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
        # Penalize heteroatom/heavy-group and multi-atom contracted stub labels (and terminal Me stubs
        # whose printed 'Me' text extends horizontally) so labels like 'Ph' and 'Me' or 'S' and 'Me'
        # never crowd each other.
        best = float('inf')
        for i in sub:
            if i == v:
                continue
            xi, yi = pts[i]
            ai = mol.GetAtomWithIdx(i)
            ai_stub = ai.GetIntProp('_cdx_stub_len') if ai.HasProp('_cdx_stub_len') else 0
            ai_gem_me = 2 if (
                ai.GetAtomicNum() == 6 and ai.GetDegree() == 1
                and any(nb.IsInRing() and nb.GetDegree() == 4 for nb in ai.GetNeighbors())
            ) else 0
            ai_heavy = max(1 if ai.GetAtomicNum() != 6 else 0, 3 if ai_stub >= 3 else (2 if ai_stub >= 2 else ai_gem_me))
            for j in rest:
                if j == u or (min(i, j), max(i, j)) in bonded:
                    continue
                xj, yj = pts[j]
                d = math.hypot(xi - xj, yi - yj)
                aj = mol.GetAtomWithIdx(j)
                aj_stub = aj.GetIntProp('_cdx_stub_len') if aj.HasProp('_cdx_stub_len') else 0
                aj_gem_me = 2 if (
                    aj.GetAtomicNum() == 6 and aj.GetDegree() == 1
                    and any(nb.IsInRing() and nb.GetDegree() == 4 for nb in aj.GetNeighbors())
                ) else 0
                aj_heavy = max(1 if aj.GetAtomicNum() != 6 else 0, 3 if aj_stub >= 3 else (2 if aj_stub >= 2 else aj_gem_me))
                eff = d - 0.14 * bond_length * (ai_heavy + aj_heavy)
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
            sub_locked = (sub & locked) if locked else set()
            # Only flip terminal pendant ring groups (smaller side of the molecule, or unlocked
            # substituent attached to a locked core) with no stereocenters.
            if (not (locked and u in locked and not sub_locked) and len(sub) > n // 2 + 2) or not _is_achiral_planar_sub(sub):
                continue
            rest = set(range(n)) - sub
            cur_clear = _min_clearance(points, sub, rest, u, v)
            if cur_clear >= 1.05 * bond_length:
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
            if sub_locked:
                # Never mirror an asymmetric locked core (e.g. oxazoline O vs N); allow flipping
                # a locked pendant ring (e.g. phenyl in core_template carrying ortho-CF3) only when
                # every locked atom in sub reflects onto an identical-element locked atom in sub.
                tol = 0.25 * bond_length
                sym_ok = True
                for li in sub_locked:
                    fx, fy = flipped[li]
                    anum_li = mol.GetAtomWithIdx(li).GetAtomicNum()
                    if not any(
                        mol.GetAtomWithIdx(lj).GetAtomicNum() == anum_li
                        and math.hypot(fx - points[lj][0], fy - points[lj][1]) <= tol
                        for lj in sub_locked
                    ):
                        sym_ok = False
                        break
                if not sym_ok:
                    continue
            new_clear = _min_clearance(flipped, sub, rest, u, v)
            if new_clear > cur_clear + 0.18 * bond_length:
                points = flipped
    return points


_EXIT_DIR_ANGLES = {
    'left': (180.0, (-1.0, 0.0)),
    'right': (0.0, (1.0, 0.0)),
    'up': (-90.0, (0.0, -1.0)),
    'down': (90.0, (0.0, 1.0)),
}


def orient_core_for_exit(mol, xy, exit_dir, scale=None):
    """Purely rotate a scope core template (never reflecting chiral centers) so its primary varying
    exit vector (e.g. C4 -> [*:1]) aligns cleanly onto a 30-deg hexagonal-grid angle along
    ``exit_dir`` ('left', 'right', 'up', 'down'), keeping secondary varying exits downward (for
    horizontal exits) and small conserved substituents (e.g. C2-Me) upward.

    Updates ``mol``'s 2D conformer in place and returns the rotated ``xy`` list (y-down points).
    """
    spec = _EXIT_DIR_ANGLES.get(str(exit_dir or '').lower())
    if spec is None or len(xy) < 3:
        return list(xy)
    target_deg, (tx, ty) = spec
    dummies = sorted(
        (a for a in mol.GetAtoms() if a.GetAtomicNum() == 0 and a.GetDegree() == 1),
        key=lambda a: (a.GetAtomMapNum() or 999, a.GetIdx()),
    )
    if not dummies:
        return list(xy)

    def _unit_vec(a_idx, b_idx):
        dx = xy[b_idx][0] - xy[a_idx][0]
        dy = xy[b_idx][1] - xy[a_idx][1]
        d = math.hypot(dx, dy)
        return (dx / d, dy / d) if d > 1e-6 else (1.0, 0.0)

    d1 = dummies[0]
    v1 = _unit_vec(d1.GetNeighbors()[0].GetIdx(), d1.GetIdx())
    v2 = _unit_vec(dummies[1].GetNeighbors()[0].GetIdx(), dummies[1].GetIdx()) if len(dummies) >= 2 else None
    v_smalls = [
        _unit_vec(a.GetNeighbors()[0].GetIdx(), a.GetIdx())
        for a in mol.GetAtoms()
        if a.GetDegree() == 1 and a.GetAtomicNum() > 1 and a.GetNeighbors()[0].IsInRing()
    ]
    a1_deg = math.degrees(math.atan2(v1[1], v1[0]))

    def _rot(v, rad):
        c, s = math.cos(rad), math.sin(rad)
        return (v[0] * c - v[1] * s, v[0] * s + v[1] * c)

    best_score = -1e9
    best_rad = 0.0
    is_horiz = exit_dir in ('left', 'right')
    for off_deg in (-30.0, 0.0, 30.0):
        want_deg = target_deg + off_deg
        rad = math.radians(want_deg - a1_deg)
        r1 = _rot(v1, rad)
        sc = 1.50 * (r1[0] * tx + r1[1] * ty)
        if is_horiz and v2 is not None:
            r2 = _rot(v2, rad)
            sc += 0.35 * r2[1]
        for vs in v_smalls:
            rs = _rot(vs, rad)
            sc -= 0.25 * rs[1]
        if sc > best_score:
            best_score = sc
            best_rad = rad

    c, s = math.cos(best_rad), math.sin(best_rad)
    cx = sum(p[0] for p in xy) / len(xy)
    cy = sum(p[1] for p in xy) / len(xy)
    out_xy = [((px - cx) * c - (py - cy) * s + cx, (px - cx) * s + (py - cy) * c + cy) for px, py in xy]
    if mol.GetNumConformers():
        sc_f = scale if scale is not None else (14.4 / 1.5)
        conf = mol.GetConformer()
        for idx, (px, py) in enumerate(out_xy):
            conf.SetAtomPosition(idx, (px / sc_f, -py / sc_f, 0.0))
        Chem.WedgeMolBonds(mol, conf)
    return out_xy


def _horizontalize_long_substituents(mol, xy, bond_length, exit_dir, locked_atoms=None):
    """Unfold elongated achiral substituents along ``exit_dir`` by reflecting downstream subtrees
    across acyclic non-ring single bonds when doing so eliminates 90-deg vertical U-turns while
    preserving exact bond lengths, bond angles, stereochemistry, and non-bonded clearance."""
    spec = _EXIT_DIR_ANGLES.get(str(exit_dir or '').lower())
    if spec is None or not locked_atoms:
        return xy
    n = mol.GetNumAtoms()
    locked = set(locked_atoms)
    if n - len(locked) < 6:
        return xy
    _, (ex, ey) = spec
    is_horiz = abs(ex) >= abs(ey)
    points = list(xy)
    bonded = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
              for b in mol.GetBonds()}
    adj = [[] for _ in range(n)]
    for b in mol.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[u].append(v)
        adj[v].append(u)

    # Shortest hop distance from locked core atoms
    dist = {i: 0 for i in locked}
    queue = list(locked)
    head = 0
    while head < len(queue):
        cur = queue[head]
        head += 1
        for nb in adj[cur]:
            if nb not in dist:
                dist[nb] = dist[cur] + 1
                queue.append(nb)

    def _subtree(start, blocked):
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

    def _has_chiral(sub):
        for idx in sub:
            if mol.GetAtomWithIdx(idx).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                return True
        return False

    def _pair_clearance(pts, sub, rest, u, v):
        best = float('inf')
        for i in sub:
            if i == v:
                continue
            xi, yi = pts[i]
            for j in rest:
                if j == u or (min(i, j), max(i, j)) in bonded:
                    continue
                d = math.hypot(xi - pts[j][0], yi - pts[j][1])
                if d < best:
                    best = d
        return best

    def _score_pose(pts, sub, vx, vy):
        # Measure how well sub extends along exit_dir without ballooning perpendicularly.
        m_dx = sum(pts[i][0] - vx for i in sub) / len(sub)
        m_dy = sum(pts[i][1] - vy for i in sub) / len(sub)
        proj = m_dx * ex + m_dy * ey
        end_reach = max((pts[i][0] - vx) * ex + (pts[i][1] - vy) * ey for i in sub)
        if is_horiz:
            perp_span = max(p[1] for p in pts) - min(p[1] for p in pts)
        else:
            perp_span = max(p[0] for p in pts) - min(p[0] for p in pts)
        return 1.0 * proj + 0.55 * end_reach - 0.85 * perp_span

    cand_bonds = []
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        d1, d2 = dist.get(a1, 999), dist.get(a2, 999)
        if d1 == d2:
            continue
        u, v = (a1, a2) if d1 < d2 else (a2, a1)
        cand_bonds.append((min(d1, d2), u, v))
    cand_bonds.sort(key=lambda t: t[0])

    for _pass in range(2):
        changed = False
        for _, u, v in cand_bonds:
            sub = _subtree(v, u)
            if len(sub) < 3 or (sub & locked) or _has_chiral(sub):
                continue
            rest = set(range(n)) - sub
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
            cur_cl = _pair_clearance(points, sub, rest, u, v)
            new_cl = _pair_clearance(flipped, sub, rest, u, v)
            if new_cl < min(cur_cl, 0.78 * bond_length) or new_cl < 0.72 * bond_length:
                continue
            cur_sc = _score_pose(points, sub, vx, vy)
            new_sc = _score_pose(flipped, sub, vx, vy)
            if new_sc > cur_sc + 0.35 * bond_length:
                points = flipped
                changed = True
        if not changed:
            break
    return points


def _regularize_ring_geminal_and_label_clashes(mol, xy, bond_length, locked_atoms=None):
    """Two universal post-alignment substituent polish rules:
    1) Splay symmetric ring gem-dialkyl substituents (e.g. C5-Me2 on a 5/6-membered ring) outward
       at +/-32 deg around the ring's exterior bisector so neither Me label crowds an adjacent ring
       heteroatom (O/N);
    2) Move any achiral degree-1 terminal carbon/stub leaf (e.g. C4-Me in 14) that sits too close
       to a non-bonded heteroatom (risking visual misread like N-Me) or another labeled stub into
       the widest open angular sector around its hub."""
    n = mol.GetNumAtoms()
    if n < 5:
        return xy
    locked = set(locked_atoms or ())
    points = list(xy)
    ring_info = mol.GetRingInfo()
    rings = ring_info.AtomRings()
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]

    def _ang_diff(a, b):
        return abs((a - b + math.pi) % (2 * math.pi) - math.pi)

    def _pt_seg_dist(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / ((dx * dx + dy * dy) or 1.0)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)

    # Pass 1 (A9): Splay 5/6-ring gem-dialkyl leaves symmetrically outward along exterior bisector
    for ring in rings:
        if len(ring) not in (5, 6):
            continue
        rset = set(ring)
        rcx = sum(points[k][0] for k in ring) / len(ring)
        rcy = sum(points[k][1] for k in ring) / len(ring)
        for hub in ring:
            a_hub = mol.GetAtomWithIdx(hub)
            if a_hub.GetAtomicNum() != 6 or a_hub.GetDegree() != 4:
                continue
            r_nbs = [nb.GetIdx() for nb in a_hub.GetNeighbors() if nb.GetIdx() in rset]
            exo_leaves = []
            for nb in a_hub.GetNeighbors():
                ni = nb.GetIdx()
                if ni in rset:
                    continue
                b_obj = mol.GetBondBetweenAtoms(hub, ni)
                if (nb.GetDegree() == 1 and nb.GetAtomicNum() == 6 and ni not in locked
                        and b_obj is not None and b_obj.GetBondType() == Chem.BondType.SINGLE
                        and b_obj.GetBondDir() == Chem.BondDir.NONE):
                    exo_leaves.append(ni)
            if len(r_nbs) != 2 or len(exo_leaves) != 2:
                continue
            hx, hy = points[hub]
            u1 = (points[r_nbs[0]][0] - hx, points[r_nbs[0]][1] - hy)
            u2 = (points[r_nbs[1]][0] - hx, points[r_nbs[1]][1] - hy)
            d1, d2 = math.hypot(*u1) or 1.0, math.hypot(*u2) or 1.0
            bx, by = -(u1[0] / d1 + u2[0] / d2), -(u1[1] / d1 + u2[1] / d2)
            bd = math.hypot(bx, by)
            if bd < 1e-4:
                bx, by = hx - rcx, hy - rcy
                bd = math.hypot(bx, by) or 1.0
            bis = math.atan2(by / bd, bx / bd)
            l1, l2 = exo_leaves
            a1 = math.atan2(points[l1][1] - hy, points[l1][0] - hx)
            a2 = math.atan2(points[l2][1] - hy, points[l2][0] - hx)
            rel1 = (a1 - bis + math.pi) % (2 * math.pi) - math.pi
            rel2 = (a2 - bis + math.pi) % (2 * math.pi) - math.pi
            if rel1 > rel2:
                l1, l2 = l2, l1
            t1 = bis - math.radians(32.0)
            t2 = bis + math.radians(32.0)
            p1 = (hx + bond_length * math.cos(t1), hy + bond_length * math.sin(t1))
            p2 = (hx + bond_length * math.cos(t2), hy + bond_length * math.sin(t2))
            cand = list(points)
            cand[l1] = p1
            cand[l2] = p2
            ok = True
            for li, lp in ((l1, p1), (l2, p2)):
                min_d = min(
                    (math.hypot(lp[0] - cand[k][0], lp[1] - cand[k][1]) for k in range(n) if k not in (li, hub)),
                    default=bond_length * 2.0,
                )
                if min_d < 0.85 * bond_length:
                    ok = False
                    break
            if ok:
                points = cand

    # Pass 2 (A3): Move any achiral degree-1 terminal carbon/stub leaf away from close non-bonded heteroatoms
    for atom in mol.GetAtoms():
        if atom.GetDegree() != 1 or atom.GetAtomicNum() != 6:
            continue
        leaf = atom.GetIdx()
        if leaf in locked:
            continue
        hub = atom.GetNeighbors()[0].GetIdx()
        a_hub = mol.GetAtomWithIdx(hub)
        if a_hub.GetDegree() < 3 or a_hub.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        b_obj = mol.GetBondBetweenAtoms(leaf, hub)
        if b_obj is None or b_obj.GetBondType() != Chem.BondType.SINGLE or b_obj.GetBondDir() != Chem.BondDir.NONE:
            continue
        hx, hy = points[hub]
        lx, ly = points[leaf]
        het_dists = [
            (math.hypot(lx - points[k][0], ly - points[k][1]), abs(lx - points[k][0]))
            for k in range(n)
            if k not in (leaf, hub) and mol.GetAtomWithIdx(k).GetAtomicNum() not in (1, 6)
        ]
        if not het_dists:
            continue
        min_het_d = min(d for d, _ in het_dists)
        vert_misread = any(d < 1.15 * bond_length and dx < 0.55 * bond_length for d, dx in het_dists)
        if min_het_d >= 1.05 * bond_length and not vert_misread:
            continue
        other_angs = [
            math.atan2(points[nb.GetIdx()][1] - hy, points[nb.GetIdx()][0] - hx)
            for nb in a_hub.GetNeighbors() if nb.GetIdx() != leaf
        ]

        def _leaf_score(px, py):
            d_all = min(
                (math.hypot(px - points[k][0], py - points[k][1]) for k in range(n) if k not in (leaf, hub)),
                default=bond_length * 2.0,
            )
            d_het = min(
                (math.hypot(px - points[k][0], py - points[k][1])
                 for k in range(n) if k not in (leaf, hub) and mol.GetAtomWithIdx(k).GetAtomicNum() not in (1, 6)),
                default=bond_length * 2.0,
            )
            d_b = min(
                (_pt_seg_dist((px, py), points[u], points[v]) for u, v in bonds if leaf not in (u, v) and hub not in (u, v)),
                default=bond_length * 2.0,
            )
            mis_pen = 0.45 * bond_length if any(
                math.hypot(px - points[k][0], py - points[k][1]) < 1.15 * bond_length
                and abs(px - points[k][0]) < 0.55 * bond_length
                for k in range(n) if k not in (leaf, hub) and mol.GetAtomWithIdx(k).GetAtomicNum() not in (1, 6)
            ) else 0.0
            return min(d_all, d_b) + 0.65 * d_het - mis_pen

        cur_sc = _leaf_score(lx, ly)
        best_sc = cur_sc
        best_pt = (lx, ly)
        for deg in range(0, 360, 15):
            rad = math.radians(deg)
            if any(_ang_diff(rad, oa) < math.radians(36) for oa in other_angs):
                continue
            cx, cy = hx + bond_length * math.cos(rad), hy + bond_length * math.sin(rad)
            sc = _leaf_score(cx, cy)
            if sc > best_sc + 0.12 * bond_length:
                best_sc = sc
                best_pt = (cx, cy)
        points[leaf] = best_pt
    return points


def _find_bicyclo221_cages(mol):
    """Detect bridged bicyclo[2.2.1]heptane/heptene cages attached via a single exocyclic bond
    on a 2-atom bridge carbon (e.g. exo/endo-norbornenyl substituents).

    Returns a list of dicts describing the 7 cage atom indices and the external attachment anchor.
    """
    ring_info = mol.GetRingInfo()
    rings = [set(r) for r in ring_info.AtomRings()]
    # A bicyclo[2.2.1] cage has two 5-rings sharing 3 atoms (bh1, c_bridge1, bh2) whose union is 7 atoms.
    cages = []
    seen_sets = set()
    five_rings = [r for r in rings if len(r) == 5]
    for i in range(len(five_rings)):
        for j in range(i + 1, len(five_rings)):
            r1, r2 = five_rings[i], five_rings[j]
            shared = r1 & r2
            union = r1 | r2
            if len(shared) != 3 or len(union) != 7:
                continue
            key = frozenset(union)
            if key in seen_sets:
                continue
            # Identify the 2 bridgeheads (cage degree 3) and 1-atom bridge (cage degree 2 bonded to both)
            cage_deg = {}
            cage_nbs = {}
            for idx in union:
                nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(idx).GetNeighbors() if nb.GetIdx() in union]
                cage_nbs[idx] = nbs
                cage_deg[idx] = len(nbs)
            bhs = [idx for idx in shared if cage_deg[idx] == 3]
            mids = [idx for idx in shared if cage_deg[idx] == 2]
            if len(bhs) != 2 or len(mids) != 1:
                continue
            c_bridge1 = mids[0]
            if set(cage_nbs[c_bridge1]) != set(bhs):
                continue
            # Find external attachments on the 7 cage atoms
            ext_links = []
            for idx in union:
                for nb in mol.GetAtomWithIdx(idx).GetNeighbors():
                    if nb.GetIdx() not in union and nb.GetAtomicNum() > 1:
                        ext_links.append((idx, nb.GetIdx()))
            if len(ext_links) != 1:
                continue
            c_exo, ext_anchor = ext_links[0]
            if c_exo in shared:
                continue
            # Identify which 5-ring holds c_exo (front 2-atom bridge) vs back 2-atom bridge
            front_pair = (r1 - shared) if c_exo in r1 else (r2 - shared)
            back_pair = (r2 - shared) if c_exo in r1 else (r1 - shared)
            c_front2 = next(k for k in front_pair if k != c_exo)
            bh_near = next(b for b in bhs if b in cage_nbs[c_exo])
            bh_far = next(b for b in bhs if b != bh_near)
            c_back_near = next(k for k in back_pair if bh_near in cage_nbs[k])
            c_back_far = next(k for k in back_pair if k != c_back_near)
            seen_sets.add(key)
            cages.append({
                'cage_set': union,
                'bh_near': bh_near,
                'bh_far': bh_far,
                'c_bridge1': c_bridge1,
                'c_exo': c_exo,
                'c_front2': c_front2,
                'c_back_near': c_back_near,
                'c_back_far': c_back_far,
                'ext_anchor': ext_anchor,
            })
    return cages


def _regularize_bridged_bicyclo221(mol, xy, bond_length, locked_atoms=None):
    """Apply textbook ChemDraw perspective 2D coordinates to any unlocked bicyclo[2.2.1]heptane/heptene
    substituent (e.g. norbornene in compound 21), keeping the 1-atom CH2 bridge peak upward and
    every cage bond crisp at unit bond length."""
    cages = _find_bicyclo221_cages(mol)
    if not cages:
        return xy
    locked = set(locked_atoms or ())
    points = list(xy)
    # Textbook ChemDraw perspective bicyclo[2.2.1] template in unit bond-length coordinates (y-down),
    # with c_exo at (0, 0), external bond arriving from right (+0.92, -0.38), and c_bridge1 peak UP (-y).
    tpl_left = {
        'c_exo': (0.000, 0.000),
        'bh_near': (-0.966, -0.260),
        'c_front2': (-0.501, 0.865),
        'bh_far': (-1.467, 0.606),
        'c_bridge1': (-1.466, -1.124),
        'c_back_near': (-1.932, 0.000),
        'c_back_far': (-2.433, 0.865),
    }
    for cage in cages:
        if locked and (cage['cage_set'] & locked):
            continue
        ext_idx = cage['ext_anchor']
        exo_idx = cage['c_exo']
        ex, ey = points[ext_idx]
        ox, oy = points[exo_idx]
        # Place c_exo at exact bond_length from ext_anchor along current outward direction (or left-down)
        dx, dy = ox - ex, oy - ey
        dn = math.hypot(dx, dy)
        if dn < 1e-4:
            dx, dy = -0.924, 0.382
            dn = 1.0
        ux, uy = dx / dn, dy / dn
        # Point cage horizontally away from ext_anchor (flip_x when extending rightward)
        go_right = ux > 0.15
        # Keep external bond clean at ~22 deg from horizontal toward the cage
        bx = ex + bond_length * (0.924 if go_right else -0.924)
        by = ey + bond_length * (0.382 if uy >= -0.1 else -0.382)
        for role, (tx, ty) in tpl_left.items():
            sx = (-tx if go_right else tx) * bond_length
            sy = ty * bond_length
            points[cage[role]] = (bx + sx, by + sy)
    return points


def _regularize_macrocycles(mol, xy, bond_length, locked_atoms=None):
    """Replace bloated regular-polygon depictions of fused macrocycles (9-16 membered rings fused along
    one shared edge to a 5/6-membered core ring) with compact ChemDraw hexagonal-grid zigzag loops
    so every ring bond keeps unit length and compact publication height."""
    ring_info = mol.GetRingInfo()
    rings = [list(r) for r in ring_info.AtomRings()]
    small_rings = [set(r) for r in rings if len(r) in (5, 6)]
    if not small_rings:
        return xy
    locked = set(locked_atoms or ())
    points = list(xy)

    # Exact unit-bond 120-deg hexagonal-grid zigzag loops from u=(0,0) to v=(0,1) in (e_out, e_par) coords
    _HEX_LOOPS = {
        10: [
            (0.8660, -0.5000), (1.7321, 0.0000), (2.5981, -0.5000), (3.4641, 0.0000),
            (3.4641, 1.0000), (2.5981, 1.5000), (1.7321, 1.0000), (0.8660, 1.5000),
        ],
        12: [
            (0.8660, -0.5000), (0.8660, -1.5000), (1.7321, -2.0000), (2.5981, -1.5000),
            (2.5981, -0.5000), (3.4641, 0.0000), (3.4641, 1.0000), (2.5981, 1.5000),
            (1.7321, 1.0000), (0.8660, 1.5000),
        ],
    }

    for ring in rings:
        n_r = len(ring)
        if not (9 <= n_r <= 16):
            continue
        rset = set(ring)
        # Skip rings that carry substituents outside the fused edge (only clean carbocyclic macrocycles)
        matched_small = None
        shared_edge = None
        for sr in small_rings:
            inter = rset & sr
            if len(inter) == 2:
                a, b = tuple(inter)
                if mol.GetBondBetweenAtoms(a, b) is not None:
                    matched_small = sr
                    shared_edge = (a, b)
                    break
        if matched_small is None or shared_edge is None:
            continue
        ext_ring_atoms = rset - set(shared_edge)
        if locked and (ext_ring_atoms & locked):
            continue
        if any(mol.GetAtomWithIdx(k).GetDegree() > 2 for k in ext_ring_atoms):
            continue
        # Order ring starting at u -> w1 -> ... -> w_{n-2} -> v where (u, v) = shared_edge
        u0, v0 = shared_edge
        # Put u above v (smaller y in y-down coords) so the stepped loop opens consistently upward/outward
        if points[u0][1] > points[v0][1]:
            u0, v0 = v0, u0
        idx_u = ring.index(u0)
        idx_v = ring.index(v0)
        # Walk ring from u away from v to reach v at the end
        if (idx_u + 1) % n_r == idx_v:
            ordered = [ring[(idx_u - k) % n_r] for k in range(n_r)]
        else:
            ordered = [ring[(idx_u + k) % n_r] for k in range(n_r)]
        ext_chain = ordered[1:-1]
        if len(ext_chain) != n_r - 2:
            continue
        ux, uy = points[u0]
        vx, vy = points[v0]
        edge_len = math.hypot(vx - ux, vy - uy)
        if edge_len < 1e-4:
            continue
        ep_x, ep_y = (vx - ux) / edge_len, (vy - uy) / edge_len
        # Outward unit normal pointing away from the fused small ring's centroid
        scx = sum(points[k][0] for k in matched_small) / len(matched_small)
        scy = sum(points[k][1] for k in matched_small) / len(matched_small)
        mid_x, mid_y = (ux + vx) / 2.0, (uy + vy) / 2.0
        n1x, n1y = -ep_y, ep_x
        if n1x * (mid_x - scx) + n1y * (mid_y - scy) < 0:
            n1x, n1y = -n1x, -n1y
        if n_r in _HEX_LOOPS:
            loop_pts = _HEX_LOOPS[n_r]
            best_pts = None
            best_h = float('inf')
            other_ring_idx = [
                k for k in range(len(points))
                if k not in ext_ring_atoms and k not in shared_edge and mol.GetAtomWithIdx(k).IsInRing()
            ]
            for flip_par in (False, True):
                seq = ([(lo, 1.0 - lp) for lo, lp in reversed(loop_pts)] if flip_par else loop_pts)
                cand = list(points)
                for atom_i, (lo, lp_use) in zip(ext_chain, seq):
                    cand[atom_i] = (
                        ux + (lo * n1x + lp_use * ep_x) * edge_len,
                        uy + (lo * n1y + lp_use * ep_y) * edge_len,
                    )
                min_d = min(
                    (math.hypot(cand[a][0] - cand[b][0], cand[a][1] - cand[b][1])
                     for a in ext_ring_atoms for b in other_ring_idx),
                    default=edge_len * 2.0,
                )
                if min_d < 0.72 * edge_len:
                    continue
                cand_h = max(p[1] for p in cand) - min(p[1] for p in cand)
                if cand_h < best_h:
                    best_h = cand_h
                    best_pts = cand
            if best_pts is not None:
                points = best_pts
        else:
            # General flattened stadium-elliptical loop for other macrocycle sizes (9, 11, 13-16)
            m_ext = len(ext_chain)
            rad_par = max(1.15, (n_r / (2.0 * math.pi)) * 0.78)
            rad_out = max(1.35, (n_r / (2.0 * math.pi)) * 1.18)
            for k, atom_i in enumerate(ext_chain, 1):
                theta = math.pi * k / (m_ext + 1)
                lo = rad_out * math.sin(theta) * (1.0 - 0.12 * math.cos(2 * theta))
                lp = 0.5 - rad_par * math.cos(theta)
                points[atom_i] = (
                    ux + (lo * n1x + lp * ep_x) * edge_len,
                    uy + (lo * n1y + lp * ep_y) * edge_len,
                )
    return points


def _preferred_fused_ring_bond_displays(full_mol, xy, bond_length):
    """Place stereo wedges on fused-ring bridgehead stereocenters (e.g. C5 in 1-5) onto short 5/6-ring
    heteroatom bonds (C5-O) or exocyclic bonds (C4-Ph/C5-Me) rather than large carbocycle ring edges.

    Every candidate wedge assignment is strictly verified via RDKit MolBlock roundtrip so absolute
    and relative stereochemistry are guaranteed 100% unchanged."""
    if full_mol is None or full_mol.GetNumAtoms() != len(xy):
        return {}
    ring_info = full_mol.GetRingInfo()
    atom_rings = ring_info.AtomRings()
    if len(atom_rings) < 2:
        return {}
    cage_atoms = set()
    for c in _find_bicyclo221_cages(full_mol):
        cage_atoms |= c['cage_set']

    # Identify chiral bridgehead carbons belonging to >=2 fused rings (one of size 5 or 6)
    chiral_centers = []
    ref_mol = Chem.Mol(full_mol)
    Chem.AssignStereochemistry(ref_mol, force=True, cleanIt=True)
    ref_smi = Chem.MolToSmiles(ref_mol, isomericSmiles=True)

    for a in ref_mol.GetAtoms():
        idx = a.GetIdx()
        if idx in cage_atoms or a.GetAtomicNum() != 6:
            continue
        if a.GetChiralTag() not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            continue
        r_sizes = sorted(len(r) for r in atom_rings if idx in r)
        if len(r_sizes) >= 2 and r_sizes[0] in (5, 6):
            chiral_centers.append(idx)
    if not chiral_centers:
        return {}

    scale = float(bond_length) / 1.5

    def _build_probe(bond_dirs):
        m = Chem.Mol(full_mol)
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, (px, py) in enumerate(xy):
            conf.SetAtomPosition(i, (px / scale, -py / scale, 0.0))
        m.AddConformer(conf, assignId=True)
        Chem.WedgeMolBonds(m, m.GetConformer())
        for bi, bdir in bond_dirs.items():
            m.GetBondWithIdx(bi).SetBondDir(bdir)
        mb = Chem.MolToMolBlock(m, kekulize=False)
        parsed = Chem.MolFromMolBlock(mb, sanitize=True, removeHs=True)
        if parsed is None:
            return None
        Chem.AssignStereochemistry(parsed, force=True, cleanIt=True)
        return Chem.MolToSmiles(parsed, isomericSmiles=True)

    # Start from the exact rendered bond orientation produced by _rdkit_mol_to_atom_bond_dicts
    # and verify every candidate override directly through _build_fragment + MolsFromCDXML.
    import xml.etree.ElementTree as ET
    from ..chemistry_semantics import read_molecules, semantic_key
    from ..image.structure_from_image import _rdkit_mol_to_atom_bond_dicts
    from ..render.renderer import _IDGen, _build_fragment

    expected_key = semantic_key(ref_mol)
    base_m = Chem.Mol(full_mol)
    base_conf = Chem.Conformer(base_m.GetNumAtoms())
    for i, (px, py) in enumerate(xy):
        base_conf.SetAtomPosition(i, (px / scale, -py / scale, 0.0))
    base_m.AddConformer(base_conf, assignId=True)
    Chem.Kekulize(base_m, clearAromaticFlags=True)
    base_atoms, base_bonds = _rdkit_mol_to_atom_bond_dicts(base_m)
    for a_d in base_atoms:
        a_d['y'] = -a_d['y']
    base_xml, _, _ = _build_fragment(base_atoms, base_bonds, _IDGen(1))
    # Note: _rdkit_mol_to_atom_bond_dicts emits 1-based atom1/atom2 indices!
    idx_base = min(a_d['index'] for a_d in base_atoms) if base_atoms else 0
    bond_endpoints = {i: (bd['atom1'] - idx_base, bd['atom2'] - idx_base) for i, bd in enumerate(base_bonds)}
    bond_wedged_by = {
        i: bd['atom1'] - idx_base
        for i, bd in enumerate(base_bonds)
        if bd.get('cfg') in (1, 6)
    }

    def _cdxml_roundtrip_ok(ov_map):
        frag = ET.fromstring(base_xml)
        bs = frag.findall('b')
        for kb, disp in ov_map.items():
            b_el = bs[int(kb)]
            if disp == 'None':
                b_el.attrib.pop('Display', None)
            else:
                b_el.set('Display', disp)
        try:
            ms = read_molecules('<CDXML><page>' + ET.tostring(frag, encoding='unicode') + '</page></CDXML>')
            return bool(ms) and semantic_key(ms[0]) == expected_key
        except Exception:
            return False

    # Only act when a chiral fusion center currently puts its wedge on a carbocycle C-C ring edge
    # while a preferred exocyclic or 5/6-ring heteroatom bond is available.
    overrides = {}
    used_bonds = set()
    for center in chiral_centers:
        a = ref_mol.GetAtomWithIdx(center)
        inc_single = [b for b in a.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE]
        cur_wedged = [b for b in inc_single if bond_wedged_by.get(b.GetIdx()) == center]

        def _bond_pref(b):
            other = b.GetOtherAtom(a)
            b_rings = [len(r) for r in atom_rings if center in r and other.GetIdx() in r]
            is_exo = (len(b_rings) == 0)
            is_shared = (len(b_rings) >= 2)
            is_small_het = (len(b_rings) == 1 and b_rings[0] in (5, 6) and other.GetAtomicNum() not in (1, 6))
            is_small_c = (len(b_rings) == 1 and b_rings[0] in (5, 6) and other.GetAtomicNum() == 6)
            return (
                1 if is_exo else 0,
                1 if is_small_het else 0,
                1 if is_small_c else 0,
                0 if is_shared else 1,
                -(max(b_rings) if b_rings else 0),
            )

        ranked = sorted(inc_single, key=_bond_pref, reverse=True)
        best_b = next((b for b in ranked if b.GetIdx() not in used_bonds), None)
        if best_b is None:
            continue
        if cur_wedged and _bond_pref(cur_wedged[0]) >= _bond_pref(best_b):
            continue
        bi = best_b.GetIdx()
        cdxml_from_begin = (bond_endpoints[bi][0] == center)
        cand_clear = {str(b.GetIdx()): 'None' for b in cur_wedged if b.GetIdx() != bi}
        for disp_base in ('Wedge', 'WedgedHash'):
            disp_val = disp_base + ('Begin' if cdxml_from_begin else 'End')
            cand_ov = {**overrides, **cand_clear, str(bi): disp_val}
            if _cdxml_roundtrip_ok(cand_ov):
                overrides = cand_ov
                used_bonds.add(bi)
                break
    return overrides




