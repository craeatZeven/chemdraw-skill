"""Shared MCS core/varying-site analysis and colour-cluster partitioning for scope figures.

Single source of truth consumed by both ``figure_scope._highlight_brief`` (accent highlighting)
and ``layout._orient_by_varying_site`` (automatic canonical orientation), preventing highlighting
and orientation from drifting on multi-partner or multi-band scope tables.
"""
from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

from rdkit import Chem
from rdkit.Chem import rdFMCS


def partition_color_clusters(
    entries: Sequence[Mapping[str, Any]],
    group_colors: Mapping[str, str] | None,
    default_color: str,
    *,
    group_key: str = "group",
) -> dict[str, list[Mapping[str, Any]]]:
    """Group primary scope entries by their band accent colour when 2+ distinct band colours exist.

    Returns ``{color_hex: [entries...]}``. When fewer than 2 distinct group colours are active,
    all entries stay in a single cluster under ``default_color``.
    """
    gmap = group_colors or {}
    distinct = {
        gmap.get(str(e.get(group_key) or ""))
        for e in entries
        if gmap.get(str(e.get(group_key) or ""))
    }
    if len(distinct) < 2:
        return {default_color: list(entries)}
    clusters: dict[str, list[Mapping[str, Any]]] = {}
    for entry in entries:
        col = gmap.get(str(entry.get(group_key) or "")) or default_color
        clusters.setdefault(col, []).append(entry)
    return clusters


def prune_partial_ring_atoms(mol, core_set: set[int]) -> set[int]:
    """Strip any partial-ring atom(s) matched outside a complete ring (e.g. a single ipso ring atom
    attached to an acyclic hub under RDKit ``completeRingsOnly=True``)."""
    out = set(core_set)
    for ring_t in mol.GetRingInfo().AtomRings():
        rset = set(ring_t)
        if (rset & out) and not (rset <= out):
            out -= rset
    return out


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
    bonds = [
        b.GetIdx() for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms
    ]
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


def _extend_core_by_shared_rings(mols: Mapping[str, Any], matched: dict[str, set[int]], share: float = 2 / 3) -> dict[str, set[int]]:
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
    shared = {
        smart for smart in candidates
        if sum(1 for systems in per_mol.values() if any(s == smart for _, s, _ in systems)) >= wanted
    }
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


def find_cluster_mcs(
    mols: Mapping[str, Any],
    *,
    extend_shared_rings: bool = True,
    prune_multi_varying_hub: bool = False,
    bond_compare=rdFMCS.BondCompare.CompareOrder,
    timeout: int = 10,
) -> tuple[dict[str, set[int]], str | None]:
    """Compute conserved core atom index sets across a cluster of RDKit ``Mol`` objects.

    Returns ``(matched_by_id, error_message_or_None)``.
    """
    if len(mols) < 2:
        return {}, "highlight_varying needs at least two compounds to compare."
    found = rdFMCS.FindMCS(
        list(mols.values()),
        timeout=timeout,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        bondCompare=bond_compare,
    )
    if found.canceled or found.numAtoms < 3:
        return {}, (
            "highlight_varying found no core of three or more atoms that every compound shares, "
            "so nothing was highlighted."
        )
    core = Chem.MolFromSmarts(found.smartsString)
    core_matches = {ident: tuple(mol.GetSubstructMatch(core)) for ident, mol in mols.items()}
    matched = {ident: set(m) for ident, m in core_matches.items()}
    if extend_shared_rings:
        matched = _extend_core_by_shared_rings(mols, matched)
    if prune_multi_varying_hub:
        # When a colour-cluster's conserved core is a ring system plus an acyclic hub branch whose
        # hub varies on >= 2 distinct outgoing branches across the cluster (e.g. C-nucleophile
        # band modifying both ester CO2R and alpha-substituent R' on a quaternary C* attached to DNP),
        # prune that multi-varying acyclic partner branch off the conserved ring core so the entire
        # coupling partner highlights cleanly in the band colour.
        n_core = core.GetNumAtoms()
        first_id = next(iter(mols))
        for c_idx in range(n_core):
            a0 = mols[first_id].GetAtomWithIdx(core_matches[first_id][c_idx])
            if a0.IsInRing():
                continue
            ring_c_nbs = [
                nb_c for nb_c in range(n_core)
                if nb_c != c_idx
                and mols[first_id].GetBondBetweenAtoms(core_matches[first_id][c_idx], core_matches[first_id][nb_c]) is not None
                and mols[first_id].GetAtomWithIdx(core_matches[first_id][nb_c]).IsInRing()
            ]
            if len(ring_c_nbs) != 1:
                continue
            r_c = ring_c_nbs[0]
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
    return matched, None
