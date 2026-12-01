"""Regression tests for scope engine modular architecture, scaffold policy mutual exclusion,
unified MCS clustering, house-style wedge ceilings, abbreviation tie-breaking, and layout combination precedence."""
from __future__ import annotations

import math
from xml.etree import ElementTree as ET

from rdkit import Chem

from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


def _root(rep) -> ET.Element:
    return ET.parse(rep["pages"][0]["path"]).getroot()


def test_publication_modules_split_and_layout_reexports():
    """Core layout subsystems live in focused modules and remain re-exported by publication.layout."""
    from cdxml_toolkit.publication import caption_format, depiction_pose, layout, scope_mcs

    # Focused module exports
    assert hasattr(depiction_pose, "classify_scaffold_policy")
    assert hasattr(depiction_pose, "molecule_coordinates")
    assert hasattr(depiction_pose, "_orient_canonical_pose")
    assert hasattr(depiction_pose, "_regularize_acyclic_quaternary_and_y_hubs")
    assert hasattr(depiction_pose, "_tetrahedral_quaternary_bond_displays")

    assert hasattr(caption_format, "caption_runs")
    assert hasattr(caption_format, "footnote_runs")
    assert hasattr(caption_format, "heading_runs")
    assert hasattr(caption_format, "label_group")

    assert hasattr(scope_mcs, "partition_color_clusters")
    assert hasattr(scope_mcs, "prune_partial_ring_atoms")
    assert hasattr(scope_mcs, "find_cluster_mcs")

    # Backward-compatible re-exports on publication.layout
    assert layout.molecule_coordinates is depiction_pose.molecule_coordinates
    assert layout.caption_runs is caption_format.caption_runs
    assert layout.label_group is caption_format.label_group


def test_scaffold_policy_mutual_exclusion_on_hybrid_beta_lactam_quaternary_molecule(tmp_path):
    """A molecule containing BOTH a 4-membered beta-lactam ring and an acyclic chiral quaternary center
    must deterministically select the 'four_ring' scaffold policy (keeping the 4-ring edges horizontal/vertical)
    without fighting the acyclic quaternary vertical-aryl rule, while preserving 100% readback."""
    from cdxml_toolkit.publication.depiction_pose import classify_scaffold_policy

    # Beta-lactam with an acyclic chiral quaternary side chain attached to a phenyl ring
    hybrid_smi = "O=C1N(c2ccc([C@](C)(C#N)C(=O)OCC)cc2)C(C)(C)C1"
    hybrid_mol = Chem.MolFromSmiles(hybrid_smi)
    assert classify_scaffold_policy(hybrid_mol) == "four_ring"

    # Pure acyclic chiral quaternary aryl selects 'acyclic_quaternary_aryl'
    quat_mol = Chem.MolFromSmiles("CCOC(=O)[C@](C)(C#N)c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]")
    assert classify_scaffold_policy(quat_mol) == "acyclic_quaternary_aryl"

    # Compact 0-ring Y-hub selects 'acyclic_y_hub'
    y_mol = Chem.MolFromSmiles("[*:2]C([*:3])[*:4]")
    assert classify_scaffold_policy(y_mol) == "acyclic_y_hub"

    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.0,
        "bond_length": 16.0,
        "columns": 2,
        "width_mm": 220,
        "abbreviate": ["CO2Et", "CN", "Me"],
        "fields": [{"key": "yield", "label": "", "show_label": False}],
        "species": [
            {"id": "h1", "smiles": hybrid_smi, "label": "1", "values": {"yield": "82%"}},
            {"id": "h2", "smiles": "O=C1N(c2ccc([C@](C)(C#N)C(=O)OC)cc2)C(C)(C)C1", "label": "2", "values": {"yield": "76%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "hybrid_scaffold"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]

    # Verify the 4-ring C=O bond/ring edges stay snapped to orthogonal 0/90 deg axes
    root = _root(rep)
    page = root.find("page")
    frag = next(g.find("fragment") for g in page.findall("group") if g.find("fragment") is not None)
    pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
    n_el = next(n for n in frag.findall("n") if n.get("Element") == "7")
    nid = n_el.get("id")
    # Every 4-ring bond incident to N1 must be nearly horizontal or vertical (within 8 deg)
    adj = {}
    for b in frag.findall("b"):
        adj.setdefault(b.get("B"), []).append(b.get("E"))
        adj.setdefault(b.get("E"), []).append(b.get("B"))
    orth_count = 0
    for nb in adj[nid]:
        ang = abs(math.degrees(math.atan2(pts[nb][1] - pts[nid][1], pts[nb][0] - pts[nid][0]))) % 90.0
        if min(ang, 90.0 - ang) <= 8.0:
            orth_count += 1
    assert orth_count >= 2, f"Expected >=2 orthogonal 4-ring bonds at N1 under four_ring policy, got {orth_count}"


def test_unified_scope_mcs_clusters_match_for_highlighting_and_orientation():
    """Shared scope_mcs clustering partitions dual-colour partners identically for both
    figure_scope highlighting and layout orientation, and prunes partial-ring atoms cleanly."""
    from cdxml_toolkit.publication.scope_mcs import find_cluster_mcs, partition_color_clusters, prune_partial_ring_atoms

    DNP = "c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"
    NUC = "CCOC(=O)[C@](C)(C#N)"
    entries = [
        {"id": "3", "group": "para"},
        {"id": "15", "group": "het"},
        {"id": "19", "group": "nuc"},
        {"id": "23", "group": "nuc"},
    ]
    gcols = {"para": "#0072B2", "het": "#0072B2", "nuc": "#E67E22"}
    clusters = partition_color_clusters(entries, gcols, "#FF6600")
    assert set(clusters.keys()) == {"#0072B2", "#E67E22"}
    assert [e["id"] for e in clusters["#0072B2"]] == ["3", "15"]
    assert [e["id"] for e in clusters["#E67E22"]] == ["19", "23"]

    mols_nuc = {
        "19": Chem.MolFromSmiles(f"CC(C)(C)OC(=O)[C@](C)(C#N){DNP}"),
        "23": Chem.MolFromSmiles(f"CCOC(=O)[C@](CC=C)(C#N){DNP}"),
    }
    matched, err = find_cluster_mcs(mols_nuc, extend_shared_rings=False, prune_multi_varying_hub=True)
    assert err is None
    # In the orange C-nucleophile cluster, the quaternary C* hub must be pruned so the entire nucleophile varies
    for ident, mol in mols_nuc.items():
        q_idx = next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and not a.IsInRing() and a.GetDegree() == 4)
        assert q_idx not in matched[ident], f"{ident}: quaternary hub should be pruned from conserved DNP core"

    # Partial-ring pruning removes any single ipso ring atom matched outside a full ring
    m_test = Chem.MolFromSmiles(f"{NUC}c1ccccc1")
    ring_atoms = set(m_test.GetRingInfo().AtomRings()[0])
    ipso = next(idx for idx in ring_atoms if any(nb.GetIdx() not in ring_atoms for nb in m_test.GetAtomWithIdx(idx).GetNeighbors()))
    pruned = prune_partial_ring_atoms(m_test, {ipso, 0, 1})
    assert ipso not in pruned and pruned == {0, 1}


def test_house_style_measured_bold_width_is_capped_to_publication_ceiling(tmp_path):
    """House style cards with inflated raster-measured bold_width ratios (e.g. nature_portfolio 0.244)
    are capped at the publication wedge ceiling (<= 0.18 * BondLength) by default, while explicit
    bold_width overrides remain honored."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "font_size": 8.8,
        "bond_length": 17.5,
        "columns": 2,
        "width_mm": 220,
        "fields": [{"key": "yield", "label": "", "show_label": False}],
        "species": [
            {"id": "1", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccc(F)cc1", "label": "1", "values": {"yield": "90%"}},
            {"id": "2", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccc(Cl)cc1", "label": "2", "values": {"yield": "85%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "np_capped_wedge"))
    assert rep["ok"] is True, rep.get("errors")
    root = _root(rep)
    bw = float(root.get("BoldWidth"))
    assert bw <= 0.18 * 17.5 + 0.05, f"Expected nature_portfolio BoldWidth capped <= 3.2 pt (not bloated 4.27 pt), got {bw}"


def test_abbreviation_equal_atom_count_tie_breaking_follows_user_order(tmp_path):
    """When two requested abbreviations match the exact same number of atoms (CO2tBu vs Boc, COMe vs Ac),
    the user's declared list order breaks ties deterministically."""
    for order, expected in (
        (["CO2tBu", "Boc"], {"CO2tBu", "tBuO2C"}),
        (["Boc", "CO2tBu"], {"Boc"}),
        (["COMe", "Ac"], {"COMe", "MeCO"}),
        (["Ac", "COMe"], {"Ac"}),
    ):
        smi = "CC(C)(C)OC(=O)c1ccccc1" if "Boc" in order else "CC(=O)c1ccccc1"
        brief = {
            "kind": "scope",
            "title": "",
            "abbreviate": order,
            "fields": [{"key": "yield", "label": "", "show_label": False}],
            "species": [{"id": "1", "smiles": smi, "label": "1", "values": {"yield": "90%"}}],
        }
        rep = draw_figure(brief, output_path=str(tmp_path / f"abbr_{order[0]}"))
        assert rep["ok"] is True, rep.get("errors")
        assert rep["readback"]["status"] == "matched"
        frag = next(g.find("fragment") for g in _root(rep).find("page").findall("group") if g.find("fragment") is not None)
        labels = {"".join(n.itertext()).strip() for n in frag.findall("n") if n.get("NodeType") == "Fragment"}
        assert labels & expected, f"Order {order}: expected one of {expected}, got {labels}"


def test_layout_combination_precedence_tiled_with_justify_and_sidebar(tmp_path):
    """Cross-feature layout combinations (tiled + justify, tiled + sidebar_group) follow deterministic
    precedence without crashing or producing overlapping boxes."""
    base_species = [
        {"id": "1", "group": "Band A", "smiles": "Fc1ccccc1", "label": "1", "values": {"yield": "90%"}},
        {"id": "2", "group": "Band A", "smiles": "Clc1ccccc1", "label": "2", "values": {"yield": "85%"}},
        {"id": "3", "group": "Band B", "smiles": "Brc1ccccc1", "label": "3", "values": {"yield": "80%"}},
        {"id": "4", "group": "Band B", "smiles": "Ic1ccccc1", "label": "4", "values": {"yield": "75%"}},
    ]
    # 1) band_style='boxed' + band_layout='tiled' + row_align='justify' (tiled grid stays intact)
    rep1 = draw_figure(
        {
            "kind": "scope",
            "title": "",
            "columns": 3,
            "band_style": "boxed",
            "band_layout": "tiled",
            "row_align": "justify",
            "width_mm": 220,
            "fields": [{"key": "yield", "label": "", "show_label": False}],
            "species": base_species,
        },
        output_path=str(tmp_path / "combo_tiled_justify"),
    )
    assert rep1["ok"] is True, rep1.get("errors")
    assert rep1["checks_passed"] is True, rep1.get("warnings")
    assert rep1["readback"]["status"] == "matched"

    # 2) band_style='boxed' + band_layout='tiled' + sidebar_group='Band A' (sidebar takes precedence)
    rep2 = draw_figure(
        {
            "kind": "scope",
            "title": "",
            "columns": 3,
            "band_style": "boxed",
            "band_layout": "tiled",
            "sidebar_group": "Band A",
            "width_mm": 240,
            "fields": [{"key": "yield", "label": "", "show_label": False}],
            "species": base_species,
        },
        output_path=str(tmp_path / "combo_tiled_sidebar"),
    )
    assert rep2["ok"] is True, rep2.get("errors")
    assert rep2["checks_passed"] is True, rep2.get("warnings")
    assert rep2["readback"]["status"] == "matched"
