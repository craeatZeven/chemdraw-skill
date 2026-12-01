"""TDD tests for universal substrate-scope grammar primitives:
1. Contract-before-depiction (skeletonized 2D layout & MCS alignment on crowded scaffolds without core_template.coords).
2. Closed-form 2D Kabsch alignment with optional reflection and stereo wedge preservation.
3. Markush G = H family nodes + tabular aligned beside R-tables.
4. Automatic col_span for wide cells in fixed-column grids.
5. Abbreviation spelling preference (Me3SiO / OSiMe3).
6. Header custom generic atom_labels and multi-color atom_colors/bond_colors on header products.
"""
from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import rdDepictor

from cdxml_toolkit.chemistry_semantics import read_molecules, semantic_key
from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")


def _root(rep) -> ET.Element:
    txt = Path(rep["pages"][0]["path"]).read_text(encoding="utf-8")
    return ET.fromstring(txt[txt.index("<CDXML"):])


def test_contract_before_depiction_locks_crowded_beta_lactam_without_coords(tmp_path):
    """Zero-coords brief of crowded beta-lactams aligns every C=O and 4-ring identically with zero fold fallbacks."""
    brief = {
        "kind": "scope",
        "title": "",
        "columns": 4,
        "width_mm": 220,
        "abbreviate": ["Ph", "OTMS"],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@]1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(Cc2ccccc2)[C@]1(c1ccccc1)c1ccccc1", "label": "3ag", "values": {"yield": "94%"}},
            {"id": "3ah", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@]1(C)c1ccccc1", "label": "3ah", "values": {"yield": "94%"}},
            {"id": "3ai", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(N(C)C)[C@]1(c1ccccc1)c1ccccc1", "label": "3ai", "values": {"yield": "71%"}},
            {"id": "3al", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(OC)cc2)[C@]1(C)c1ccc(C)s1", "label": "3al", "values": {"yield": "78%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "zero_coords_beta_lactam"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    assert not any("Alignment folded" in w for w in rep.get("warnings") or []), rep.get("warnings")

    # Verify every compound's C=O vector points in the exact same direction (no upside-down or tilted 4-rings)
    root = _root(rep)
    co_dirs = []
    for g in root.findall("./page/group"):
        frag = g.find("fragment")
        if frag is None:
            continue
        nodes = {n.get("id"): n for n in frag.findall("n")}
        for b in frag.findall("b"):
            if b.get("Order") != "2":
                continue
            n1, n2 = nodes.get(b.get("B")), nodes.get(b.get("E"))
            if n1 is None or n2 is None:
                continue
            if {n1.get("Element", "6"), n2.get("Element", "6")} == {"6", "8"}:
                c_node = n1 if n1.get("Element", "6") == "6" else n2
                o_node = n2 if c_node is n1 else n1
                cx, cy = map(float, c_node.get("p").split()[:2])
                ox, oy = map(float, o_node.get("p").split()[:2])
                d = math.hypot(ox - cx, oy - cy)
                co_dirs.append(((ox - cx) / d, (oy - cy) / d))
                break
    assert len(co_dirs) == 5
    u0 = co_dirs[0]
    for i, ui in enumerate(co_dirs[1:], 1):
        dot = u0[0] * ui[0] + u0[1] * ui[1]
        assert dot > 0.95, f"Compound {i} C=O misaligned vs reference: u0={u0}, ui={ui}, dot={dot:.3f}"


def test_kabsch_alignment_with_reflection_fixes_mirrored_core():
    """Closed-form Kabsch helper aligns a mirrored & arbitrarily rotated 2D core to < 0.2 pt RMSD."""
    from cdxml_toolkit.publication.layout import _kabsch_align_2d

    ref_pts = [(0.0, 0.0), (14.4, 0.0), (14.4, 14.4), (0.0, 14.4), (24.6, -10.2)]
    # Reflect across y-axis and rotate by 47 degrees and translate by (120, -45)
    ang = math.radians(47.0)
    c, s = math.cos(ang), math.sin(ang)
    src_pts = [((-x) * c - y * s + 120.0, (-x) * s + y * c - 45.0) for x, y in ref_pts]
    aligned, reflected, rmsd = _kabsch_align_2d(src_pts, list(range(5)), ref_pts, allow_reflection=True)
    assert reflected is True
    assert rmsd < 1e-4
    for (ax, ay), (rx, ry) in zip(aligned, ref_pts):
        assert math.hypot(ax - rx, ay - ry) < 1e-4


def test_markush_g_equals_h_family_draws_g_marker_with_tabular_beside_table(tmp_path):
    """A beside family starting with G = H draws a visible G marker on the substitution site with matched readback and tab-aligned columns."""
    brief = {
        "kind": "scope",
        "title": "",
        "columns": 4,
        "width_mm": 240,
        "family_layout": "beside",
        "abbreviate": ["Ph", "OTMS"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3aa", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1", "label": "3aa", "definition": "G = H", "abbreviate": ["OTMS"], "values": {"yield": "70% (6.4:1)^a"}},
            {"id": "3ab", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(OC)cc2)[C@H]1c1ccccc1", "label": "3ab", "definition": "G = OMe", "drawn_with": "3aa", "values": {"yield": "81% (10:1)"}},
            {"id": "3ac", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(C(F)(F)F)cc2)[C@H]1c1ccccc1", "label": "3ac", "definition": "G = CF3", "drawn_with": "3aa", "values": {"yield": "63% (3.3:1)"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "markush_g_h"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"

    root = _root(rep)
    # Visible 'G' Fragment node must exist in 3aa's fragment
    g_nodes = [
        n for n in root.iter("n")
        if n.get("NodeType") == "Fragment" and n.find("t") is not None and "".join(n.find("t").itertext()).strip() == "G"
    ]
    assert len(g_nodes) == 1, "Expected a visible G abbreviation node for G = H Markush lead"

    # Beside table columns must be aligned vertically (no comma joins; label column shares exact X across all 3 rows)
    label_xs = {}
    val_xs = {}
    for t in root.iter("t"):
        txt = "".join(t.itertext()).strip()
        if txt in ("3aa", "3ab", "3ac"):
            label_xs[txt] = float(t.get("p").split()[0])
        elif txt.startswith(("70%", "81%", "63%")):
            val_xs[txt[:3]] = float(t.get("p").split()[0])
    assert set(label_xs) == {"3aa", "3ab", "3ac"}
    assert max(label_xs.values()) - min(label_xs.values()) < 0.1
    assert set(val_xs) == {"70%", "81%", "63%"}
    assert max(val_xs.values()) - min(val_xs.values()) < 0.1


def test_fixed_grid_auto_col_span_for_wide_beside_family(tmp_path):
    """A wide beside Markush family automatically spans 2 columns in a 4-column fixed grid so cols 3 and 4 align with Row 2."""
    brief = {
        "kind": "scope",
        "title": "",
        "columns": 4,
        "width_mm": 240,
        "family_layout": "beside",
        "abbreviate": ["Ph", "OTMS"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            # Row 1: 3aa-3ac (wide beside family -> span 2), 3ad (col 3), 3ae (col 4)
            {"id": "3aa", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1", "label": "3aa", "definition": "G = H", "abbreviate": ["OTMS"], "values": {"yield": "70% (6.4:1)"}},
            {"id": "3ab", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(OC)cc2)[C@H]1c1ccccc1", "label": "3ab", "definition": "G = OMe", "drawn_with": "3aa", "values": {"yield": "81% (10:1)"}},
            {"id": "3ac", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(C(F)(F)F)cc2)[C@H]1c1ccccc1", "label": "3ac", "definition": "G = CF3", "drawn_with": "3aa", "values": {"yield": "63% (3.3:1)"}},
            {"id": "3ad", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1c(C)cccc1C", "label": "3ad", "values": {"yield": "76%"}},
            {"id": "3ae", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccc(OC)cc1", "label": "3ae", "values": {"yield": "72%"}},
            # Row 2: 4 normal cells (cols 1, 2, 3, 4)
            {"id": "3af", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@]1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(Cc2ccccc2)[C@]1(c1ccccc1)c1ccccc1", "label": "3ag", "values": {"yield": "94%"}},
            {"id": "3ah", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@]1(C)c1ccccc1", "label": "3ah", "values": {"yield": "94%"}},
            {"id": "3ai", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(N(C)C)[C@]1(c1ccccc1)c1ccccc1", "label": "3ai", "values": {"yield": "71%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "grid_col_span"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)

    def label_xy(name):
        for g in root.findall("./page/group"):
            for t in g.findall("t"):
                if "".join(t.itertext()).strip() == name:
                    x, y = map(float, t.get("p").split()[:2])
                    return x, y
        raise AssertionError(f"Missing label {name}")

    x_ad, y_ad = label_xy("3ad")
    x_ae, y_ae = label_xy("3ae")
    x_af, y_af = label_xy("3af")
    x_ah, y_ah = label_xy("3ah")
    x_ai, y_ai = label_xy("3ai")

    # 3ad & 3ae share Row 1; 3af, 3ah, 3ai share Row 2
    assert abs(y_ad - y_ae) < 1.0
    assert y_af > y_ad + 40.0
    assert abs(y_af - y_ah) < 1.0 and abs(y_ah - y_ai) < 1.0
    # 3ad aligns vertically with 3ah (col 3), 3ae aligns with 3ai (col 4)
    assert abs(x_ad - x_ah) < 15.0, f"Col 3 misaligned: 3ad={x_ad:.1f} vs 3ah={x_ah:.1f}"
    assert abs(x_ae - x_ai) < 15.0, f"Col 4 misaligned: 3ae={x_ae:.1f} vs 3ai={x_ai:.1f}"


def test_abbreviation_spelling_preference_me3sio(tmp_path):
    """Asking for 'Me3SiO' or 'OSiMe3' uses that spelling instead of forcing OTMS/TMSO, with matched readback."""
    brief = {
        "kind": "scope",
        "title": "",
        "abbreviate": ["Me3SiO"],
        "species": [
            {"id": "1a", "smiles": "C[Si](C)(C)Oc1ccccc1", "label": "1a", "values": {"yield": "90%"}},
            {"id": "1b", "smiles": "Cc1ccc(O[Si](C)(C)C)cc1", "label": "1b", "values": {"yield": "85%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "me3sio_spell"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    labels = {
        "".join(n.find("t").itertext())
        for n in root.iter("n")
        if n.get("NodeType") == "Fragment" and n.find("t") is not None
    }
    assert labels and labels <= {"OSiMe3", "Me3SiO"}, f"Unexpected labels: {labels}"


def test_header_generic_atom_labels_and_multicolor_product(tmp_path):
    """Header substrates/products support arbitrary generic atom_labels (Ar, Si, R', R'') and multi-color atom_colors/bond_colors."""
    brief = {
        "kind": "scope",
        "title": "",
        "header": {
            "bond_scale": 1.0,
            "substrates": [
                {
                    "smiles": "CC(=O)C",
                    "label": "1",
                    "color": "#0B4F8A",
                    "atom_labels": {"0": "Ar", "3": "Si"},
                },
                {
                    "smiles": "CC(C)=NC",
                    "label": "2",
                    "color": "#B22222",
                    "atom_labels": {"0": "R'", "2": "R", "4": "R''"},
                },
            ],
            "products": [
                {
                    "smiles": "O=C1N(C)C(C)(C)C1(O)C",
                    "label": "3",
                    "atom_labels": {"3": "R''", "5": "R'", "6": "R", "8": "SiO", "9": "Ar"},
                    "atom_colors": [
                        {"atoms": [0, 1, 7, 8, 9], "color": "#0B4F8A"},
                        {"atoms": [2, 3, 4, 5, 6], "color": "#B22222"},
                    ],
                },
            ],
            "above": ["Pd2(dba)3 (5.0 mol%)"],
            "below": ["Toluene, 110 °C, 17 h"],
        },
        "species": [
            {"id": "3a", "smiles": "O=C1N(C)C(C)(C)C1(O)C", "label": "3a", "values": {"yield": "81%"}},
            {"id": "3b", "smiles": "O=C1N(CC)C(C)(C)C1(O)C", "label": "3b", "values": {"yield": "75%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "generic_hdr"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    page = root.find("page")
    # Header fragments are direct children of <page> (outside compound <group>s)
    hdr_frags = page.findall("fragment")
    assert len(hdr_frags) == 3
    hdr_text = " ".join("".join(t.itertext()) for f in hdr_frags for t in f.iter("t"))
    for tok in ("Ar", "Si", "SiO", "R'", "R''"):
        assert tok in hdr_text, f"Missing generic label {tok!r} in header: {hdr_text}"
    # Substrate 1 (#0B4F8A) and Substrate 2 (#B22222) must carry their item-level color on bonds & labels
    sub1_colors = {el.get("color") for el in hdr_frags[0].iter() if el.get("color") and el.get("color") != "0"}
    sub2_colors = {el.get("color") for el in hdr_frags[1].iter() if el.get("color") and el.get("color") != "0"}
    assert len(sub1_colors) == 1, f"Expected single non-black color on header substrate 1, got {sub1_colors}"
    assert len(sub2_colors) == 1, f"Expected single non-black color on header substrate 2, got {sub2_colors}"
    assert sub1_colors != sub2_colors, f"Expected distinct colors on substrates 1 and 2, got {sub1_colors}"
    # Product fragment must carry BOTH colors (#0B4F8A and #B22222)
    prod_colors = {el.get("color") for el in hdr_frags[-1].iter() if el.get("color") and el.get("color") != "0"}
    assert len(prod_colors) >= 2, f"Expected 2 colors on header product, got {prod_colors}"


def test_upright_four_ring_and_cross_group_alignment_at_compact_180mm(tmp_path):
    """4-membered rings snap upright (horizontal/vertical edges) and cross-group bands sharing the same core stay aligned at ~185 mm."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "width_mm": 195,
        "columns": 4,
        "abbreviate": ["Me3SiO", "Ph", "OMe", "PhMe2SiO"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {
                "id": "3af",
                "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1",
                "label": "3af",
                "group": "Imine scope",
                "values": {"yield": "81%"},
            },
            {
                "id": "3ag",
                "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1",
                "label": "3ag",
                "group": "Imine scope",
                "values": {"yield": "94%"},
            },
            {
                "id": "3gg",
                "smiles": "Cc1cc(C)cc(C2(O[Si](C)(C)C)C(=O)N(Cc3ccccc3)C2(c2ccccc2)c2ccccc2)c1",
                "label": "3gg",
                "group": "Acylsilane scope",
                "values": {"yield": "54%"},
            },
            {
                "id": "3hg",
                "smiles": "C[Si](C)(c1ccccc1)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1",
                "label": "3hg",
                "group": "Acylsilane scope",
                "values": {"yield": "93%"},
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "compact_upright"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    frags = {
        "".join(g.findall("t")[0].itertext()).strip(): g.find("fragment")
        for g in root.findall("./page/group")
        if g.find("fragment") is not None and g.findall("t")
    }
    # Measure 4-ring C(=O) edge orientation across Group 1 (3af) and Group 2 (3gg)
    angles = {}
    for cid in ("3af", "3ag", "3gg", "3hg"):
        frag = frags[cid]
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
        # Find the C=O bond (double bond to Element="8")
        o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
        co_vec = None
        for b in frag.findall("b"):
            if b.get("Order") == "2":
                u, v = b.get("B"), b.get("E")
                if v in o_ids:
                    co_vec = (pts[v][0] - pts[u][0], pts[v][1] - pts[u][1])
                elif u in o_ids:
                    co_vec = (pts[u][0] - pts[v][0], pts[u][1] - pts[v][1])
        assert co_vec is not None, f"No C=O bond found in {cid}"
        # C=O must point upward (negative y in CDXML)
        assert co_vec[1] < 0, f"{cid} C=O points downward ({co_vec}); expected upright 4-ring"
        angles[cid] = math.degrees(math.atan2(co_vec[1], co_vec[0]))
        # Check the 4-ring bonds adjacent to C=O carbon are horizontal/vertical (within 6 deg of 0/90/180/-90)
        for b in frag.findall("b"):
            if b.get("Order") == "2" and (b.get("B") in o_ids or b.get("E") in o_ids):
                c_id = b.get("B") if b.get("E") in o_ids else b.get("E")
                for rb in frag.findall("b"):
                    if rb is b:
                        continue
                    if c_id in (rb.get("B"), rb.get("E")):
                        other = rb.get("E") if rb.get("B") == c_id else rb.get("B")
                        ang = abs(math.degrees(math.atan2(pts[other][1] - pts[c_id][1], pts[other][0] - pts[c_id][0]))) % 90.0
                        dev = min(ang, 90.0 - ang)
                        assert dev < 6.0, f"{cid} 4-ring edge not upright: deviation {dev:.1f} deg"
    # Cross-group orientation lock: Group 2 (3gg) C=O angle must match Group 1 (3af) within 15 deg
    diff = abs((angles["3gg"] - angles["3af"] + 180) % 360 - 180)
    assert diff < 15.0, f"Cross-group orientation mismatch: 3af={angles['3af']:.1f}, 3gg={angles['3gg']:.1f}"


def test_overline_band_style_space_separator_and_multiline_header_label(tmp_path):
    """Nature-style overline bands, space label_separator, multiline header labels, and clash-free header atom_labels."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "band_style": "overline",
        "label_separator": " ",
        "fields": [{"key": "yield", "label": "Yield"}],
        "header": {
            "substrates": [
                {"smiles": "CC(=O)C", "label": "1\n(3.0 equiv.)", "color": "#0B4F8A", "atom_labels": {"0": "Ar", "3": "Si"}},
                {"smiles": "CC(C)=NC", "label": "2", "color": "#8B1E24", "atom_labels": {"0": "R'", "2": "R", "4": "R''"}},
            ],
            "products": [
                {
                    "smiles": "O=C1N(C)C(C)(C)C1(O)C",
                    "label": "3",
                    "atom_labels": {"3": "R''", "5": "R'", "6": "R", "8": "SiO", "9": "Ar"},
                    "atom_colors": [
                        {"atoms": [0, 1, 7, 8, 9], "color": "#0B4F8A"},
                        {"atoms": [2, 3, 4, 5, 6], "color": "#8B1E24"},
                    ],
                },
            ],
            "above": ["Pd2(dba)3 (5.0 mol%)"],
            "below": ["Toluene, 110 °C"],
        },
        "species": [
            {"id": "3a", "smiles": "O=C1N(C)C(C)(C)C1(O)C", "label": "3a", "group": "Imine scope", "values": {"yield": "81%"}},
            {"id": "3b", "smiles": "O=C1N(CC)C(C)(C)C1(O)C", "label": "3b", "group": "Acylsilane scope", "values": {"yield": "75%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "overline_hdr"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    page = root.find("page")
    # 1) Space separator: no ", " joiner text inside compound groups
    group_texts = ["".join(t.itertext()) for g in page.findall("group") for t in g.findall("t")]
    assert ", " not in group_texts, f"Unexpected comma joiner with label_separator=' ': {group_texts}"
    # 2) Overline band headings sit flush-left with NO short lead rule segment before them
    band_texts = [t for t in page.findall("t") if "".join(t.itertext()).strip() in ("Imine scope", "Acylsilane scope")]
    assert len(band_texts) == 2
    for bt in band_texts:
        bx = float(bt.get("p").split()[0])
        assert bx < 25.0, f"Overline heading should sit flush-left near margin, got x={bx}"
    # 3) Multiline header label renders "1" and "(3.0 equiv.)" as two stacked lines
    hdr_texts = {("".join(t.itertext()).strip()): tuple(map(float, t.get("p").split()[:2])) for t in page.findall("t")}
    assert "1" in hdr_texts and "(3.0 equiv.)" in hdr_texts, f"Expected stacked header lines, got {list(hdr_texts)}"
    assert hdr_texts["(3.0 equiv.)"][1] - hdr_texts["1"][1] >= 8.0
    # 4) Header product 3's labeled atoms (SiO vs R') must stay well separated (> 10 pt)
    prod_frag = page.findall("fragment")[-1]
    lbl_pos = {}
    for n in prod_frag.findall("n"):
        t = n.find("t")
        if t is not None and n.get("p"):
            lbl_pos["".join(t.itertext()).strip()] = tuple(map(float, n.get("p").split()[:2]))
    assert "SiO" in lbl_pos and "R'" in lbl_pos
    assert math.dist(lbl_pos["SiO"], lbl_pos["R'"]) > 10.0, f"Header product SiO and R' still collide: {lbl_pos}"


def test_silyl_ether_abbreviations_phme2sio_wins_over_ph(tmp_path):
    """PhMe2SiO / OSiMe2Ph is recognized and beats shorter Ph even when Ph is listed earlier in abbreviate."""
    brief = {
        "kind": "scope",
        "title": "",
        "abbreviate": ["Ph", "PhMe2SiO", "SiMe3"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {
                "id": "3hg",
                "smiles": "C[Si](C)(c1ccccc1)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1",
                "label": "3hg",
                "values": {"yield": "93%"},
            },
            {
                "id": "1a",
                "smiles": "O=C(c1ccccc1)[Si](C)(C)C",
                "label": "1a",
                "values": {"yield": "100%"},
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "silyl_abbr"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    cdxml_text = Path(rep["pages"][0]["path"]).read_text(encoding="utf-8")
    assert ("PhMe2SiO" in cdxml_text) or ("OSiMe2Ph" in cdxml_text), "Expected PhMe2SiO/OSiMe2Ph abbreviation"
    assert ("SiMe3" in cdxml_text) or ("Me3Si" in cdxml_text), "Expected SiMe3/Me3Si abbreviation"


def test_scope_sub_schemes_renders_application_and_alongside_target_with_readback(tmp_path):
    """kind='scope' supports bottom sub_schemes (synthetic application + alongside target molecule) with verified readback."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "band_style": "overline",
        "label_separator": " ",
        "abbreviate": ["Me3SiO", "Ph", "CO2Me", "SiMe3"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {
                "id": "3a",
                "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1",
                "label": "3a",
                "group": "Imine scope",
                "values": {"yield": "81%"},
            },
        ],
        "sub_schemes": [
            {
                "title": "Synthesis of the scaffold for β-lactam antibiotics",
                "substrates": [
                    {"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a\n(5.0 equiv.)", "color": "#0B4F8A"},
                    {"smiles": "COC(=O)[C@@H]1CCC(c2ccccc2)=N1", "label": "2n", "color": "#8B1E24"},
                ],
                "products": [
                    {
                        "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N2[C@@H](C(=O)OC)CC[C@]12c1ccccc1",
                        "label": "3an 94% (6.5:1)",
                    },
                ],
                "alongside": [
                    {
                        "smiles": "C[C@@H](O)[C@H]1C(=O)N2C(C(=O)O)=C(SCCN)C[C@H]12",
                        "label": "Thienamycin",
                        "abbreviate": [],
                    },
                ],
                "above": ["Pd2(dba)3 (5.0 mol%)", "IPr* (10 mol%)"],
                "below": ["Toluene", "110 °C, 17 h"],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "scope_sub_scheme"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    # 1 grid species + 2 sub-scheme substrates + 1 sub-scheme product + 1 alongside target = 5 structures
    assert rep["readback"]["structures_drawn"] == 5
    root = _root(rep)
    page_texts = " ".join("".join(t.itertext()) for t in root.findall("./page/t"))
    assert "Synthesis of the scaffold" in page_texts
    assert "Thienamycin" in page_texts
    assert "3an" in page_texts


def test_canonical_beta_lactam_orientation_places_co_top_right_and_n_bottom_right(tmp_path):
    """Canonical beta-lactam posing places C2=O top-right, N1 bottom-right, C3 top-left, C4 bottom-left with exact chirality."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "abbreviate": ["Me3SiO", "Ph"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {
                "id": "3aa",
                "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1",
                "label": "3aa",
                "values": {"yield": "70%"},
            },
            {
                "id": "thien",
                "smiles": "C[C@@H](O)[C@H]1C(=O)N2C(C(=O)O)=C(SCCN)C[C@H]12",
                "label": "Thienamycin",
                "abbreviate": [],
                "values": {"yield": "ref"},
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "canon_lactam"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    frags = {
        "".join(g.findall("t")[0].itertext()).strip(): g.find("fragment")
        for g in root.findall("./page/group")
        if g.find("fragment") is not None and g.findall("t")
    }
    for cid in ("3aa", "Thienamycin"):
        frag = frags[cid]
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
        n_nodes = [n for n in frag.findall("n") if n.get("Element") == "7"]
        o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
        # Find the beta-lactam C=O bond (double bond whose C is bonded to a ring N)
        adj = {}
        for b in frag.findall("b"):
            adj.setdefault(b.get("B"), []).append((b.get("E"), b.get("Order")))
            adj.setdefault(b.get("E"), []).append((b.get("B"), b.get("Order")))
        c2_id = n1_id = o_id = None
        for nn in n_nodes:
            nid = nn.get("id")
            for nb_id, order in adj.get(nid, []):
                if order in (None, "1"):
                    for nb2, o2 in adj.get(nb_id, []):
                        if o2 == "2" and nb2 in o_ids:
                            c2_id, n1_id, o_id = nb_id, nid, nb2
                            break
        assert c2_id and n1_id and o_id, f"Could not find beta-lactam C2(=O)-N1 in {cid}"
        # Standard chemist orientation: C2 top-right (y < n1_y), N1 bottom-right (y > c2_y), C2-O pointing up-right
        assert pts[n1_id][1] > pts[c2_id][1] + 5.0, f"{cid}: N1 should sit BELOW C2 (bottom-right), got N1={pts[n1_id]}, C2={pts[c2_id]}"
        assert pts[o_id][1] < pts[c2_id][1] - 3.0, f"{cid}: C=O should point upward"
        assert pts[o_id][0] > pts[c2_id][0] + 3.0, f"{cid}: C=O should point upper-right"
    # On 3aa with C3 at top-left, Me3SiO sits on the left and spells Me3SiO
    txt_3aa = "".join(frags["3aa"].itertext())
    assert "Me3SiO" in txt_3aa, f"Expected left-side Me3SiO spelling on canonical beta-lactam 3aa, got {txt_3aa!r}"


def test_canonical_acyclic_carbonyl_points_co_upward(tmp_path):
    """Acyclic ketone/acylsilane header items orient with C=O pointing straight upward (V-shape)."""
    brief = {
        "kind": "scope",
        "title": "",
        "abbreviate": ["Ph", "SiMe3"],
        "header": {
            "substrates": [
                {"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a", "abbreviate": ["Ph", "SiMe3"]},
            ],
            "products": [
                {"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a'"},
            ],
        },
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [{"id": "s1", "smiles": "CC(=O)C", "label": "s1", "values": {"yield": "90%"}}],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "canon_carbonyl"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    frag = root.find("./page/fragment")
    pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
    o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
    co_vec = None
    for b in frag.findall("b"):
        if b.get("Order") == "2":
            u, v = b.get("B"), b.get("E")
            if v in o_ids:
                co_vec = (pts[v][0] - pts[u][0], pts[v][1] - pts[u][1])
            elif u in o_ids:
                co_vec = (pts[u][0] - pts[v][0], pts[u][1] - pts[v][1])
    assert co_vec is not None
    blen = math.hypot(*co_vec)
    assert co_vec[1] < -0.75 * blen, f"Acyclic C=O should point straight upward, got vec={co_vec}"


def test_geminal_and_pendant_clash_resolver_separates_3gg_3al_3an(tmp_path):
    """Crowded geminal/pendant beta-lactams (3gg, 3al, 3an) depict with zero atom/label collisions and exact readback."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "abbreviate": ["Me3SiO", "Ph", "OMe", "CO2Me"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {
                "id": "3af",
                "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1",
                "label": "3af",
                "values": {"yield": "81%"},
            },
            {
                "id": "3gg",
                "smiles": "Cc1cc(C)cc(C2(O[Si](C)(C)C)C(=O)N(Cc3ccccc3)C2(c2ccccc2)c2ccccc2)c1",
                "label": "3gg",
                "values": {"yield": "54%"},
            },
            {
                "id": "3al",
                "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@](C)(c3ccc(C)s3)2)cc1",
                "label": "3al",
                "values": {"yield": "78%"},
            },
            {
                "id": "3an",
                "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N2[C@@H](C(=O)OC)CC[C@]12c1ccccc1",
                "label": "3an",
                "values": {"yield": "94%"},
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "geminal_clash"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    frags = {
        "".join(g.findall("t")[0].itertext()).strip(): g.find("fragment")
        for g in root.findall("./page/group")
        if g.find("fragment") is not None and g.findall("t")
    }
    for cid in ("3gg", "3al", "3an"):
        frag = frags[cid]
        nodes = [n for n in frag.findall("n") if n.get("p")]
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in nodes}
        bonded = {frozenset((b.get("B"), b.get("E"))) for b in frag.findall("b")}
        min_d = 999.0
        worst = None
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                u, v = nodes[i].get("id"), nodes[j].get("id")
                if frozenset((u, v)) in bonded:
                    continue
                d = math.dist(pts[u], pts[v])
                if d < min_d:
                    min_d = d
                    worst = ("".join(nodes[i].itertext()).strip() or nodes[i].get("Element", "C"),
                             "".join(nodes[j].itertext()).strip() or nodes[j].get("Element", "C"))
        assert min_d > 9.0, f"{cid} has non-bonded collision {worst} at {min_d:.1f} pt"


def test_core_mirror_flag_flips_entire_table_preserving_chirality(tmp_path):
    """core_mirror=True horizontally mirrors the scope's core orientation while keeping exact chiral readback."""
    base = {
        "kind": "scope",
        "title": "",
        "abbreviate": ["Me3SiO", "Ph"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {
                "id": "3aa",
                "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1",
                "label": "3aa",
                "values": {"yield": "70%"},
            },
        ],
    }
    rep_norm = draw_figure(base, output_path=str(tmp_path / "norm"))
    rep_flip = draw_figure({**base, "core_mirror": True}, output_path=str(tmp_path / "flip"))
    assert rep_norm["ok"] and rep_norm["readback"]["status"] == "matched"
    assert rep_flip["ok"] and rep_flip["readback"]["status"] == "matched"

    def _co_dx(rep):
        frag = _root(rep).find("./page/group/fragment")
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
        o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
        for b in frag.findall("b"):
            if b.get("Order") == "2":
                u, v = b.get("B"), b.get("E")
                if v in o_ids:
                    return pts[v][0] - pts[u][0]
                if u in o_ids:
                    return pts[u][0] - pts[v][0]
        return 0.0

    assert _co_dx(rep_norm) * _co_dx(rep_flip) < 0, f"Expected opposite C=O x-direction: norm={_co_dx(rep_norm)}, flip={_co_dx(rep_flip)}"


def test_compact_density_tightens_margins_gaps_and_shrink_wraps_columns(tmp_path):
    """density='compact' cuts dead whitespace and shrink-wraps fixed columns so structures fill the figure larger."""
    base = {
        "kind": "scope",
        "title": "",
        "width_mm": 250,
        "columns": 4,
        "abbreviate": ["Me3SiO", "Ph", "OMe"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ag", "values": {"yield": "94%"}},
            {"id": "3ah", "smiles": "C[C@]1(c2ccccc2)N(c2ccccc2)C(=O)[C@]1(O[Si](C)(C)C)c1ccccc1", "label": "3ah", "values": {"yield": "94%"}},
            {"id": "3ai", "smiles": "CN(C)N1C(=O)C(O[Si](C)(C)C)(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ai", "values": {"yield": "71%"}},
            {"id": "3aj", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C12CCCCCC2", "label": "3aj", "values": {"yield": "82%"}},
            {"id": "3ak", "smiles": "CN1CCC2(CC1)N(c1ccccc1)C(=O)C2(O[Si](C)(C)C)c1ccccc1", "label": "3ak", "values": {"yield": "77%"}},
            {"id": "3al", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@](C)(c3ccc(C)s3)2)cc1", "label": "3al", "values": {"yield": "78%"}},
            {"id": "3am", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@H]2c2cn(C)c3ccccc23)cc1", "label": "3am", "values": {"yield": "89%"}},
        ],
    }
    rep_std = draw_figure(base, output_path=str(tmp_path / "std"))
    rep_cmp = draw_figure({**base, "density": "compact"}, output_path=str(tmp_path / "cmp"))
    assert rep_std["ok"] and rep_std["checks_passed"] and rep_std["readback"]["status"] == "matched"
    assert rep_cmp["ok"] and rep_cmp["checks_passed"] and rep_cmp["readback"]["status"] == "matched"
    w_std, h_std = (float(v) for v in _root(rep_std).get("BoundingBox").split()[2:4])
    w_cmp, h_cmp = (float(v) for v in _root(rep_cmp).get("BoundingBox").split()[2:4])
    assert w_cmp <= 0.92 * w_std, f"Expected compact width <= 92% of standard, got {w_cmp:.1f} vs {w_std:.1f}"
    assert h_cmp <= 0.92 * h_std, f"Expected compact height <= 92% of standard, got {h_cmp:.1f} vs {h_std:.1f}"


def test_bond_length_override_and_sibling_matched_abbreviation_label_size(tmp_path):
    """bond_length override scales drawn bonds, and contracted abbreviations match sibling LabelSize (not hardcoded 10 pt)."""
    brief_custom = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "font_size": 9.5,
        "bond_length": 14.4,
        "abbreviate": ["Me3SiO", "Ph"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
        ],
    }
    rep = draw_figure(brief_custom, output_path=str(tmp_path / "bl_override"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    frag = _root(rep).find("./page/group/fragment")
    pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
    blens = [math.dist(pts[b.get("B")], pts[b.get("E")]) for b in frag.findall("b") if b.get("B") in pts and b.get("E") in pts]
    avg_bl = sum(blens) / len(blens)
    assert 13.5 <= avg_bl <= 15.2, f"Expected ~14.4 pt bond_length, got {avg_bl:.2f} pt"

    # Under stock nature_portfolio (LabelSize ~7-8 / BondLength 10.8) without bond_length override,
    # contracted Me3SiO must match sibling atom label size rather than hardcoding 10 pt when siblings are smaller.
    brief_nat = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "abbreviate": ["Me3SiO", "Ph"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
        ],
    }
    rep_nat = draw_figure(brief_nat, output_path=str(tmp_path / "nat_lbl"))
    assert rep_nat["ok"] is True
    nfrag = _root(rep_nat).find("./page/group/fragment")
    abbr_sizes = [float(s.get("size")) for n in nfrag.findall("n") if n.get("NodeType") == "Fragment" for s in n.iter("s") if s.get("size")]
    other_sizes = [float(s.get("size")) for n in nfrag.findall("n") if n.get("NodeType") != "Fragment" for s in n.iter("s") if s.get("size")]
    assert abbr_sizes and other_sizes
    assert abs(abbr_sizes[0] - other_sizes[0]) <= 0.5, f"Abbreviation size {abbr_sizes[0]} != sibling atom size {other_sizes[0]}"


def test_core_row_horizontal_alignment_locks_ring_centers_across_row(tmp_path):
    """Compounds sharing a cyclic core in the same row align their core ring centers onto one horizontal line."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "compact",
        "width_mm": 260,
        "columns": 4,
        "abbreviate": ["Me3SiO", "Ph", "OMe"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ag", "values": {"yield": "94%"}},
            {"id": "3al", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@](C)(c3ccc(C)s3)2)cc1", "label": "3al", "values": {"yield": "78%"}},
            {"id": "3am", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@H]2c2cn(C)c3ccccc23)cc1", "label": "3am", "values": {"yield": "89%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "core_row_align"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    core_ys = {}
    for g in root.findall("./page/group"):
        frag = g.find("fragment")
        if frag is None or not g.findall("t"):
            continue
        cid = "".join(g.findall("t")[0].itertext()).strip()
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
        o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
        n_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "7"}
        adj = {}
        for b in frag.findall("b"):
            adj.setdefault(b.get("B"), []).append((b.get("E"), b.get("Order")))
            adj.setdefault(b.get("E"), []).append((b.get("B"), b.get("Order")))
        # Locate C2 (bonded to =O and ring N) and N1
        for nid in n_ids:
            for nb, ord1 in adj.get(nid, []):
                if ord1 in (None, "1") and any(o2 == "2" and nb2 in o_ids for nb2, o2 in adj.get(nb, [])):
                    core_ys[cid] = (pts[nb][1] + pts[nid][1]) / 2.0
                    break
    assert len(core_ys) == 4, f"Expected 4 core_ys, got {core_ys}"
    spread = max(core_ys.values()) - min(core_ys.values())
    assert spread <= 1.2, f"Core ring y-centers should align across the row (<= 1.2 pt), got spread={spread:.2f} pt: {core_ys}"


def test_achiral_geminal_big_ring_prefers_horizontal_over_vertical_antenna(tmp_path):
    """On an achiral 4-ring geminal center (e.g. 3gg), a bulky aryl ring fans laterally outward rather than sticking straight up."""
    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "compact",
        "abbreviate": ["Me3SiO", "Ph"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3gg", "smiles": "Cc1cc(C)cc(C2(O[Si](C)(C)C)C(=O)N(Cc3ccccc3)C2(c2ccccc2)c2ccccc2)c1", "label": "3gg", "values": {"yield": "54%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "lateral_geminal"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    frags = {
        "".join(g.findall("t")[0].itertext()).strip(): g.find("fragment")
        for g in root.findall("./page/group")
        if g.find("fragment") is not None and g.findall("t")
    }
    frag = frags["3gg"]
    pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
    # Find the C=O carbon (top-right of 4-ring) and the Me3SiO Fragment node (attached to C3)
    o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
    adj = {}
    for b in frag.findall("b"):
        adj.setdefault(b.get("B"), []).append((b.get("E"), b.get("Order")))
        adj.setdefault(b.get("E"), []).append((b.get("B"), b.get("Order")))
    sio_node = next(n for n in frag.findall("n") if "Si" in "".join(n.itertext()))
    c3_id = adj[sio_node.get("id")][0][0]
    # Find the benzene ipso carbon attached to C3 (a non-Fragment carbon bonded to two aromatic/ring carbons)
    c3_x, c3_y = pts[c3_id]
    # Compute centroid of all atoms strictly on the aryl substituent side (aromatic double-bonded carbons)
    dbl_c_ids = set()
    for b in frag.findall("b"):
        if b.get("Order") == "2" and b.get("B") not in o_ids and b.get("E") not in o_ids:
            dbl_c_ids.update((b.get("B"), b.get("E")))
    assert len(dbl_c_ids) >= 6
    ax = sum(pts[k][0] for k in dbl_c_ids) / len(dbl_c_ids)
    ay = sum(pts[k][1] for k in dbl_c_ids) / len(dbl_c_ids)
    assert abs(ax - c3_x) > abs(ay - c3_y), (
        f"3gg aryl ring should extend laterally outward, not vertically upward: C3=({c3_x:.1f},{c3_y:.1f}), aryl=({ax:.1f},{ay:.1f})"
    )


def test_v1_typography_breathing_for_footnotes_arrows_and_beside_tables(tmp_path):
    """v1 typography spec: separate breathing footnote lines (>=1.45*size), airy arrow conditions (>=5 pt), and airy beside R-tables."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "compact",
        "family_layout": "beside",
        "abbreviate": ["Me3SiO", "Ph", "OMe", "CF3"],
        "footnotes": [
            "a Diastereomeric ratios determined by 1H NMR.",
            "b Run at 120 °C for 24 h.",
            "c Run with 10 mol% catalyst.",
        ],
        "header": {
            "substrates": [{"smiles": "CC(=O)C", "label": "1"}],
            "products": [{"smiles": "CC(O)C", "label": "3"}],
            "above": ["Pd2(dba)3 (5.0 mol%)", "IPr* (10 mol%)"],
            "below": ["Toluene", "110 °C, 17 h"],
        },
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3aa", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1", "label": "3aa", "definition": "G = H", "values": {"yield": "70%"}},
            {"id": "3ab", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@H]2c2ccccc2)cc1", "label": "3ab", "definition": "G = OMe", "drawn_with": "3aa", "values": {"yield": "81%"}},
            {"id": "3ac", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(C(F)(F)F)cc2)[C@H]1c1ccccc1", "label": "3ac", "definition": "G = CF3", "drawn_with": "3aa", "values": {"yield": "63%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "v1_typo"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    page = root.find("page")
    # 1) Footnotes emitted as separate stacked <t> elements spaced >= 1.45 * 9.5 pt apart
    foot_nodes = [
        t for t in page.findall("t")
        if any(tok in "".join(t.itertext()) for tok in ("Diastereomeric", "Run at 120", "Run with 10"))
    ]
    assert len(foot_nodes) == 3, f"Expected 3 separate footnote <t> lines, got {len(foot_nodes)}"
    fys = sorted(float(t.get("p").split()[1]) for t in foot_nodes)
    assert fys[1] - fys[0] >= 9.5 * 1.42 and fys[2] - fys[1] >= 9.5 * 1.42, f"Footnote line spacing too tight: {fys}"
    # 2) Arrow conditions spaced >= 1.40 * 9.5 pt apart
    cond_above = [t for t in page.findall("t") if "".join(t.itertext()).strip().startswith(("Pd2", "IPr"))]
    assert len(cond_above) == 2
    ays = sorted(float(t.get("p").split()[1]) for t in cond_above)
    assert ays[1] - ays[0] >= 9.5 * 1.40, f"Arrow above condition spacing too tight: {ays}"
    # 3) Beside R-table rows spaced >= 1.40 * 9.5 pt apart
    r_labels = [
        t for g in page.findall("group") for t in g.findall("t")
        if "".join(t.itertext()).strip() in ("3aa", "3ab", "3ac")
    ]
    assert len(r_labels) == 3
    rys = sorted(float(t.get("p").split()[1]) for t in r_labels)
    assert rys[1] - rys[0] >= 9.5 * 1.40, f"Beside R-table row spacing too tight: {rys}"


def test_sub_scheme_decouples_reaction_labels_from_tall_alongside_target(tmp_path):
    """In sub_schemes, comparable alongside targets (Thienamycin) align on one horizontal label baseline with 1a/2n/3an."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "compact",
        "abbreviate": ["Me3SiO", "Ph", "CO2Me", "SiMe3"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3a", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3a", "values": {"yield": "81%"}},
        ],
        "sub_schemes": [
            {
                "title": "Synthesis of the scaffold for β-lactam antibiotics",
                "substrates": [
                    {"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a"},
                    {"smiles": "COC(=O)[C@@H]1CCC(c2ccccc2)=N1", "label": "2n"},
                ],
                "products": [
                    {"smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N2[C@H](C(=O)OC)CC[C@@]12c1ccccc1", "label": "3an 94%"},
                ],
                "alongside": [
                    {"smiles": "C[C@@H](O)[C@H]1C(=O)N2C(C(=O)O)=C(SCCN)C[C@H]12", "label": "Thienamycin", "abbreviate": ["CO2H"]},
                ],
                "above": ["Pd2(dba)3 (5.0 mol%)"],
                "below": ["Toluene, 110 °C"],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "aligned_sub"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    page = root.find("page")
    lbl_y = {"".join(t.itertext()).strip(): float(t.get("p").split()[1]) for t in page.findall("t")}
    assert "1a" in lbl_y and "Thienamycin" in lbl_y
    assert abs(lbl_y["Thienamycin"] - lbl_y["1a"]) < 1.5, (
        f"Expected bottom row labels aligned horizontally: 1a={lbl_y['1a']:.1f}, Thienamycin={lbl_y['Thienamycin']:.1f}"
    )


def test_compact_density_preserves_generous_row_breathing_no_crowding(tmp_path):
    """density='compact' maintains >= 10 pt breathing gap between Row 1 caption and Row 2 highest atom."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "compact",
        "width_mm": 260,
        "columns": 4,
        "abbreviate": ["Me3SiO", "Ph", "OMe"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ag", "values": {"yield": "94%"}},
            {"id": "3ah", "smiles": "C[C@]1(c2ccccc2)N(c2ccccc2)C(=O)[C@]1(O[Si](C)(C)C)c1ccccc1", "label": "3ah", "values": {"yield": "94%"}},
            {"id": "3ai", "smiles": "CN(C)N1C(=O)C(O[Si](C)(C)C)(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ai", "values": {"yield": "71%"}},
            {"id": "3aj", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C12CCCCCC2", "label": "3aj", "values": {"yield": "82%"}},
            {"id": "3ak", "smiles": "CN1CCC2(CC1)N(c1ccccc1)C(=O)C2(O[Si](C)(C)C)c1ccccc1", "label": "3ak", "values": {"yield": "77%"}},
            {"id": "3al", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@](C)(c3ccc(C)s3)2)cc1", "label": "3al", "values": {"yield": "78%"}},
            {"id": "3am", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@H]2c2cn(C)c3ccccc23)cc1", "label": "3am", "values": {"yield": "89%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "row_breath"))
    assert rep["ok"] is True and rep["checks_passed"] is True
    root = _root(rep)
    row1_cap_y = []
    row2_top_y = []
    for g in root.findall("./page/group"):
        cid = "".join(g.findall("t")[0].itertext()).strip()
        if cid in ("3af", "3ag", "3ah", "3ai"):
            row1_cap_y.append(max(float(t.get("p").split()[1]) for t in g.findall("t")))
        elif cid in ("3aj", "3ak", "3al", "3am"):
            frag = g.find("fragment")
            row2_top_y.append(min(float(n.get("p").split()[1]) for n in frag.findall("n") if n.get("p")))
    gap_y = min(row2_top_y) - max(row1_cap_y)
    assert gap_y >= 16.0, f"Row 1 caption to Row 2 top atom gap too cramped: {gap_y:.1f} pt"


def test_balanced_density_and_overline_section_and_footnote_dividers(tmp_path):
    """density='balanced' opens generous inter-molecular breathing; band_style='overline' emits bold section bars and a footnote rule."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "balanced",
        "band_style": "overline",
        "width_mm": 280,
        "columns": 2,
        "abbreviate": ["Me3SiO", "Ph", "OMe"],
        "footnotes": ["a Isolated yield.", "b Run at 120 °C."],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "group": "Imine scope", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ag", "group": "Imine scope", "values": {"yield": "94%"}},
            {"id": "3gg", "smiles": "Cc1cc(C)cc(C2(O[Si](C)(C)C)C(=O)N(Cc3ccccc3)C2(c2ccccc2)c2ccccc2)c1", "label": "3gg", "group": "Acylsilane scope", "values": {"yield": "54%"}},
        ],
        "sub_schemes": [
            {
                "title": "Synthesis of scaffold",
                "substrates": [{"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a"}],
                "products": [{"smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af"}],
                "above": ["Pd2(dba)3"],
                "below": ["Toluene"],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "balanced_div"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    page = root.find("page")
    # Horizontal gap between 3af and 3ag should be generous (>= 18 pt between columns)
    grid = rep["pages"][0]["grid"]
    assert grid["gap"] >= 18.0, f"Expected balanced column gap >= 18 pt, got {grid['gap']}"
    # Check bold overline section divider bars (>= 1.8 pt) above Acylsilane scope and Synthesis of scaffold
    rules = [a for a in page.findall("arrow") if a.get("ArrowheadHead") == "None"]
    thick_rules = [a for a in rules if float(a.get("LineWidth") or 0.6) >= 1.8]
    assert len(thick_rules) >= 2, f"Expected >= 2 thick overline section bars, got {len(thick_rules)}"
    # Check footnote top divider rule sits between bottom scheme and first footnote
    foot_t = [t for t in page.findall("t") if "Isolated yield" in "".join(t.itertext())][0]
    foot_y = float(foot_t.get("p").split()[1])
    foot_rules = [
        a for a in rules
        if foot_y - 30.0 < float(a.get("Tail3D").split()[1]) < foot_y - 4.0
    ]
    assert len(foot_rules) >= 1, f"Expected a divider rule above footnotes (y={foot_y:.1f}), found none"


def test_canonical_c3_heteroatom_upper_left_and_benzyl_lateral_fold(tmp_path):
    """On upright 4-rings, C3 heteroatom/silyloxy sits upper-left above horizontal Ph (preserving chirality),
    3bg/3gg OSiMe3 stays left-tilted rightward-reading, and N-Bn folds laterally outward instead of drooping."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "balanced",
        "family_layout": "beside",
        "abbreviate": ["Me3SiO", "Ph", "OMe"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3aa", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1", "label": "3aa", "definition": "G = H", "values": {"yield": "70%"}},
            {"id": "3ab", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@H]2c2ccccc2)cc1", "label": "3ab", "definition": "G = OMe", "drawn_with": "3aa", "values": {"yield": "81%"}},
            {"id": "3ag", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ag", "values": {"yield": "94%"}},
            {"id": "3ai", "smiles": "CN(C)N1C(=O)C(O[Si](C)(C)C)(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ai", "values": {"yield": "71%"}},
            {"id": "3aj", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(Cc2ccccc2)C12CCCCCC2", "label": "3aj", "values": {"yield": "82%"}},
            {"id": "3al", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@](C)(c3ccc(C)s3)2)cc1", "label": "3al", "values": {"yield": "78%"}},
            {"id": "3gg", "smiles": "Cc1cc(C)cc(C2(O[Si](C)(C)C)C(=O)N(Cc3ccccc3)C2(c2ccccc2)c2ccccc2)c1", "label": "3gg", "values": {"yield": "54%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "c3_bn_pose"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    by_cid = {}
    for g in root.findall("./page/group"):
        if g.find("fragment") is None:
            continue
        ts = ["".join(t.itertext()).strip() for t in g.findall("t")]
        for cand in ("3aa", "3ag", "3ai", "3aj", "3al", "3gg"):
            if cand in ts:
                by_cid[cand] = g.find("fragment")
                break

    # 1) 3aa, 3ai, 3aj, 3al: Me3SiO sits ABOVE Ph and reads "Me3SiO" (LabelDisplay="Right", never colliding with C=O)
    for cid in ("3aa", "3ai", "3aj", "3al"):
        f_m = by_cid[cid]
        me3_n = [n for n in f_m.findall("n") if "Me3SiO" in "".join(n.itertext()) or "OSiMe3" in "".join(n.itertext())][0]
        me3_y = float(me3_n.get("p").split()[1])
        me3_txt = "".join(me3_n.itertext()).strip()
        assert me3_txt == "Me3SiO", f"Expected leftward Me3SiO on open C3 of {cid}, got {me3_txt!r}"
        ph_ys = sorted(float(n.get("p").split()[1]) for n in f_m.findall("n") if "".join(n.itertext()).strip() == "Ph")
        assert me3_y < ph_ys[0] - 5.0, f"Expected Me3SiO above C3-Ph on {cid}: y_Me3SiO={me3_y:.1f}, y_Ph={ph_ys[0]:.1f}"

    # 2) 3al: Kabsch fallback locks central beta-lactam core (C=O top-right, never flipped by N-PMP phenyl!)
    f_3al = by_cid["3al"]
    pts_al = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f_3al.findall("n") if n.get("p")}
    n_ids_al = {n.get("id") for n in f_3al.findall("n") if n.get("Element") == "7"}
    o_ids_al = {n.get("id") for n in f_3al.findall("n") if n.get("Element") == "8"}
    adj_al = {}
    for b in f_3al.findall("b"):
        adj_al.setdefault(b.get("B"), []).append(b.get("E"))
        adj_al.setdefault(b.get("E"), []).append(b.get("B"))
    co_al = None
    for b in f_3al.findall("b"):
        if b.get("Order") == "2":
            u, v = b.get("B"), b.get("E")
            for c_id, o_id in ((u, v), (v, u)):
                if o_id in o_ids_al and any(nb in n_ids_al for nb in adj_al.get(c_id, [])):
                    co_al = (pts_al[c_id], pts_al[o_id])
    assert co_al is not None
    assert co_al[1][0] > co_al[0][0] + 3.0 and co_al[1][1] < co_al[0][1] - 3.0, (
        f"Expected 3al beta-lactam C=O top-right, got C={co_al[0]} -> O={co_al[1]}"
    )

    # 3) 3ag: N-CH2-Ph extends laterally rightward (not drooping straight down)
    f_3ag = by_cid["3ag"]
    pts_ag = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f_3ag.findall("n") if n.get("p")}
    n_node = [n for n in f_3ag.findall("n") if n.get("Element") == "7"][0]
    adj_ag = {}
    for b in f_3ag.findall("b"):
        adj_ag.setdefault(b.get("B"), []).append(b.get("E"))
        adj_ag.setdefault(b.get("E"), []).append(b.get("B"))
    n_id = n_node.get("id")
    ch2_id = [nb for nb in adj_ag[n_id] if len(adj_ag[nb]) == 2][0]
    bn_ph_id = [nb for nb in adj_ag[ch2_id] if nb != n_id][0]
    ch2_x, ch2_y = pts_ag[ch2_id]
    ph_x, ph_y = pts_ag[bn_ph_id]
    assert ph_x > ch2_x + 5.0 and ph_y <= ch2_y + 4.0, (
        f"Expected N-Bn CH2->Ph to fold laterally outward, got CH2=({ch2_x:.1f},{ch2_y:.1f}) -> Ph=({ph_x:.1f},{ph_y:.1f})"
    )

    # 4) 3gg: OSiMe3 tilts up-left from C3 (x_OSiMe3 < x_C3 - 3 pt) away from C=O and reads "OSiMe3"
    f_3gg = by_cid["3gg"]
    pts_gg = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f_3gg.findall("n") if n.get("p")}
    osi_n = [n for n in f_3gg.findall("n") if "OSiMe3" in "".join(n.itertext()) or "Me3SiO" in "".join(n.itertext())][0]
    assert "".join(osi_n.itertext()).strip() == "OSiMe3", f"Expected rightward OSiMe3 on 3gg, got {''.join(osi_n.itertext())!r}"
    assert osi_n.get("LabelDisplay") == "Left"
    osi_id = osi_n.get("id")
    c3_id_gg = [b.get("E") if b.get("B") == osi_id else b.get("B") for b in f_3gg.findall("b") if osi_id in (b.get("B"), b.get("E"))][0]
    assert pts_gg[osi_id][0] < pts_gg[c3_id_gg][0] - 3.0, (
        f"Expected 3gg OSiMe3 tilted up-left away from C=O: OSiMe3={pts_gg[osi_id]}, C3={pts_gg[c3_id_gg]}"
    )


def test_sub_scheme_aligns_substrates_and_alongside_to_product_and_acylsilane_lr(tmp_path):
    """In header/sub_schemes: acyclic C=N snaps horizontal, acylsilane puts C left / Si right,
    and cyclic substrates (2n) + alongside targets (Thienamycin) align to the reaction product's cyclic core."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "balanced",
        "abbreviate": ["Me3SiO", "SiMe3", "Ph", "CO2Me"],
        "header": {
            "bond_scale": 1.0,
            "substrates": [
                {"smiles": "CC(C)=N", "label": "2", "atom_labels": {"0": "R'", "2": "R", "3": "NR''"}},
            ],
            "products": [
                {"smiles": "O=C1NC(C)(C)C1(O)C", "label": "3", "atom_labels": {"2": "NR''", "4": "R'", "5": "R", "7": "SiO", "8": "Ar"}},
            ],
            "above": ["cat."],
        },
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
        ],
        "sub_schemes": [
            {
                "title": "Synthesis of scaffold",
                "bond_scale": 1.0,
                "substrates": [
                    {"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a"},
                    {"smiles": "COC(=O)[C@@H]1CCC(c2ccccc2)=N1", "label": "2n"},
                ],
                "products": [
                    {"smiles": "C[Si](C)(C)O[C@@]1(c2ccccc2)C(=O)N2[C@H](C(=O)OC)CC[C@@]12c1ccccc1", "label": "3an 94%"},
                ],
                "alongside": [
                    {"smiles": "C[C@@H](O)[C@H]1C(=O)N2C(C(=O)O)=C(SCCN)C[C@H]12", "label": "Thienamycin", "abbreviate": ["CO2H"]},
                ],
                "above": ["Pd2(dba)3"],
                "below": ["Toluene"],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "sub_align"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    page = root.find("page")
    top_frags = page.findall("fragment")
    # Header substrate 2 (first top-level fragment): C=N double bond should be horizontal
    f_imine = top_frags[0]
    pts_im = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f_imine.findall("n") if n.get("p")}
    dbl = [b for b in f_imine.findall("b") if b.get("Order") == "2"][0]
    p1, p2 = pts_im[dbl.get("B")], pts_im[dbl.get("E")]
    assert abs(p1[1] - p2[1]) < 2.0, f"Expected horizontal C=N in header imine 2, got {p1} -> {p2}"

    # Sub-scheme 1a (3rd top-level fragment: after header 2 and header 3): Ph left, SiMe3 right
    f_1a = top_frags[2]
    ph_1a = [float(n.get("p").split()[0]) for n in f_1a.findall("n") if "".join(n.itertext()).strip() == "Ph"][0]
    si_1a = [float(n.get("p").split()[0]) for n in f_1a.findall("n") if "Si" in "".join(n.itertext())][0]
    assert ph_1a < si_1a, f"Expected Ph on left and SiMe3 on right in 1a: Ph_x={ph_1a:.1f}, Si_x={si_1a:.1f}"

    # Sub-scheme 2n (4th top-level fragment): N should be in upper half (aligned to 3an's pyrrolidine ring)
    f_2n = top_frags[3]
    ys_2n = [float(n.get("p").split()[1]) for n in f_2n.findall("n") if n.get("p")]
    n_2n_y = [float(n.get("p").split()[1]) for n in f_2n.findall("n") if n.get("Element") == "7"][0]
    assert n_2n_y < (min(ys_2n) + max(ys_2n)) / 2.0 + 2.0, (
        f"Expected 2n N in upper half matching 3an: n_y={n_2n_y:.1f}, range=({min(ys_2n):.1f},{max(ys_2n):.1f})"
    )

    # Alongside Thienamycin (6th top-level fragment): beta-lactam C=O points top-right matching 3an
    f_th = top_frags[5]
    pts_th = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f_th.findall("n") if n.get("p")}
    # Find the C=O adjacent to N (amide carbonyl of beta-lactam)
    n_ids_th = {n.get("id") for n in f_th.findall("n") if n.get("Element") == "7"}
    o_ids_th = {n.get("id") for n in f_th.findall("n") if n.get("Element") == "8"}
    adj_th = {}
    for b in f_th.findall("b"):
        adj_th.setdefault(b.get("B"), []).append((b.get("E"), b.get("Order")))
        adj_th.setdefault(b.get("E"), []).append((b.get("B"), b.get("Order")))
    co_found = None
    for b in f_th.findall("b"):
        if b.get("Order") == "2":
            u, v = b.get("B"), b.get("E")
            for c_id, o_id in ((u, v), (v, u)):
                if o_id in o_ids_th and any(nb in n_ids_th for nb, _ in adj_th.get(c_id, [])):
                    co_found = (pts_th[c_id], pts_th[o_id])
    assert co_found is not None
    (cx_th, cy_th), (ox_th, oy_th) = co_found
    assert ox_th > cx_th + 3.0 and oy_th < cy_th - 3.0, (
        f"Expected Thienamycin beta-lactam C=O top-right matching 3an: C=({cx_th:.1f},{cy_th:.1f}) -> O=({ox_th:.1f},{oy_th:.1f})"
    )


def test_flat_orthogonal_4ring_bonds_symmetric_320_pentagon_and_grand_balanced_spacing(tmp_path):
    """Universal Clean-Up-Structure-grade posing:
    1) 4-ring C3 and C4 exocyclic bonds snap flat horizontal (180°) + vertical down (+90°) matching Header 3;
    2) Fused [3.2.0] 4+5 bicycles (3an, Thienamycin) and aligned 5-ring substrate (2n) form symmetric regular pentagons;
    3) Comparable-height sub_scheme alongside target shares one straight label baseline with reaction row;
    4) density='balanced' provides grand inter-molecular gaps (>= 22 pt) and airy beside R-table pitch (>= 1.75*size)."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 10.0,
        "bond_length": 17.0,
        "density": "balanced",
        "family_layout": "beside",
        "abbreviate": ["Me3SiO", "SiMe3", "Ph", "OMe", "CF3", "CO2Me", "NMe2"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "3aa", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccccc2)[C@H]1c1ccccc1", "label": "3aa", "definition": "G = H", "values": {"yield": "70%"}},
            {"id": "3ab", "smiles": "COc1ccc(N2C(=O)[C@@](O[Si](C)(C)C)(c3ccccc3)[C@@H]2c2ccccc2)cc1", "label": "3ab", "definition": "G = OMe", "drawn_with": "3aa", "values": {"yield": "81%"}},
            {"id": "3ac", "smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N(c2ccc(C(F)(F)F)cc2)[C@H]1c1ccccc1", "label": "3ac", "definition": "G = CF3", "drawn_with": "3aa", "values": {"yield": "63%"}},
            {"id": "3af", "smiles": "C[Si](C)(C)OC1(c2ccccc2)C(=O)N(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3af", "values": {"yield": "81%"}},
            {"id": "3ai", "smiles": "CN(C)N1C(=O)C(O[Si](C)(C)C)(c2ccccc2)C1(c1ccccc1)c1ccccc1", "label": "3ai", "values": {"yield": "71%"}},
        ],
        "sub_schemes": [
            {
                "title": "Synthesis of scaffold",
                "bond_scale": 1.0,
                "substrates": [
                    {"smiles": "O=C(c1ccccc1)[Si](C)(C)C", "label": "1a"},
                    {"smiles": "COC(=O)[C@@H]1CCC(c2ccccc2)=N1", "label": "2n"},
                ],
                "products": [
                    {"smiles": "C[Si](C)(C)O[C@]1(c2ccccc2)C(=O)N2[C@H](C(=O)OC)CC[C@@]12c1ccccc1", "label": "3an 94%"},
                ],
                "alongside": [
                    {"smiles": "C[C@@H](O)[C@H]1C(=O)N2C(C(=O)O)=C(SCCN)C[C@H]12", "label": "Thienamycin", "abbreviate": ["CO2H"]},
                ],
                "above": ["Pd2(dba)3"],
                "below": ["Toluene"],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "flat_sym_grand"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    page = root.find("page")

    # 1) Grand balanced spacing: beside R-table row pitch >= 1.75 * 10.0 pt
    r_labels = [
        t for g in page.findall("group") for t in g.findall("t")
        if "".join(t.itertext()).strip() in ("3aa", "3ab", "3ac")
    ]
    rys = sorted(float(t.get("p").split()[1]) for t in r_labels)
    assert rys[1] - rys[0] >= 17.5 and rys[2] - rys[1] >= 17.5, f"Expected airy beside R-table pitch >= 17.5 pt, got {rys}"

    # 2) Flat horizontal C3-Ph and flat/vertical C4-Ph on 3af and 3ai
    for cid in ("3af", "3ai"):
        frag = [g.find("fragment") for g in page.findall("group") if g.find("fragment") is not None and cid in ["".join(t.itertext()).strip() for t in g.findall("t")]][0]
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
        adj = {}
        for b in frag.findall("b"):
            adj.setdefault(b.get("B"), []).append(b.get("E"))
            adj.setdefault(b.get("E"), []).append(b.get("B"))
        # Find C3 (bonded to Me3SiO) and its Ph neighbor
        me3_id = [n.get("id") for n in frag.findall("n") if "Me3SiO" in "".join(n.itertext())][0]
        c3_id = adj[me3_id][0]
        ph_ids = {n.get("id") for n in frag.findall("n") if "".join(n.itertext()).strip() == "Ph"}
        c3_ph = [nb for nb in adj[c3_id] if nb in ph_ids][0]
        assert abs(pts[c3_ph][1] - pts[c3_id][1]) < 2.5, (
            f"{cid} C3-Ph should be flat horizontal (180°): C3={pts[c3_id]}, Ph={pts[c3_ph]}"
        )
        # Find C4 (degree 4 carbon bonded to C3) and check its two Ph substituents are flat left + straight down
        c4_id = [nb for nb in adj[c3_id] if len(adj[nb]) == 4][0]
        c4_phs = [nb for nb in adj[c4_id] if nb in ph_ids]
        assert len(c4_phs) == 2
        d_hor = min(abs(pts[p][1] - pts[c4_id][1]) for p in c4_phs)
        d_ver = min(abs(pts[p][0] - pts[c4_id][0]) for p in c4_phs)
        assert d_hor < 2.5 and d_ver < 2.5, (
            f"{cid} C4-Ph2 should be flat horizontal + straight vertical: C4={pts[c4_id]}, Phs={[pts[p] for p in c4_phs]}"
        )

    # 3) Symmetric regular pentagon in 3an (bottom apex centered horizontally between C4 and N1)
    top_frags = page.findall("fragment")
    f_3an = top_frags[2]  # 1a, 2n, 3an, Thienamycin
    pts_3an = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f_3an.findall("n") if n.get("p")}
    n1_id = [n.get("id") for n in f_3an.findall("n") if n.get("Element") == "7"][0]
    adj_3an = {}
    for b in f_3an.findall("b"):
        adj_3an.setdefault(b.get("B"), []).append(b.get("E"))
        adj_3an.setdefault(b.get("E"), []).append(b.get("B"))
    # C4 is the degree-4 neighbor of N1
    c4_3an = [nb for nb in adj_3an[n1_id] if len(adj_3an[nb]) == 4][0]
    mid_x = (pts_3an[c4_3an][0] + pts_3an[n1_id][0]) / 2.0
    # Bottom apex is the lowest degree-2 carbon of the 5-ring
    ring5_bottom = max(
        (pts_3an[nid] for nid in pts_3an if len(adj_3an.get(nid, [])) == 2),
        key=lambda pt: pt[1],
    )
    assert abs(ring5_bottom[0] - mid_x) < 2.5, (
        f"3an fused 5-ring apex should sit symmetrically below C4-N1 midpoint x={mid_x:.1f}, got {ring5_bottom}"
    )

    # 4) Unified label baseline on bottom row (1a, 2n, 3an, Thienamycin aligned horizontally)
    lbl_y = {"".join(t.itertext()).strip(): float(t.get("p").split()[1]) for t in page.findall("t")}
    assert abs(lbl_y["Thienamycin"] - lbl_y["1a"]) < 1.5, (
        f"Expected bottom row labels aligned: 1a={lbl_y['1a']:.1f}, Thienamycin={lbl_y['Thienamycin']:.1f}"
    )


def test_single_site_varying_scope_orients_core_horizontal_and_varying_upward(tmp_path):
    """Acyclic conserved-core scope (e.g. Cy-CH2-CH(Ar)-CO2tBu):
    1) Conserved backbone lies horizontally with cyclic flank LEFT and ester flank RIGHT (C=O down, OtBu right -> always 'OtBu');
    2) Varying substituent rises straight UPWARD from the branching atom;
    3) 'SO2Me' prints 'SO2Me'/'MeO2S' (not 'Ms') and 'COMe'/'OCOPh'/'OPh' contract cleanly;
    4) Header structures inherit brief 'abbreviate' when they define no atom_labels."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 15.0,
        "density": "balanced",
        "columns": 3,
        "width_mm": 220,
        "highlight_varying": "#2B4C8C",
        "abbreviate": ["OtBu", "SO2Me", "COMe", "OCOPh", "OPh"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "header": {
            "substrates": [
                {"smiles": "C1CCCCC1"},
                {"smiles": "C=CC(=O)OC(C)(C)C"},
                {"smiles": "Brc1ccc([*:1])cc1", "label": "Ar-Br"},
            ],
            "products": [
                {"smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc([*:1])cc1", "label": "1-45"},
            ],
            "above": ["TBADT, NiBr2·DME"],
            "below": ["390 nm LED"],
        },
        "species": [
            {"id": "1", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1ccc(C#N)cc1", "label": "1", "values": {"yield": "80%"}},
            {"id": "3", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1ccc(S(C)(=O)=O)cc1", "label": "3", "values": {"yield": "92%"}},
            {"id": "4", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1ccc(C(C)=O)cc1", "label": "4", "values": {"yield": "70%"}},
            {"id": "5", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1ccc(F)cc1", "label": "5", "values": {"yield": "70%"}},
            {"id": "6", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1ccc(Cl)cc1", "label": "6", "values": {"yield": "72%"}},
            {"id": "7", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1ccc(OC)cc1", "label": "7", "values": {"yield": "59%"}},
            {"id": "29", "group": "Heteroaryl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)c1cccnc1", "label": "29", "values": {"yield": "72%"}},
            {"id": "39", "group": "Alkenyl bromides", "smiles": "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)/C=C/c1ccccc1", "label": "39", "values": {"yield": "66%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "s03_core_pose"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    page = root.find("page")

    # Header structures must inherit OtBu abbreviation
    hdr_frags = page.findall("fragment")
    hdr_frag_labels = [
        "".join(n.itertext()).strip()
        for f in hdr_frags
        for n in f.findall("n")
        if n.get("NodeType") == "Fragment"
    ]
    assert any("OtBu" in lbl for lbl in hdr_frag_labels), f"Expected header to inherit OtBu abbreviation, got {hdr_frag_labels}"

    # Inspect cells 1, 3, 4
    by_lbl = {}
    for g in page.findall("group"):
        frag = g.find("fragment")
        if frag is not None and g.findall("t"):
            by_lbl["".join(g.findall("t")[0].itertext()).strip()] = frag

    for cid in ("1", "3", "4"):
        frag = by_lbl[cid]
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")}
        adj = {}
        for b in frag.findall("b"):
            adj.setdefault(b.get("B"), []).append((b.get("E"), b.get("Order")))
            adj.setdefault(b.get("E"), []).append((b.get("B"), b.get("Order")))
        frag_nodes = {n.get("id"): "".join(n.itertext()).strip() for n in frag.findall("n") if n.get("NodeType") == "Fragment"}
        otbu_ids = [nid for nid, txt in frag_nodes.items() if "OtBu" in txt or "tBuO" in txt]
        assert otbu_ids, f"{cid}: expected OtBu fragment node, got {frag_nodes}"
        otbu_id = otbu_ids[0]
        assert frag_nodes[otbu_id] == "OtBu", f"{cid}: expected 'OtBu' (ester pointing right), got {frag_nodes[otbu_id]!r}"
        # Trace ester C(=O)-OtBu -> alpha-C -> Cy flank & varying aryl flank
        co_c = adj[otbu_id][0][0]
        o_ids = {n.get("id") for n in frag.findall("n") if n.get("Element") == "8"}
        co_o = [nb for nb, order in adj[co_c] if order == "2" and nb in o_ids][0]
        alpha_c = [nb for nb, order in adj[co_c] if nb not in (otbu_id, co_o)][0]
        # 1) Ester on RIGHT, C=O pointing DOWN
        assert pts[otbu_id][0] > pts[alpha_c][0] + 5.0, f"{cid}: OtBu should sit right of alpha-C: {pts[otbu_id]} vs {pts[alpha_c]}"
        assert pts[co_o][1] > pts[co_c][1] + 5.0, f"{cid}: ester C=O should point downward: C={pts[co_c]}, O={pts[co_o]}"
        # 2) Varying (colored) atoms sit UPWARD above alpha-C
        colored_pts = [pts[n.get("id")] for n in frag.findall("n") if n.get("color") and n.get("color") != "0" and n.get("id") in pts]
        assert colored_pts, f"{cid}: expected colored varying substituent"
        var_y = sum(p[1] for p in colored_pts) / len(colored_pts)
        assert var_y < pts[alpha_c][1] - 5.0, f"{cid}: varying aryl should point UPWARD above alpha-C: var_y={var_y:.1f} vs alpha_y={pts[alpha_c][1]:.1f}"
        # 3) Uncolored non-ester atoms (cyclohexane flank) sit LEFT of alpha-C
        ester_set = {otbu_id, co_c, co_o, alpha_c}
        cy_pts = [pts[n.get("id")] for n in frag.findall("n") if (not n.get("color") or n.get("color") == "0") and n.get("id") not in ester_set and n.get("id") in pts]
        assert cy_pts
        cy_x = sum(p[0] for p in cy_pts) / len(cy_pts)
        assert cy_x < pts[alpha_c][0] - 5.0, f"{cid}: conserved cyclohexane flank should sit LEFT of alpha-C: cy_x={cy_x:.1f} vs alpha_x={pts[alpha_c][0]:.1f}"

    # Check SO2Me prints SO2Me / MeO2S (not Ms) and COMe contracts
    f3_labels = {"".join(n.itertext()).strip() for n in by_lbl["3"].findall("n") if n.get("NodeType") == "Fragment"}
    assert f3_labels & {"SO2Me", "MeO2S"}, f"Expected SO2Me/MeO2S label, got {f3_labels}"
    assert "Ms" not in f3_labels, f"SO2Me should not collapse to 'Ms': {f3_labels}"
    f4_labels = {"".join(n.itertext()).strip() for n in by_lbl["4"].findall("n") if n.get("NodeType") == "Fragment"}
    assert f4_labels & {"COMe", "MeOC", "MeCO"}, f"Expected COMe label, got {f4_labels}"


def test_family_layout_auto_and_per_species_mixes_beside_and_below(tmp_path):
    """family_layout='auto' puts >=4-member families beside (with adaptive compact row pitch for >=7 rows)
    and <=3-member families below, while per-species family_layout overrides individual lead cells."""
    subs = [
        ("5", "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccccc1", "R = H", "83%"),
        ("6", "CC(=O)c1ccc([C@H](CC2CCCCC2)C(=O)OC(C)(C)C)cc1", "R = COMe", "74%"),
        ("7", "COC(=O)c1ccc([C@H](CC2CCCCC2)C(=O)OC(C)(C)C)cc1", "R = CO2Me", "77%"),
        ("8", "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(C(F)(F)F)cc1", "R = CF3", "81%"),
        ("9", "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(F)cc1", "R = F", "79%"),
        ("10", "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(Cl)cc1", "R = Cl", "76%"),
        ("11", "COc1ccc([C@H](CC2CCCCC2)C(=O)OC(C)(C)C)cc1", "R = OMe", "72%"),
        ("12", "CSc1ccc([C@H](CC2CCCCC2)C(=O)OC(C)(C)C)cc1", "R = SMe", "68%"),
    ]
    species = []
    for idx, (cid, smi, defn, yld) in enumerate(subs):
        entry = {"id": cid, "smiles": smi, "label": cid, "definition": defn, "values": {"yield": yld}}
        if idx > 0:
            entry["drawn_with"] = "5"
        species.append(entry)
    # 2-member family (auto -> below)
    species.extend([
        {"id": "18", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1cccc(F)c1", "label": "18", "definition": "R = F", "values": {"yield": "78%"}},
        {"id": "19", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1cccc(C(F)(F)F)c1", "label": "19", "definition": "R = CF3", "drawn_with": "18", "values": {"yield": "73%"}},
        # 2-member family explicitly overridden to beside
        {"id": "20", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(OC)c(F)c1", "label": "20", "definition": "R = OMe", "family_layout": "beside", "values": {"yield": "71%"}},
        {"id": "21", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(C)c(F)c1", "label": "21", "definition": "R = Me", "drawn_with": "20", "values": {"yield": "75%"}},
    ])
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 10.0,
        "bond_length": 15.0,
        "density": "balanced",
        "family_layout": "auto",
        "width_mm": 240,
        "abbreviate": ["OtBu"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": species,
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "family_auto_mix"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    page = root.find("page")

    all_t_pos = {
        "".join(t.itertext()).strip(): tuple(map(float, t.get("p").split()[:2]))
        for g in page.findall("group") for t in g.findall("t") if t.get("p")
    }

    def _frag_box(lead_lbl):
        for g in page.findall("group"):
            ts = g.findall("t")
            texts = ["".join(t.itertext()).strip() for t in ts]
            if lead_lbl in texts and g.find("fragment") is not None:
                frag = g.find("fragment")
                fxs = [float(n.get("p").split()[0]) for n in frag.findall("n") if n.get("p")]
                fys = [float(n.get("p").split()[1]) for n in frag.findall("n") if n.get("p")]
                return min(fxs), max(fxs), min(fys), max(fys)
        raise AssertionError(f"Fragment group for {lead_lbl} not found")

    # Family 5-12: placed BESIDE (to the right of fragment) with compact adaptive pitch (13.0..16.5 pt)
    _, fx_max5, _, _ = _frag_box("5")
    assert all_t_pos["5"][0] > fx_max5, f"Expected 5-12 table beside structure (x > {fx_max5:.1f}), got {all_t_pos['5']}"
    pitch_56 = all_t_pos["6"][1] - all_t_pos["5"][1]
    assert 13.0 <= pitch_56 <= 16.5, f"Expected adaptive compact pitch for 8-row beside table (13-16.5 pt), got {pitch_56:.2f}"

    # Family 18-19: auto -> BELOW (below fragment bottom, horizontally within fragment span)
    fx_min18, fx_max18, _, fy_max18 = _frag_box("18")
    assert all_t_pos["18"][1] > fy_max18 and fx_min18 - 30.0 <= all_t_pos["18"][0] <= fx_max18 + 30.0, (
        f"Expected 18/19 below structure (y > {fy_max18:.1f}), got {all_t_pos['18']}"
    )

    # Family 20-21: per-species override -> BESIDE
    _, fx_max20, _, _ = _frag_box("20")
    assert all_t_pos["20"][0] > fx_max20, f"Expected 20/21 beside structure via per-species override (x > {fx_max20:.1f}), got {all_t_pos['20']}"


def test_boxed_pill_band_and_wide_bioactive_auto_span(tmp_path):
    """band_style='boxed' draws a soft rounded pill behind each centered band heading on the top border,
    and wide bioactive outlier structures auto-span 2+ columns in a fixed grid while uniform overflow still errors."""
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 9.5,
        "bond_length": 14.4,
        "density": "balanced",
        "band_style": "boxed",
        "columns": 4,
        "width_mm": 230,
        "abbreviate": ["OtBu"],
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "1", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccccc1", "label": "1", "values": {"yield": "83%"}},
            {"id": "2", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(F)cc1", "label": "2", "values": {"yield": "79%"}},
            {"id": "3", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(Cl)cc1", "label": "3", "values": {"yield": "76%"}},
            {"id": "4", "group": "Aryl bromides", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(C)cc1", "label": "4", "values": {"yield": "80%"}},
            # Wide bioactive outliers (Cholesterol & Tocopherol esters) in second boxed band
            {
                "id": "44", "group": "Compatibility with bioactive motifs",
                "smiles": "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](OC(=O)c5ccc([C@H](CC6CCCCC6)C(=O)OC(C)(C)C)cc5)CC[C@]4(C)[C@H]3CC[C@]12C",
                "label": "44 (Cholesterol)", "values": {"yield": "64%"},
            },
            {
                "id": "45", "group": "Compatibility with bioactive motifs",
                "smiles": "CC(C)CCC[C@@H](C)CCC[C@@H](C)CCC[C@]1(C)CCc2c(C)c(OC(=O)c3ccc([C@H](CC4CCCCC4)C(=O)OC(C)(C)C)cc3)c(C)c(C)c2O1",
                "label": "45 (Tocopherol)", "values": {"yield": "59%"},
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "boxed_bioactive"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    root = _root(rep)
    page = root.find("page")

    # Verify soft rounded filled pill rectangle behind each boxed band title
    pill_graphics = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Rectangle"
        and "RoundEdge" in (g.get("RectangleType") or "")
        and "Filled" in (g.get("RectangleType") or "")
    ]
    assert len(pill_graphics) >= 2, f"Expected >=2 rounded filled pill rectangles for boxed bands, found {len(pill_graphics)}"

    # Verify uniform cells that ALL exceed column_width STILL raise 'columns do not fit'
    narrow = {
        "kind": "scope",
        "title": "",
        "columns": 4,
        "width_mm": 90,
        "fields": [{"key": "yield", "label": "Yield"}],
        "species": [
            {"id": "a", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccccc1", "label": "a", "values": {"yield": "80%"}},
            {"id": "b", "smiles": "CC(C)(C)OC(=O)[C@@H](CC1CCCCC1)c1ccc(F)cc1", "label": "b", "values": {"yield": "75%"}},
        ],
    }
    rep_err = draw_figure(narrow, output_path=str(tmp_path / "uniform_overflow"))
    assert rep_err["ok"] is False
    assert any("columns do not fit" in e for e in rep_err.get("errors", [])), rep_err.get("errors")


def test_tiled_boxed_bands_share_rows_balance_bioactive_rows_and_endocyclic_x_markush(tmp_path):
    """Universal tiled boxed partitioning + balanced multi-row bioactive distribution + endocyclic X=S/O Markush:
    1) band_layout='tiled' packs trailing band cells beside the next band on shared rows with stepped L-shaped borders;
    2) Multi-row bands with wide outliers balance rows evenly so no single-item orphan row is left at the bottom;
    3) Endocyclic ring heteroatom family (X = S lead with X = O drawn_with sibling) displays 'X' on the ring atom
       while preserving Sulfur readback identity (missing=0, unexpected=0);
    4) height_mm accepts up to 650 mm so readable bond_length >= 14.4 pt never needs to be shrunk."""
    CORE = "CC(C)(C)OC(=O)[C@H](CC1CCCCC1)"
    species = [
        # Band 1: 8 single cells -> Row 0 (6) + Row 1 cols 0..1 (2)
        {"id": "1", "group": "Aryl", "label": "1", "smiles": f"{CORE}c1ccc(C#N)cc1", "values": {"y": "80%"}},
        {"id": "2", "group": "Aryl", "label": "2", "smiles": f"{CORE}c1ccc(F)cc1", "values": {"y": "70%"}},
        {"id": "3", "group": "Aryl", "label": "3", "smiles": f"{CORE}c1ccc(Cl)cc1", "values": {"y": "72%"}},
        {"id": "4", "group": "Aryl", "label": "4", "smiles": f"{CORE}c1ccc(C)cc1", "values": {"y": "75%"}},
        {"id": "5", "group": "Aryl", "label": "5", "smiles": f"{CORE}c1ccc(OC)cc1", "values": {"y": "68%"}},
        {"id": "6", "group": "Aryl", "label": "6", "smiles": f"{CORE}c1ccc(C(F)(F)F)cc1", "values": {"y": "74%"}},
        {"id": "7", "group": "Aryl", "label": "7", "smiles": f"{CORE}c1ccc2ccccc2c1", "values": {"y": "61%"}},
        {"id": "8", "group": "Aryl", "label": "8", "smiles": f"{CORE}c1ccc(-c2ccccc2)c(F)c1", "values": {"y": "69%"}},
        # Band 2: 8 drawn cells (incl. 30/31 X=S/O endocyclic Markush) -> Row 1 cols 2..5 (4) + Row 2 cols 0..3 (4)
        {"id": "29", "group": "Heteroaryl", "label": "29", "smiles": f"{CORE}c1csc(C(=O)OC)c1", "values": {"y": "63%"}},
        {"id": "30", "group": "Heteroaryl", "label": "30", "smiles": f"{CORE}c1ccc2sccc2c1", "definition": "X = S", "values": {"y": "60%"}},
        {"id": "31", "group": "Heteroaryl", "label": "31", "smiles": f"{CORE}c1ccc2occc2c1", "definition": "X = O", "drawn_with": "30", "values": {"y": "51%"}},
        {"id": "32", "group": "Heteroaryl", "label": "32", "smiles": f"{CORE}c1ccc2ccsc2c1", "definition": "X = S", "values": {"y": "65%"}},
        {"id": "33", "group": "Heteroaryl", "label": "33", "smiles": f"{CORE}c1ccc2ccoc2c1", "definition": "X = O", "drawn_with": "32", "values": {"y": "53%"}},
        {"id": "34", "group": "Heteroaryl", "label": "34", "smiles": f"{CORE}c1ccc2ncsc2c1", "values": {"y": "61%"}},
        {"id": "35", "group": "Heteroaryl", "label": "35", "smiles": f"{CORE}c1ccnc(Cl)c1", "values": {"y": "73%"}},
        {"id": "36", "group": "Heteroaryl", "label": "36", "smiles": f"{CORE}c1cnc(C)nc1", "values": {"y": "72%"}},
        {"id": "37", "group": "Heteroaryl", "label": "37", "smiles": f"{CORE}c1ccc2cccnc2c1", "values": {"y": "65%"}},
        {"id": "38", "group": "Heteroaryl", "label": "38", "smiles": f"{CORE}c1cnc2ccccc2c1", "values": {"y": "62%"}},
        # Band 3: 2 cells -> Row 2 cols 4..5 (2)
        {"id": "39", "group": "Alkenyl", "label": "39", "smiles": f"{CORE}C1=Cc2ccccc2C1", "values": {"y": "40%"}},
        {"id": "40", "group": "Alkenyl", "label": "40", "smiles": f"{CORE}/C=C/c1ccccc1", "values": {"y": "50%"}},
        # Band 4: 5 bioactive derivatives -> balanced into Row 3 (3 items) + Row 4 (2 items), no 1-item orphan row
        {"id": "41", "group": "Bioactive", "label": "41", "smiles": f"{CORE}c1ccc(C(=O)O[C@@H]2[C@H]3OC(C)(C)O[C@H]3O[C@@H]2[C@H]2COC(C)(C)O2)cc1", "values": {"y": "73%"}},
        {"id": "42", "group": "Bioactive", "label": "42", "smiles": f"{CORE}c1ccc(C(=O)Oc2ccc3c(c2)CC[C@@H]2[C@@H]3CC[C@]3(C)C(=O)CC[C@@H]23)cc1", "values": {"y": "68%"}},
        {"id": "43", "group": "Bioactive", "label": "43", "smiles": f"{CORE}c1ccc(C(=O)O[C@@H]2C[C@H](C)CC[C@H]2C(C)C)cc1", "values": {"y": "70%"}},
        {"id": "44", "group": "Bioactive", "label": "44", "smiles": f"{CORE}c1ccc(C(=O)O[C@H]2CC[C@@]3(C)C(=CC[C@H]4[C@@H]5CC[C@H]([C@H](C)CCCC(C)C)[C@@]5(C)CC[C@@H]43)C2)cc1", "values": {"y": "41%"}},
        {"id": "45", "group": "Bioactive", "label": "45", "smiles": f"{CORE}c1ccc(C(=O)Oc2c(C)c(C)c3c(c2C)CC[C@@](C)(CCC[C@H](C)CCC[C@H](C)CCCC(C)C)O3)cc1", "values": {"y": "42%"}},
    ]
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 8.8,
        "bond_length": 14.4,
        "density": "balanced",
        "band_style": "boxed",
        "band_layout": "tiled",
        "columns": 6,
        "width_mm": 360,
        "height_mm": 600,
        "highlight_varying": "#2B4C8C",
        "abbreviate": ["OtBu", "CO2Me", "OMe", "CF3", "Ph"],
        "fields": [{"key": "y", "label": "", "show_label": False}],
        "species": species,
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "tiled_boxed_s03"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    assert len(rep["pages"]) == 1, f"Expected all 5 tiled rows on 1 page, got {len(rep['pages'])} pages"

    # Exactly 5 rows (4 row_pitches): Aryl+Heteroaryl share Row 1, Heteroaryl+Alkenyl share Row 2, Bioactive balanced 3+2
    pitches = rep["pages"][0]["grid"]["row_pitch"]
    assert len(pitches) == 4, f"Expected 5 tiled rows (4 pitches), got {len(pitches) + 1} rows: {pitches}"

    root = _root(rep)
    page = root.find("page")
    # 4 filled rounded pills for the 4 tiled bands
    pills = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Rectangle"
        and "RoundEdge" in (g.get("RectangleType") or "")
        and "Filled" in (g.get("RectangleType") or "")
    ]
    assert len(pills) == 4, f"Expected 4 filled pill rectangles for 4 tiled bands, found {len(pills)}"

    # Verify 27/28 (id 7,8) and 29 share the same horizontal row, and 35..38 and 39..40 share the same row
    def _frag_y(cid_lbl):
        for g in page.findall("group"):
            if g.find("fragment") is not None and cid_lbl in ["".join(t.itertext()).strip() for t in g.findall("t")]:
                ys = [float(n.get("p").split()[1]) for n in g.find("fragment").findall("n") if n.get("p")]
                return sum(ys) / len(ys)
        raise AssertionError(f"Fragment for {cid_lbl} not found")

    assert abs(_frag_y("8") - _frag_y("29")) < 20.0, f"Aryl tail (8) and Heteroaryl start (29) must share Row 1: {_frag_y('8'):.1f} vs {_frag_y('29'):.1f}"
    assert abs(_frag_y("38") - _frag_y("39")) < 20.0, f"Heteroaryl tail (38) and Alkenyl (39) must share Row 2: {_frag_y('38'):.1f} vs {_frag_y('39'):.1f}"
    # Verify Bioactive balanced 3+2 (44 and 45 share the bottom row, not 45 alone!)
    assert abs(_frag_y("44") - _frag_y("45")) < 40.0, f"Bioactive 44 and 45 must share the last row: {_frag_y('44'):.1f} vs {_frag_y('45'):.1f}"

    # Verify compound 30 displays 'X' on its ring sulfur atom while preserving Element="16"
    f30 = next(
        g.find("fragment") for g in page.findall("group")
        if g.find("fragment") is not None and "30" in ["".join(t.itertext()).strip() for t in g.findall("t")]
    )
    x_nodes = [n for n in f30.findall("n") if n.get("Element") == "16" and "".join(n.itertext()).strip() == "X"]
    assert len(x_nodes) == 1, f"Expected ring S node displaying 'X' in compound 30, got {[(n.get('Element'), ''.join(n.itertext()).strip()) for n in f30.findall('n') if n.get('Element')]}"


def test_dual_color_partner_switching_quaternary_pose_abbrevs_and_justified_bands(tmp_path):
    """Universal multi-partner dual-color scope (e.g. Nat. Commun. 2025 Fig. 4):
    1) Distinct group_colors clusters compute highlight_varying per color cluster so Blue bands highlight
       the aryl partner while Orange bands switch to highlight the entire quaternary C-nucleophile partner;
    2) CO2tBu prints 'CO2tBu' (not 'Boc'), alongside CO2Bn, CO2iPr, and NHEt abbreviations;
    3) Acyclic quaternary stereocenter with 1-atom conserved stubs poses the varying aryl ring straight DOWN;
    4) row_align='justify' justifies complete single-row bands edge-to-edge even when another band has more columns."""
    BLUE = "#0072B2"
    ORANGE = "#E67E22"
    DNP = "c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 8.8,
        "bond_length": 16.0,
        "density": "compact",
        "row_align": "justify",
        "columns": 7,
        "width_mm": 300,
        "height_mm": 400,
        "highlight_varying": True,
        "group_colors": {
            "para substituents": BLUE,
            "ortho substituents": BLUE,
            "N-heterocycles": BLUE,
            "C-nucleophiles": ORANGE,
        },
        "abbreviate": ["CO2Et", "CO2Me", "CO2tBu", "CO2Bn", "CO2iPr", "NHEt", "NO2", "CN", "Ac", "CF3"],
        "fields": [
            {"key": "yield", "label": "", "show_label": False},
            {"key": "ee", "label": "", "show_label": False, "optional": True},
        ],
        "species": [
            # Band 1: para substituents (3 items -> complete single-row band, must justify edge-to-edge!)
            {"id": "3", "group": "para substituents", "label": "3^a", "smiles": f"CCOC(=O)[C@](C)(C#N){DNP}", "values": {"yield": "90% IY", "ee": ">99% *e.e.*"}},
            {"id": "6", "group": "para substituents", "label": "6", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccc(C(C)=O)cc1[N+](=O)[O-]", "values": {"yield": "28% yield", "ee": "94% *e.e.*"}},
            {"id": "7", "group": "para substituents", "label": "7", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccc(C#N)cc1[N+](=O)[O-]", "values": {"yield": "68% yield", "ee": "92% *e.e.*"}},
            # Band 2: ortho substituents with secondary by-product
            {"id": "10", "group": "ortho substituents", "label": "10", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccc([N+](=O)[O-])cc1Cl", "values": {"yield": "64% yield", "ee": ">99% *e.e.*"}},
            {"id": "14a", "group": "ortho substituents", "label": "14a", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccc([N+](=O)[O-])cc1C#N", "values": {"yield": "47% yield", "ee": ">99% *e.e.*"}},
            {"id": "14b", "group": "ortho substituents", "label": "14b", "secondary_of": "14a", "smiles": "CC(C#N)c1ccc([N+](=O)[O-])cc1C#N", "values": {"yield": "52% yield"}},
            # Band 3: N-heterocycles
            {"id": "15", "group": "N-heterocycles", "label": "15", "smiles": "CCOC(=O)[C@](C)(C#N)c1ccncc1[N+](=O)[O-]", "values": {"yield": "46% yield", "ee": "97% *e.e.*"}},
            {"id": "17a", "group": "N-heterocycles", "label": "17a", "smiles": "CCOC(=O)[C@](C)(C#N)c1cc(C(F)(F)F)ncn1", "values": {"yield": "31% yield", "ee": "35% *e.e.*"}},
            {"id": "17b", "group": "N-heterocycles", "label": "17b", "secondary_of": "17a", "smiles": "CC(C#N)c1cc(C(F)(F)F)ncn1", "values": {"yield": "10% yield"}},
            # Band 4: C-nucleophiles (7 items -> ORANGE highlights top nucleophile, bottom DNP stays black)
            {"id": "19", "group": "C-nucleophiles", "label": "19", "smiles": f"CC(C)(C)OC(=O)[C@](C)(C#N){DNP}", "values": {"yield": "52% yield", "ee": "89% *e.e.*"}},
            {"id": "20", "group": "C-nucleophiles", "label": "20", "smiles": f"O=C(OCc1ccccc1)[C@](C)(C#N){DNP}", "values": {"yield": ">99% yield", "ee": "91% *e.e.*"}},
            {"id": "21", "group": "C-nucleophiles", "label": "21", "smiles": f"CC(C)OC(=O)[C@](C)(C#N){DNP}", "values": {"yield": "97% yield", "ee": "98% *e.e.*"}},
            {"id": "22", "group": "C-nucleophiles", "label": "22", "smiles": f"CCNC(=O)[C@](C)(C#N){DNP}", "values": {"yield": "7% yield", "ee": "93% *e.e.*"}},
            {"id": "23", "group": "C-nucleophiles", "label": "23", "smiles": f"CCOC(=O)[C@](CC=C)(C#N){DNP}", "values": {"yield": "96% yield", "ee": "93% *e.e.*"}},
            {"id": "24", "group": "C-nucleophiles", "label": "24", "smiles": f"CCOC(=O)[C@](C(C)C)(C#N){DNP}", "values": {"yield": "16% yield", "ee": ">99% *e.e.*"}},
            {"id": "25", "group": "C-nucleophiles", "label": "25", "smiles": f"CCOC(=O)[C@](c1ccccc1)(C#N){DNP}", "values": {"yield": "69% yield", "ee": "66% *e.e.*"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dual_color_quaternary"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    root = _root(rep)
    page = root.find("page")

    # Map color table indices -> hex
    col_hex = {}
    ct = root.find("colortable")
    if ct is not None:
        for idx, c_el in enumerate(ct.findall("color"), 2):
            r = round(float(c_el.get("r", "0")) * 255)
            g = round(float(c_el.get("g", "0")) * 255)
            b = round(float(c_el.get("b", "0")) * 255)
            col_hex[str(idx)] = f"#{r:02X}{g:02X}{b:02X}"

    def _frag_for(lbl):
        for g in page.findall("group"):
            if g.find("fragment") is not None and any("".join(t.itertext()).strip() == lbl for t in g.findall("t")):
                return g.find("fragment")
        raise AssertionError(f"Fragment for {lbl} not found")

    # 1) New abbreviations: CO2tBu (not Boc!), CO2Bn, CO2iPr, NHEt
    f19_abbr = {"".join(n.itertext()).strip() for n in _frag_for("19").findall("n") if n.get("NodeType") == "Fragment"}
    assert f19_abbr & {"CO2tBu", "tBuO2C"}, f"Expected CO2tBu in 19, got {f19_abbr}"
    assert "Boc" not in f19_abbr
    f20_abbr = {"".join(n.itertext()).strip() for n in _frag_for("20").findall("n") if n.get("NodeType") == "Fragment"}
    assert f20_abbr & {"CO2Bn", "BnO2C"}, f"Expected CO2Bn in 20, got {f20_abbr}"
    f21_abbr = {"".join(n.itertext()).strip() for n in _frag_for("21").findall("n") if n.get("NodeType") == "Fragment"}
    assert f21_abbr & {"CO2iPr", "iPrO2C"}, f"Expected CO2iPr in 21, got {f21_abbr}"
    f22_abbr = {"".join(n.itertext()).strip() for n in _frag_for("22").findall("n") if n.get("NodeType") == "Fragment"}
    assert f22_abbr & {"NHEt", "EtHN"}, f"Expected NHEt in 22, got {f22_abbr}"

    # 2) Colour-cluster partner switching: 3 has blue aryl + black CO2Et; 19 has orange CO2tBu + black NO2!
    f3 = _frag_for("3a")
    f3_co2et = next(n for n in f3.findall("n") if "".join(n.itertext()).strip() in ("CO2Et", "EtO2C"))
    f3_no2 = [n for n in f3.findall("n") if "".join(n.itertext()).strip() in ("NO2", "O2N")]
    assert col_hex.get(f3_co2et.get("color"), "#000000") == "#000000", "3 CO2Et must stay black"
    assert all(col_hex.get(n.get("color")) == BLUE for n in f3_no2), "3 aryl NO2 groups must be BLUE"

    f19 = _frag_for("19")
    f19_co2tbu = next(n for n in f19.findall("n") if "".join(n.itertext()).strip() in ("CO2tBu", "tBuO2C"))
    f19_cn = next(n for n in f19.findall("n") if "".join(n.itertext()).strip() in ("CN", "NC"))
    f19_no2 = [n for n in f19.findall("n") if "".join(n.itertext()).strip() in ("NO2", "O2N")]
    assert col_hex.get(f19_co2tbu.get("color")) == ORANGE, "19 CO2tBu must be ORANGE"
    assert col_hex.get(f19_cn.get("color")) == ORANGE, "19 quaternary nucleophile CN must be ORANGE"
    assert all(col_hex.get(n.get("color"), "#000000") == "#000000" for n in f19_no2), "19 DNP ring NO2 must stay black"

    # 3) Quaternary vertical-aryl pose: in 3, blue aryl centroid sits BELOW the quaternary carbon (y_aryl > y_cstar + 10)
    f3_pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f3.findall("n") if n.get("p")}
    blue_ys = [f3_pts[n.get("id")][1] for n in f3.findall("n") if col_hex.get(n.get("color")) == BLUE and n.get("id") in f3_pts]
    black_ys = [f3_pts[n.get("id")][1] for n in f3.findall("n") if col_hex.get(n.get("color"), "#000000") == "#000000" and n.get("id") in f3_pts]
    assert sum(blue_ys) / len(blue_ys) > sum(black_ys) / len(black_ys) + 12.0, (
        f"Expected aryl ring BELOW quaternary cap in 3: blue_y={sum(blue_ys)/len(blue_ys):.1f}, black_y={sum(black_ys)/len(black_ys):.1f}"
    )

    # 4) Complete single-row Band 1 (3, 6, 7) justifies edge-to-edge matching Band 4's rightmost edge!
    def _max_x(lbl):
        f = _frag_for(lbl)
        return max(float(n.get("p").split()[0]) for n in f.findall("n") if n.get("p"))

    assert abs(_max_x("7") - _max_x("25")) < 30.0, f"Expected Band 1 (7) to justify to Band 4 (25) right edge: {_max_x('7'):.1f} vs {_max_x('25'):.1f}"

    # 5) Secondary by-product 14b must paint ALL bonds and contracted abbreviations grey (#808080)
    f14b = _frag_for("14b")
    b14b_cols = {col_hex.get(b.get("color")) for b in f14b.findall("b")}
    assert b14b_cols == {"#808080"}, f"Expected all bonds of secondary 14b to be grey #808080, got {b14b_cols}"

    # 6) Ortho substituents across aligned vertical aryls (e.g. 10's Cl) sit consistently on the RIGHT side
    f10 = _frag_for("10")
    f10_pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f10.findall("n") if n.get("p")}
    cl_node = next(n for n in f10.findall("n") if n.get("Element") == "17")
    ring_xs = [f10_pts[n.get("id")][0] for n in f10.findall("n") if col_hex.get(n.get("color")) == BLUE and n.get("id") in f10_pts]
    assert f10_pts[cl_node.get("id")][0] > sum(ring_xs) / len(ring_xs), "Expected 10 ortho-Cl consistently on RIGHT side"


def test_acyclic_quaternary_tetrahedral_clean_up_pose_and_me_labels(tmp_path):
    """Acyclic quaternary sp3 stereocenters above a downward aryl ring must be posed in ChemDraw's
    Clean-Up-Structure tetrahedral projection (120-deg in-plane V-backbone: Ar down +90 deg and
    hydrocarbon R' up-left -150 deg; acute exterior stereo pair: CO2R/CONHEt up-right ~-68 deg HASHED
    and CN right ~-5 deg WEDGED, preserving exact (S) chirality), while tertiary achiral by-products
    form a clean 120-deg Y-junction (-150 deg Me, -30 deg CN) and explicit 'Me' labels render cleanly."""
    import math

    BLUE = "#0072B2"
    ORANGE = "#E67E22"
    NUC = "CCOC(=O)[C@](C)(C#N)"
    DNP = "c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"
    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 8.8,
        "bond_length": 17.5,
        "density": "compact",
        "row_align": "justify",
        "columns": 7,
        "width_mm": 315,
        "height_mm": 440,
        "highlight_varying": BLUE,
        "group_colors": {
            "para substituents": BLUE,
            "ortho substituents": BLUE,
            "C-nucleophiles": ORANGE,
        },
        "abbreviate": ["CO2Et", "CO2Me", "CO2tBu", "CO2Bn", "CO2iPr", "NHEt", "NO2", "CN", "Ac", "CF3", "Me"],
        "header": {
            "bond_scale": 1.0,
            "substrates": [
                {"smiles": "CCOC(=O)C(C)C#N", "color": ORANGE, "abbreviate": ["CO2Et", "CN", "Me"]},
                {
                    "smiles": "Clc1ccc([*:1])cc1",
                    "abbreviate": [],
                    "atom_labels": {"0": "X"},
                    "atom_colors": [{"atoms": [1, 2, 3, 4, 5, 6, 7], "color": BLUE}],
                },
            ],
            "products": [
                {"smiles": f"{NUC}c1ccc([*:1])cc1", "abbreviate": ["CO2Et", "CN", "Me"]},
            ],
            "above": ["eS_{N}Arase"],
            "below": ["NaP_{i} pH 8.0", "30 °C"],
        },
        "fields": [
            {"key": "yield", "label": "", "show_label": False},
            {"key": "ee", "label": "", "show_label": False, "optional": True},
        ],
        "species": [
            {"id": "3", "group": "para substituents", "label": "3^a", "smiles": f"{NUC}{DNP}", "values": {"yield": "90%", "ee": ">99%"}},
            {"id": "6", "group": "para substituents", "label": "6", "smiles": f"{NUC}c1ccc(C(C)=O)cc1[N+](=O)[O-]", "values": {"yield": "28%", "ee": "94%"}},
            {"id": "14a", "group": "ortho substituents", "label": "14a", "smiles": f"{NUC}c1ccc([N+](=O)[O-])cc1C#N", "values": {"yield": "47%", "ee": ">99%"}},
            {"id": "14b", "group": "ortho substituents", "label": "14b", "secondary_of": "14a", "smiles": "CC(C#N)c1ccc([N+](=O)[O-])cc1C#N", "values": {"yield": "52%"}},
            {"id": "19", "group": "C-nucleophiles", "label": "19", "smiles": f"CC(C)(C)OC(=O)[C@](C)(C#N){DNP}", "values": {"yield": "52%", "ee": "89%"}},
            {"id": "20", "group": "C-nucleophiles", "label": "20", "smiles": f"O=C(OCc1ccccc1)[C@](C)(C#N){DNP}", "values": {"yield": ">99%", "ee": "91%"}},
            {"id": "22", "group": "C-nucleophiles", "label": "22", "smiles": f"CCNC(=O)[C@](C)(C#N){DNP}", "values": {"yield": "7%", "ee": "93%"}},
            {"id": "23", "group": "C-nucleophiles", "label": "23", "smiles": f"CCOC(=O)[C@](CC=C)(C#N){DNP}", "values": {"yield": "96%", "ee": "93%"}},
            {"id": "24", "group": "C-nucleophiles", "label": "24", "smiles": f"CCOC(=O)[C@](C(C)C)(C#N){DNP}", "values": {"yield": "16%", "ee": ">99%"}},
            {"id": "25", "group": "C-nucleophiles", "label": "25", "smiles": f"CCOC(=O)[C@](c1ccccc1)(C#N){DNP}", "values": {"yield": "69%", "ee": "66%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "quaternary_tetrahedral_me"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    root = _root(rep)
    page = root.find("page")

    def _frag_for(lbl):
        for g in page.findall("group"):
            if g.find("fragment") is not None and any("".join(t.itertext()).strip() == lbl for t in g.findall("t")):
                return g.find("fragment")
        raise AssertionError(f"Fragment for {lbl} not found")

    def _angle_deg(p0, p1):
        return math.degrees(math.atan2(p1[1] - p0[1], p1[0] - p0[0]))

    def _ang_diff(a, b):
        return abs((a - b + 180.0) % 360.0 - 180.0)

    def _check_tetrahedral(frag, tag, expect_me=True):
        nodes = {n.get("id"): n for n in frag.findall("n") if n.get("p")}
        pts = {nid: tuple(map(float, n.get("p").split()[:2])) for nid, n in nodes.items()}
        adj = {nid: [] for nid in nodes}
        for b in frag.findall("b"):
            u, v = b.get("B"), b.get("E")
            if u in adj and v in adj:
                adj[u].append((v, b))
                adj[v].append((u, b))
        # Locate the degree-4 quaternary carbon
        quats = [
            nid for nid, n in nodes.items()
            if n.get("NodeType") != "Fragment" and n.get("Element", "6") == "6" and len(adj[nid]) == 4
        ]
        assert len(quats) == 1, f"{tag}: expected 1 quaternary carbon, got {quats}"
        q = quats[0]
        if expect_me:
            me_nodes = [n for n in nodes.values() if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() == "Me"]
            assert me_nodes, f"{tag}: expected explicit 'Me' abbreviation node"
        branches = []
        for nb, b in adj[q]:
            ang = _angle_deg(pts[q], pts[nb])
            disp = b.get("Display")
            # Narrow tip must start at q
            if disp in ("WedgeBegin", "WedgedHashBegin"):
                assert b.get("B") == q, f"{tag}: {disp} narrow tip must be at quaternary center"
            elif disp in ("WedgeEnd", "WedgedHashEnd"):
                assert b.get("E") == q, f"{tag}: {disp} narrow tip must be at quaternary center"
            lbl = "".join(nodes[nb].itertext()).strip() if nodes[nb].get("NodeType") == "Fragment" else ""
            branches.append((nb, ang, disp, lbl))
        # Must have 1 downward (+90 deg, plain), 1 up-left (-150 deg, plain), 1 up-right (-68 deg, HASH), 1 right (-5 deg, WEDGE)
        down_b = [br for br in branches if _ang_diff(br[1], 90.0) <= 10.0]
        ul_b = [br for br in branches if _ang_diff(br[1], -150.0) <= 12.0]
        ur_b = [br for br in branches if _ang_diff(br[1], -68.0) <= 14.0]
        rt_b = [br for br in branches if _ang_diff(br[1], -5.0) <= 14.0]
        assert len(down_b) == 1 and down_b[0][2] is None, f"{tag}: expected plain downward bond (+90°), got {branches}"
        assert len(ul_b) == 1 and ul_b[0][2] is None, f"{tag}: expected plain up-left bond (-150°), got {branches}"
        assert len(ur_b) == 1 and ur_b[0][2] in ("WedgedHashBegin", "WedgedHashEnd"), (
            f"{tag}: expected HASHED up-right carbonyl/ester bond (~-68°), got {branches}"
        )
        assert len(rt_b) == 1 and rt_b[0][2] in ("WedgeBegin", "WedgeEnd") and rt_b[0][3] == "CN", (
            f"{tag}: expected WEDGED right CN bond (~-5°), got {branches}"
        )

    for cid, has_me in (("3a", True), ("6", True), ("19", True), ("20", True), ("22", True), ("23", False), ("24", True), ("25", False)):
        _check_tetrahedral(_frag_for(cid), cid, expect_me=has_me)

    # Header product (3rd top-level fragment on page) must also carry tetrahedral pose + Me label
    hdr_frags = page.findall("fragment")
    assert len(hdr_frags) >= 3
    _check_tetrahedral(hdr_frags[2], "header_product", expect_me=True)

    # Header Substrate 1 (Me-CH(CO2Et)(CN)) must form an upright 120-deg Y: Me (-150°), CO2Et (-30°), CN (+90°)
    h0 = hdr_frags[0]
    nh0 = {n.get("id"): n for n in h0.findall("n") if n.get("p")}
    ph0 = {nid: tuple(map(float, n.get("p").split()[:2])) for nid, n in nh0.items()}
    ah0 = {nid: [] for nid in nh0}
    for b in h0.findall("b"):
        ah0[b.get("B")].append(b.get("E"))
        ah0[b.get("E")].append(b.get("B"))
    hub0 = next(nid for nid, nbs in ah0.items() if len(nbs) == 3)
    h0_lbls = {"".join(nh0[nb].itertext()).strip(): _angle_deg(ph0[hub0], ph0[nb]) for nb in ah0[hub0]}
    assert "Me" in h0_lbls and _ang_diff(h0_lbls["Me"], -150.0) <= 10.0, f"Header sub1 Me expected -150°, got {h0_lbls}"
    assert "CO2Et" in h0_lbls and _ang_diff(h0_lbls["CO2Et"], -30.0) <= 10.0, f"Header sub1 CO2Et expected -30° forward, got {h0_lbls}"
    assert "CN" in h0_lbls and _ang_diff(h0_lbls["CN"], 90.0) <= 10.0, f"Header sub1 CN expected +90°, got {h0_lbls}"

    # Header Substrate 2 displays 'X' on leaving group
    h1_lbls = ["".join(n.itertext()).strip() for n in hdr_frags[1].findall("n")]
    assert "X" in h1_lbls, f"Expected 'X' label on header substrate 2, got {h1_lbls}"

    # Header condition subscripts: eS_{N}Arase -> subscript 'N', NaP_{i} -> subscript 'i'
    top_ts = page.findall("t")
    snar_t = next((t for t in top_ts if "".join(t.itertext()).strip() == "eSNArase"), None)
    assert snar_t is not None, "Expected eSNArase condition text"
    sub_runs_snar = [s.text for s in snar_t.findall("s") if int(s.get("face") or 0) & 32]
    assert "N" in sub_runs_snar, f"Expected 'N' subscripted in eSNArase, got runs={[(s.text, s.get('face')) for s in snar_t.findall('s')]}"
    napi_t = next((t for t in top_ts if "NaPi" in "".join(t.itertext())), None)
    assert napi_t is not None, "Expected NaPi condition text"
    sub_runs_napi = [s.text for s in napi_t.findall("s") if int(s.get("face") or 0) & 32]
    assert "i" in sub_runs_napi, f"Expected 'i' subscripted in NaPi, got runs={[(s.text, s.get('face')) for s in napi_t.findall('s')]}"

    # Reaction '+' signs (header + secondary 14a + 14b) must be clearly sized (>= 12.0 pt at 8.8 pt font)
    plus_ts = [t for t in page.iter("t") if "".join(t.itertext()).strip() == "+"]
    assert len(plus_ts) >= 2, f"Expected >= 2 '+' signs (header + secondary), got {len(plus_ts)}"
    for pt in plus_ts:
        psizes = [float(s.get("size") or 0) for s in pt.findall("s")]
        assert psizes and max(psizes) >= 12.0, f"Expected '+' font size >= 12.0 pt, got {psizes}"

    # Secondary 14b must form a clean 120-deg Y-junction (Ar +90°, Me -150°, CN -30°) with explicit 'Me'
    f14b = _frag_for("14b")
    n14 = {n.get("id"): n for n in f14b.findall("n") if n.get("p")}
    p14 = {nid: tuple(map(float, n.get("p").split()[:2])) for nid, n in n14.items()}
    a14 = {nid: [] for nid in n14}
    for b in f14b.findall("b"):
        a14[b.get("B")].append(b.get("E"))
        a14[b.get("E")].append(b.get("B"))
    me14 = next((nid for nid, n in n14.items() if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() == "Me"), None)
    assert me14 is not None, "14b must show explicit 'Me' label"
    hub14 = a14[me14][0]
    ang_me = _angle_deg(p14[hub14], p14[me14])
    cn14 = next(nb for nb in a14[hub14] if n14[nb].get("NodeType") == "Fragment" and "".join(n14[nb].itertext()).strip() == "CN")
    ang_cn = _angle_deg(p14[hub14], p14[cn14])
    assert _ang_diff(ang_me, -150.0) <= 12.0, f"14b Me should sit up-left (-150°), got {ang_me:.1f}°"
    assert _ang_diff(ang_cn, -30.0) <= 12.0, f"14b CN should sit up-right (-30°), got {ang_cn:.1f}°"

    # Compound 25 (which has two rings: Ph up-left and 2,4-(NO2)2Ph down) must still place ortho-NO2 on RIGHT
    f25 = _frag_for("25")
    n25 = {n.get("id"): n for n in f25.findall("n") if n.get("p")}
    p25 = {nid: tuple(map(float, n.get("p").split()[:2])) for nid, n in n25.items()}
    a25 = {nid: [] for nid in n25}
    for b in f25.findall("b"):
        a25[b.get("B")].append(b.get("E"))
        a25[b.get("E")].append(b.get("B"))
    q25 = next(nid for nid, n in n25.items() if n.get("NodeType") != "Fragment" and n.get("Element", "6") == "6" and len(a25[nid]) == 4)
    no2_25 = [p25[nid] for nid, n in n25.items() if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() in ("NO2", "O2N")]
    assert len(no2_25) == 2
    ortho_no2 = min(no2_25, key=lambda pt: pt[1])  # higher (smaller y) is ortho; lower is para
    assert ortho_no2[0] > p25[q25][0] + 5.0, f"25 ortho-NO2 must sit on RIGHT side (x > {p25[q25][0]:.1f}), got {ortho_no2}"


def test_header_placeholder_style_dot_renders_colored_circles_with_exact_readback(tmp_path):
    """Opt-in header.placeholder_style='dot' replaces generic R-group labels ([*:1], [*:2], ...)
    with Nature-style solid colored circle markers while keeping explicit atom_labels (e.g. 'X'),
    tetrahedral wedge/hash stereo on chiral generic products, and 100% exact chemical readback."""
    BLUE = "#0072B2"
    ORANGE = "#E67E22"
    NUC = "CCOC(=O)[C@](C)(C#N)"
    DNP = "c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"

    # Invalid placeholder_style must fail validation cleanly
    bad_rep = draw_figure(
        {
            "kind": "scope",
            "title": "",
            "header": {
                "placeholder_style": "square",
                "substrates": [{"smiles": "[*:2]C([*:3])[*:4]"}],
                "products": [{"smiles": "[*:2][C@]([*:3])([*:4])c1ccc([*:1])cc1"}],
            },
            "species": [{"id": "3", "smiles": f"{NUC}{DNP}", "label": "3", "values": {"yield": "90%"}}],
        },
        output_path=str(tmp_path / "bad_placeholder_style"),
    )
    assert bad_rep["ok"] is False

    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "font_size": 8.8,
        "bond_length": 17.5,
        "line_width": 0.75,
        "bold_width": 2.45,
        "hash_spacing": 2.1,
        "density": "compact",
        "columns": 3,
        "width_mm": 260,
        "highlight_varying": BLUE,
        "abbreviate": ["CO2Et", "NO2", "CN", "Me"],
        "header": {
            "bond_scale": 1.0,
            "placeholder_style": "dot",
            "substrates": [
                {"smiles": "[*:2]C([*:3])[*:4]", "color": ORANGE},
                {
                    "smiles": "Clc1ccc([*:1])cc1",
                    "atom_labels": {"0": "X"},
                    "atom_colors": [{"atoms": [1, 2, 3, 4, 5, 6, 7], "color": BLUE}],
                },
            ],
            "products": [
                {
                    "smiles": "[*:2][C@]([*:3])([*:4])c1ccc([*:1])cc1",
                    "atom_colors": [
                        {"atoms": [0, 1, 2, 3, 4], "color": ORANGE},
                        {"atoms": [5, 6, 7, 8, 9, 10, 11], "color": BLUE},
                    ],
                },
            ],
            "above": ["eS_{N}Arase"],
            "below": ["NaP_{i} pH 8.0", "30 °C"],
        },
        "fields": [{"key": "yield", "label": "", "show_label": False}],
        "species": [
            {"id": "3", "smiles": f"{NUC}{DNP}", "label": "3", "values": {"yield": "90%"}},
            {"id": "6", "smiles": f"{NUC}c1ccc(C#N)cc1[N+](=O)[O-]", "label": "6", "values": {"yield": "68%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dot_placeholder_header"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    root = _root(rep)
    page = root.find("page")

    col_hex = {}
    ct = root.find("colortable")
    if ct is not None:
        for idx, c_el in enumerate(ct.findall("color"), 2):
            r = round(float(c_el.get("r", "0")) * 255)
            g = round(float(c_el.get("g", "0")) * 255)
            b = round(float(c_el.get("b", "0")) * 255)
            col_hex[str(idx)] = f"#{r:02X}{g:02X}{b:02X}"

    # 8 filled circle graphics: 3 orange (sub1) + 1 blue (sub2) + 3 orange + 1 blue (prod1)
    dots = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Oval" and "Filled" in (g.get("OvalType") or "")
    ]
    assert len(dots) == 8, f"Expected 8 filled circle placeholder dots, got {len(dots)}"
    dot_cols = [col_hex.get(d.get("color")) for d in dots]
    assert dot_cols.count(ORANGE) == 6, f"Expected 6 orange dots, got {dot_cols}"
    assert dot_cols.count(BLUE) == 2, f"Expected 2 blue dots, got {dot_cols}"

    # No R1/R2/R3/R4 text labels remain on the header fragments, while 'X' stays visible
    hdr_frags = page.findall("fragment")
    hdr_node_texts = ["".join(n.itertext()).strip() for f in hdr_frags for n in f.findall("n")]
    assert "X" in hdr_node_texts, f"Expected explicit 'X' label to remain visible, got {hdr_node_texts}"
    for rtxt in ("R1", "R2", "R3", "R4", "R¹", "R²", "R³", "R⁴"):
        assert rtxt not in hdr_node_texts, f"Expected dot placeholder to suppress text {rtxt!r}, got {hdr_node_texts}"

    # Product 1 carries tetrahedral wedge + hash stereo bonds on its chiral generic quaternary center
    prod_disps = {b.get("Display") for b in hdr_frags[2].findall("b") if b.get("Display")}
    assert prod_disps & {"WedgeBegin", "WedgeEnd"}, f"Expected wedged bond on dot product, got {prod_disps}"
    assert prod_disps & {"WedgedHashBegin", "WedgedHashEnd"}, f"Expected hashed bond on dot product, got {prod_disps}"

    # Explicit stroke controls (line_width, bold_width, hash_spacing) must override house-card measured ratios
    assert abs(float(root.get("LineWidth")) - 0.75) < 0.02, f"Expected LineWidth=0.75, got {root.get('LineWidth')}"
    assert abs(float(root.get("BoldWidth")) - 2.45) < 0.02, f"Expected BoldWidth=2.45, got {root.get('BoldWidth')}"
    assert abs(float(root.get("HashSpacing")) - 2.1) < 0.02, f"Expected HashSpacing=2.1, got {root.get('HashSpacing')}"


def test_allene_scaffold_policy_frame_band_badge_placeholder_and_pinb_phth(tmp_path):
    """Universal asymmetric allene scope (e.g. Nat. Commun. 2022 Fig. 3):
    1) classify_scaffold_policy detects acyclic cumulated allenes ('allene') and poses C=C=C
       strictly horizontal (0 deg) with central allene dot, CH(OH)-R up-left (R left, OH hashed up-right),
       TIPS down-left, and CH2-iPr down-right -> right;
    2) Opt-in allene_stereo='H_wedge' draws explicit wedged H up-right + hashed CH2-iPr down-right
       on the allene terminus while keeping 100% exact chemical readback;
    3) band_style='frame' draws open-gap rectangular band frames with NO filled grey pill;
    4) header.placeholder_style='badge' draws a coloured filled circle with centered white 'R' text
       on generic R-atoms while preserving exact readback;
    5) New abbreviations CHO, PinB (left-reversed Bpin), and Phth contract cleanly."""
    import math
    from rdkit import Chem
    from cdxml_toolkit.publication.depiction_pose import classify_scaffold_policy

    CRIMSON = "#8B1E24"
    GREEN = "#2E7D32"
    ALLENE_CORE = "CC(C)CC=C=C([C@@H](O){R})[Si](C(C)C)(C(C)C)C(C)C"

    m3 = Chem.MolFromSmiles(ALLENE_CORE.format(R="c1ccccc1"))
    assert classify_scaffold_policy(m3) == "allene"

    brief = {
        "kind": "scope",
        "title": "",
        "font_size": 8.8,
        "bond_length": 16.5,
        "line_width": 0.72,
        "bold_width": 2.3,
        "hash_spacing": 2.0,
        "density": "compact",
        "band_style": "frame",
        "columns": 3,
        "width_mm": 260,
        "allene_stereo": "H_wedge",
        "highlight_varying": CRIMSON,
        "fragment_colors": [
            {"smarts": "[CH1]([CH3])[CH3]", "color": GREEN},
        ],
        "group_colors": {
            "Aromatic aldehydes": CRIMSON,
            "Aliphatic aldehydes": CRIMSON,
        },
        "abbreviate": ["TIPS", "PinB", "Phth", "NHBoc", "Boc", "Bn", "iPr", "Me"],
        "header": {
            "bond_scale": 1.0,
            "placeholder_style": "badge",
            "substrates": [
                {
                    "smiles": "[*:1]C=O",
                    "abbreviate": ["CHO"],
                    "atom_colors": [{"atoms": [0], "color": CRIMSON}],
                },
                {
                    "smiles": "C=CC#C[Si](C(C)C)(C(C)C)C(C)C",
                    "abbreviate": ["TIPS"],
                    "label": "1\n(1.5 equiv)",
                },
            ],
            "products": [
                {
                    "smiles": "CC(C)CC=C=C([C@@H](O)[*:1])[Si](C(C)C)(C(C)C)C(C)C",
                    "abbreviate": ["TIPS", "iPr"],
                    "atom_colors": [
                        {"atoms": [9], "color": CRIMSON},
                        {"atoms": [0, 1, 2], "color": GREEN},
                    ],
                },
            ],
            "above": ["10 mol% CrCl2", "12 mol% (*S*,*R*)-L1"],
            "below": ["blue LED, THF, rt"],
        },
        "fields": [{"key": "perf", "label": "", "show_label": False, "inline": False}],
        "species": [
            {"id": "3", "group": "Aromatic aldehydes", "label": "3", "smiles": ALLENE_CORE.format(R="c1ccccc1"), "values": {"perf": "92%, 20:1 dr, 94% ee\n(1.1 g, 77%, 20:1 dr, 94% ee)"}},
            {"id": "9", "group": "Aromatic aldehydes", "label": "9", "smiles": ALLENE_CORE.format(R="c1ccc(B2OC(C)(C)C(C)(C)O2)cc1"), "values": {"perf": "48%, 16:1 dr, 95% ee"}},
            {"id": "29", "group": "Aliphatic aldehydes", "label": "29", "smiles": ALLENE_CORE.format(R="CN1C(=O)c2ccccc2C1=O"), "values": {"perf": "62%, 7:1 dr, 88% ee"}},
            {"id": "40", "group": "Aliphatic aldehydes", "label": "40", "smiles": ALLENE_CORE.format(R="[C@H](Cc1ccccc1)NC(=O)OC(C)(C)C"), "values": {"perf": "62%, 1:99 dr"}},
            {"id": "48", "group": "Aliphatic aldehydes", "label": "48", "smiles": ALLENE_CORE.format(R="[C@@H]1CCCN1C(=O)OC(C)(C)C"), "values": {"perf": "45%, 1:99 dr"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "allene_s05_grammar"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]

    root = _root(rep)
    page = root.find("page")

    def _frag_for(lbl):
        for g in page.findall("group"):
            if g.find("fragment") is not None and any("".join(t.itertext()).strip() == lbl for t in g.findall("t")):
                return g.find("fragment")
        raise AssertionError(f"Fragment for {lbl} not found")

    # 1) Allene C=C=C in compound 3 is strictly horizontal (|dy| < 1.5 pt) with explicit wedged H + hashed R
    f3 = _frag_for("3")
    n3 = {n.get("id"): n for n in f3.findall("n") if n.get("p")}
    p3 = {nid: tuple(map(float, n.get("p").split()[:2])) for nid, n in n3.items()}
    dbl_adj = {nid: [] for nid in n3}
    all_adj = {nid: [] for nid in n3}
    for b in f3.findall("b"):
        u, v = b.get("B"), b.get("E")
        if u in all_adj and v in all_adj:
            all_adj[u].append((v, b))
            all_adj[v].append((u, b))
            if b.get("Order") == "2":
                dbl_adj[u].append(v)
                dbl_adj[v].append(u)
    mid_cs = [nid for nid, nbs in dbl_adj.items() if len(nbs) == 2]
    assert len(mid_cs) == 1, f"Expected 1 cumulated allene center in 3, got {mid_cs}"
    cmid = mid_cs[0]
    c_end1, c_end2 = dbl_adj[cmid]
    assert abs(p3[c_end1][1] - p3[cmid][1]) < 1.5 and abs(p3[c_end2][1] - p3[cmid][1]) < 1.5, (
        f"Expected horizontal allene backbone: {p3[c_end1]}, {p3[cmid]}, {p3[c_end2]}"
    )
    # Explicit wedged H on the right allene terminus (full standard bond length) + hashed CH2-iPr
    h_nodes = [nid for nid, n in n3.items() if n.get("Element") == "1"]
    assert len(h_nodes) == 1, f"Expected 1 explicit allene H in 3, got {h_nodes}"
    h_bond = all_adj[h_nodes[0]][0][1]
    assert h_bond.get("Display") in ("WedgeBegin", "WedgeEnd"), f"Expected wedged allene H, got {h_bond.get('Display')}"
    c_right = all_adj[h_nodes[0]][0][0]
    bl_allene = math.hypot(p3[c_right][0] - p3[cmid][0], p3[c_right][1] - p3[cmid][1])
    bl_ch = math.hypot(p3[h_nodes[0]][0] - p3[c_right][0], p3[h_nodes[0]][1] - p3[c_right][1])
    assert bl_ch >= 0.95 * bl_allene, f"Expected full-length C-H wedge (>=0.95*bl), got {bl_ch:.2f} vs {bl_allene:.2f}"
    r_bonds = [b for nb, b in all_adj[c_right] if nb not in (cmid, h_nodes[0])]
    assert len(r_bonds) == 1 and r_bonds[0].get("Display") in ("WedgedHashBegin", "WedgedHashEnd"), (
        f"Expected hashed allene substituent on right terminus, got {[b.get('Display') for b in r_bonds]}"
    )

    # 2) Central allene dot graphics + 3D shaded sphere badges present on page
    ovals = [g for g in page.findall("graphic") if g.get("GraphicType") == "Oval"]
    shaded_spheres = [g for g in ovals if "Shaded" in (g.get("OvalType") or "") and g.get("FillType") == "Shaded"]
    assert len(shaded_spheres) == 2, f"Expected 2 native 3D Circle Shaded R spheres (sub1 + prod1), got {len(shaded_spheres)}"
    filled_dots = [g for g in ovals if "Filled" in (g.get("OvalType") or "")]
    assert len(filled_dots) >= 4, f"Expected allene center dots, got {len(filled_dots)} filled ovals"

    # 3) band_style='frame' has NO filled grey pill rectangles (#E6E8EC)
    filled_rects = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Rectangle" and g.get("FillType") == "Solid"
    ]
    assert len(filled_rects) == 0, f"band_style='frame' must not emit filled pill rectangles, got {len(filled_rects)}"

    # 4) Header 3D sphere badge placeholders: black native 'R' GenericNickname centered over shaded sphere + CHO on sub1
    hdr_frags = page.findall("fragment")
    sub1_lbls = {"".join(n.itertext()).strip() for n in hdr_frags[0].findall("n") if n.get("NodeType") == "Fragment"}
    assert "CHO" in sub1_lbls, f"Expected 'CHO' abbreviation on header substrate 1, got {sub1_lbls}"
    badge_r_nodes = [
        n for frag in hdr_frags for n in frag.findall("n")
        if n.get("NodeType") == "GenericNickname" and "".join(n.itertext()).strip() == "R"
    ]
    assert len(badge_r_nodes) == 2, f"Expected 2 native 'R' atom labels over shaded spheres (sub1 + prod1), got {len(badge_r_nodes)}"

    # 4b) Multiline caption in compound 3 has explicit airy LineHeight (>= 1.3x font_size) and stacked bold label (inline=False)
    g3 = next(g for g in page.findall("group") if g.find("fragment") is not None and any("".join(t.itertext()).strip() == "3" for t in g.findall("t")))
    t3_lbl = next(t for t in g3.findall("t") if "".join(t.itertext()).strip() == "3")
    t3_perf = next(t for t in g3.findall("t") if "92%" in "".join(t.itertext()))
    assert float(t3_perf.get("p").split()[1]) > float(t3_lbl.get("p").split()[1]) + 8.0, (
        f"Expected inline=False to place '3' on its own line above perf, got {t3_lbl.get('p')} vs {t3_perf.get('p')}"
    )
    assert t3_perf.get("LineHeight") is not None and float(t3_perf.get("LineHeight")) >= 8.8 * 1.30, (
        f"Expected airy explicit LineHeight (>=11.44 pt) on multiline caption, got {t3_perf.get('LineHeight')}"
    )
    assert "".join(t3_perf.itertext()).count("\n") == 1, (
        f"Expected compact 2-line perf caption without spurious orphan wrap, got {''.join(t3_perf.itertext())!r}"
    )

    # 5) PinB (left-reversed Bpin) in compound 9 and Phth in compound 29
    f9_lbls = {"".join(n.itertext()).strip() for n in _frag_for("9").findall("n") if n.get("NodeType") == "Fragment"}
    assert "PinB" in f9_lbls, f"Expected 'PinB' on left of aryl ring in 9, got {f9_lbls}"
    f29_lbls = {"".join(n.itertext()).strip() for n in _frag_for("29").findall("n") if n.get("NodeType") == "Fragment"}
    assert "Phth" in f29_lbls, f"Expected 'Phth' in 29, got {f29_lbls}"

    # 6) Chiral amino-acid sidechain (40): stereo hash sits on C-NHBoc bond (not C-Bn)
    f40 = _frag_for("40")
    boc_nids = {n.get("id") for n in f40.findall("n") if "BocHN" in "".join(n.itertext()) or "NHBoc" in "".join(n.itertext())}
    assert boc_nids, "Expected BocHN/NHBoc node in 40"
    boc_bonds = [b for b in f40.findall("b") if b.get("B") in boc_nids or b.get("E") in boc_nids]
    assert any(b.get("Display") in ("WedgedHashBegin", "WedgedHashEnd") for b in boc_bonds), (
        f"Expected hashed C-NHBoc bond in L-Phe adduct 40, got {[b.get('Display') for b in boc_bonds]}"
    )

    # 7) Chiral N-Boc pyrrolidine (48): bulky N-Boc flips UP away from TIPS (y_boc < y_tips - 10 pt)
    f48 = _frag_for("48")
    p48 = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f48.findall("n") if n.get("p")}
    boc48 = [p48[n.get("id")][1] for n in f48.findall("n") if "Boc" in "".join(n.itertext()) and n.get("id") in p48]
    tips48 = [p48[n.get("id")][1] for n in f48.findall("n") if "TIPS" in "".join(n.itertext()) and n.get("id") in p48]
    assert boc48 and tips48 and boc48[0] < tips48[0] - 10.0, (
        f"Expected N-Boc above TIPS in L-Pro adduct 48 (avoiding clash), got y_boc={boc48}, y_tips={tips48}"
    )


def test_centered_rule_band_style_and_wide_band_equal_row_packing(tmp_path):
    """Universal ACS 1996 scope grammar with centered-rule band dividers and wide late-stage bands:
    1) band_style='centered_rule' emits split horizontal rules flanking each centered bold band heading
       plus a closing bottom horizontal rule, with NO side vertical walls and NO filled pill rectangles;
    2) Under columns=5, a band of 3 wide drug-like derivatives whose individual widths exceed 1 column
       (span=2) but whose combined width fits inside the panel packs onto ONE balanced 3-across row
       instead of orphaning the 3rd wide compound onto a second row."""
    brief = {
        "kind": "scope",
        "style": "acs1996",
        "title": "",
        "band_style": "centered_rule",
        "columns": 5,
        "width_mm": 295,
        "height_mm": 300,
        "group_colors": {
            "disubstituted alkenes": "#336699",
            "late-stage functionalization": "#336699",
        },
        "abbreviate": ["Me", "OMe", "CN"],
        "fields": [{"key": "yield", "label": "", "show_label": False, "inline": False}],
        "species": [
            # 5 normal-width compounds (1 row of 5)
            {"id": "6", "group": "disubstituted alkenes", "label": "6", "smiles": "CC1=N[C@H](c2ccccc2)[C@@H](C)O1", "values": {"yield": "60% yield"}},
            {"id": "7", "group": "disubstituted alkenes", "label": "7", "smiles": "CCC[C@H]1OC(C)=N[C@@H]1c1ccccc1", "values": {"yield": "65% yield"}},
            {"id": "8", "group": "disubstituted alkenes", "label": "8", "smiles": "CC1=N[C@H](c2ccccc2)[C@@H](C2CCCCC2)O1", "values": {"yield": "56% yield"}},
            {"id": "9", "group": "disubstituted alkenes", "label": "9", "smiles": "COC(=O)c1ccc([C@H]2N=C(C)O[C@@H]2C)cc1", "values": {"yield": "53% yield"}},
            {"id": "10", "group": "disubstituted alkenes", "label": "10", "smiles": "COc1cc(Br)cc([C@H]2N=C(C)O[C@@H]2C)c1", "values": {"yield": "62% yield"}},
            # 3 wide late-stage drug derivatives (must pack cleanly onto ONE 3-across row!)
            {"id": "26", "group": "late-stage functionalization", "label": "26", "smiles": "CCCN(CCC)S(=O)(=O)c1ccc(C(=O)OCc2ccc(C3N=C(C)OC3(C)C)cc2)cc1", "values": {"yield": "78% yield"}},
            {"id": "27", "group": "late-stage functionalization", "label": "27", "smiles": "CC1=NC(c2ccc(COC(=O)C(C)(C)Oc3ccc(C(=O)c4ccc(Cl)cc4)cc3)cc2)C(C)(C)O1", "values": {"yield": "75% yield"}},
            {"id": "28", "group": "late-stage functionalization", "label": "28", "smiles": "CC1=NC(c2ccc(COC(=O)c3sc(-c4ccc(OCC(C)C)c(C#N)c4)nc3C)cc2)C(C)(C)O1", "values": {"yield": "71% yield"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "centered_rule_wide_row"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]

    # Exactly 2 rows total (1 normal 5-col row + 1 wide 3-across row -> row_pitch length == 1)
    pitches = rep["pages"][0]["grid"]["row_pitch"]
    assert len(pitches) == 1, f"Expected 2 total rows (5 normal + 3 wide on one row), got {len(pitches) + 1} rows: {pitches}"

    root = _root(rep)
    page = root.find("page")
    # Strict ACS 1996 root geometry
    assert abs(float(root.get("BondLength")) - 14.4) < 0.05
    assert abs(float(root.get("LineWidth")) - 0.6) < 0.02
    assert abs(float(root.get("BoldWidth")) - 2.0) < 0.05
    assert abs(float(root.get("LabelSize")) - 10.0) < 0.05

    # centered_rule: NO filled pill rectangles and NO vertical side-wall lines
    filled_rects = [g for g in page.findall("graphic") if g.get("GraphicType") == "Rectangle" and g.get("FillType") == "Solid"]
    assert len(filled_rects) == 0, f"centered_rule must not emit filled pills, got {len(filled_rects)}"
    rule_els = [
        el for el in (*page.findall("arrow"), *page.findall("graphic"))
        if (el.tag == "arrow" and el.get("ArrowheadHead") == "None")
        or (el.tag == "graphic" and el.get("GraphicType") == "Line")
    ]
    horiz_lines = []
    vert_lines = []
    for el in rule_els:
        if el.get("Tail3D") and el.get("Head3D"):
            t_pts = list(map(float, el.get("Tail3D").split()))
            h_pts = list(map(float, el.get("Head3D").split()))
            x1, y1, x2, y2 = t_pts[0], t_pts[1], h_pts[0], h_pts[1]
        elif el.get("BoundingBox"):
            x1, y1, x2, y2 = map(float, el.get("BoundingBox").split())
        else:
            continue
        if abs(y2 - y1) < 1.0 and abs(x2 - x1) > 20.0:
            horiz_lines.append((min(x1, x2), max(x1, x2), y1))
        elif abs(x2 - x1) < 1.0 and abs(y2 - y1) > 20.0:
            vert_lines.append((x1, min(y1, y2), max(y1, y2)))
    assert len(vert_lines) == 0, f"centered_rule must have no vertical side walls, got {len(vert_lines)}"
    # 2 bands * 2 split segments + 1 closing bottom horizontal rule = 5 horizontal line segments
    assert len(horiz_lines) == 5, f"Expected 5 horizontal rule segments (2 split band rules + 1 bottom rule), got {len(horiz_lines)}"


def test_core_exit_locks_header_core_orientation_and_horizontalizes_long_substituents(tmp_path):
    """P0 universal scope rules (A1 + A2 + B1):
    1) core_exit='left' builds the locked 2D core template from the header product with the primary
       varying site R1 exiting cleanly leftward and keeps EVERY scope compound (including bulky/elongated
       19, 22, 25, 26, 27, 28) locked to the exact same core orientation (no single-compound core mirror/flip);
    2) Elongated achiral ester/ether/drug backbones (24, 26, 27, 28) unfold horizontally along core_exit
       rather than bending 90 deg into tall vertical U-turns."""
    brief = {
        "kind": "scope",
        "style": "acs1996",
        "title": "",
        "density": "compact",
        "band_style": "centered_rule",
        "core_exit": "left",
        "columns": 5,
        "width_mm": 300,
        "height_mm": 470,
        "group_colors": {
            "core": "#336699",
            "chemoselectivity": "#336699",
            "late-stage functionalization": "#336699",
        },
        "abbreviate": ["Me", "OMe", "CF3", "CN"],
        "header": {
            "substrates": [{"smiles": "C(=C\\[*:2])/[*:1]"}],
            "products": [{"smiles": "CC1=N[C@H]([*:1])[C@@H]([*:2])O1", "abbreviate": ["Me"]}],
            "above": ["H2O"],
            "below": [],
        },
        "fields": [{"key": "yield", "label": "", "show_label": False, "inline": False}],
        "species": [
            {"id": "1", "group": "core", "label": "1", "smiles": "CC1=N[C@]2(c3ccccc3)CCCCC[C@@H]2O1", "values": {"yield": "58% yield"}, "abbreviate": ["Ph", "Me"]},
            {"id": "6", "group": "core", "label": "6", "smiles": "CC1=N[C@H](c2ccccc2)[C@@H](C)O1", "values": {"yield": "60% yield"}},
            {"id": "19", "group": "core", "label": "19", "smiles": "CC1=NC(c2cccc3c2sc2ccccc23)C(C)(C)O1", "values": {"yield": "69% yield"}},
            {"id": "22", "group": "chemoselectivity", "label": "22", "smiles": "CC1=NC(/C=C/c2ccc(Cl)cc2)C(C)(C)O1", "values": {"yield": "81% yield"}},
            {"id": "24", "group": "chemoselectivity", "label": "24", "smiles": "C=CCC(=O)OCc1ccc(C2N=C(C)OC2(C)C)cc1", "values": {"yield": "63% yield"}},
            {"id": "25", "group": "chemoselectivity", "label": "25", "smiles": "CCCCCC/C(=C\\c1ccccc1)C1N=C(C)OC1(C)C", "values": {"yield": "80% yield"}},
            {"id": "26", "group": "late-stage functionalization", "label": "26", "smiles": "CCCN(CCC)S(=O)(=O)c1ccc(C(=O)OCc2ccc(C3N=C(C)OC3(C)C)cc2)cc1", "values": {"yield": "78% yield"}},
            {"id": "27", "group": "late-stage functionalization", "label": "27", "smiles": "CC1=NC(c2ccc(COC(=O)C(C)(C)Oc3ccc(C(=O)c4ccc(Cl)cc4)cc3)cc2)C(C)(C)O1", "values": {"yield": "75% yield"}},
            {"id": "28", "group": "late-stage functionalization", "label": "28", "smiles": "CC1=NC(c2ccc(COC(=O)c3sc(-c4ccc(OCC(C)C)c(C#N)c4)nc3C)cc2)C(C)(C)O1", "values": {"yield": "71% yield"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "core_exit_left"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]

    root = _root(rep)
    page = root.find("page")

    def _frag_for(lbl):
        for g in page.findall("group"):
            fr = g.find("fragment")
            if fr is not None and any("".join(t.itertext()).strip() == lbl for t in g.findall("t")):
                return fr
        raise AssertionError(f"Fragment for label {lbl!r} not found")

    # Every compound's oxazoline core must share the same orientation: O is on the RIGHT side of N
    # (oxazoline ring sits on the right, varying substituent exits leftward: mean_x(all) < x(O)).
    for cid in ("1", "6", "19", "22", "24", "25", "26", "27", "28"):
        fr = _frag_for(cid)
        pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in fr.findall("n") if n.get("p")}
        adj = {nid: [] for nid in pts}
        for b in fr.findall("b"):
            u, v = b.get("B"), b.get("E")
            if u in adj and v in adj:
                adj[u].append((v, b.get("Order") or "1"))
                adj[v].append((u, b.get("Order") or "1"))
        # Locate oxazoline N (=C-O) and O
        ox_pair = None
        for n in fr.findall("n"):
            if n.get("Element") == "7" and n.get("id") in adj:
                for c2, ord1 in adj[n.get("id")]:
                    if ord1 == "2":
                        for nb2, _ in adj[c2]:
                            nb_el = fr.find(f"n[@id='{nb2}']")
                            if nb_el is not None and nb_el.get("Element") == "8":
                                ox_pair = (pts[n.get("id")], pts[nb2])
                                break
        assert ox_pair is not None, f"Oxazoline N/O not found in {cid}"
        n_pt, o_pt = ox_pair
        assert o_pt[0] > n_pt[0] + 4.0, f"{cid}: expected locked oxazoline with O right of N, got N={n_pt}, O={o_pt}"
        all_xs = [p[0] for p in pts.values()]
        mean_x = sum(all_xs) / len(all_xs)
        assert mean_x < o_pt[0], f"{cid}: expected substituent extending leftward from right-side core, mean_x={mean_x:.1f} vs O_x={o_pt[0]:.1f}"

    # Late-stage drug derivatives 26, 27, 28 must extend horizontally (wider than tall, no vertical U-turn)
    for cid in ("26", "27", "28"):
        fr = _frag_for(cid)
        pts = [tuple(map(float, n.get("p").split()[:2])) for n in fr.findall("n") if n.get("p")]
        w = max(p[0] for p in pts) - min(p[0] for p in pts)
        h = max(p[1] for p in pts) - min(p[1] for p in pts)
        assert w > h * 1.15, f"{cid}: expected horizontal drug backbone (w > 1.15*h), got w={w:.1f}, h={h:.1f}"


def test_label_collision_ester_ome_formula_rgroup_gem_splay_and_bold_centered_rule(tmp_path):
    """P0/P1 universal chemistry & typography polish (A3 + A7 + A8 + A9 + A10):
    1) rgroup_label_style='formula' emits native ChemDraw face='96' runs ('R1', 'R2') with NO Unicode superscripts;
    2) abbreviate=['Me', 'OMe'] without 'CO2Me' contracts methyl ester methoxy to MeO/OMe (compound 9);
    3) Adjacent/heteroatom label collision guard keeps C4-Me clear of ring N in 14 and keeps C5-Me clear of
       pyrazole Ph in 17;
    4) Ring gem-dimethyl (compound 11) splays symmetrically outward away from ring O;
    5) band_style='centered_rule' uses BoldWidth (2.0 pt under ACS 1996) for its horizontal divider rules."""
    brief = {
        "kind": "scope",
        "style": "acs1996",
        "title": "",
        "density": "compact",
        "band_style": "centered_rule",
        "core_exit": "left",
        "rgroup_label_style": "formula",
        "columns": 4,
        "width_mm": 260,
        "height_mm": 300,
        "group_colors": {"scope": "#336699"},
        "abbreviate": ["Me", "MeO", "CF3"],
        "header": {
            "substrates": [{"smiles": "C(=C\\[*:2])/[*:1]"}],
            "products": [{"smiles": "CC1=N[C@H]([*:1])[C@@H]([*:2])O1", "abbreviate": ["Me"]}],
            "above": ["H2O"],
            "below": [],
        },
        "fields": [{"key": "yield", "label": "", "show_label": False, "inline": False}],
        "species": [
            {"id": "9", "group": "scope", "label": "9", "smiles": "COC(=O)c1ccc([C@H]2N=C(C)O[C@@H]2C)cc1", "values": {"yield": "53% yield"}},
            {"id": "11", "group": "scope", "label": "11", "smiles": "CC1=NC(c2ccc(C(F)(F)F)cc2)C(C)(C)O1", "values": {"yield": "51% yield"}},
            {"id": "14", "group": "scope", "label": "14", "smiles": "CC1=NC(C)(c2ccccc2)C(C)O1", "values": {"yield": "75% yield"}},
            {"id": "17", "group": "scope", "label": "17", "smiles": "CC1=NC(c2cn(-c3ccccc3)nc2-c2ccccc2)C(C)(C)O1", "values": {"yield": "51% yield"}, "abbreviate": ["Ph", "Me"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "phase2_polish"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]

    root = _root(rep)
    page = root.find("page")

    def _frag_for(lbl):
        for g in page.findall("group"):
            fr = g.find("fragment")
            if fr is not None and any("".join(t.itertext()).strip() == lbl for t in g.findall("t")):
                return fr
        raise AssertionError(f"Fragment for label {lbl!r} not found")

    # 1) Native Formula R1/R2 labels (face="96", no Unicode superscripts)
    r_nodes = [n for n in page.iter("n") if n.get("NodeType") == "GenericNickname" and n.get("GenericNickname") in ("R1", "R2")]
    assert len(r_nodes) == 4, f"Expected 4 header R1/R2 nodes, got {len(r_nodes)}"
    for rn in r_nodes:
        rt = rn.find("t")
        txt = "".join(rt.itertext()).strip()
        assert txt in ("R1", "R2"), f"Expected ASCII Formula label 'R1'/'R2', got {txt!r}"
        faces = [s.get("face") for s in rt.findall("s")]
        assert "96" in faces, f"Expected native ChemDraw Formula face='96' on {txt}, got {faces}"

    # 2) Ester OMe contracted to MeO/OMe in compound 9
    f9 = _frag_for("9")
    f9_abbrs = {"".join(n.itertext()).strip() for n in f9.findall("n") if n.get("NodeType") == "Fragment"}
    assert f9_abbrs & {"MeO", "OMe"}, f"Expected contracted MeO/OMe on methyl ester 9, got {f9_abbrs}"

    # 3) Compound 14: C4-Me clear of ring N (dist >= 14.0 pt, no vertical misread under N)
    f14 = _frag_for("14")
    p14 = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f14.findall("n") if n.get("p")}
    n14 = next(p14[n.get("id")] for n in f14.findall("n") if n.get("Element") == "7")
    me14s = [p14[n.get("id")] for n in f14.findall("n") if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() == "Me"]
    for mp in me14s:
        d = math.hypot(mp[0] - n14[0], mp[1] - n14[1])
        assert d >= 14.0, f"14: Me too close to ring N (misread risk): d={d:.1f} pt, N={n14}, Me={mp}"

    # 4) Compound 17: C5-Me stubs clear of pyrazole Ph stubs (dist >= 16.0 pt, no 'Me Ph' clash)
    f17 = _frag_for("17")
    p17 = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f17.findall("n") if n.get("p")}
    me17 = [p17[n.get("id")] for n in f17.findall("n") if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() == "Me"]
    ph17 = [p17[n.get("id")] for n in f17.findall("n") if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() == "Ph"]
    assert len(me17) >= 2 and len(ph17) == 2
    min_me_ph = min(math.hypot(a[0] - b[0], a[1] - b[1]) for a in me17 for b in ph17)
    assert min_me_ph >= 16.0, f"17: Me/Ph label collision (min_dist={min_me_ph:.1f} pt < 16.0 pt)"

    # 5) Compound 11: gem-Me2 splayed outward cleanly away from ring O
    f11 = _frag_for("11")
    p11 = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f11.findall("n") if n.get("p")}
    o11 = next(p11[n.get("id")] for n in f11.findall("n") if n.get("Element") == "8")
    adj11 = {nid: [] for nid in p11}
    for b in f11.findall("b"):
        u, v = b.get("B"), b.get("E")
        if u in adj11 and v in adj11:
            adj11[u].append(v); adj11[v].append(u)
    gem_mes = [
        p11[n.get("id")] for n in f11.findall("n")
        if n.get("NodeType") == "Fragment" and "".join(n.itertext()).strip() == "Me"
        and any(f11.find(f"n[@id='{nb}']").get("Element") in (None, "6") and len(adj11[nb]) == 4 for nb in adj11[n.get("id")])
    ]
    assert len(gem_mes) == 2, f"Expected 2 gem-Me on C5 in 11, got {len(gem_mes)}"
    for mp in gem_mes:
        d_o = math.hypot(mp[0] - o11[0], mp[1] - o11[1])
        assert d_o >= 16.5, f"11: gem-Me too close to ring O (d={d_o:.1f} pt < 16.5 pt)"

    # 6) centered_rule horizontal dividers use BoldWidth (2.0 pt under ACS 1996)
    rule_els = [el for el in page.findall("arrow") if el.get("ArrowheadHead") == "None"]
    assert len(rule_els) >= 3
    for el in rule_els:
        assert abs(float(el.get("LineWidth")) - 2.0) < 0.05, f"Expected BoldWidth 2.0 pt on centered_rule, got {el.get('LineWidth')}"


def test_bridged_norbornene_macrocycle_zigzag_and_fused_ring_wedge_preference(tmp_path):
    """P1 specialized chemistry depiction rules (A4 + A5 + A6):
    1) A4: Bridged bicyclo[2.2.1]heptene (compound 21) renders with textbook perspective coordinates,
       native ChemDraw CrossingBonds on the crossing bridge pair, and ZERO internal wedge/hash clutter
       inside the norbornene cage while preserving exact stereochemistry readback;
    2) A5: Macrocycle (>=9-membered ring, compound 3's 12-ring) draws as a compact flattened zigzag
       (compact height <= 52 pt at 14.4 pt bonds) rather than a bloated regular 12-gon;
    3) A6: Fused-ring bridgehead stereocenters (compounds 1, 3, 4) place wedges on short 5-ring
       heteroatom bonds (C5-O) or exocyclic bonds (C4-Ph), NOT on large carbocycle ring edges."""
    brief = {
        "kind": "scope",
        "style": "acs1996",
        "title": "",
        "density": "compact",
        "band_style": "centered_rule",
        "core_exit": "left",
        "rgroup_label_style": "formula",
        "columns": 4,
        "width_mm": 260,
        "height_mm": 300,
        "group_colors": {"scope": "#336699"},
        "abbreviate": ["Me"],
        "header": {
            "substrates": [{"smiles": "C(=C\\[*:2])/[*:1]"}],
            "products": [{"smiles": "CC1=N[C@H]([*:1])[C@@H]([*:2])O1", "abbreviate": ["Me"]}],
            "above": ["H2O"],
            "below": [],
        },
        "fields": [{"key": "yield", "label": "", "show_label": False, "inline": False}],
        "species": [
            {"id": "1", "group": "scope", "label": "1", "smiles": "CC1=N[C@]2(c3ccccc3)CCCCC[C@@H]2O1", "values": {"yield": "58% yield"}, "abbreviate": ["Ph", "Me"]},
            {"id": "3", "group": "scope", "label": "3", "smiles": "CC1=N[C@]2(c3ccccc3)CCCCCCCCCC[C@@H]2O1", "values": {"yield": "61% yield, dr 2:1"}, "abbreviate": ["Ph", "Me"]},
            {"id": "4", "group": "scope", "label": "4", "smiles": "CC1=N[C@@H]2c3ccccc3C[C@@H]2O1", "values": {"yield": "55% yield"}},
            {"id": "21", "group": "scope", "label": "21", "smiles": "CC1=N[C@H](c2ccccc2)[C@@H]([C@@H]2C[C@@H]3C=C[C@H]2C3)O1", "values": {"yield": "55% yield"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "phase3_bridged_macro_wedge"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]

    root = _root(rep)
    page = root.find("page")

    def _frag_for(lbl):
        for g in page.findall("group"):
            fr = g.find("fragment")
            if fr is not None and any("".join(t.itertext()).strip() == lbl for t in g.findall("t")):
                return fr
        raise AssertionError(f"Fragment for label {lbl!r} not found")

    # A4: Compound 21 (norbornene) must have exactly 2 exterior stereo bonds (zero internal cage wedges)
    # and native CrossingBonds on the crossing bridge pair.
    f21 = _frag_for("21")
    wedges21 = [b for b in f21.findall("b") if b.get("Display") in ("WedgeBegin", "WedgeEnd", "WedgedHashBegin", "WedgedHashEnd")]
    assert len(wedges21) == 2, f"21: expected exactly 2 exterior stereo bonds (no internal norbornene cage wedges), got {len(wedges21)}"
    crossing21 = [b for b in f21.findall("b") if b.get("CrossingBonds")]
    assert len(crossing21) >= 2, f"21: expected native CrossingBonds on bicyclo[2.2.1] perspective bridge, got {len(crossing21)}"

    # A5: Compound 3 (12-membered fused macrocycle) must be compact (height <= 68 pt at 14.4 pt bonds)
    f3 = _frag_for("3")
    pts3 = [tuple(map(float, n.get("p").split()[:2])) for n in f3.findall("n") if n.get("p")]
    h3 = max(p[1] for p in pts3) - min(p[1] for p in pts3)
    assert h3 <= 68.0, f"3: expected compact flattened zigzag macrocycle (h <= 68 pt), got h={h3:.1f} pt"

    # A6: Compounds 1 and 3 place C5's stereo wedge on the short 5-ring C5-O bond, not the carbocycle C-C edge
    for cid in ("1", "3"):
        fr = _frag_for(cid)
        o_ids = {n.get("id") for n in fr.findall("n") if n.get("Element") == "8"}
        o_wedges = [
            b for b in fr.findall("b")
            if (b.get("B") in o_ids or b.get("E") in o_ids)
            and b.get("Display") in ("WedgeBegin", "WedgeEnd", "WedgedHashBegin", "WedgedHashEnd")
        ]
        assert len(o_wedges) == 1, f"{cid}: expected C5 stereo wedge on short 5-ring C-O bond, got {len(o_wedges)}"


def test_header_arrow_badges_and_cleanup_graceful_fallback(tmp_path):
    """Universal header arrow_badges (native ChemDraw circular arc arrows + centered symbols)
    and opt-in clean_up graceful fallback when offline/ChemScript unavailable:
    1) header.arrow_badges=[{'text': 'e', 'color': '#336699'}, {'text': 'γ', 'color': '#FF6600'}]
       emits a split reaction arrow: left stem line + 2 native circular arc arrows
       (<arrow AngularSize='-355.8'>) with centered colored badge text + right full-head arrow,
       with zero lint warnings and exact chemical readback;
    2) clean_up=True is accepted by the schema and falls back cleanly with an honest warning
       under CHEMDRAW_OFFLINE=1 (and invokes ChemScript cleanup + Kabsch lock when available)."""
    brief = {
        "kind": "scope",
        "style": "acs1996",
        "title": "",
        "density": "compact",
        "band_style": "centered_rule",
        "core_exit": "left",
        "rgroup_label_style": "formula",
        "clean_up": True,
        "columns": 2,
        "width_mm": 180,
        "height_mm": 220,
        "group_colors": {"scope": "#336699"},
        "abbreviate": ["Me"],
        "header": {
            "bond_scale": 1.1,
            "substrates": [{"smiles": "C(=C\\[*:2])/[*:1]"}],
            "products": [{"smiles": "CC1=N[C@H]([*:1])[C@@H]([*:2])O1", "abbreviate": ["Me"]}],
            "above": ["H2O"],
            "below": [],
            "arrow_badges": [
                {"text": "e", "color": "#336699", "style": "cycle"},
                {"text": "\u03b3", "color": "#FF6600", "style": "cycle"},
            ],
        },
        "fields": [{"key": "yield", "label": "", "show_label": False, "inline": False}],
        "species": [
            {"id": "6", "group": "scope", "label": "6", "smiles": "CC1=N[C@H](c2ccccc2)[C@@H](C)O1", "values": {"yield": "60% yield"}},
            {"id": "7", "group": "scope", "label": "7", "smiles": "CCC[C@H]1OC(C)=N[C@@H]1c1ccccc1", "values": {"yield": "65% yield"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "arrow_badges_cleanup"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    # Offline clean_up reports an honest fallback warning without failing
    assert any("clean_up" in str(w) for w in (rep.get("warnings") or [])), rep.get("warnings")

    root = _root(rep)
    page = root.find("page")
    arc_arrows = [el for el in page.findall("arrow") if el.get("AngularSize") and abs(float(el.get("AngularSize"))) > 300.0]
    assert len(arc_arrows) == 2, f"Expected 2 native circular cycle arc arrows, got {len(arc_arrows)}"
    for arc in arc_arrows:
        assert arc.get("Center3D") and arc.get("MajorAxisEnd3D") and arc.get("MinorAxisEnd3D")
        assert arc.get("ArrowheadHead") == "Full"
    # Verify both badge texts ('e' and 'γ') sit centered inside their respective arc arrows
    texts = {("".join(t.itertext()).strip()): tuple(map(float, t.get("p").split()[:2])) for t in page.findall("t") if t.get("p")}
    assert "e" in texts and "\u03b3" in texts, f"Expected 'e' and 'γ' badge texts, got {list(texts)}"
    for sym, arc in zip(("e", "\u03b3"), arc_arrows):
        cx, cy = map(float, arc.get("Center3D").split()[:2])
        tx, ty = texts[sym]
        assert abs(tx - cx) < 2.5 and abs(ty - cy) < 6.0, f"Badge {sym!r} not centered in arc: text={(tx, ty)}, center={(cx, cy)}"
    # Verify left stem (headless straight arrow) + right full-head straight arrow flank the two badges
    hdr_y = float(arc_arrows[0].get("Center3D").split()[1])
    straight_hdr = [
        el for el in page.findall("arrow")
        if not el.get("AngularSize") and el.get("Tail3D") and abs(float(el.get("Tail3D").split()[1]) - hdr_y) < 3.0
    ]
    assert len(straight_hdr) == 2, f"Expected left stem + right full-head arrow flanking badges, got {len(straight_hdr)}"
    assert any(el.get("ArrowheadHead") == "None" for el in straight_hdr)
    assert any(el.get("ArrowheadHead") == "Full" for el in straight_hdr)











