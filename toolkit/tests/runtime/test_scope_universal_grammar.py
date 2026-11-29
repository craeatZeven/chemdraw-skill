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
