"""TDD tests for universal mechanism & catalytic-cycle upgrades.

Covers:
1. Unified species features in kind="mechanism" (color, atom_colors, bond_colors, abbreviate,
   orientation, caption, box, ts_bracket, ring_fills, atom_halos, panel_label, label_face,
   styled condition runs).
2. Universal dashed_bonds (existing bond Display="Dash", partial_double Display2="Dash",
   non-bonded forming/breaking dashed curve) with preserved chemical readback.
3. Universal atom_badges (solid circle and rounded-box catalyst/metal badges) with preserved
   chemical readback.
4. TS-bracket bounding clearance (no clipping of heteroatom labels or adjacent arrows).
"""
from __future__ import annotations

import math
import xml.etree.ElementTree as ET

import pytest

from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")


def _root(report):
    return ET.parse(report["output_path"]).getroot()


def _point(value):
    x, y, *_ = map(float, value.split())
    return x, y


def _curves(root):
    out = []
    for arrow in root.iter("arrow"):
        if not arrow.get("AngularSize"):
            continue
        tail, head = _point(arrow.get("Tail3D")), _point(arrow.get("Head3D"))
        ends = [tail, head] if arrow.get("ArrowheadHead", "None") != "None" else [head, tail]
        out.append((arrow, ends))
    return out


def test_mechanism_supports_species_color_abbreviate_box_caption_and_bold_labels(tmp_path):
    brief = {
        "kind": "mechanism",
        "label_face": "bold",
        "panel_label": "a",
        "title": "Nucleophilic addition",
        "species": [
            {
                "id": "ester",
                "smiles": "COC(=O)c1ccccc1",
                "label": "1",
                "caption": "substrate",
                "abbreviate": ["Ph"],
                "atom_colors": [{"atoms": [2, 3], "color": "#D55E00"}],
            },
            {"id": "hyd", "smiles": "[OH-]", "color": "#0072B2"},
            {
                "id": "tet",
                "smiles": "COC([O-])(O)c1ccccc1",
                "label": "2",
                "box": {"color": "#1F4E9E", "rounded": True},
                "abbreviate": ["Ph"],
            },
        ],
        "steps": [
            {
                "substrates": ["ester", "hyd"],
                "products": ["tet"],
                "above": [{"text": "H2O", "color": "#0072B2", "bold": True}],
                "moves": [
                    {"from": {"species": "hyd", "atom": 0}, "to": {"species": "ester", "atom": 2}},
                    {"from": {"species": "ester", "bond": [2, 3]}, "to": {"species": "ester", "atom": 3}},
                ],
            }
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "mech_rich.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    # Abbreviated Ph group created as a nested Fragment node
    frag_nodes = [n for n in root.iter("n") if n.get("NodeType") == "Fragment"]
    assert len(frag_nodes) >= 2
    # Bold compound number labels ("1" and "2" carry bold bit 1 in face)
    label_faces = []
    for t in root.find("page").findall("t"):
        txt = "".join(t.itertext()).strip()
        if txt in ("1", "2"):
            s = t.find("s")
            assert s is not None
            label_faces.append(int(s.get("face", "0")) & 1)
    assert label_faces == [1, 1]
    # Box graphic emitted for product "2"
    rects = [g for g in root.iter("graphic") if g.get("GraphicType") == "Rectangle"]
    assert len(rects) == 1
    assert rects[0].get("RectangleType") == "RoundEdge"
    # Caption and panel label present
    texts = ["".join(t.itertext()).strip() for t in root.find("page").findall("t")]
    assert any("substrate" in txt for txt in texts)
    assert any("a" in txt and "Nucleophilic addition" in txt for txt in texts)


def test_mechanism_orientation_flips_structure_before_curved_arrows_are_routed(tmp_path):
    base = {
        "kind": "mechanism",
        "species": [
            {"id": "ald", "smiles": "CC=O", "label": "1"},
            {"id": "hyd", "smiles": "[OH-]"},
            {"id": "alk", "smiles": "CC([O-])O", "label": "2"},
        ],
        "steps": [
            {
                "substrates": ["ald", "hyd"],
                "products": ["alk"],
                "moves": [
                    {"from": {"species": "hyd", "atom": 0}, "to": {"species": "ald", "atom": 1}},
                    {"from": {"species": "ald", "bond": [1, 2]}, "to": {"species": "ald", "atom": 2}},
                ],
            }
        ],
    }
    flipped = {
        **base,
        "species": [
            {"id": "ald", "smiles": "CC=O", "label": "1", "orientation": "flip_horizontal"},
            {"id": "hyd", "smiles": "[OH-]"},
            {"id": "alk", "smiles": "CC([O-])O", "label": "2"},
        ],
    }
    r1 = draw_figure(base, output_path=str(tmp_path / "base.cdxml"))
    r2 = draw_figure(flipped, output_path=str(tmp_path / "flip.cdxml"))
    assert r1["ok"] is True and r2["ok"] is True
    assert r2["readback"]["status"] == "matched"
    assert r2["arrows"]["crossings"] == []

    root2 = _root(r2)
    ald_pts = [_point(n.get("p")) for n in root2.find("page").findall("fragment")[0].findall("n")]
    (_, first), (_, second) = _curves(root2)
    # Arrow 1 still lands on the flipped carbonyl carbon (atom 1), arrow 2 on flipped O (atom 2)
    assert math.dist(first[-1], ald_pts[1]) <= 12.0
    assert math.dist(second[-1], ald_pts[2]) <= 12.0


def test_mechanism_ts_bracket_and_dashed_bonds_preserve_readback_and_clearance(tmp_path):
    # Carbene C-H insertion TS: (d)-5 -> [TS]‡ -> (d)-8 (inspired by BJOC 6-121 scheme 4)
    brief = {
        "kind": "mechanism",
        "label_face": "bold",
        "species": [
            {"id": "carb", "smiles": "COc1ccccc1[CH]O", "label": "5"},
            {
                "id": "ts1",
                "smiles": "COc1ccccc1[CH]O",
                "ts_bracket": True,
                "dashed_bonds": [
                    {"atoms": [0, 8], "style": "dash"},          # non-bonded forming C---C bond
                    {"atoms": [8, 9], "style": "partial_double"},  # partial bond styling
                ],
            },
            {"id": "prod", "smiles": "O[C@H]1COc2ccccc21", "label": "8"},
        ],
        "steps": [
            {"substrates": ["carb"], "products": ["ts1"], "above": ["k_ins"]},
            {"substrates": ["ts1"], "products": ["prod"]},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "ts_mech.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    # Transition-state bracket + double dagger emitted
    brackets = [g for g in root.iter("graphic") if g.get("GraphicType") == "Bracket"]
    assert len(brackets) == 2
    assert any("\u2021" in "".join(t.itertext()) for t in root.iter("t"))
    # Dashed forming bond curve emitted in ChemDraw's native (in, anchor, out) triple format
    dashed_curves = [c for c in root.iter("curve") if c.get("LineType") == "Dashed"]
    assert len(dashed_curves) >= 1
    assert all(c.get("CurveType") == "2" for c in dashed_curves)
    assert all(len((c.get("CurvePoints") or "").split()) == 12 for c in dashed_curves)
    # Brackets must not overlap adjacent step arrows horizontally
    left_br, right_br = sorted(brackets, key=lambda g: float(g.get("BoundingBox").split()[0]))
    br_x1 = float(left_br.get("BoundingBox").split()[0])
    br_x2 = float(right_br.get("BoundingBox").split()[2])
    straight_arrows = [a for a in root.iter("arrow") if not a.get("AngularSize")]
    assert len(straight_arrows) == 2
    a1_head = _point(straight_arrows[0].get("Head3D"))[0]
    a2_tail = _point(straight_arrows[1].get("Tail3D"))[0]
    assert a1_head < br_x1 - 2.0, (a1_head, br_x1)
    assert a2_tail > br_x2 + 6.0, (a2_tail, br_x2)  # leaves room for dagger superscript too


def test_scheme_dashed_bonds_and_atom_badges_preserve_readback(tmp_path):
    brief = {
        "species": [
            {
                "id": "epox_al",
                "smiles": "[Al]O1CC1",
                "label": "I",
                "dashed_bonds": [[0, 1]],
                "atom_badges": [{"atom": 0, "shape": "circle", "fill": "#000000", "text_color": "#FFFFFF"}],
            },
            {
                "id": "alkox_al",
                "smiles": "[Al]OCCBr",
                "label": "II",
                "atom_badges": [{"atom": 0, "shape": "rounded_box", "fill": "#FFFFFF", "border": "#000000"}],
            },
        ],
        "steps": [
            {"substrates": ["epox_al"], "products": ["alkox_al"], "above": ["Br-"]},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "badge_scheme.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    # Existing Al-O bond marked Display="Dash"
    dashed_b = [b for b in root.iter("b") if b.get("Display") == "Dash"]
    assert len(dashed_b) == 1
    # Circle badge + rounded_box badge emitted as graphics
    ovals = [g for g in root.iter("graphic") if g.get("GraphicType") == "Oval" and g.get("OvalType") == "Circle Filled"]
    rects = [g for g in root.iter("graphic") if g.get("GraphicType") == "Rectangle" and g.get("RectangleType") == "RoundEdge"]
    assert len(ovals) == 1
    assert len([g for g in rects if g.get("FillType") == "Solid"]) == 1
    assert len([g for g in rects if g.get("FillType") == "None"]) == 1


def test_mechanism_serpentine_wrap_connects_rows_with_vertical_arrow_and_reverses_row2(tmp_path):
    # 4-step chain forced to wrap after step 2: row 1 L->R, vertical arrow down on right, row 2 R->L.
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 600,
        "label_face": "bold",
        "species": [
            {"id": "s1", "smiles": "c1ccc([N+]([O-])=Nc2ccccc2)cc1", "label": "103"},
            {"id": "s2", "smiles": "c1ccc([N+](O)=Nc2ccccc2)cc1", "label": "104"},
            {"id": "s3", "smiles": "c1ccc([N+]([OH2+])=Nc2ccccc2)cc1", "label": "105"},
            {"id": "s4", "smiles": "c1ccc([N+]#[N+]c2ccccc2)cc1", "label": "106"},
            {"id": "s5", "smiles": "Oc1ccc(N=Nc2ccccc2)cc1", "label": "107"},
        ],
        "steps": [
            {"substrates": ["s1"], "products": ["s2"], "arrow": "solid", "above": ["HF-SbF5"],
             "moves": [{"from": {"species": "s1", "atom": 5}, "to": {"species": "s1", "atom": 4}}]},
            {"substrates": ["s2"], "products": ["s3"], "arrow": "reversible"},
            {"substrates": ["s3"], "products": ["s4"], "arrow": "solid", "above": ["-H2O"],
             "moves": [{"from": {"species": "s3", "bond": [4, 5]}, "to": {"species": "s3", "atom": 5}}]},
            {"substrates": ["s4"], "products": ["s5"], "arrow": "resonance"},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "serp.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"
    assert report["arrows"]["crossings"] == []

    root = _root(report)
    frags = root.find("page").findall("fragment")
    # Every intermediate is drawn ONCE (no repeated wrap species)
    assert len(frags) == 5

    def center(f):
        pts = [_point(n.get("p")) for n in f.findall("n")]
        return (min(p[0] for p in pts) + max(p[0] for p in pts)) / 2, (min(p[1] for p in pts) + max(p[1] for p in pts)) / 2

    centers = [center(f) for f in frags]
    # First row progresses left->right, second row sits below and progresses right->left
    assert centers[1][0] > centers[0][0]
    assert centers[-1][1] > centers[0][1] + 40.0
    assert centers[-1][0] < centers[-2][0]

    # At least one straight vertical downward arrow (tail_x ~= head_x, head_y > tail_y)
    straight = [a for a in root.iter("arrow") if not a.get("AngularSize")]
    vertical = [a for a in straight if abs(_point(a.get("Tail3D"))[0] - _point(a.get("Head3D"))[0]) < 2.0
                and _point(a.get("Head3D"))[1] > _point(a.get("Tail3D"))[1] + 20.0]
    assert len(vertical) == 1
    # At least one leftward arrow on row 2 (head_x < tail_x)
    leftward = [a for a in straight if _point(a.get("Head3D"))[0] < _point(a.get("Tail3D"))[0] - 20.0]
    assert len(leftward) >= 1


def test_mechanism_downward_branch_splits_off_existing_substrate_without_redrawing_it(tmp_path):
    brief = {
        "kind": "mechanism",
        "label_face": "bold",
        "species": [
            {"id": "carb", "smiles": "COc1ccccc1[CH]O", "label": "5"},
            {"id": "ts1", "smiles": "COc1ccccc1[CH]O", "ts_bracket": True, "dashed_bonds": [[0, 8]]},
            {"id": "p8", "smiles": "O[C@H]1COc2ccccc21", "label": "8"},
            {"id": "ald7", "smiles": "COc1ccccc1C=O", "label": "7"},
        ],
        "steps": [
            {"substrates": ["carb"], "products": ["ts1"], "above": ["k_ins"]},
            {"substrates": ["ts1"], "products": ["p8"]},
            {
                "substrates": ["carb"],
                "products": ["ald7"],
                "direction": "down",
                "above": ["k_tunnel"],
                "below": ["2 h"],
                "moves": [{"from": {"species": "carb", "atom": 9}, "to": {"species": "carb", "bond": [8, 9]}}],
            },
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "branch.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    frags = root.find("page").findall("fragment")
    # carb is drawn ONCE (4 total species, not 5)
    assert len(frags) == 4

    def center(f):
        pts = [_point(n.get("p")) for n in f.findall("n")]
        return (min(p[0] for p in pts) + max(p[0] for p in pts)) / 2, (min(p[1] for p in pts) + max(p[1] for p in pts)) / 2

    c_carb, _, _, c_ald7 = [center(f) for f in frags]
    # Branch product sits directly below carb with a vertical arrow between them
    assert abs(c_ald7[0] - c_carb[0]) < 8.0
    assert c_ald7[1] > c_carb[1] + 50.0
    straight = [a for a in root.iter("arrow") if not a.get("AngularSize")]
    vertical = [a for a in straight if abs(_point(a.get("Tail3D"))[0] - _point(a.get("Head3D"))[0]) < 2.0
                and _point(a.get("Head3D"))[1] > _point(a.get("Tail3D"))[1] + 20.0]
    assert len(vertical) == 1


def test_catalytic_cycle_curved_connectors_and_electron_pushing_moves(tmp_path):
    # Inspired by BJOC 22-130 scheme 25: Al-catalyzed CO2 + epoxide cycloaddition
    brief = {
        "layout": "catalytic-cycle",
        "connector_style": "curved",
        "cycle_center_text": ["Al-catalyzed", "cycloaddition"],
        "species": [
            {"id": "cat", "smiles": "[Br-].[Al+]", "label": "Cat",
             "atom_badges": [{"atom": 1, "shape": "circle", "fill": "#000000", "text_color": "#FFFFFF"}]},
            {"id": "epox", "smiles": "CC1CO1", "label": "epoxide"},
            {"id": "int1", "smiles": "[Br-].[Al]O1CC1C",
             "dashed_bonds": [[1, 2]],
             "atom_badges": [{"atom": 1, "shape": "circle", "fill": "#000000", "text_color": "#FFFFFF"}]},
            {"id": "int2", "smiles": "CC(CBr)O[Al]",
             "atom_badges": [{"atom": 5, "shape": "circle", "fill": "#000000", "text_color": "#FFFFFF"}]},
            {"id": "co2", "smiles": "O=C=O", "label": "CO2"},
            {"id": "int3", "smiles": "CC(CBr)OC(=O)O[Al]",
             "atom_badges": [{"atom": 8, "shape": "circle", "fill": "#000000", "text_color": "#FFFFFF"}]},
            {"id": "carb", "smiles": "CC1COC(=O)O1", "label": "product"},
        ],
        "steps": [
            {"substrates": ["cat", "epox"], "products": ["int1"]},
            {
                "substrates": ["int1"],
                "products": ["int2"],
                "moves": [
                    {"from": {"species": "int1", "atom": 0}, "to": {"species": "int1", "atom": 3}, "color": "#1F4E9E"},
                    {"from": {"species": "int1", "bond": [2, 3]}, "to": {"species": "int1", "atom": 2}},
                ],
            },
            {"substrates": ["int2", "co2"], "products": ["int3"]},
            {
                "substrates": ["int3"],
                "products": ["cat", "carb"],
                "moves": [
                    {"from": {"species": "int3", "atom": 7}, "to": {"species": "int3", "atom": 2}},
                    {"from": {"species": "int3", "bond": [2, 3]}, "to": {"species": "int3", "atom": 3}},
                ],
            },
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "cat_moves.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["layout"] == "catalytic-cycle"
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    arcs = [a for a in root.iter("arrow") if a.get("AngularSize")]
    straight = [a for a in root.iter("arrow") if not a.get("AngularSize")]
    # 4 main cycle arcs + 3 curved entering/leaving connector arcs + 4 electron-pushing arcs = 11 curved arcs, 0 straight!
    assert len(straight) == 0
    assert len(arcs) == 11
    # Center text placed inside the cycle
    texts = ["".join(t.itertext()) for t in root.find("page").findall("t")]
    assert any("Al-catalyzed" in txt for txt in texts)
    # One curved move carried the custom blue colour #1F4E9E
    table = [tuple(round(float(c.get(k)) * 255) for k in "rgb") for c in root.find("colortable").findall("color")]
    colored_arcs = [table[int(a.get("color")) - 2] for a in arcs if a.get("color") and int(a.get("color")) >= 2]
    assert (0x1F, 0x4E, 0x9E) in colored_arcs


def test_catalytic_cycle_with_precatalyst_entry_step_places_entry_above_ring(tmp_path):
    # Inspired by BJOC 22-130 scheme 12: pre-catalyst Al-Cl + activator enters active cycle at 12 o'clock
    brief = {
        "layout": "catalytic-cycle",
        "connector_style": "curved",
        "species": [
            {"id": "pre", "smiles": "[Al]Cl", "label": "pre-cat"},
            {"id": "c1", "smiles": "[Al]O", "label": "I"},
            {"id": "c2", "smiles": "[Al]OC=C", "label": "II"},
            {"id": "c3", "smiles": "[Al]OCC#N", "label": "III"},
        ],
        "steps": [
            {"substrates": ["pre"], "products": ["c1"], "above": ["4-PPON"], "entry": True},
            {"substrates": ["c1"], "products": ["c2"], "above": ["alkene"]},
            {"substrates": ["c2"], "products": ["c3"], "above": ["TMSCN"]},
            {"substrates": ["c3"], "products": ["c1"], "above": ["-product"]},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "precat.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["layout"] == "catalytic-cycle"
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    frags = root.find("page").findall("fragment")
    assert len(frags) == 4

    def center(f):
        pts = [_point(n.get("p")) for n in f.findall("n")]
        return (min(p[0] for p in pts) + max(p[0] for p in pts)) / 2, (min(p[1] for p in pts) + max(p[1] for p in pts)) / 2

    # Find the highest fragment (lowest y) — that must be pre-cat above c1
    centers = [center(f) for f in frags]
    top_y = min(c[1] for c in centers)
    second_y = sorted(c[1] for c in centers)[1]
    assert second_y - top_y > 35.0
    # Vertical entry arrow from pre-cat down into c1
    straight = [a for a in root.iter("arrow") if not a.get("AngularSize")]
    vertical = [a for a in straight if abs(_point(a.get("Tail3D"))[0] - _point(a.get("Head3D"))[0]) < 2.0
                and _point(a.get("Head3D"))[1] > _point(a.get("Tail3D"))[1] + 15.0]
    assert len(vertical) == 1


def test_atom_badge_suffix_places_oxidation_state_beside_badge(tmp_path):
    brief = {
        "species": [
            {
                "id": "al1",
                "smiles": "[Al]Cl",
                "label": "14",
                "atom_badges": [{
                    "atom": 0, "shape": "rounded_box", "fill": "#FFFFFF", "border": "#000000",
                    "suffix": "(III)", "suffix_side": "right",
                }],
            },
            {
                "id": "al2",
                "smiles": "[Al]O",
                "label": "I",
                "atom_badges": [{
                    "atom": 0, "shape": "rounded_box", "fill": "#FFFFFF", "border": "#000000",
                    "suffix": "(III)", "suffix_side": "left",
                }],
            },
        ],
        "steps": [{"substrates": ["al1"], "products": ["al2"]}],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "badge_suffix.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"
    root = _root(report)
    suffixes = ["".join(t.itertext()).strip() for t in root.find("page").findall("t") if "(III)" in "".join(t.itertext())]
    assert len(suffixes) == 2


def test_radical_doublet_emits_visible_native_electron_symbol(tmp_path):
    brief = {
        "kind": "mechanism",
        "charges": "circled",
        "species": [
            {"id": "rad", "smiles": "Cl[Al-](Cl)(Cl)[N]c1ccccc1", "label": "13", "abbreviate": ["Ph"]},
            {"id": "am", "smiles": "Cl[Al-](Cl)(Cl)Nc1ccccc1", "label": "14", "abbreviate": ["Ph"]},
        ],
        "steps": [
            {
                "substrates": ["rad"],
                "products": ["am"],
                "above": ["RH"],
                "moves": [{"from": {"species": "rad", "atom": 4}, "to": {"species": "rad", "bond": [1, 4]}, "electrons": 1}],
            }
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "rad_dot.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"
    root = _root(report)
    # Visible ChemDraw SymbolType="Electron" graphic placed beside the radical nitrogen
    dots = [g for g in root.iter("graphic") if g.get("GraphicType") == "Symbol" and g.get("SymbolType") == "Electron"]
    assert len(dots) == 1
    assert not any("Charge symbol" in w for w in report["warnings"])


def test_mechanism_step_above_arc_draws_curved_reagent_arc_and_labels(tmp_path):
    brief = {
        "kind": "mechanism",
        "species": [
            {"id": "s1", "smiles": "CCCCN", "label": "1"},
            {"id": "s2", "smiles": "CCCCNI", "label": "2"},
        ],
        "steps": [
            {
                "substrates": ["s1"],
                "products": ["s2"],
                "above_arc": {"from": "B:", "to": "BH+ + I-"},
                "moves": [{"from": {"species": "s1", "atom": 4}, "to": {"species": "s1", "bond": [3, 4]}}],
            }
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "above_arc.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"
    root = _root(report)
    texts = ["".join(t.itertext()).strip() for t in root.find("page").findall("t")]
    assert any("B:" in txt for txt in texts)
    assert any("BH+" in txt for txt in texts)
    # 1 electron-pushing curved arrow + 1 curved reagent arc above the step arrow = 2 curved arcs
    arcs = [a for a in root.iter("arrow") if a.get("AngularSize")]
    assert len(arcs) == 2


def test_mechanism_electrochemical_cell_side_arc_and_bold_box(tmp_path):
    # Inspired by Stahl (2019) electrophotochemical Hofmann-Loffler-Freytag mechanism
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 480,
        "label_face": "bold",
        "title": "B. Proposed mechanism",
        "electrochemical_cell": {
            "anode": {"label": "anode", "from": "2I-", "to": "I2", "color": "#336699", "full_height": True, "join_first": True},
            "cathode": {"label": "cathode", "from": "2BH+", "to": "2B: + H2", "color": "#336699", "full_height": False},
            "legend": {"text": "B: = CF3CH2O-", "fill": "#E5F3F1"},
        },
        "species": [
            {"id": "s1", "smiles": "c1ccccc1CCCCNS(=O)(=O)c2ccc(C)cc2", "label": "X", "abbreviate": ["Ph", "NHTs", "NTs"], "orientation": "rotate_180"},
            {"id": "s2", "smiles": "c1ccccc1CCCCN(I)S(=O)(=O)c2ccc(C)cc2", "label": "X", "abbreviate": ["Ph", "NHTs", "NTs"], "orientation": "rotate_180"},
            {"id": "s3", "smiles": "c1ccccc1CCCC[N]S(=O)(=O)c2ccc(C)cc2", "label": "X", "abbreviate": ["Ph", "NHTs", "NTs"], "orientation": "rotate_180"},
            {"id": "s4", "smiles": "c1ccccc1[CH]CCCNS(=O)(=O)c2ccc(C)cc2", "label": "X", "abbreviate": ["Ph", "NHTs", "NTs"], "orientation": "rotate_180"},
            {"id": "s5", "smiles": "c1ccccc1C(I)CCCNS(=O)(=O)c2ccc(C)cc2", "label": "X", "abbreviate": ["Ph", "NHTs", "NTs"], "orientation": "rotate_180"},
            {
                "id": "s6",
                "smiles": "c1ccccc1C2CCCN2S(=O)(=O)c3ccc(C)cc3",
                "label": "X",
                "abbreviate": ["Ph", "NHTs", "NTs"],
                "orientation": "rotate_270",
                "bond_colors": [{"bonds": [[6, 10]], "color": "#CC0000", "bold": True}],
                "box": {"color": "#999999", "line_width": 1.44},
            },
        ],
        "steps": [
            {"substrates": ["s1"], "products": ["s2"], "above_arc": {"from": "B:", "to": "BH+ + I-"}},
            {
                "substrates": ["s2"],
                "products": ["s3"],
                "direction": "down",
                "below": [{"text": "light", "color": "#FF6600", "italic": True}],
                "side_arc": {"text": "1/2 I2", "kind": "out", "side": "left"},
            },
            {"substrates": ["s3"], "products": ["s4"], "above": ["1,5-HAT"]},
            {
                "substrates": ["s4"],
                "products": ["s5"],
                "direction": "down",
                "side_arc": {"text": "1/2 I2", "kind": "in", "side": "left"},
            },
            {"substrates": ["s5"], "products": ["s6"], "above_arc": {"from": "B:", "to": "BH+ + I-"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "stahl_hlf.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True, report.get("warnings")
    assert report["readback"]["status"] == "matched"

    root = _root(report)
    page = root.find("page")
    # Shaded electrode bars (anode + cathode)
    shaded = [g for g in page.findall("graphic") if g.get("GraphicType") == "Rectangle" and g.get("RectangleType") == "Shaded"]
    assert len(shaded) == 2
    # Filled pastel legend pill using native ChemDraw RectangleType="Filled"
    filled_pills = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Rectangle" and g.get("RectangleType") == "Filled" and g.get("Center3D")
    ]
    assert len(filled_pills) == 1
    # Thick grey product box with LineWidth="1.44"
    thick_boxes = [g for g in page.findall("graphic") if g.get("GraphicType") == "Rectangle" and g.get("LineWidth") == "1.44"]
    assert len(thick_boxes) == 1
    # Bold red newly formed C-N bond
    bold_red = [b for b in root.iter("b") if b.get("Display") == "Bold" and b.get("color")]
    assert len(bold_red) == 1
    # Two visible radical dots (N• on s3 and benzylic C• on s4)
    dots = [g for g in root.iter("graphic") if g.get("GraphicType") == "Symbol" and g.get("SymbolType") == "Electron"]
    assert len(dots) == 2
    # Curved arcs: 2 above_arc + 2 side_arc + 2 electrode arcs = 6 curved arcs
    arcs = [a for a in root.iter("arrow") if a.get("AngularSize")]
    assert len(arcs) == 6
    # Incoming left side_arc curves cleanly as a 90-degree quarter-circle tangent into vertical arrow
    in_arcs = [a for a in arcs if a.get("ArrowheadHead") == "None" and a.get("ArrowheadTail") == "None"]
    assert len(in_arcs) == 1
    assert abs(float(in_arcs[0].get("AngularSize"))) == pytest.approx(90.0, abs=1.0)
    # Key text labels present
    texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert "anode" in texts
    assert "cathode" in texts
    assert any("CF3CH2O" in txt for txt in texts)
    assert any("1,5-HAT" in txt for txt in texts)
    assert any("light" in txt for txt in texts)

    # P0-4: "1/2 I2" must not place the fraction "1/2" inside face="96" (ChemDraw Formula subscripts "/2")
    frac_texts = [t for t in page.findall("t") if "1/2" in "".join(t.itertext())]
    assert len(frac_texts) == 2
    for ft in frac_texts:
        for s in ft.iter("s"):
            if "1/2" in (s.text or ""):
                assert s.get("face") == "0", f"Fraction '1/2' must use face='0', got {s.attrib}"

    # P0-1 & P0-2: Unified serpentine column grid + post-abbreviation compact layout
    # Straight horizontal reaction arrows (exclude wires/battery which have no arrowheads and vertical arrows)
    h_arrows = []
    for a in page.findall("arrow"):
        if a.get("AngularSize") or not (a.get("ArrowheadHead") and a.get("ArrowheadHead") != "None"):
            continue
        hx, hy = (float(v) for v in a.get("Head3D").split()[:2])
        tx, ty = (float(v) for v in a.get("Tail3D").split()[:2])
        if abs(hy - ty) < 1.0 and abs(hx - tx) > 30.0:
            h_arrows.append((min(hx, tx), max(hx, tx), (hy + ty) / 2.0))
    assert len(h_arrows) == 3
    left_xs = [a[0] for a in h_arrows]
    right_xs = [a[1] for a in h_arrows]
    ys = sorted(a[2] for a in h_arrows)
    assert max(left_xs) - min(left_xs) <= 0.5, f"Horizontal arrows misaligned on left: {left_xs}"
    assert max(right_xs) - min(right_xs) <= 0.5, f"Horizontal arrows misaligned on right: {right_xs}"
    # Compact row pitch (reference ~82-89 pt; previously bloated to 114-117 pt)
    assert ys[1] - ys[0] <= 98.0, f"Row 0->1 pitch too tall: {ys[1] - ys[0]:.1f} pt"
    assert ys[2] - ys[1] <= 98.0, f"Row 1->2 pitch too tall: {ys[2] - ys[1]:.1f} pt"
    # Compact cell width between anode & cathode bars (previously 500 pt; reference 404 pt)
    bar_xs = sorted(float(g.get("Center3D").split()[0]) for g in shaded)
    assert bar_xs[1] - bar_xs[0] <= 435.0, f"Electrochemical cell too wide: {bar_xs[1] - bar_xs[0]:.1f} pt"

    # P0-3: Product box has generous padding, X is centered inside box, and Row 3 arrow hits near box mid-height
    bx1, by1, bx2, by2 = (float(v) for v in thick_boxes[0].get("BoundingBox").split()[:4])
    box_cx, box_cy = (bx1 + bx2) / 2.0, (by1 + by2) / 2.0
    box_x_labels = [
        t for t in page.findall("t")
        if "".join(t.itertext()).strip() == "X"
        and bx1 <= float(t.get("p").split()[0]) <= bx2
        and by1 <= float(t.get("p").split()[1]) <= by2
    ]
    assert len(box_x_labels) == 1
    lbl_x = float(box_x_labels[0].get("p").split()[0])
    assert abs(lbl_x - box_cx) <= 2.5, f"Boxed label X off-center: {lbl_x:.1f} vs box_cx={box_cx:.1f}"
    assert abs(ys[2] - box_cy) <= 14.0, f"Row 3 arrow y={ys[2]:.1f} misses box center {box_cy:.1f}"

    # Condensed NHTs / NTs / TsN labels with zero stub "Ts" nodes
    frag_labels = [
        "".join(t.itertext()).strip()
        for f in page.findall("fragment")
        for n in f.findall("n")
        for t in n.findall("t")
    ]
    assert frag_labels.count("NHTs") == 3, frag_labels
    assert sum(1 for lbl in frag_labels if lbl in ("NTs", "TsN")) == 3, frag_labels
    assert "Ts" not in frag_labels, frag_labels

    # Hexagonal-grid alkane chains (s1..s5) must snap cleanly to ChemDraw's ±30°/±90° grid (<= 1.0° tilt)
    for f in page.findall("fragment"):
        node_pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f.findall("n") if n.get("p")}
        bonds_here = f.findall("b")
        # Acyclic chain fragments have 5-6 visible bonds and no 5-membered ring (s6 has 6 bonds with a ring)
        if len(node_pts) == len(bonds_here) + 1 and len(bonds_here) >= 5:
            for b in bonds_here:
                p1, p2 = node_pts.get(b.get("B")), node_pts.get(b.get("E"))
                if p1 and p2:
                    ang = math.degrees(math.atan2(p2[1] - p1[1], p2[0] - p1[0]))
                    # Distance to nearest 30° mod 60° (±30°, ±90°, ±150°)
                    err = abs(((ang - 30.0 + 30.0) % 60.0) - 30.0)
                    assert err <= 1.0, f"Visible chain bond tilted by {err:.2f}° (angle={ang:.1f}°)"

    # P1-6: Radical dots have uniform Electron symbol length (~10 pt)
    dot_lens = []
    for g in dots:
        dx, dy, ax, ay = (float(v) for v in g.get("BoundingBox").split()[:4])
        dot_lens.append(math.hypot(dx - ax, dy - ay))
    assert max(dot_lens) - min(dot_lens) <= 0.8, f"Radical dot sizes inconsistent: {dot_lens}"
    assert min(dot_lens) >= 9.0, f"Radical dot too small: {dot_lens}"


def test_text_formatting_fraction_outside_formula_face():
    from cdxml_toolkit.text_formatting import build_formatted_s_xml
    xml = build_formatted_s_xml("1/2 I2")
    root = ET.fromstring(f"<t>{xml}</t>")
    runs = [(s.get("face"), s.text) for s in root.findall("s")]
    assert any(face == "0" and "1/2" in (txt or "") for face, txt in runs), runs
    assert any(face == "32" and txt == "2" for face, txt in runs), runs
    assert not any(face == "96" and "1/2" in (txt or "") for face, txt in runs), runs


def test_text_formatting_mechanism_designators_not_subscripted():
    from cdxml_toolkit.text_formatting import build_formatted_s_xml
    for label in ("E1cb (-OH-)", "SN2 displacement", "E2 elimination"):
        xml = build_formatted_s_xml(label)
        root = ET.fromstring(f"<t>{xml}</t>")
        runs = [(s.get("face"), s.text) for s in root.findall("s")]
        assert not any(face == "32" for face, _ in runs), f"{label} should not subscript digits: {runs}"


def test_radical_fishhook_bond_forming_pair_does_not_flag_arrow_clash(tmp_path):
    # Two 1e- fishhook arrows meeting at the same target (e.g. decarboxylation beta-scission) are valid bond formation
    brief = {
        "kind": "mechanism",
        "species": [
            {"id": "co2rad", "smiles": "[O]C(=O)C1CCCC1", "label": "A"},
            {"id": "rad", "smiles": "[CH]1CCCC1", "label": "B"},
        ],
        "steps": [
            {
                "substrates": ["co2rad"],
                "products": ["rad"],
                "above": ["-CO2"],
                "moves": [
                    {"from": {"species": "co2rad", "atom": 0}, "to": {"species": "co2rad", "bond": [0, 1]}, "electrons": 1},
                    {"from": {"species": "co2rad", "bond": [1, 3]}, "to": {"species": "co2rad", "bond": [0, 1]}, "electrons": 1},
                    {"from": {"species": "co2rad", "bond": [1, 3]}, "to": {"species": "co2rad", "atom": 3}, "electrons": 1},
                ],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "fishhook_pair.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert not any("passes through the arrow" in w for w in rep.get("warnings", [])), rep.get("warnings")


def test_hover_substrates_align_to_pmp_cross_eq_and_charge_clears_curved_arrows(tmp_path):
    # Exercises universal mechanism upgrades: PMP/PhCO abbreviations to center the reactive C=C core,
    # hover_substrates above the attacked atom, align_to cross-step backbone lock, orthogonal cross_eq,
    # and circled formal charges automatically clearing curved electron-pushing arrows (>= 3 pt).
    from cdxml_toolkit.mcp_runtime import figure_house

    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "charges": "circled",
        "label_face": "bold",
        "species": [
            {
                "id": "chalc",
                "smiles": "O=C(c1ccccc1)/C=C/c1ccc(OC)cc1",
                "label": "chalcone",
                "abbreviate": ["PhCO", "PMP"],
            },
            {
                "id": "koser",
                "smiles": "O[I+]c1ccccc1",
                "abbreviate": ["Ph"],
            },
            {
                "id": "int1",
                "smiles": "O=C(c1ccccc1)[C@H]([I](O)c1ccccc1)[CH+]c1ccc(OC)cc1",
                "label": "Int1",
                "abbreviate": ["PhCO", "PMP", "Ph"],
                "align_to": "chalc",
            },
            {
                "id": "ots",
                "smiles": "[O-]S(=O)(=O)c1ccc(C)cc1",
                "abbreviate": ["Ts"],
            },
            {
                "id": "int2",
                "smiles": "O=C(c1ccccc1)[C@H]([I](O)c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "Int2",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "chalc",
            },
        ],
        "steps": [
            {
                "substrates": ["chalc", "koser"],
                "hover_substrates": ["koser"],
                "products": ["int1"],
                "cross_eq": {"from": "PhI(OH)OTs", "to": "[PhI(OH)]+ -OTs"},
                "moves": [
                    {"from": {"species": "chalc", "bond": [8, 9]}, "to": {"species": "koser", "atom": 1}},
                ],
            },
            {
                "substrates": ["int1", "ots"],
                "hover_substrates": ["ots"],
                "products": ["int2"],
                "above": ["syn-addition"],
                "moves": [
                    {"from": {"species": "ots", "atom": 0}, "to": {"species": "int1", "atom": 17}},
                ],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "mech_hover_eq.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"

    root = _root(rep)
    page = root.find("page")

    # 1. PhCO and PMP contracted cleanly on chalcone/Int1/Int2
    node_texts = ["".join(t.itertext()).strip() for f in page.findall("fragment") for n in f.findall("n") for t in n.findall("t")]
    assert any(t in ("PhOC", "COPh") for t in node_texts), node_texts
    assert "PMP" in node_texts, node_texts

    # 2. Hover substrates leave NO '+' sign between chalc/koser or int1/ots, and hover above their host
    plus_texts = [t for t in page.findall("t") if "".join(t.itertext()).strip() == "+"]
    assert plus_texts == [], "Hover substrates should not emit inline '+' signs"

    # 3. Orthogonal cross_eq equilibrium arrow + labels emitted
    page_texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert any("PhI(OH)OTs" in txt for txt in page_texts), page_texts
    eq_arrows = [a for a in page.findall("arrow") if a.get("ArrowheadHead") == "HalfLeft" and a.get("ArrowheadTail") == "HalfLeft"]
    assert len(eq_arrows) >= 1, "Expected native reversible equilibrium arrow for orthogonal cross_eq"

    # 4. Every circled charge symbol clears all bonds, labels, AND curved electron-pushing arrows by >= 3.0 pt
    clearances = figure_house.charge_symbol_clearance(root)
    assert clearances, "Expected circled charge symbols"
    assert min(c for _, c in clearances) >= 3.0 - 1e-6, clearances






