"""TDD tests for Track 1: advanced mechanism conformers (boat, Zimmerman-Traxler,
curved moves on conformers) and electrochemistry / photoredox / SET upgrades.
"""
from __future__ import annotations

import xml.etree.ElementTree as ET

import pytest

from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure
from cdxml_toolkit.templates.conformers import build_conformer
from cdxml_toolkit.text_formatting import build_formatted_s_xml, normalize_condition_text


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")


def _root(report):
    return ET.parse(report["output_path"]).getroot()


def test_boat_conformer_template_and_in_mechanism(tmp_path):
    res = build_conformer({
        "template": "boat",
        "substituents": {
            1: {"ax": "H", "eq": "Me"},
            4: {"ax": "H", "eq": "Ph"},
        },
    })
    assert res["template"] == "boat"
    assert len(res["atoms"]) == 10
    assert len(res["bonds"]) == 10

    brief = {
        "kind": "mechanism",
        "species": [
            {
                "id": "chair1",
                "conformer": {"template": "chair", "substituents": {1: {"ax": "H"}, 4: {"ax": "H"}}},
                "label": "chair",
            },
            {
                "id": "boat1",
                "conformer": {"template": "boat", "substituents": {1: {"ax": "H"}, 4: {"ax": "H"}}},
                "label": "boat",
                "ts_bracket": True,
            },
        ],
        "steps": [
            {"substrates": ["chair1"], "products": ["boat1"], "arrow": "reversible"},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "chair_boat.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")


def test_zimmerman_traxler_ts_conformer_with_dashed_and_partial_bonds_and_moves(tmp_path):
    brief = {
        "kind": "mechanism",
        "label_face": "bold",
        "species": [
            {
                "id": "zt",
                "conformer": {
                    "template": "zimmerman_traxler",
                    "metal": "Li",
                    "substituents": {
                        3: {"eq": "tBu"},
                        4: {"eq": "Me", "ax": "H"},
                        5: {"eq": "Ph", "ax": "H"},
                    },
                },
                "label": "TS-ZT",
                "ts_bracket": True,
            },
            {
                "id": "aldol",
                "smiles": "CC(C)(C)C(=O)[C@@H](C)[C@H](O)c1ccccc1",
                "label": "syn-1",
                "abbreviate": ["tBu", "Ph"],
            },
        ],
        "steps": [
            {
                "substrates": ["zt"],
                "products": ["aldol"],
                "above": ["H2O"],
                "moves": [
                    {"from": {"species": "zt", "bond": [2, 3]}, "to": {"species": "zt", "bond": [3, 4]}},
                    {"from": {"species": "zt", "bond": [4, 5]}, "to": {"species": "zt", "bond": [5, 0]}},
                    {"from": {"species": "zt", "bond": [0, 1]}, "to": {"species": "zt", "bond": [1, 2]}},
                ],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "zt_ts.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")

    root = _root(rep)
    bonds = list(root.iter("b"))
    assert any(b.get("Display") == "Dash" for b in bonds), "Expected dashed forming/coordinating TS bonds"
    partial_bonds = [b for b in bonds if b.get("Display2") == "Dash"]
    assert len(partial_bonds) == 3, f"Expected 3 partial-double TS bonds (Display2='Dash'), got {len(partial_bonds)}"
    # Every partial-double bond on the concave chair TS must declare DoublePosition toward the
    # ring interior (Right for flip=False, Left for flip=True) so ChemDraw never places a
    # dashed line on the outside of the 6-membered ring.
    assert [b.get("DoublePosition") for b in partial_bonds] == ["Right", "Right", "Right"]

    flipped = build_conformer({"template": "zimmerman_traxler", "flip": True})
    flipped_root = ET.fromstring(flipped["cdxml"])
    flipped_partial = [b for b in flipped_root.iter("b") if b.get("Display2") == "Dash"]
    assert len(flipped_partial) == 3
    assert [b.get("DoublePosition") for b in flipped_partial] == ["Left", "Left", "Left"]

    curved_arrows = [a for a in root.iter("arrow") if a.get("AngularSize")]
    assert len(curved_arrows) == 3, f"Expected 3 concerted curved arrows on ZT TS, got {len(curved_arrows)}"

    # Every curved arrow must have a legible chord (no collapsed 4 pt comma in the acute Li-O2-C3 corner)
    # and must never cross any partial-double bond's interior dashed line.
    import math
    from cdxml_toolkit.mcp_runtime.figure_mechanism import _bond_stroke_profile, _segment_distance

    node_xy = {}
    for n in root.iter("n"):
        if n.get("id") and n.get("p"):
            parts = n.get("p").split()
            node_xy[n.get("id")] = (float(parts[0]), float(parts[1]))

    partial_rails = []
    for pb in partial_bonds:
        pa, pc = node_xy[pb.get("B")], node_xy[pb.get("E")]
        prof = _bond_stroke_profile(pa, pc, 2, pb.get("DoublePosition"))
        partial_rails.extend(prof["rails"])
        partial_rails.append((pa, pc))

    for arr in curved_arrows:
        hx, hy = map(float, arr.get("Head3D").split()[:2])
        tx, ty = map(float, arr.get("Tail3D").split()[:2])
        cx_a, cy_a = map(float, arr.get("Center3D").split()[:2])
        mx_a, my_a = map(float, arr.get("MajorAxisEnd3D").split()[:2])
        chord = math.hypot(hx - tx, hy - ty)
        assert chord >= 9.0, f"Curved arrow collapsed to tiny chord {chord:.2f} pt"

        r = math.hypot(mx_a - cx_a, my_a - cy_a)
        ang_deg = float(arr.get("AngularSize"))
        assert ang_deg <= 140.0, f"Curved arrow overly ballooned ({ang_deg:.1f} deg); expected sleeker <= 140 deg arc"
        if chord < 16.0:
            assert int(arr.get("HeadSize")) <= 880, (
                f"Short curved arrow (chord={chord:.1f} pt) should auto-scale arrowhead down, got HeadSize={arr.get('HeadSize')}"
            )
        a0 = math.atan2(-(ty - cy_a), tx - cx_a)
        sweep = math.radians(ang_deg)
        pts = [
            (cx_a + r * math.cos(a0 + sweep * k / 24), cy_a - r * math.sin(a0 + sweep * k / 24))
            for k in range(25)
        ]
        # Every segment of each curved arrow (tail to tip) must keep >= 1.2 pt air gap from
        # every partial-double solid bond and its true 0.18*L ChemDraw interior dashed rail.
        for p, q in zip(pts, pts[1:]):
            for ra, rb in partial_rails:
                assert _segment_distance(p, q, ra, rb) >= 1.2, (
                    f"Curved arrow touches/crosses partial-double bond/dashed rail ({ra}..{rb})"
                )

    # Explicit move.side / bulge / head_scale options
    bad_side = {
        **brief,
        "steps": [{
            **brief["steps"][0],
            "moves": [{**brief["steps"][0]["moves"][0], "side": "diagonal"}],
        }],
    }
    bad_rep = draw_figure(bad_side, output_path=str(tmp_path / "bad_side.cdxml"))
    assert bad_rep["ok"] is False

    bad_hs = {
        **brief,
        "steps": [{
            **brief["steps"][0],
            "moves": [{**brief["steps"][0]["moves"][0], "head_scale": 5.0}],
        }],
    }
    assert draw_figure(bad_hs, output_path=str(tmp_path / "bad_hs.cdxml"))["ok"] is False

    tuned = {
        **brief,
        "steps": [{
            **brief["steps"][0],
            "moves": [
                {**brief["steps"][0]["moves"][0], "bulge": 0.85, "head_scale": 0.72},
                {**brief["steps"][0]["moves"][1], "side": "outside", "head_scale": 0.78},
                {**brief["steps"][0]["moves"][2], "head_scale": 0.70},
            ],
        }],
    }
    tuned_rep = draw_figure(tuned, output_path=str(tmp_path / "zt_tuned.cdxml"))
    assert tuned_rep["ok"] is True, tuned_rep.get("errors")
    tuned_heads = sorted(int(a.get("HeadSize")) for a in _root(tuned_rep).iter("arrow") if a.get("AngularSize"))
    assert tuned_heads == [700, 720, 780]


def test_electrochemical_divided_cell_source_label_legend_color_and_multi_events(tmp_path):
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 520,
        "label_face": "bold",
        "condition_pill": {"fill": "#EEF2FA", "text_color": "#1F4E9E"},
        "electrochemical_cell": {
            "source_label": "I = 10 mA (C+ | Pt-)",
            "electron_flow": True,
            "divided": {"label": "membrane", "style": "dashed"},
            "anode": {
                "label": "anode",
                "color": "#336699",
                "full_height": True,
                "events": [
                    {"from": "ArOMe", "to": "[ArOMe]•+ (-e-)"},
                    {"from": "Int1", "to": "Int2+ (-e-)"},
                ],
            },
            "cathode": {
                "label": "cathode",
                "from": "2 MeOH + 2e-",
                "to": "2 MeO- + H2",
                "color": "#993333",
                "full_height": True,
            },
            "legend": {"text": "n-Bu4NPF6, MeCN", "fill": "#E5F3F1", "color": "#0F4C5C"},
        },
        "species": [
            {"id": "s1", "smiles": "COc1ccccc1", "label": "1"},
            {"id": "s2", "smiles": "COc1ccc(OC)cc1", "label": "2"},
            {"id": "s3", "smiles": "COc1ccc(C#N)cc1", "label": "3"},
        ],
        "steps": [
            {"substrates": ["s1"], "products": ["s2"], "above": ["hv, SET"]},
            {"substrates": ["s2"], "products": ["s3"], "above": ["TMSCN"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "divided_ecec.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")

    root = _root(rep)
    page = root.find("page")
    texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert any("10 mA" in txt for txt in texts), texts
    assert any("membrane" in txt for txt in texts), texts
    assert any("h\u03bd" in txt for txt in texts), texts  # hv normalized to hν

    # Divided cell emits a vertical dashed divider arrow/line
    dashed_dividers = [
        a for a in page.findall("arrow")
        if a.get("LineType") == "Dashed" and not a.get("AngularSize")
    ]
    assert len(dashed_dividers) >= 1, "Expected vertical dashed membrane divider"

    # Legend text uses requested color #0F4C5C (not default black "0")
    legend_ts = [t for t in page.findall("t") if "MeCN" in "".join(t.itertext())]
    assert legend_ts, texts
    legend_colors = {s.get("color") for s in legend_ts[0].iter("s")}
    assert legend_colors != {"0"}, f"Legend text color should apply #0F4C5C, got {legend_colors}"

    # Two anodic redox arcs + one cathodic redox arc = >= 3 curved electrode arcs
    curved = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(curved) >= 3, f"Expected >= 3 electrode redox arcs, got {len(curved)}"

    # Condition pill emitted in mechanism mode
    round_fills = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Rectangle" and g.get("RectangleType") == "RoundEdge Filled"
    ]
    assert len(round_fills) >= 1, "Expected condition_pill rounded filled rectangle in mechanism"


def test_text_formatting_hv_and_electron_superscript():
    assert normalize_condition_text("hv, 365 nm") == "h\u03bd, 365 nm"
    assert normalize_condition_text("have MeOH") == "have MeOH"
    assert normalize_condition_text("HV cell") == "HV cell"

    xml = build_formatted_s_xml("-2e-")
    root = ET.fromstring(f"<t>{xml}</t>")
    runs = [(s.get("face"), s.text) for s in root.findall("s")]
    assert any(face == "64" and txt in ("-", "\u2212") for face, txt in runs), runs


def test_one_electron_set_arrow_from_lone_pair_anion_warns_only_for_saturated_carbon(tmp_path):
    brief = {
        "kind": "mechanism",
        "species": [
            {"id": "alkox", "smiles": "CC[O-]", "label": "1"},
            {"id": "rad", "smiles": "CC[O]", "label": "2"},
        ],
        "steps": [
            {
                "substrates": ["alkox"],
                "products": ["rad"],
                "above": ["-e-"],
                "moves": [
                    {"from": {"species": "alkox", "atom": 2}, "to": {"species": "alkox", "bond": [1, 2]}, "electrons": 1},
                ],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "set_1e.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert not any("no unpaired electron" in w for w in rep["warnings"]), rep["warnings"]
