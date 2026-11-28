"""Regression tests for textbook native objects and geometry gates (Phase A & B)."""
from __future__ import annotations

import sys
from pathlib import Path
from xml.etree import ElementTree as ET

SKILL_SCRIPTS = Path(__file__).resolve().parents[2] / "skill" / "chemdraw" / "scripts"
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

import acs_builder
from cdxml_toolkit import cdxml_check


def test_acs_builder_curved_arrow_emits_native_editable_arc_arrow():
    fig = acs_builder.Fig()
    fig.mol("[OH-]", at=(80, 100))
    fig.mol("CBr", at=(150, 100))
    fig.curved_arrow(start=(86, 90), end=(142, 90), bend=16, electrons=2, color="#336699")
    fig.curved_arrow(start=(145, 90), end=(95, 90), bend=-14, electrons=1, color="#FF6600")
    cdxml = fig.to_cdxml()
    root = ET.fromstring(cdxml.split("\n", 2)[2])

    arc_arrows = [a for a in root.iter("arrow") if a.get("AngularSize") and a.get("Center3D")]
    assert len(arc_arrows) == 2
    assert any(a.get("ArrowheadHead") == "Full" or a.get("ArrowheadTail") == "Full" for a in arc_arrows)
    assert any(a.get("ArrowheadHead") == "HalfLeft" or a.get("ArrowheadTail") == "HalfLeft" for a in arc_arrows)
    # No legacy <curve> emitted for standard start/end curved arrows
    assert not [c for c in root.iter("curve") if c.get("ArrowheadHead") or c.get("ArrowheadTail")]

    chk = cdxml_check.check_cdxml(cdxml)
    assert chk["ok"], chk["errors"]


def test_acs_builder_short_curved_arrow_uses_uniform_head_bezier():
    """Short intramolecular curved arrows (< 21.5 pt arc length) auto-emit an exact cubic Bezier
    <curve CurveType="8"> so ChemDraw renders a full, uniform ACS 1996 arrowhead rather than
    proportionally crushing the head on short <arrow AngularSize> arcs."""
    fig = acs_builder.Fig()
    fig.mol("CC=O", at=(100, 100))
    fig.curved_arrow(start=(95, 80), end=(105, 80), bend=3.8, electrons=2)
    cdxml = fig.to_cdxml()
    root = ET.fromstring(cdxml.split("\n", 2)[2])

    short_curves = [c for c in root.iter("curve") if c.get("CurveType") == "8" and c.get("ArrowheadHead") == "Full"]
    assert len(short_curves) == 1
    assert len(short_curves[0].get("CurvePoints", "").split()) == 12
    chk = cdxml_check.check_cdxml(cdxml, palette=None)
    assert chk["ok"], chk["errors"]


def test_acs_builder_radicals_and_lone_pairs_use_native_symbols_not_text():
    fig = acs_builder.Fig()
    fig.mol("C", at=(100, 100), radicals={0}, lone_pairs=[(0, "right")], label_text={0: "CH{sub:3}"})
    cdxml = fig.to_cdxml()
    root = ET.fromstring(cdxml.split("\n", 2)[2])

    rad_nodes = [n for n in root.iter("n") if n.get("Radical") == "Doublet"]
    assert len(rad_nodes) == 1
    symbols = [g.get("SymbolType") for g in root.iter("graphic") if g.get("GraphicType") == "Symbol"]
    assert "Electron" in symbols
    assert "LonePair" in symbols
    # Never emit fake bullet dot or bold colon text
    all_text = "".join("".join(t.itertext()) for t in root.iter("t"))
    assert "\u2022" not in all_text
    assert ":" not in all_text

    chk = cdxml_check.check_cdxml(cdxml)
    assert chk["ok"], chk["errors"]


def test_cdxml_check_catches_slanted_brackets_tiny_ovals_and_over_180_arcs():
    bad_xml = """<?xml version="1.0" encoding="UTF-8"?>
<CDXML BondLength="14.4" LineWidth="0.6" BoldWidth="2.0" HashSpacing="2.5" MarginWidth="1.6"
       LabelSize="10" CaptionSize="10" ChainAngle="120">
  <colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/></colortable>
  <fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
  <page id="1" Width="500" Height="400">
    <graphic id="10" GraphicType="Bracket" BracketType="Square" BoundingBox="100 80 105 140" LipSize="5"/>
    <graphic id="11" GraphicType="Oval" OvalType="Circle" BoundingBox="150 100 152 102"/>
    <arrow id="12" FillType="None" LineWidth="0.6" ArrowheadHead="Full" ArrowheadType="Solid"
           HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250"
           AngularSize="210.0" Head3D="120 100 0" Tail3D="100 100 0"
           Center3D="110 100 0" MajorAxisEnd3D="120 100 0" MinorAxisEnd3D="110 90 0"/>
    <graphic id="13" GraphicType="Symbol" SymbolType="CirclePlus" BoundingBox="200 100 206 106"/>
    <graphic id="14" GraphicType="Symbol" SymbolType="CircleMinus" BoundingBox="202 100 208 106"/>
  </page>
</CDXML>"""
    res = cdxml_check.check_cdxml(bad_xml)
    err_codes = {e["code"] for e in res["errors"]}
    warn_codes = {w["code"] for w in res["warnings"]}
    assert "bracket_slanted" in err_codes
    assert "decorative_oval_mark" in err_codes
    assert "arc_angle_over_180" in err_codes
    assert "mark_overlap" in warn_codes


def test_scope_auto_enables_native_variable_attachment_for_aromatic_header_r(tmp_path):
    from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure

    brief = {
        "kind": "scope",
        "title": "",
        "highlight_varying": "#DC3220",
        "header": {
            "substrates": [{"smiles": "Nc1ccc([*:1])cc1I", "label": "1a-d"}],
            "products": [{"smiles": "O=C(Nc1ccccc1)c1nc2cc([*:1])ccc2s1", "label": "3a-t"}],
        },
        "species": [
            {"id": "3a", "smiles": "Cc1ccc(NC(=O)c2nc3ccccc3s2)cc1", "label": "3a", "values": {"yield": "64%"}},
            {"id": "3b", "smiles": "Cc1cccc(NC(=O)c2nc3ccccc3s2)c1", "label": "3b", "values": {"yield": "64%"}},
        ],
    }
    res = draw_figure(brief, output_path=str(tmp_path / "auto_va"))
    assert res["ok"] is True, res
    assert res["readback"]["status"] == "matched", res["readback"]
    page_xml = (tmp_path / "auto_va" / res["pages"][0]["file"]).read_text(encoding="utf-8")
    root = ET.fromstring(page_xml.split("\n", 2)[2] if page_xml.startswith("<?xml") and "<!DOCTYPE" in page_xml[:200] else page_xml)
    vas = [n for n in root.iter("n") if n.get("NodeType") == "VariableAttachment"]
    assert len(vas) == 2
    assert all(len((n.get("Attachments") or "").split()) >= 2 for n in vas)
    assert not any(n.get("Visible") == "no" for n in root.iter("n"))

    # Explicit opt-out keeps standard fixed single-carbon attachment
    brief_fixed = {**brief, "rmark_in_ring": False}
    res_fixed = draw_figure(brief_fixed, output_path=str(tmp_path / "fixed_r"))
    assert res_fixed["ok"] is True, res_fixed
    fixed_xml = (tmp_path / "fixed_r" / res_fixed["pages"][0]["file"]).read_text(encoding="utf-8")
    assert 'NodeType="VariableAttachment"' not in fixed_xml


def test_acs_builder_variable_attachments_emits_native_cdxml():
    fig = acs_builder.Fig()
    fig.mol("Nc1ccccc1I", at=(100, 100), variable_attachments=[{"label": "R\u00b9", "ring_index": 0, "side": "left", "color": "#FF6600"}])
    cdxml = fig.to_cdxml()
    root = ET.fromstring(cdxml.split("\n", 2)[2])
    vas = [n for n in root.iter("n") if n.get("NodeType") == "VariableAttachment"]
    assert len(vas) == 1
    assert len((vas[0].get("Attachments") or "").split()) == 4
    rnodes = [n for n in root.iter("n") if n.get("NodeType") == "GenericNickname" and n.get("GenericNickname") == "R1"]
    assert len(rnodes) == 1
    chk = cdxml_check.check_cdxml(cdxml)
    assert chk["ok"], chk["errors"]


def test_acs_builder_mechanism_primitives_and_partial_double_readback():
    from cdxml_toolkit.chemistry_semantics import read_fragments

    fig = acs_builder.Fig()
    pts = fig.mol(
        "C1CC[O+]C1[*:2]",
        at=(100, 100),
        labels={2: "Y"},
        label_text={0: "X"},
        bond_orders={2: "2", 4: "1.5", 5: "1.5"},
        double_pos={2: "Left", 4: "Left", 5: "Left"},
        hide_charge_label=True,
    )
    fig.generic_ring(pts[0], pts[1], away=pts[3], members=6)
    fig.pi_coord(((pts[0][0] + pts[1][0]) / 2, (pts[0][1] + pts[1][1]) / 2), (60, 130))
    fig.branch_arrow((150, 100), (165, 88), bend=-5.0, label="[Au]")
    nw = fig.newman(240, 110, front_labels={0: "[Rh]", 1: "Ar", 2: "CO{sub:2}Me"}, rear_labels={0: "H"})
    fig.steric_clash(pts[0], nw["front"][0], color="#FF0000")
    fig.bifurcated_eq_arrow((180, 140), (180, 165), (155, 185), (205, 185))

    cdxml = fig.to_cdxml()
    root = ET.fromstring(cdxml.split("\n", 2)[2])
    # Partial double bonds written as Order="2" Display2="Dash"
    partial_bonds = [b for b in root.iter("b") if b.get("Order") == "2" and b.get("Display2") == "Dash"]
    assert len(partial_bonds) == 2
    # Dashed generic ring curve
    assert any(c.get("LineType") == "Dashed" and c.get("CurveType") == "2" for c in root.iter("curve"))
    # Editable branch arc arrow
    assert any(a.get("AngularSize") and a.get("Center3D") for a in root.iter("arrow"))
    # RDKit readback succeeds despite two delocalized partial-double bonds on one carbon
    frags = read_fragments(cdxml)
    assert len(frags) == 1
    chk = cdxml_check.check_cdxml(cdxml, palette=None)
    assert chk["ok"], chk["errors"]


def test_beilstein_scope_font_size_parity_and_ortho_cf3_clearance(tmp_path):
    """Abbreviated groups (Me/OMe/CF3) and VariableAttachment R1 must match sibling atom label size,
    and ortho-CF3 in 3k must flip away from the amide carbonyl O rather than colliding with it."""
    import math
    from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure

    abbr = ["Me", "OMe", "CF3"]
    brief = {
        "kind": "scope",
        "title": "",
        "style": "beilstein_joc",
        "width_mm": 240,
        "height_mm": 180,
        "columns": 2,
        "highlight_varying": "#DC3220",
        "depiction_rotation": 180,
        "fields": [{"key": "yield", "label": "Yield", "inline": True, "hide_label": True}],
        "header": {
            "substrates": [{"smiles": "Nc1ccc([*:1])cc1I", "label": "1a-d"}],
            "products": [{"smiles": "O=C(N[*:2])c1nc2cc([*:1])ccc2s1", "label": "3a-t"}],
        },
        "species": [
            {"id": "3a", "label": "3a", "smiles": "Cc1ccc(NC(=O)c2nc3ccccc3s2)cc1", "values": {"yield": "64%"}, "abbreviate": abbr},
            {"id": "3k", "label": "3k", "smiles": "O=C(Nc1ccccc1C(F)(F)F)c1nc2ccccc2s1", "values": {"yield": "63%"}, "abbreviate": abbr},
        ],
    }
    res = draw_figure(brief, output_path=str(tmp_path / "bjoc_parity"))
    assert res["ok"] is True, res
    page_xml = (tmp_path / "bjoc_parity" / res["pages"][0]["file"]).read_text(encoding="utf-8")
    root = ET.fromstring(page_xml.split("\n", 2)[2] if page_xml.startswith("<?xml") and "<!DOCTYPE" in page_xml[:200] else page_xml)

    # Every fragment's R1 / Me / CF3 nodes must have the same font size as sibling heteroatom labels
    for frag in root.iter("fragment"):
        sibling_sizes = set()
        target_sizes = set()
        for n in frag.findall("n"):
            nt = n.get("NodeType")
            runs = [s for s in n.iter("s") if s.get("size")]
            if not runs:
                continue
            txt = "".join(s.text or "" for s in runs)
            if nt in ("Fragment", "GenericNickname") and any(tok in txt for tok in ("R", "Me", "CF")):
                target_sizes.update(float(s.get("size")) for s in runs)
            elif nt is None:
                sibling_sizes.update(float(s.get("size")) for s in runs)
        if sibling_sizes and target_sizes:
            assert target_sizes == sibling_sizes, f"Font size mismatch: targets={target_sizes} vs siblings={sibling_sizes}"

    # Verify ortho-CF3 node in 3k sits well clear of the amide carbonyl O (> 1.4 * bond_length)
    bond_len = float(root.get("BondLength") or 14.4)
    checked_cf3 = False
    for frag in root.iter("fragment"):
        cf3_nodes = [
            n for n in frag.findall("n")
            if n.get("NodeType") == "Fragment"
            and any(tok in "".join(s.text or "" for s in n.iter("s")) for tok in ("CF", "F3C"))
        ]
        o_nodes = [n for n in frag.findall("n") if n.get("Element") == "8"]
        if cf3_nodes and o_nodes:
            checked_cf3 = True
            cx, cy = (float(v) for v in cf3_nodes[0].get("p").split())
            ox, oy = (float(v) for v in o_nodes[0].get("p").split())
            dist = math.hypot(cx - ox, cy - oy)
            assert dist >= 1.8 * bond_len, f"ortho-CF3 too close to carbonyl O: {dist:.2f} pt (bond_len={bond_len})"
    assert checked_cf3, "Expected to find CF3 + carbonyl O fragment for 3k"


def test_ring_fills_emit_curvetype_129_in_draw_figure_and_acs_builder(tmp_path):
    from cdxml_toolkit.mcp_runtime import figure_draw

    brief = {
        "species": [
            {
                "id": "ArBr",
                "smiles": "c1ccccc1Br",
                "label": "1",
                "ring_fills": [{"ring_index": 0, "color": "pastel_blue", "style": "polygon", "inset": 1.0}],
            },
            {
                "id": "ArOH",
                "smiles": "c1ccccc1O",
                "label": "2",
            },
        ],
        "steps": [{"substrates": ["ArBr"], "products": ["ArOH"]}],
    }
    out_path = tmp_path / "ring_fill_scheme.cdxml"
    report = figure_draw.draw_figure(brief, output_path=str(out_path))
    assert report["ok"], report
    root = ET.parse(report["output_path"]).getroot()
    df_curves = [c for c in root.iter("curve") if c.get("Closed") == "yes" and c.get("FillType") == "Solid"]
    assert df_curves and all(c.get("CurveType") == "129" for c in df_curves)
    df_chk = cdxml_check.check_cdxml(report["output_path"], palette=None)
    assert df_chk["ok"], df_chk["errors"]

    fig = acs_builder.Fig()
    fig.mol(
        "c1ccccc1O",
        at=(150, 120),
        ring_fills=[{"ring_index": 0, "color": "pastel_blue", "style": "polygon", "inset": 1.0}],
    )
    cdxml = fig.to_cdxml()
    fig_root = ET.fromstring(cdxml.split("\n", 2)[2])
    fig_curves = [c for c in fig_root.iter("curve") if c.get("Closed") == "yes" and c.get("FillType") == "Solid"]
    assert fig_curves and all(c.get("CurveType") == "129" for c in fig_curves)
    fig_chk = cdxml_check.check_cdxml(cdxml, palette=None)
    assert fig_chk["ok"], fig_chk["errors"]


def test_markush_arc_emits_curvetype_0(tmp_path):
    from cdxml_toolkit.mcp_runtime.markush_tools import markush_compile

    spec_path = Path(__file__).resolve().parents[2] / "skill" / "chemdraw" / "assets" / "markush" / "indole-macrocycle.json"
    out_dir = tmp_path / "markush_out"
    res = markush_compile(str(spec_path), str(out_dir), render=False)
    assert res["ok"], res
    cdxml_path = out_dir / "markush.cdxml"
    root = ET.parse(cdxml_path).getroot()
    curves = list(root.iter("curve"))
    assert curves, "Expected arc <curve> elements in indole macrocycle Markush output"
    assert all(c.get("CurveType") == "0" for c in curves)
    chk = cdxml_check.check_cdxml(str(cdxml_path), palette=None, ignore=("bond_length", "setting"))
    assert chk["ok"], chk["errors"]
    assert not [e for e in chk["errors"] if e.get("code") == "curve_type_missing"], chk["errors"]


def test_optimization_table_preview_asset_header_clear_of_rule(tmp_path):
    spec_path = Path(__file__).resolve().parents[2] / "skill" / "chemdraw" / "assets" / "preview" / "optimization-table.json"
    out_path = acs_builder.build_from_spec(spec_path, tmp_path / "optimization_table.cdxml")
    chk = cdxml_check.check_cdxml(str(out_path), palette=None)
    assert chk["ok"], chk["errors"]
    overlaps = [w for w in chk["warnings"] if w.get("code") == "text_over_ink"]
    assert not overlaps, overlaps
