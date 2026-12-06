"""TDD tests for Track 2: catalytic cycle bug fixes and publication upgrades."""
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


def _frag_box(frag):
    pts = [tuple(map(float, n.get("p").split()[:2])) for n in frag.findall("n") if n.get("p")]
    return (min(p[0] for p in pts), min(p[1] for p in pts), max(p[0] for p in pts), max(p[1] for p in pts))


def test_catalytic_cycle_detects_ring_intermediate_regardless_of_substrate_order(tmp_path):
    # Deliberately list entering substrate ArBr BEFORE ring catalyst Pd0 in step 1!
    brief = {
        "layout": "catalytic-cycle",
        "connector_style": "curved",
        "cycle_center_text": ["Pd-catalyzed", "Suzuki-Miyaura"],
        "species": [
            {"id": "pd0", "smiles": "[Pd]", "label": "Pd(0)"},
            {"id": "arbr", "smiles": "Brc1ccccc1", "label": "ArBr"},
            {"id": "pd_ar", "smiles": "Br[Pd]c1ccccc1", "label": "I"},
            {"id": "bor", "smiles": "OB(O)c1ccc(C)cc1", "label": "Ar'B(OH)2"},
            {"id": "pd_bi", "smiles": "Cc1ccc([Pd]c2ccccc2)cc1", "label": "II"},
            {"id": "prod", "smiles": "Cc1ccc(-c2ccccc2)cc1", "label": "product"},
        ],
        "steps": [
            {"substrates": ["arbr", "pd0"], "products": ["pd_ar"], "above": ["OA"]},
            {"substrates": ["bor", "pd_ar"], "products": ["pd_bi"], "above": ["TM"], "below": ["base"]},
            {"substrates": ["pd_bi"], "products": ["prod", "pd0"], "above": ["RE"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "order_indep.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["layout"] == "catalytic-cycle"
    assert rep["readback"]["status"] == "matched"
    assert rep["checks_passed"] is True, rep.get("warnings")

    root = _root(rep)
    page = root.find("page")
    # Ensure cycle_center_text does not collide with any other <t> element (such as "base")
    texts = []
    for t in page.findall("t"):
        bb = t.get("BoundingBox")
        if bb:
            texts.append(("".join(t.itertext()).strip(), tuple(map(float, bb.split()[:4]))))
    center_t = [b for txt, b in texts if "Suzuki" in txt]
    base_t = [b for txt, b in texts if "base" in txt]
    assert center_t and base_t, texts
    c_box, b_box = center_t[0], base_t[0]
    overlaps = not (c_box[2] < b_box[0] or b_box[2] < c_box[0] or c_box[3] < b_box[1] or b_box[3] < c_box[1])
    assert not overlaps, f"cycle_center_text {c_box} overlaps below-text {b_box}"
    # Verify Pd(0) is on the ring (near the top 12 o'clock) and ArBr is outside as an entering side species!
    label_pos = {
        "".join(t.itertext()).strip(): tuple(map(float, t.get("p").split()[:2]))
        for t in page.findall("t") if t.get("p")
    }
    ring_cx, ring_cy = (c_box[0] + c_box[2]) / 2.0, (c_box[1] + c_box[3]) / 2.0
    d_pd0 = math.hypot(label_pos["Pd(0)"][0] - ring_cx, label_pos["Pd(0)"][1] - ring_cy)
    d_arbr = math.hypot(label_pos["ArBr"][0] - ring_cx, label_pos["ArBr"][1] - ring_cy)
    assert d_arbr > d_pd0 + 18.0, f"Expected ArBr outside ring (d={d_arbr:.1f}) and Pd(0) on ring (d={d_pd0:.1f})"


def test_catalytic_cycle_multi_entering_species_fan_out_without_crossing(tmp_path):
    brief = {
        "layout": "catalytic-cycle",
        "connector_style": "curved",
        "species": [
            {"id": "c1", "smiles": "[Ni]", "label": "Ni(0)"},
            {"id": "c2", "smiles": "Br[Ni]c1ccccc1", "label": "I"},
            {"id": "c3", "smiles": "C[Ni]c1ccccc1", "label": "II"},
            {"id": "sub1", "smiles": "Brc1ccccc1", "label": "1"},
            {"id": "sub2", "smiles": "C[Mg]Br", "label": "2"},
            {"id": "sub3", "smiles": "C1CCOC1", "label": "THF"},
            {"id": "prod", "smiles": "Cc1ccccc1", "label": "3"},
        ],
        "steps": [
            {"substrates": ["c1", "sub1"], "products": ["c2"], "above": ["OA"]},
            {"substrates": ["c2", "sub2", "sub3"], "products": ["c3"], "above": ["transmetalation"]},
            {"substrates": ["c3"], "products": ["c1", "prod"], "above": ["RE"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "fan_out.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert not any("crosses a name or structure" in w for w in rep["warnings"]), rep["warnings"]


def test_catalytic_cycle_off_cycle_branch_and_text_peel_arcs(tmp_path):
    brief = {
        "layout": "catalytic-cycle",
        "connector_style": "curved",
        "cycle_center_text": ["Photoredox / Ni"],
        "species": [
            {"id": "pre", "smiles": "Cl[Ni]Cl", "label": "NiCl2"},
            {"id": "c1", "smiles": "[Ni]", "label": "Ni(0)"},
            {"id": "c2", "smiles": "Br[Ni]c1ccccc1", "label": "Ni(II)"},
            {"id": "c3", "smiles": "C[Ni](Br)c1ccccc1", "label": "Ni(III)"},
            {"id": "off", "smiles": "Br[Ni]Br", "label": "resting"},
        ],
        "steps": [
            {"substrates": ["pre"], "products": ["c1"], "entry": True, "above": ["Zn"]},
            {
                "substrates": ["c1"],
                "products": ["c2"],
                "above": ["OA"],
                "enter_text": ["Ar-Br"],
            },
            {
                "substrates": ["c2"],
                "products": ["c3"],
                "above": ["radical capture"],
                "enter_text": ["Me•"],
            },
            {
                "substrates": ["c3"],
                "products": ["c1"],
                "above": ["RE / SET"],
                "leave_text": ["Ar-Me", "-e-"],
            },
            {
                "substrates": ["c2"],
                "products": ["off"],
                "off_cycle": True,
                "arrow": "reversible",
                "above": ["comprop."],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "off_cycle_peel.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["layout"] == "catalytic-cycle"
    assert rep["checks_passed"] is True, rep.get("warnings")

    root = _root(rep)
    page = root.find("page")
    texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert any("Ar-Br" in txt for txt in texts), texts
    assert any("Ar-Me" in txt for txt in texts), texts
    assert any("resting" in txt for txt in texts), texts
    # 3 main cycle arcs + 4 curved text peel-in/out arcs >= 7 curved arcs
    curved = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(curved) >= 7, f"Expected >= 7 curved arcs (3 cycle + 4 text peel), got {len(curved)}"


def test_draw_figure_supports_organometallic_multi_attachments(tmp_path):
    brief = {
        "species": [
            {
                "id": "cp_rh",
                "smiles": "[cH-]1cccc1.[Rh+]",
                "label": "CpRh",
                "multi_attachments": [{"atoms": [0, 1, 2, 3, 4], "to": 5}],
            },
            {
                "id": "prod",
                "smiles": "[cH-]1cccc1.[Rh](Cl)",
                "label": "CpRhCl",
                "multi_attachments": [{"atoms": [0, 1, 2, 3, 4], "to": 5}],
            },
        ],
        "steps": [
            {"substrates": ["cp_rh"], "products": ["prod"], "above": ["Cl-"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "cp_rh.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    root = _root(rep)
    ma_nodes = [n for n in root.iter("n") if n.get("NodeType") == "MultiAttachment"]
    assert len(ma_nodes) == 2, f"Expected 2 MultiAttachment nodes, got {len(ma_nodes)}"
    for ma in ma_nodes:
        assert len((ma.get("Attachments") or "").split()) == 5
