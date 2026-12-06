"""TDD tests for Track 3: multi-step total synthesis (serpentine wrap fix, co-substrate
preservation on wrapped rows, top-level abbreviate + protecting groups, condition_key legend,
and convergent scheme fidelity).
"""
from __future__ import annotations

import xml.etree.ElementTree as ET

import pytest

from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")


def _root(report):
    return ET.parse(report["output_path"]).getroot()


def test_serpentine_total_synthesis_does_not_crash_preserves_cosubstrates_and_arrow_style(tmp_path):
    brief = {
        "wrap": "serpentine",
        "max_width": 440,
        "label_face": "bold",
        "abbreviate": ["OTBS", "OPMB", "OMOM", "OTBDPS"],
        "species": [
            {"id": "s1", "smiles": "O=CC1CCC(O[Si](C)(C)C(C)(C)C)CC1", "label": "1"},
            {"id": "s2", "smiles": "OC(C)C1CCC(O[Si](C)(C)C(C)(C)C)CC1", "label": "2"},
            {"id": "s3", "smiles": "COc1ccc(COC(C)C2CCC(O[Si](C)(C)C(C)(C)C)CC2)cc1", "label": "3"},
            {"id": "s4", "smiles": "COc1ccc(COC(C)C2CCC(O)CC2)cc1", "label": "4"},
            {"id": "co", "smiles": "C=CC(=O)Cl", "label": "5"},
            {"id": "s5", "smiles": "COc1ccc(COC(C)C2CCC(OC(=O)C=C)CC2)cc1", "label": "6"},
            {"id": "s6", "smiles": "CC(O)C1CCC(OC(=O)C=C)CC1", "label": "7"},
        ],
        "steps": [
            {"substrates": ["s1"], "products": ["s2"], "above": ["MeMgBr, THF"], "below": ["0 °C, 91%"]},
            {"substrates": ["s2"], "products": ["s3"], "above": ["PMBCl, NaH"], "below": ["DMF, 86%"]},
            {
                "substrates": ["s3"],
                "products": ["s4"],
                "arrow": "reversible",
                "above": ["TBAF (1.2 equiv)", "THF, rt, 3 h"],
                "below": ["AcOH workup", "94%"],
            },
            # Co-substrate "co" on wrapped Row 2 step 1 must NOT be dropped!
            {"substrates": ["s4", "co"], "products": ["s5"], "above": ["Et3N, DMAP"], "below": ["CH2Cl2, 88%"]},
            {"substrates": ["s5"], "products": ["s6"], "above": ["DDQ, H2O"], "below": ["CH2Cl2, 82%"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "serp_ts.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    assert rep["checks_passed"] is True, rep.get("warnings")

    root = _root(rep)
    page = root.find("page")
    # Every species including co-substrate "5" (co) is drawn!
    texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert "5" in texts, f"Wrapped-row co-substrate label '5' missing from {texts}"
    # Vertical transition arrow preserved reversible equilibrium style
    eq_arrows = [
        a for a in page.findall("arrow")
        if a.get("ArrowheadHead") == "HalfLeft" and a.get("ArrowheadTail") == "HalfLeft"
    ]
    assert len(eq_arrows) >= 1, "Expected vertical reversible transition arrow in serpentine route"


def test_total_synthesis_condition_key_and_new_protecting_group_abbreviations(tmp_path):
    brief = {
        "wrap": "continue",
        "max_width": 460,
        "label_face": "bold",
        "abbreviate": ["OTES", "OPMB", "OMOM", "OPiv", "OSEM"],
        "condition_key": {
            "a": "TESCl, imidazole, DMF, rt, 95%",
            "b": "MOMCl, i-Pr2NEt, CH2Cl2, 0 °C to rt, 89%",
            "c": "PivCl, Et3N, DMAP, CH2Cl2, 92%",
        },
        "species": [
            {"id": "a1", "smiles": "OCCC(O)CC(O)c1ccccc1", "label": "10"},
            {"id": "a2", "smiles": "CC[Si](CC)(CC)OCCC(O)CC(O)c1ccccc1", "label": "11"},
            {"id": "a3", "smiles": "CC[Si](CC)(CC)OCCC(OCOC)CC(O)c1ccccc1", "label": "12"},
            {"id": "a4", "smiles": "CC[Si](CC)(CC)OCCC(OCOC)CC(OC(=O)C(C)(C)C)c1ccccc1", "label": "13"},
        ],
        "steps": [
            {"substrates": ["a1"], "products": ["a2"], "above": ["(a)"], "yield": "95%"},
            {"substrates": ["a2"], "products": ["a3"], "above": ["(b)"], "yield": "89%"},
            {"substrates": ["a3"], "products": ["a4"], "above": ["(c)"], "yield": "92%"},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "cond_key.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    assert rep["checks_passed"] is True, rep.get("warnings")

    root = _root(rep)
    page = root.find("page")
    texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert any("TESCl" in txt for txt in texts), texts
    assert any("MOMCl" in txt for txt in texts), texts
    assert any("PivCl" in txt for txt in texts), texts

    frag_labels = [
        "".join(t.itertext()).strip()
        for f in page.findall("fragment")
        for n in f.findall("n")
        for t in n.findall("t")
    ]
    assert any(lbl in ("OTES", "TESO") for lbl in frag_labels), frag_labels
    assert any(lbl in ("OMOM", "MOMO") for lbl in frag_labels), frag_labels
    assert any(lbl in ("OPiv", "PivO") for lbl in frag_labels), frag_labels


def test_convergent_total_synthesis_preserves_abbreviations_and_readback(tmp_path):
    brief = {
        "label_face": "bold",
        "abbreviate": ["OTBS", "OPMB"],
        "species": [
            {"id": "a1", "smiles": "OCCC1CC1", "label": "1"},
            {"id": "a2", "smiles": "CC(C)(C)[Si](C)(C)OCCC1CC1", "label": "2"},
            {"id": "b1", "smiles": "OCCc1ccc(Br)cc1", "label": "3"},
            {"id": "b2", "smiles": "COc1ccc(COCCc2ccc(Br)cc2)cc1", "label": "4"},
            {"id": "p", "smiles": "COc1ccc(COCCc2ccc(CCC(O[Si](C)(C)C(C)(C)C)C3CC3)cc2)cc1", "label": "5"},
        ],
        "steps": [
            {"substrates": ["a1"], "products": ["a2"], "above": ["TBSCl, imid."]},
            {"substrates": ["b1"], "products": ["b2"], "above": ["PMBCl, NaH"]},
            {"substrates": ["a2", "b2"], "products": ["p"], "above": ["Pd(PPh3)4, K2CO3"]},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "conv_ts.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["layout"] == "convergent"
    assert rep["readback"]["status"] == "matched", rep["readback"]
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    frag_labels = [
        "".join(t.itertext()).strip()
        for f in root.find("page").findall("fragment")
        for n in f.findall("n")
        for t in n.findall("t")
    ]
    assert any(lbl in ("OTBS", "TBSO") for lbl in frag_labels), frag_labels
    assert any(lbl in ("OPMB", "PMBO") for lbl in frag_labels), frag_labels
