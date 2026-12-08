"""TDD tests for Track 4: publication-grade condition optimization tables (kind: "table")."""
from __future__ import annotations

import xml.etree.ElementTree as ET

import pytest

from cdxml_toolkit.cdxml_check import check_cdxml
from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")


def _root(report):
    return ET.parse(report["output_path"]).getroot()


def test_optimization_table_shaded_fill_boxed_and_word_wrapped_footnotes(tmp_path):
    out = tmp_path / "shaded_table.cdxml"
    brief = {
        "kind": "table",
        "panel_label": "a",
        "title": "Optimization of reaction conditions",
        "max_width": 440,
        "header": {
            "bond_scale": 0.9,
            "substrates": [{"smiles": "Brc1ccccc1", "label": "1a"}],
            "products": [{"smiles": "Cc1ccccc1", "label": "2a"}],
            "above": ["[Pd], ligand"],
            "below": ["base, solvent, 80 °C"],
        },
        "columns": [
            {"key": "entry", "label": "Entry", "align": "center"},
            {"key": "variation", "label": "Variation from standard conditions", "align": "left"},
            {"key": "yield", "label": "Yield (%)^a", "align": "center"},
        ],
        "rows": [
            {"entry": "1", "variation": "none (standard conditions)", "yield": "94^b", "highlight": "shaded"},
            {"entry": "2", "variation": "K3PO4 instead of Cs2CO3 in 1,4-dioxane at 100 °C", "yield": "78"},
            {"entry": "3", "variation": "without Pd catalyst", "yield": {"text": "n.d.", "color": "#808080"}},
            {"entry": "4", "variation": "MeCN as solvent", "yield": "82", "highlight": "boxed"},
        ],
        "footnotes": [
            "^a Standard conditions: 1a (0.20 mmol), Pd(OAc)2 (5 mol %), XPhos (10 mol %), Cs2CO3 (2.0 equiv), THF (2.0 mL), 80 °C, 12 h; yield determined by 1H NMR using mesitylene as internal standard.",
            "^b Isolated yield.",
        ],
    }
    rep = draw_figure(brief, str(out), render=False)
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"

    root = _root(rep)
    page = root.find("page")
    # Shaded row emits Filled solid rectangle with Center3D in background; boxed emits unfilled rectangle
    rects = [g for g in page.findall("graphic") if g.get("GraphicType") == "Rectangle"]
    filled_rects = [g for g in rects if g.get("FillType") == "Solid" and "Filled" in (g.get("RectangleType") or "")]
    unfilled_rects = [g for g in rects if g.get("FillType") != "Solid"]
    assert len(filled_rects) == 1, f"Expected 1 solid-filled shaded row rect, got {len(filled_rects)}"
    assert filled_rects[0].get("Center3D"), "Filled rectangle must carry Center3D for native ChemDraw"
    assert len(unfilled_rects) == 1, f"Expected 1 unfilled boxed row rect, got {len(unfilled_rects)}"

    # Word-aware footnote wrapping: never split English words like "internal" or "standard" mid-word
    foot_texts = ["".join(t.itertext()).strip() for t in page.findall("t") if t.get("p")]
    joined_foots = "\n".join(foot_texts)
    assert "internal" in joined_foots and "standard" in joined_foots and "mesitylene" in joined_foots, joined_foots

    # Panel label "a" rendered alongside title
    assert any("Optimization" in txt for txt in foot_texts)

    # Header reaction centered above wider table (mid-x of header frags near mid-x of table)
    frags = page.findall("fragment")
    h_xs = [float(n.get("p").split()[0]) for f in frags for n in f.findall("n") if n.get("p")]
    h_mid = (min(h_xs) + max(h_xs)) / 2.0
    rules = [
        a for a in page.findall("arrow")
        if a.get("ArrowheadHead") == "None" and a.get("Tail3D") and a.get("Head3D")
    ]
    t_xs = [float(a.get(k).split()[0]) for a in rules for k in ("Tail3D", "Head3D")]
    t_mid = (min(t_xs) + max(t_xs)) / 2.0
    assert abs(h_mid - t_mid) <= 25.0, f"Header mid={h_mid:.1f} should be centered over table mid={t_mid:.1f}"


def test_optimization_table_column_groups_section_dividers_ligands_and_max_width_wrap(tmp_path):
    out = tmp_path / "jacs_table.cdxml"
    brief = {
        "kind": "table",
        "title": "Ligand and solvent screening",
        "max_width": 420,
        "header": {
            "substrates": [{"smiles": "Brc1ccccc1", "label": "1"}],
            "products": [{"smiles": "COc1ccccc1", "label": "2"}],
            "above": ["[Pd] (2 mol %), L (4 mol %)"],
            "below": ["MeOH, base, 60 °C"],
        },
        "ligands": [
            {"id": "L1", "smiles": "c1ccc(P(c2ccccc2)c2ccccc2)cc1", "label": "L1 (PPh3)"},
            {"id": "L2", "smiles": "CC(C)P(C(C)C)c1ccccc1", "label": "L2"},
            {"id": "L3", "smiles": "CP(C)c1ccc(OC)cc1", "label": "L3"},
        ],
        "column_groups": [
            {"label": "Yield (%)", "columns": ["y2", "y3"]},
        ],
        "columns": [
            {"key": "entry", "label": "Entry"},
            {"key": "ligand", "label": "Ligand"},
            {"key": "cond", "label": "Deviation from standard conditions", "align": "left"},
            {"key": "y2", "label": "2"},
            {"key": "y3", "label": "3"},
            {"key": "ee", "label": "ee\n(%)"},
        ],
        "rows": [
            {"section": "Ligand screening"},
            {"entry": "1", "ligand": "L1", "cond": "standard conditions", "y2": "42", "y3": "15", "ee": "64"},
            {"entry": "2", "ligand": "L2", "cond": "standard conditions", "y2": "76", "y3": "8", "ee": "88"},
            {"entry": "3", "ligand": "L3", "cond": "standard conditions (optimal)", "y2": {"text": "95", "bold": True, "color": "#0072B2"}, "y3": "<2", "ee": "97", "highlight": "shaded"},
            {"divider": "dashed"},
            {"section": "Control experiments"},
            {"entry": "4", "ligand": "-", "cond": "without ligand or base additive in anhydrous THF at 80 °C", "y2": "n.d.", "y3": "-", "ee": "-"},
        ],
        "footnotes": ["^a Yields determined by GC using dodecane as internal standard."],
    }
    rep = draw_figure(brief, str(out), render=False)
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    # 2 header structures + 3 ligand structures = 5 structures read back!
    assert rep["readback"]["structures_drawn"] == 5, rep["readback"]
    # Automatic column wrapping keeps table within max_width budget (no overflow warning!)
    assert not any("exceeds max_width" in w for w in rep["warnings"]), rep["warnings"]

    root = _root(rep)
    page = root.find("page")
    texts = ["".join(t.itertext()).strip() for t in page.findall("t")]
    assert any("Yield (%)" in txt for txt in texts), texts
    assert any("Ligand screening" in txt for txt in texts), texts
    assert any("Control experiments" in txt for txt in texts), texts
    assert any("L1 (PPh3)" in txt for txt in texts), texts
    # Dashed divider line emitted
    dashed_lines = [a for a in page.findall("arrow") if a.get("ArrowheadHead") == "None" and a.get("LineType") == "Dashed"]
    assert len(dashed_lines) >= 1, "Expected dashed divider rule"

    chk = check_cdxml(out, profile="acs1996", allow_sizes=(8, 9))
    non_palette_errors = [e for e in chk["errors"] if e["code"] != "palette"]
    assert not non_palette_errors, non_palette_errors
    assert not any(w["code"] == "text_over_ink" for w in chk["warnings"]), chk["warnings"]


def test_optimization_table_grid_style_draws_vertical_rules(tmp_path):
    out = tmp_path / "grid_table.cdxml"
    brief = {
        "kind": "table",
        "table_style": "grid",
        "columns": ["Entry", "Solvent", "Yield (%)"],
        "rows": [
            ["1", "THF", "60"],
            ["2", "MeCN", "85"],
        ],
    }
    rep = draw_figure(brief, str(out), render=False)
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    root = _root(rep)
    lines = [a for a in root.find("page").findall("arrow") if a.get("ArrowheadHead") == "None" and a.get("Tail3D") and a.get("Head3D")]
    vert_lines = []
    for a in lines:
        x1, y1 = (float(v) for v in a.get("Tail3D").split()[:2])
        x2, y2 = (float(v) for v in a.get("Head3D").split()[:2])
        if abs(x2 - x1) <= 1.0 and abs(y2 - y1) >= 20.0:
            vert_lines.append(a)
    assert len(vert_lines) >= 4, f"Expected >= 4 vertical grid rules for 3 columns, got {len(vert_lines)}"


def _natcomm_opt_table_brief(variant: str) -> dict:
    return {
        "kind": "table",
        "variant": variant,
        "style": "acs1996",
        "panel_label": "Table 1.",
        "title": "Reaction Discovery and Optimization (Fe/Ni Dual Electrocatalysis)",
        "header": {
            "substrates": [
                {
                    "smiles": "CCOC(=O)c1ccc(Br)cc1",
                    "label": "1",
                    "abbreviate": ["CO2Et"],
                    "color": "#2E7D32",
                    "rotation": 150,
                },
                {"text": "CF2HCO2K", "color": "#1F4E9E", "bold": True},
            ],
            "products": [
                {
                    "smiles": "CCOC(=O)c1ccc(C(F)F)cc1",
                    "label": "2",
                    "abbreviate": ["CO2Et", "CF2H"],
                    "color": "#2E7D32",
                    "rotation": 150,
                    "atom_colors": [{"atoms": [9, 10, 11], "color": "#1F4E9E", "bold": True}],
                    "bond_colors": [{"bonds": [[8, 9]], "color": "#C00000", "bold": True}],
                }
            ],
            "above": [
                "Fe(OTf)2 (15 mol%)",
                "NiBr2·diglyme (15 mol%)",
                "*^{t}*Bubpy (15 mol%)",
            ],
            "below": [
                "phthalimide (1.0 equiv)",
                "TBABr (1.5 equiv), DMSO, C(+)|C(-)",
                "*E*_{cell} = 2.3 V, 400 nm LEDs, r.t., 12 h",
            ],
        },
        "columns": [
            {"key": "entry", "label": "Entry", "align": "center"},
            {"key": "dev", "label": "Variation from above conditions", "align": "left"},
            {"key": "yld", "label": "Yield (%)^a", "align": "center"},
        ],
        "rows": [
            {"entry": "1", "dev": "none", "yld": {"text": "84 (80)^b", "bold": True}, "highlight": True},
            {"entry": "2", "dev": "no phthalimide", "yld": "20"},
            {"entry": "3", "dev": "TBABF4 as electrolyte", "yld": "40"},
            {"entry": "4", "dev": "no TBABr", "yld": "42"},
            {"entry": "5", "dev": "*E*_{cell} = 2.0 V", "yld": "51"},
            {"entry": "6", "dev": "FeCl2 or FeBr2 instead of Fe(OTf)2", "yld": "54, 44"},
            {"divider": "dashed"},
            {"section": "Control experiments"},
            {"entry": "7", "dev": "no iron catalyst", "yld": "0"},
            {"entry": "8", "dev": "no nickel catalyst", "yld": "0"},
            {"entry": "9", "dev": "no electricity", "yld": "0"},
            {"entry": "10", "dev": "no light", "yld": "0"},
        ],
        "footnotes": [
            "^a Yields determined by ^{19}F NMR using PhCF3 as internal standard (Nat. Commun. 2025, 16, 10734, Table 1).",
            "^b Isolated yield in parentheses.",
        ],
    }


def test_optimization_table_three_journal_variants_compact_gaps_typography_and_bold_header_bonds(tmp_path):
    # Unknown variant is rejected cleanly
    bad = _natcomm_opt_table_brief("bogus_journal")
    rep_bad = draw_figure(bad, str(tmp_path / "bad.cdxml"), render=False)
    assert rep_bad["ok"] is False

    # 1. nature_compact: compact single-column width, tight Entry->Variation gap, shaded optimal row,
    #    crisp superscript/subscript typography (19F, tBubpy, Ecell), bold crimson forming bond & bold blue CF2H
    rep_nat = draw_figure(_natcomm_opt_table_brief("nature_compact"), str(tmp_path / "var_nature.cdxml"), render=False)
    assert rep_nat["ok"] is True, rep_nat.get("errors")
    assert rep_nat["checks_passed"] is True, rep_nat.get("warnings")
    assert rep_nat["readback"]["status"] == "matched", rep_nat["readback"]
    assert rep_nat["lint"]["width_pt"] <= 440.0, f"nature_compact too wide: {rep_nat['lint']['width_pt']} pt"
    assert not any("exceeds max_width" in w for w in rep_nat["warnings"]), rep_nat["warnings"]

    root_nat = _root(rep_nat)
    page_nat = root_nat.find("page")
    # Tight Entry -> Variation column gap (no 140 pt dead void!)
    entry_t = next(t for t in page_nat.findall("t") if "".join(t.itertext()).strip() == "Entry")
    var_t = next(t for t in page_nat.findall("t") if "".join(t.itertext()).strip() == "Variation from above conditions")
    entry_x = float(entry_t.get("p").split()[0])
    var_x = float(var_t.get("p").split()[0])
    assert var_x - entry_x <= 60.0, f"Entry->Variation gap too wide ({var_x - entry_x:.1f} pt)"

    # Chemical typography: no raw ^{ / _{ / * markers left in rendered text; native sup/sub/italic runs present
    all_runs = list(page_nat.iter("s"))
    all_txt = "".join(s.text or "" for s in all_runs)
    assert "^{" not in all_txt and "_{" not in all_txt and "*E*" not in all_txt, all_txt
    assert any((s.text or "").strip() == "19" and (int(s.get("face", "0")) & 64) for s in all_runs), "Expected superscript 19 in 19F NMR"
    assert any((s.text or "").strip() == "cell" and (int(s.get("face", "0")) & 32) for s in all_runs), "Expected subscript cell in E_cell"
    assert any((s.text or "").strip() == "t" and (int(s.get("face", "0")) & 64) for s in all_runs), "Expected superscript t in tBubpy"

    # Bold newly formed crimson C-C bond & bold blue CF2H in header product
    bold_bonds = [b for b in page_nat.iter("b") if b.get("Display") == "Bold"]
    assert len(bold_bonds) >= 1, "Expected bold newly formed bond in header product"
    ct_cols = list(root_nat.find("colortable").findall("color"))
    b_col = ct_cols[int(bold_bonds[0].get("color")) - 2]
    assert float(b_col.get("r", "0")) > 0.6 and float(b_col.get("b", "0")) < 0.2, f"Bold forming bond should stay crimson red after abbreviation, got {b_col.attrib}"
    cf2h_runs = [s for f in page_nat.findall("fragment") for s in f.iter("s") if "CF2H" in (s.text or "") or "HF2C" in (s.text or "")]
    assert cf2h_runs and any(int(s.get("face", "0")) & 1 for s in cf2h_runs), f"Expected bold CF2H label, got {[s.attrib for s in cf2h_runs]}"

    # 2. jacs_booktabs: pure monochrome three-line academic style (0 filled background rects)
    rep_jacs = draw_figure(_natcomm_opt_table_brief("jacs_booktabs"), str(tmp_path / "var_jacs.cdxml"), render=False)
    assert rep_jacs["ok"] is True, rep_jacs.get("errors")
    assert rep_jacs["checks_passed"] is True, rep_jacs.get("warnings")
    page_jacs = _root(rep_jacs).find("page")
    filled_jacs = [g for g in page_jacs.findall("graphic") if g.get("GraphicType") == "Rectangle" and g.get("FillType") == "Solid"]
    assert len(filled_jacs) == 0, f"jacs_booktabs should be clean monochrome booktabs without fills, got {len(filled_jacs)}"

    # 3. angew_banded: tinted header band + zebra row stripes (>= 5 solid filled background rects with Center3D)
    rep_ang = draw_figure(_natcomm_opt_table_brief("angew_banded"), str(tmp_path / "var_angew.cdxml"), render=False)
    assert rep_ang["ok"] is True, rep_ang.get("errors")
    assert rep_ang["checks_passed"] is True, rep_ang.get("warnings")
    page_ang = _root(rep_ang).find("page")
    filled_ang = [g for g in page_ang.findall("graphic") if g.get("GraphicType") == "Rectangle" and g.get("FillType") == "Solid" and g.get("Center3D")]
    assert len(filled_ang) >= 5, f"angew_banded should emit tinted header band + zebra rows, got {len(filled_ang)}"
