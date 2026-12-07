"""TDD tests for publication figure upgrades:
- DFT free-energy profiles with inline SMILES / conformer structures, TS brackets & collision avoidance
- Dual catalytic cycles (coupled photoredox + transition-metal loops with redox/transfer bridges)
- Multi-panel composite figures (asymmetric span, column_width presets, badge titles, scope/dual_cycle inner kinds)
- TOC / Graphical Abstract presets (ACS / Wiley / RSC / Nature, border, banner, auto_fit)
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


def test_dft_energy_profile_with_inline_smiles_and_ts_conformer(tmp_path):
    brief = {
        "kind": "energy_profile",
        "profile_style": "levels",
        "unit": "kcal/mol",
        "energy_symbol": "ΔG",
        "y_label": "ΔG (kcal/mol)",
        "x_label": "Reaction Coordinate",
        "show_values": True,
        "label_bold": True,
        "ts_marker": "dagger",
        "pathways": [
            {
                "label": "Path A (syn, favored)",
                "color": "#1F4E9E",
                "points": [
                    {
                        "id": "SM",
                        "label": "SM",
                        "energy": 0.0,
                        "structure": {"smiles": "O=Cc1ccccc1"},
                    },
                    {
                        "id": "TS1",
                        "label": "TS1",
                        "kind": "ts",
                        "energy": 14.2,
                        "structure": {
                            "template": "zimmerman_traxler",
                            "metal": "Li",
                            "bond_length": 18.0,
                            "ts_bracket": True,
                            "substituents": {3: {"eq": "tBu"}, 4: {"eq": "Me"}, 5: {"eq": "Ph"}},
                        },
                    },
                    {
                        "id": "INT1",
                        "label": "INT1",
                        "energy": -6.5,
                    },
                    {
                        "id": "P_syn",
                        "label": "syn-1",
                        "energy": -18.4,
                        "structure": {"smiles": "CC(C)(C)C(=O)[C@@H](C)[C@H](O)c1ccccc1", "abbreviate": ["tBu", "Ph"]},
                    },
                ],
            },
            {
                "label": "Path B (anti, disfavored)",
                "color": "#B83A2D",
                "dashed": True,
                "points": [
                    {"id": "SM_b", "label": "SM", "energy": 0.0},
                    {"id": "TS1_b", "label": "TS1'", "kind": "ts", "energy": 19.8},
                    {"id": "INT1_b", "label": "INT1'", "energy": -3.1},
                    {"id": "P_anti", "label": "anti-1", "energy": -15.2},
                ],
            },
        ],
        "arrows": [
            {"from": "SM", "to": "TS1", "label": "ΔG{sup:‡} = 14.2"},
            {"pathway": 1, "from": "TS1", "to": "TS1_b", "label": "ΔΔG{sup:‡} = 5.6"},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dft_profile.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["structures_drawn"] == 3

    root = _root(rep)
    frags = list(root.findall(".//page/fragment"))
    assert len(frags) >= 3, f"Expected 3 embedded stationary-point fragments, got {len(frags)}"
    brackets = list(root.iter("bracketedgroup"))
    assert len(brackets) >= 1, "Expected native TS square bracket on TS1 structure"
    # Verify no structure overlap warning
    assert not any("overlaps other ink" in w for w in rep.get("warnings") or []), rep.get("warnings")


def test_dual_catalytic_cycle_photoredox_and_nickel(tmp_path):
    brief = {
        "kind": "dual_cycle",
        "title": "Photoredox / Ni Dual Catalytic Cross-Coupling",
        "cycles": [
            {
                "cycle_center_text": ["Photoredox", "Cycle"],
                "connector_style": "curved",
                "species": [
                    {"id": "ir3", "smiles": "[Ir+3]", "label": "Ir(III)", "atom_halos": [{"atom": 0, "color": "#1F4E9E"}]},
                    {"id": "ir3s", "smiles": "[Ir+3]", "label": "*Ir(III)", "atom_halos": [{"atom": 0, "color": "#2E7D32"}]},
                    {"id": "ir2", "smiles": "[Ir+2]", "label": "Ir(II)", "atom_halos": [{"atom": 0, "color": "#B83A2D"}]},
                ],
                "steps": [
                    {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hv (blue LED)"]},
                    {"substrates": ["ir3s"], "products": ["ir2"], "above": ["oxidation"], "enter_text": ["R-CO2-"], "leave_text": ["R• + CO2"]},
                    {"substrates": ["ir2"], "products": ["ir3"], "above": ["SET"]},
                ],
            },
            {
                "cycle_center_text": ["Ni Cycle"],
                "connector_style": "curved",
                "species": [
                    {"id": "ni0", "smiles": "[Ni]", "label": "Ni(0)", "atom_halos": [{"atom": 0, "color": "#1F4E9E"}]},
                    {"id": "ni2", "smiles": "COc1ccc([Ni]Br)cc1", "label": "Ni(II)", "atom_halos": [{"atom": 6, "color": "#1F4E9E"}]},
                    {"id": "ni3", "smiles": "COc1ccc([Ni](C)Br)cc1", "label": "Ni(III)", "atom_halos": [{"atom": 6, "color": "#B83A2D"}]},
                    {"id": "arbr", "smiles": "Brc1ccc(OC)cc1", "label": "1"},
                    {"id": "prod", "smiles": "Cc1ccc(OC)cc1", "label": "2"},
                ],
                "steps": [
                    {"substrates": ["ni0", "arbr"], "products": ["ni2"], "above": ["oxidative addition"]},
                    {"substrates": ["ni2"], "products": ["ni3"], "above": ["radical capture"], "enter_text": ["R•"]},
                    {"substrates": ["ni3"], "products": ["ni0", "prod"], "above": ["reductive elim."]},
                ],
            },
        ],
        "bridges": [
            {"from_cycle": 0, "to_cycle": 1, "y_fraction": 0.35, "label": "R• transfer", "color": "#2E7D32", "pill": True},
            {"from_cycle": 0, "to_cycle": 1, "y_fraction": 0.65, "label": "SET (e-)", "color": "#1F4E9E", "arrow": "dashed"},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dual_cycle.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["kind"] == "dual_cycle"
    assert len(rep["cycles"]) == 2
    assert len(rep["bridges"]) == 2

    root = _root(rep)
    text_blob = "".join("".join(t.itertext()) for t in root.iter("t"))
    assert "Photoredox" in text_blob and "Ni Cycle" in text_blob
    assert "e\u2212" in text_blob, f"Expected formatted e− in bridge text, got {text_blob!r}"
    assert "h\u03bd" in text_blob, f"Expected Greek hv in photoredox cycle, got {text_blob!r}"
    assert not any("overlap" in w for w in rep.get("warnings") or []), rep.get("warnings")


def test_multipanel_composite_with_asymmetric_span_badge_and_column_width(tmp_path):
    brief = {
        "kind": "panels",
        "title": "Figure 1. Reaction Discovery, Optimization, and Mechanistic Energy Profile",
        "columns": 2,
        "column_width": "double",
        "title_style": "badge",
        "panels": [
            {
                "title": "A  Model Cross-Coupling Reaction",
                "span": 2,
                "color": "#1F4E9E",
                "brief": {
                    "kind": "scheme",
                    "species": [
                        {"id": "s1", "smiles": "Brc1ccc(OC)cc1", "label": "1a"},
                        {"id": "s2", "smiles": "CC(O)c1ccccc1", "label": "2a"},
                        {"id": "p1", "smiles": "COc1ccc(OC(C)c2ccccc2)cc1", "label": "3a"},
                    ],
                    "steps": [
                        {
                            "substrates": ["s1", "s2"],
                            "products": ["p1"],
                            "above": ["[Pd(allyl)Cl]2 (2.5 mol %), L3 (6 mol %)"],
                            "below": ["Cs2CO3, toluene, 60 °C, 12 h"],
                            "yield": "95%",
                        }
                    ],
                },
            },
            {
                "title": "B  Key Optimization Entries",
                "brief": {
                    "kind": "table",
                    "columns": [
                        {"key": "entry", "label": "Entry", "align": "center"},
                        {"key": "dev", "label": "Variation", "align": "left"},
                        {"key": "yield", "label": "Yield (%)", "align": "center"},
                    ],
                    "rows": [
                        {"entry": "1", "dev": "none (standard)", "yield": "95", "highlight": "shaded"},
                        {"entry": "2", "dev": "L1 instead of L3", "yield": "42"},
                        {"entry": "3", "dev": "without [Pd]", "yield": "n.d."},
                    ],
                },
            },
            {
                "title": "C  Computed Free-Energy Profile",
                "brief": {
                    "kind": "energy_profile",
                    "profile_style": "levels",
                    "unit": "kcal/mol",
                    "y_label": "ΔG (kcal/mol)",
                    "show_values": True,
                    "width": 180,
                    "height": 125,
                    "pathways": [
                        {
                            "label": "Pd/L3",
                            "color": "#1F4E9E",
                            "points": [
                                {"id": "A", "label": "SM", "energy": 0.0},
                                {"id": "B", "label": "TS", "kind": "ts", "energy": 16.4},
                                {"id": "C", "label": "3a", "energy": -14.2},
                            ],
                        }
                    ],
                },
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "multipanel_abc.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert len(rep["panels"]) == 3
    assert rep["title_style"] == "badge"
    assert rep["column_width"]["preset"] == "double"
    # Panel B and Panel C sit side-by-side on the second row (same y, distinct x)
    pos_a, pos_b, pos_c = rep["panel_positions"]
    assert abs(pos_b[1] - pos_c[1]) < 1.0, f"Panels B and C should share row y: {pos_b} vs {pos_c}"
    assert pos_c[0] > pos_b[0] + 40.0, f"Panel C should sit to the right of Panel B: {pos_b} vs {pos_c}"
    assert pos_b[1] > pos_a[1] + 20.0, f"Panels B/C should sit below full-span Panel A: {pos_a} vs {pos_b}"


def test_toc_graphical_abstract_preset_border_banner_and_auto_fit(tmp_path):
    brief = {
        "kind": "panels",
        "title_style": "plain",
        "toc": {
            "preset": "acs",
            "border": True,
            "border_color": "#1F4E9E",
            "banner": "Visible-Light Photoredox / Ni Cross-Coupling",
            "banner_color": "#1F4E9E",
            "auto_fit": True,
        },
        "panels": [
            {
                "title": "Mild room-temperature C(sp2)-O coupling • 36 examples • up to 97% ee",
                "brief": {
                    "kind": "scheme",
                    "species": [
                        {"id": "a", "smiles": "Brc1ccc(OC)cc1"},
                        {"id": "b", "smiles": "CC(O)c1ccccc1"},
                        {"id": "c", "smiles": "COc1ccc(OC(C)c2ccccc2)cc1"},
                    ],
                    "steps": [
                        {
                            "substrates": ["a", "b"],
                            "products": ["c"],
                            "above": ["[Pd]/L3, blue LED"],
                            "below": ["up to 95%, 97% ee"],
                        }
                    ],
                },
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "toc_acs.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    assert rep["toc"]["preset"] == "acs"
    assert rep["toc"]["fits_acs_toc"] is True, rep["toc"]
    assert rep["toc"]["fits"] is True, rep["toc"]
    assert rep["toc"]["width_pt"] <= 234.5 and rep["toc"]["height_pt"] <= 126.5, rep["toc"]
    root = _root(rep)
    rects = [g for g in root.iter("graphic") if g.get("GraphicType") == "Rectangle"]
    assert len(rects) >= 1, "Expected TOC frame/banner rectangle"


def test_table_header_abbreviate_creates_native_superatom_fragment(tmp_path):
    """Table header `abbreviate` must contract substituents into native Fragment nodes."""
    brief = {
        "kind": "table",
        "title": "Optimization with abbreviated ester",
        "header": {
            "substrates": [
                {"smiles": "CCOC(=O)c1ccc(Br)cc1", "label": "1", "abbreviate": ["CO2Et"]},
                {"text": "CF2HCO2K"},
            ],
            "products": [
                {"smiles": "CCOC(=O)c1ccc(C(F)F)cc1", "label": "2", "abbreviate": ["CO2Et"]},
            ],
            "above": ["Fe(OTf)2 (15 mol%)"],
            "below": ["DMSO, r.t., 12 h"],
        },
        "columns": [
            {"key": "entry", "label": "Entry", "align": "center"},
            {"key": "yld", "label": "Yield (%)", "align": "center"},
        ],
        "rows": [
            {"entry": "1", "yld": "84"},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "table_abbr.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    root = _root(rep)
    frag_nodes = [n for n in root.iter("n") if n.get("NodeType") == "Fragment"]
    assert len(frag_nodes) >= 2, "Expected native Fragment superatom nodes for CO2Et in substrate & product"
    frag_texts = ["".join(n.find("t").itertext()) for n in frag_nodes if n.find("t") is not None]
    assert any("CO2Et" in t or "EtO2C" in t for t in frag_texts), f"Unexpected fragment labels: {frag_texts}"


def test_dual_cycle_ccw_and_tangent_solid_badge(tmp_path):
    """Dual cycle supports counter-clockwise right cycle, start_angle, tangent coupling, and solid badge."""
    brief = {
        "kind": "dual_cycle",
        "title": "Tangent Dual Cycle",
        "coupling": "tangent",
        "cycles": [
            {
                "cycle_center_text": ["Photoredox", "cycle"],
                "connector_style": "curved",
                "species": [
                    {"id": "ir2", "smiles": "[Ir+2]", "label": "Ir(II)"},
                    {"id": "ir3", "smiles": "[Ir+3]", "label": "Ir(III)"},
                    {"id": "ir3s", "smiles": "[Ir+3]", "label": "*Ir(III)"},
                ],
                "steps": [
                    {"substrates": ["ir2"], "products": ["ir3"], "above": ["SET"]},
                    {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hv"]},
                    {"substrates": ["ir3s"], "products": ["ir2"], "above": ["SET"]},
                ],
            },
            {
                "cycle_center_text": ["Ni cycle"],
                "connector_style": "curved",
                "direction": "ccw",
                "start_angle": -45,
                "species": [
                    {"id": "ni1", "smiles": "[Ni]Br", "label": "Ni(I)"},
                    {"id": "ni0", "smiles": "[Ni]", "label": "Ni(0)"},
                    {"id": "ni2", "smiles": "c1ccccc1[Ni]Br", "label": "Ni(II)"},
                    {"id": "ni3", "smiles": "Cc1ccccc1[Ni]Br", "label": "Ni(III)"},
                ],
                "steps": [
                    {"substrates": ["ni1"], "products": ["ni0"], "above": ["SET"]},
                    {"substrates": ["ni0"], "products": ["ni2"], "above": ["OA"]},
                    {"substrates": ["ni2"], "products": ["ni3"], "above": ["RC"]},
                    {"substrates": ["ni3"], "products": ["ni1"], "above": ["RE"]},
                ],
            },
        ],
        "bridges": [
            {"from_cycle": 0, "to_cycle": 1, "y_fraction": 0.50, "label": "SET", "pill": "#1A1A1A", "pill_style": "solid"},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dual_tangent.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    root = _root(rep)
    # Verify SET badge rectangle and hv -> hν conversion
    rects = [g for g in root.iter("graphic") if g.get("GraphicType") == "Rectangle"]
    assert len(rects) >= 1, "Expected solid SET badge rectangle"
    texts = ["".join(t.itertext()) for t in root.iter("t")]
    assert any("SET" in s for s in texts), texts
    # Verify CCW cycle has anticlockwise native arc arrows (ArrowheadHead="Full", ArrowheadTail="None")
    ccw_arcs = [
        a for a in root.iter("arrow")
        if a.get("AngularSize") and a.get("ArrowheadHead") == "Full" and a.get("ArrowheadTail") == "None"
    ]
    assert len(ccw_arcs) >= 3, f"Expected CCW native arc arrows, got {len(ccw_arcs)}"


def test_table_header_text_styling_and_cf2h_abbreviation(tmp_path):
    """Table header text items accept color/bold/italic and CF2H is a standard abbreviate group."""
    brief = {
        "kind": "table",
        "title": "Difluoromethylation Table",
        "header": {
            "substrates": [
                {"smiles": "CCOC(=O)c1ccc(Br)cc1", "label": "1", "abbreviate": ["CO2Et"], "color": "#2E7D32"},
                {"text": "CF2HCO2K", "color": "#1F4E9E", "bold": True},
            ],
            "products": [
                {"smiles": "CCOC(=O)c1ccc(C(F)F)cc1", "label": "2", "abbreviate": ["CO2Et", "CF2H"], "color": "#2E7D32"},
            ],
            "above": ["Fe(OTf)2 (15 mol%)"],
            "below": ["DMSO, r.t., 12 h"],
        },
        "columns": [
            {"key": "entry", "label": "Entry", "align": "center"},
            {"key": "yld", "label": "Yield (%)", "align": "center"},
        ],
        "rows": [{"entry": "1", "yld": "84"}],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "table_cf2h.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    root = _root(rep)
    frag_texts = [
        "".join(n.find("t").itertext())
        for n in root.iter("n")
        if n.get("NodeType") == "Fragment" and n.find("t") is not None
    ]
    assert any("CF2H" in t or "HF2C" in t for t in frag_texts), f"Expected CF2H Fragment node, got {frag_texts}"
    # Verify CF2HCO2K text element carries bold + non-default color
    cf2_ts = [t for t in root.iter("t") if "CF2HCO2K" in "".join(t.itertext())]
    assert cf2_ts, "Expected CF2HCO2K header text"
    runs = list(cf2_ts[0].findall("s"))
    assert any((int(s.get("face", "0")) & 1) for s in runs), "Expected bold face on CF2HCO2K"
    assert any(s.get("color") not in (None, "0", "3") for s in runs), "Expected explicit color on CF2HCO2K"


def test_energy_profile_terminal_ts_and_curved_side_arrows(tmp_path):
    """DFT profile allows truncated disfavored branches ending at a TS and curved enter/leave side arrows."""
    brief = {
        "kind": "energy_profile",
        "profile_style": "levels",
        "unit": "kcal/mol",
        "energy_symbol": "ΔG",
        "show_values": True,
        "pathways": [
            {
                "label": "Path Z-E (favored)",
                "color": "#2E7D32",
                "points": [
                    {"id": "CP1", "label": "CP1", "energy": 0.0, "x": 0.0},
                    {"id": "TS1Z", "label": "TS1-Z", "kind": "ts", "energy": 17.6, "x": 0.33, "leave": "H2O"},
                    {"id": "CP4Z", "label": "CP4-Z", "energy": 6.3, "x": 0.66, "enter": "CP5"},
                    {"id": "PROD", "label": "CP7-E", "energy": -4.9, "x": 1.0},
                ],
            },
            {
                "label": "Path E-E (disfavored)",
                "color": "#B83A2D",
                "dashed": True,
                "points": [
                    {"id": "CP4E", "label": "CP4-E", "energy": 8.3, "x": 0.66},
                    {"id": "TS2EE", "label": "TS2-E-E", "kind": "ts", "energy": 20.0, "x": 1.0},
                ],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dft_terminal_ts.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    root = _root(rep)
    curved = [a for a in root.iter("arrow") if a.get("AngularSize")]
    assert len(curved) >= 2, f"Expected >=2 native curved enter/leave side arrows, got {len(curved)}"
    texts = ["".join(t.itertext()) for t in root.iter("t")]
    assert any("H2O" in s for s in texts), texts
    assert any("CP5" in s for s in texts), texts




