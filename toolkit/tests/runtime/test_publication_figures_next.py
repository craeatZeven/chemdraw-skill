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
    sym_ids = {f.get("id") for f in root.iter("font") if (f.get("name") or "").lower() == "symbol"}
    has_hv = "h\u03bd" in text_blob or (
        bool(sym_ids) and any(s.get("font") in sym_ids and s.text == "n" for s in root.iter("s"))
    )
    assert has_hv, f"Expected Greek hv (Unicode or Symbol font) in photoredox cycle, got {text_blob!r}"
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


def test_dual_cycle_variants_and_compact_formula_nodes(tmp_path):
    """Dual cycle supports colored formula-text catalyst nodes and 3 compact journal variants."""
    base_cycles = [
        {
            "cycle_center_text": ["Photoredox", "cycle"],
            "connector_style": "curved",
            "species": [
                {"id": "ir2", "text": "Ir^{II}", "color": "#0072B2", "label": "B"},
                {"id": "ir3", "text": "Ir^{III}", "color": "#0072B2"},
                {"id": "ir3s", "text": "Ir^{III*}", "color": "#0072B2", "label": "A"},
                {"id": "acid2", "smiles": "CCC(=O)NCC(=O)O", "label": "2"},
                {"id": "radC", "smiles": "CCC(=O)N[CH2]", "label": "C"},
            ],
            "steps": [
                {"substrates": ["ir2"], "products": ["ir3"]},
                {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hν"]},
                {"substrates": ["ir3s", "acid2"], "products": ["ir2", "radC"], "above": ["SET"], "below": ["−H⁺, −CO₂"]},
            ],
        },
        {
            "cycle_center_text": ["Nickel", "catalytic cycle"],
            "connector_style": "curved",
            "species": [
                {"id": "ni1", "text": "Ni^{I}L_{n}Br", "color": "#D55E00", "label": "H"},
                {"id": "ni0", "text": "Ni^{0}L_{n}", "color": "#D55E00", "label": "D"},
                {"id": "intE", "smiles": "C=CCCc1ccccc1[Ni]Br", "label": "E"},
                {"id": "intF", "smiles": "Br[Ni]CC1CCc2ccccc21", "label": "F"},
                {"id": "intG", "smiles": "CCC(=O)NC[Ni](Br)CC1CCc2ccccc21", "label": "G"},
                {"id": "alk1", "smiles": "C=CCCc1ccccc1Br", "label": "1"},
                {"id": "prod3", "smiles": "CCC(=O)NCCC1CCc2ccccc21", "label": "3"},
            ],
            "steps": [
                {"substrates": ["ni1"], "products": ["ni0"]},
                {"substrates": ["ni0", "alk1"], "products": ["intE"]},
                {"substrates": ["intE"], "products": ["intF"]},
                {"substrates": ["intF"], "products": ["intG"], "enter_text": ["C"]},
                {"substrates": ["intG"], "products": ["ni1", "prod3"]},
            ],
        },
    ]

    # 1. Nature-style tangent_badge: compact width & height, auto CCW right ring, bold superscript formula nodes
    rep_tan = draw_figure(
        {
            "kind": "dual_cycle",
            "variant": "tangent_badge",
            "cycles": base_cycles,
            "bridges": [{"label": "SET", "pill": "#1A1A1A", "pill_style": "solid"}],
        },
        output_path=str(tmp_path / "dual_var_tangent.cdxml"),
    )
    assert rep_tan["ok"] is True, rep_tan.get("errors")
    assert rep_tan["checks_passed"] is True, rep_tan.get("check")
    from cdxml_toolkit.cdxml_compose import content_box
    r_tan = _root(rep_tan)
    tx1, ty1, tx2, ty2 = content_box(list(r_tan.find("page")))
    assert (tx2 - tx1) < 620.0, f"tangent_badge too wide: {tx2 - tx1:.1f} pt"
    assert (ty2 - ty1) < 470.0, f"tangent_badge too tall: {ty2 - ty1:.1f} pt"
    sup_runs = [s for s in r_tan.iter("s") if int(s.get("face", "0")) & 64 and s.text in ("II", "III", "III*", "0", "I")]
    assert len(sup_runs) >= 4, f"Expected superscript oxidation states in formula nodes, got {len(sup_runs)}"

    # 2. Angew/Single-column stacked_vertical: taller than wide, cycles stacked vertically
    rep_stack = draw_figure(
        {
            "kind": "dual_cycle",
            "variant": "stacked_vertical",
            "cycles": base_cycles,
            "bridges": [{"label": "SET (e⁻)", "color": "#1F4E9E", "pill": True, "arrow": "dashed"}],
        },
        output_path=str(tmp_path / "dual_var_stacked.cdxml"),
    )
    assert rep_stack["ok"] is True, rep_stack.get("errors")
    assert rep_stack["checks_passed"] is True, rep_stack.get("check")
    r_stk = _root(rep_stack)
    sx1, sy1, sx2, sy2 = content_box(list(r_stk.find("page")))
    assert (sy2 - sy1) > (sx2 - sx1), f"stacked_vertical should be taller than wide: {sx2-sx1:.1f}x{sy2-sy1:.1f}"


def test_dual_cycle_publication_accents_dots_metal_labels_and_bold_codes(tmp_path):
    """Scheme/dual-cycle accents: foreground atom_dots, formatted atom_labels, bold text-node codes, and above-only step pills."""
    brief = {
        "kind": "dual_cycle",
        "variant": "tangent_badge",
        "style": "acs1996",
        "label_face": "bold",
        "cycles": [
            {
                "cycle_center_text": ["Photoredox", "cycle"],
                "connector_style": "curved",
                "species": [
                    {"id": "ir2", "text": "Ir^{II}", "color": "#0072B2", "label": "B"},
                    {"id": "ir3", "text": "Ir^{III}", "color": "#0072B2"},
                    {"id": "ir3s", "text": "Ir^{III*}", "color": "#0072B2", "label": "A"},
                    {
                        "id": "acid2", "smiles": "CCC(=O)NCC(=O)O", "label": "2",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}],
                    },
                    {"id": "radC", "smiles": "CCC(=O)N[CH2]", "label": "C"},
                ],
                "steps": [
                    {"substrates": ["ir2"], "products": ["ir3"]},
                    {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hν"]},
                    {
                        "substrates": ["ir3s", "acid2"], "products": ["ir2", "radC"],
                        "above": ["SET"], "below": ["−H⁺, −CO₂"],
                        "pill": {"fill": "#1A1A1A", "text_color": "#FFFFFF", "target": "above"},
                    },
                ],
            },
            {
                "cycle_center_text": ["Nickel", "catalytic cycle"],
                "connector_style": "curved",
                "species": [
                    {"id": "ni1", "text": "Ni^{I}L_{n}Br", "color": "#D55E00", "label": "H"},
                    {"id": "ni0", "text": "Ni^{0}L_{n}", "color": "#D55E00", "label": "D"},
                    {
                        "id": "intE", "smiles": "C=CCCc1ccccc1[Ni]Br", "label": "E",
                        "atom_dots": [{"atom": 0, "color": "#0088FF"}, {"atom": 1, "color": "#FF8C00"}],
                        "atom_labels": {"10": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {"id": "intF", "smiles": "Br[Ni]CC1CCc2ccccc21", "label": "F"},
                    {"id": "alk1", "smiles": "C=CCCc1ccccc1Br", "label": "1"},
                ],
                "steps": [
                    {"substrates": ["ni1"], "products": ["ni0"]},
                    {"substrates": ["ni0", "alk1"], "products": ["intE"]},
                    {"substrates": ["intE"], "products": ["intF"]},
                    {"substrates": ["intF"], "products": ["ni1"]},
                ],
            },
        ],
        "bridges": [{"label": "SET", "pill": "#1A1A1A", "pill_style": "solid"}],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "dual_accents.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    root = _root(rep)
    # 1. Foreground atom_dots (Circle Filled ovals with Z > 10)
    fg_dots = [
        g for g in root.iter("graphic")
        if g.get("GraphicType") == "Oval" and g.get("OvalType") == "Circle Filled" and int(g.get("Z", "0")) > 10
    ]
    assert len(fg_dots) >= 3, f"Expected >=3 foreground atom_dots, got {len(fg_dots)}"
    # 2. Custom organometallic atom_labels on Ni node
    ni_labels = ["".join(t.itertext()) for n in root.iter("n") if n.get("Element") == "28" for t in n.findall("t")]
    assert any("NiIILn" in txt for txt in ni_labels), f"Expected formatted NiIILn label on Ni node, got {ni_labels}"
    # 3. Bold label codes A, B, D, H on formula-text catalyst nodes
    for code in ("A", "B", "D", "H"):
        matches = [t for t in root.iter("t") if "".join(t.itertext()).strip() == code]
        assert matches, f"Missing label {code}"
        assert any(int(s.get("face", "0")) & 1 for s in matches[0].findall("s")), f"Expected bold label {code}"


def test_cycle_v5_geometry_scaffold_lock_radical_lobe_and_typography(tmp_path):
    """Comprehensive TDD gate for all 5 Claude+Antigravity dual-cycle engine upgrades."""
    brief = {
        "kind": "dual_cycle",
        "variant": "tangent_badge",
        "style": "acs1996",
        "label_face": "bold",
        "cycles": [
            {
                "cycle_center_text": ["Photoredox", "cycle"],
                "connector_style": "curved",
                "start_angle": 0,
                "species": [
                    {"id": "ir2", "text": "Ir^{II}", "color": "#0072B2", "label": "B"},
                    {"id": "ir3", "text": "Ir^{III}", "color": "#0072B2"},
                    {"id": "ir3s", "text": "Ir^{III*}", "color": "#0072B2", "label": "A"},
                    {
                        "id": "acid2", "smiles": "CCC(=O)NCC(=O)O", "label": "2",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}],
                        "anchor_atom": 5,
                    },
                    {
                        "id": "radC", "smiles": "CCC(=O)N[CH2]", "label": "C",
                        "radical_lobe": {"atom": 5},
                        "anchor_atom": 5,
                    },
                ],
                "steps": [
                    {"substrates": ["ir2"], "products": ["ir3"]},
                    {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hν"]},
                    {
                        "substrates": ["ir3s", "acid2"], "products": ["ir2", "radC"],
                        "above": ["SET"], "leave_text": ["−H⁺, −CO₂"],
                        "pill": {"fill": "#1A1A1A", "text_color": "#FFFFFF", "target": "above", "min_width": 26},
                    },
                ],
            },
            {
                "cycle_center_text": ["Nickel", "catalytic cycle"],
                "connector_style": "curved",
                "direction": "ccw",
                "start_angle": -36,
                "orientation_ref": "prod3",
                "species": [
                    {"id": "ni1", "text": "Ni^{I}L_{n}Br", "color": "#D55E00", "label": "H"},
                    {"id": "ni0", "text": "Ni^{0}L_{n}", "color": "#D55E00", "label": "D"},
                    {
                        "id": "intE", "smiles": "C=CCCc1ccccc1[Ni]Br", "label": "E",
                        "atom_dots": [{"atom": 0, "color": "#0088FF"}, {"atom": 1, "color": "#FF8C00"}],
                        "atom_labels": {"10": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {
                        "id": "intF", "smiles": "Br[Ni]CC1CCc2ccccc21", "label": "F",
                        "atom_dots": [{"atom": 2, "color": "#0088FF"}, {"atom": 3, "color": "#FF8C00"}],
                        "atom_labels": {"1": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {
                        "id": "intG", "smiles": "CCC(=O)NC[Ni](Br)CC1CCc2ccccc21", "label": "G",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}, {"atom": 8, "color": "#0088FF"}, {"atom": 9, "color": "#FF8C00"}],
                        "atom_labels": {"6": {"text": "Ni^{III}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {
                        "id": "alk1", "smiles": "C=CCCc1ccccc1Br", "label": "1",
                        "atom_dots": [{"atom": 0, "color": "#0088FF"}, {"atom": 1, "color": "#FF8C00"}],
                    },
                    {
                        "id": "radC2", "smiles": "CCC(=O)N[CH2]", "label": "C",
                        "radical_lobe": {"atom": 5},
                        "anchor_atom": 5,
                    },
                    {
                        "id": "prod3", "smiles": "CCC(=O)NCCC1CCc2ccccc21", "label": "3",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}, {"atom": 6, "color": "#0088FF"}, {"atom": 7, "color": "#FF8C00"}],
                    },
                ],
                "steps": [
                    {"substrates": ["ni1"], "products": ["ni0"]},
                    {"substrates": ["ni0", "alk1"], "products": ["intE"]},
                    {"substrates": ["intE"], "products": ["intF"]},
                    {"substrates": ["intF", "radC2"], "products": ["intG"]},
                    {"substrates": ["intG"], "products": ["ni1", "prod3"]},
                ],
            },
        ],
        "bridges": [{"label": "SET", "pill": "#1A1A1A", "pill_style": "solid"}],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "fig8_v5_gate.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    chk = rep.get("check") or {}
    warn_codes = [w.get("code") for w in chk.get("warnings") or []]
    assert "arrows_collide" not in warn_codes, f"Curved arrows still collide: {chk.get('warnings')}"
    assert "text_size" not in warn_codes, f"Non-10pt text sizes remain: {chk.get('warnings')}"
    root = _root(rep)
    # 1. Bold-italic cycle_center_text (face="3")
    ct = [t for t in root.iter("t") if "Photoredox" in "".join(t.itertext())]
    assert ct and any(int(s.get("face", "0")) == 3 for s in ct[0].findall("s")), "Expected bold-italic cycle_center_text"
    # 2. Symbol font Greek nu in hν
    sym_fonts = {f.get("id") for f in root.iter("font") if (f.get("name") or "").lower() == "symbol"}
    assert sym_fonts, "Expected Symbol font in fonttable for Greek nu"
    assert any(s.get("font") in sym_fonts and s.text == "n" for s in root.iter("s")), "Expected Symbol 'n' for Greek nu"
    # 3. Horizontal LabelAlignment on custom Ni atom_labels (never Auto/missing)
    ni_nodes = [n for n in root.iter("n") if n.get("Element") == "28"]
    assert ni_nodes and all(n.get("LabelAlignment") in ("Left", "Right") for n in ni_nodes), "Expected explicit Left/Right LabelAlignment on Ni nodes"
    # 4. Native p-orbital lobe curves emitted for radical_lobe
    lobes = [el for el in root.iter("curve") if el.get("Closed") == "yes"]
    assert len(lobes) >= 4, f"Expected p-orbital lobe curves (2 lobes x 2 radicals), got {len(lobes)}"
    # 5. No Unicode superscript/subscript digits in <s> text (all converted to native CDXML face bits)
    all_s_txt = "".join(s.text or "" for s in root.iter("s"))
    assert not any(ch in all_s_txt for ch in "⁺⁻⁰¹²³₄₂"), f"Found raw Unicode sub/sup chars in runs: {all_s_txt}"


def test_dual_cycle_v6_reversible_hv_on_arc_set_node_angles_and_matched_density(tmp_path):
    """TDD gate: reversible hν equilibrium arc, on_arc SET badge, explicit node_angles, and compact matched rings."""
    brief = {
        "kind": "dual_cycle",
        "variant": "tangent_badge",
        "style": "acs1996",
        "label_face": "bold",
        "cycles": [
            {
                "cycle_center_text": ["Photoredox", "cycle"],
                "connector_style": "curved",
                "node_angles": [0, 180, 265],
                "species": [
                    {"id": "ir2", "text": "Ir^{II}", "color": "#0072B2", "label": "B"},
                    {"id": "ir3", "text": "Ir^{III}", "color": "#0072B2"},
                    {"id": "ir3s", "text": "Ir^{III*}", "color": "#0072B2", "label": "A"},
                    {
                        "id": "acid2", "smiles": "CCC(=O)NCC(=O)O", "label": "2",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}],
                        "anchor_atom": 5,
                    },
                    {
                        "id": "radC", "smiles": "CCC(=O)N[CH2]", "label": "C",
                        "radical_lobe": {"atom": 5},
                        "anchor_atom": 5,
                    },
                ],
                "steps": [
                    {"substrates": ["ir2"], "products": ["ir3"]},
                    {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hν"], "arrow": "reversible"},
                    {
                        "substrates": ["ir3s", "acid2"], "products": ["ir2", "radC"],
                        "above": ["SET"], "leave_text": ["−H⁺, −CO₂"],
                        "pill": {"fill": "#1A1A1A", "text_color": "#FFFFFF", "target": "above", "min_width": 26, "on_arc": True},
                    },
                ],
            },
            {
                "cycle_center_text": ["Nickel", "catalytic cycle"],
                "connector_style": "curved",
                "direction": "ccw",
                "node_angles": [320, 220, 165, 95, 25],
                "orientation_ref": "prod3",
                "species": [
                    {"id": "ni1", "text": "Ni^{I}L_{n}Br", "color": "#D55E00", "label": "H"},
                    {"id": "ni0", "text": "Ni^{0}L_{n}", "color": "#D55E00", "label": "D"},
                    {
                        "id": "intE", "smiles": "C=CCCc1ccccc1[Ni]Br", "label": "E",
                        "atom_dots": [{"atom": 0, "color": "#0088FF"}, {"atom": 1, "color": "#FF8C00"}],
                        "atom_labels": {"10": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {
                        "id": "intF", "smiles": "Br[Ni]CC1CCc2ccccc21", "label": "F",
                        "atom_dots": [{"atom": 2, "color": "#0088FF"}, {"atom": 3, "color": "#FF8C00"}],
                        "atom_labels": {"1": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {
                        "id": "intG", "smiles": "CCC(=O)NC[Ni](Br)CC1CCc2ccccc21", "label": "G",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}, {"atom": 8, "color": "#0088FF"}, {"atom": 9, "color": "#FF8C00"}],
                        "atom_labels": {"6": {"text": "Ni^{III}L_{n}", "color": "#D55E00", "bold": True}},
                    },
                    {
                        "id": "alk1", "smiles": "C=CCCc1ccccc1Br", "label": "1",
                        "atom_dots": [{"atom": 0, "color": "#0088FF"}, {"atom": 1, "color": "#FF8C00"}],
                    },
                    {
                        "id": "radC2", "smiles": "CCC(=O)N[CH2]", "label": "C",
                        "radical_lobe": {"atom": 5},
                        "anchor_atom": 5,
                    },
                    {
                        "id": "prod3", "smiles": "CCC(=O)NCCC1CCc2ccccc21", "label": "3",
                        "atom_dots": [{"atom": 5, "color": "#B5179E"}, {"atom": 6, "color": "#0088FF"}, {"atom": 7, "color": "#FF8C00"}],
                    },
                ],
                "steps": [
                    {"substrates": ["ni1"], "products": ["ni0"]},
                    {"substrates": ["ni0", "alk1"], "products": ["intE"]},
                    {"substrates": ["intE"], "products": ["intF"]},
                    {"substrates": ["intF", "radC2"], "products": ["intG"]},
                    {"substrates": ["intG"], "products": ["ni1", "prod3"]},
                ],
            },
        ],
        "bridges": [{"label": "SET", "pill": "#1A1A1A", "pill_style": "solid"}],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "fig8_v6_gate.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("check")
    chk = rep.get("check") or {}
    assert not chk.get("errors"), chk.get("errors")
    warn_codes = [w.get("code") for w in chk.get("warnings") or []]
    assert "arrows_collide" not in warn_codes, chk.get("warnings")
    assert "text_over_ink" not in warn_codes, chk.get("warnings")
    root = _root(rep)
    # 1. Reversible equilibrium pair emitted for hν step (2 HalfLeft curved arcs)
    half_arcs = [
        a for a in root.iter("arrow")
        if a.get("AngularSize") and (a.get("ArrowheadHead") == "HalfLeft" or a.get("ArrowheadTail") == "HalfLeft")
    ]
    assert len(half_arcs) >= 2, f"Expected reversible equilibrium arc pair for hν, got {len(half_arcs)}"
    # 2. Both rings are compact and closely matched in radius (ratio >= 0.78, Nickel radius <= 145 pt)
    radii_by_center = {}
    counts_by_center = {}
    for a in root.iter("arrow"):
        if a.get("AngularSize") and a.get("Center3D") and a.get("MajorAxisEnd3D"):
            if a.get("ArrowheadHead") in ("Full", "HalfLeft") or a.get("ArrowheadTail") in ("Full", "HalfLeft"):
                c = tuple(round(float(v), 1) for v in a.get("Center3D").split()[:2])
                m = tuple(float(v) for v in a.get("MajorAxisEnd3D").split()[:2])
                r = abs(m[0] - c[0])
                if r >= 45.0:
                    radii_by_center[c] = max(radii_by_center.get(c, 0.0), r)
                    counts_by_center[c] = counts_by_center.get(c, 0) + 1
    ring_radii = sorted(r for c, r in radii_by_center.items() if counts_by_center.get(c, 0) >= 2)
    assert len(ring_radii) == 2, f"Expected 2 cycle circles, got {radii_by_center} / {counts_by_center}"
    r_small, r_large = ring_radii[0], ring_radii[-1]
    assert r_large <= 120.0, f"Nickel cycle radius too large/empty: {r_large:.1f} pt"
    assert r_small / r_large >= 0.78, f"Rings not matched in size: {r_small:.1f} vs {r_large:.1f} pt"
    # 3. Rotated tangent SET badge emitted on the A->B arc (non-zero RotationAngle)
    rot_texts = [t for t in root.iter("t") if t.get("RotationAngle") and "SET" in "".join(t.itertext())]
    assert rot_texts, "Expected tangent-rotated SET text on A->B arc"
    # 4. Horizontal fused-core & upright benzene snapping:
    #    - aromatic ring bonds sit on standard vertical/30-deg grid (within 4 deg)
    #    - fused 6+5 bicyclic cores (indane in F, G, 3) have strictly horizontal ring-center axis (within 4 deg)
    from pathlib import Path
    from rdkit import Chem
    import math
    from cdxml_toolkit.chemistry_semantics import read_fragments
    frags_out = read_fragments(Path(rep["output_path"]).read_text(encoding="utf-8"))
    arom_tilts = []
    fused_axis_tilts = []
    for _fid, fm in frags_out:
        if fm.GetNumAtoms() >= 10 and fm.GetNumConformers() > 0:
            conf = fm.GetConformer()
            for b in fm.GetBonds():
                if b.GetIsAromatic():
                    p1 = conf.GetAtomPosition(b.GetBeginAtomIdx())
                    p2 = conf.GetAtomPosition(b.GetEndAtomIdx())
                    ang = math.degrees(math.atan2(p2.y - p1.y, p2.x - p1.x)) % 60.0
                    arom_tilts.append(abs(ang - 30.0))
            rings = list(fm.GetRingInfo().AtomRings())
            for ri_i in range(len(rings)):
                for ri_j in range(ri_i + 1, len(rings)):
                    if len(set(rings[ri_i]) & set(rings[ri_j])) >= 2:
                        c1x = sum(conf.GetAtomPosition(a).x for a in rings[ri_i]) / len(rings[ri_i])
                        c1y = sum(conf.GetAtomPosition(a).y for a in rings[ri_i]) / len(rings[ri_i])
                        c2x = sum(conf.GetAtomPosition(a).x for a in rings[ri_j]) / len(rings[ri_j])
                        c2y = sum(conf.GetAtomPosition(a).y for a in rings[ri_j]) / len(rings[ri_j])
                        axis_deg = abs(math.degrees(math.atan2(c2y - c1y, c2x - c1x)))
                        fused_axis_tilts.append(min(axis_deg, abs(180.0 - axis_deg)))
    assert arom_tilts and max(arom_tilts) < 4.0, f"Benzene rings are still crooked (max tilt {max(arom_tilts):.1f} deg)"
    assert fused_axis_tilts and max(fused_axis_tilts) < 4.0, f"Fused bicyclic cores not horizontal (max tilt {max(fused_axis_tilts):.1f} deg)"
    # 5. Terminal alkene C=C side chains on 1 and E extend in horizontal +/-30 deg zigzag (never drooping vertically ~90 deg)
    alkene_tilts = []
    for _fid, fm in frags_out:
        if fm.GetNumConformers() == 0:
            continue
        conf = fm.GetConformer()
        for b in fm.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE and not b.IsInRing():
                a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
                if a1.GetAtomicNum() == 6 and a2.GetAtomicNum() == 6:
                    p1, p2 = conf.GetAtomPosition(a1.GetIdx()), conf.GetAtomPosition(a2.GetIdx())
                    ang = abs(math.degrees(math.atan2(p2.y - p1.y, p2.x - p1.x)))
                    ang = min(ang, abs(180.0 - ang))
                    alkene_tilts.append(ang)
    assert alkene_tilts and max(alkene_tilts) < 45.0, f"Alkene side chains droop vertically (max angle {max(alkene_tilts):.1f} deg)"
    # 6. Paired 2 -> [SET] -> C kiss arc actually passes through the rotated SET badge (<= 4.5 pt gap)
    rot_box = [float(v) for v in rot_texts[0].get("BoundingBox").split()]
    rot_cx, rot_cy = (rot_box[0] + rot_box[2]) / 2.0, (rot_box[1] + rot_box[3]) / 2.0
    ring_centers = {c for c, cnt in counts_by_center.items() if cnt >= 2}
    side_arcs = []
    for a in root.iter("arrow"):
        if not (a.get("AngularSize") and a.get("Center3D") and a.get("Tail3D") and a.get("Head3D")):
            continue
        c = tuple(round(float(v), 1) for v in a.get("Center3D").split()[:2])
        if c in ring_centers:
            continue
        side_arcs.append(a)
    assert len(side_arcs) >= 4, f"Expected >= 4 side curved arcs (paired SET + 1, C, 3), got {len(side_arcs)}"
    def _sample_arrow_pts(a_el):
        c_v = [float(v) for v in a_el.get("Center3D").split()[:2]]
        m_v = [float(v) for v in a_el.get("MajorAxisEnd3D").split()[:2]]
        t_v = [float(v) for v in a_el.get("Tail3D").split()[:2]]
        r_a = math.hypot(m_v[0] - c_v[0], m_v[1] - c_v[1])
        ang0 = math.atan2(-(t_v[1] - c_v[1]), t_v[0] - c_v[0])
        sweep = math.radians(float(a_el.get("AngularSize")))
        return [(c_v[0] + r_a * math.cos(ang0 + sweep * k / 24), c_v[1] - r_a * math.sin(ang0 + sweep * k / 24)) for k in range(25)]
    paired_dists = [min(math.dist(p, (rot_cx, rot_cy)) for p in _sample_arrow_pts(a)) for a in side_arcs]
    assert min(paired_dists) <= 4.5, f"Paired SET kiss arc separated from rotated SET badge by {min(paired_dists):.1f} pt"
    # 7. Single-species side curves (1, C, 3) are compact (chord <= 52 pt)
    single_chords = []
    for a in side_arcs:
        pts_a = _sample_arrow_pts(a)
        if min(math.dist(p, (rot_cx, rot_cy)) for p in pts_a) <= 18.0:
            continue  # skip paired SET kiss arc
        single_chords.append(math.dist(pts_a[0], pts_a[-1]))
    assert single_chords and max(single_chords) <= 52.0, f"Single-species side connectors too long: {[round(x, 1) for x in single_chords]}"
    # 8. Compound labels sit tightly beneath their structures (carbon-bottom <= 12.0 pt, heteroatom-bottom <= 16.0 pt)
    frag_bottoms = []
    for frag_el in root.iter("fragment"):
        pts_f = []
        for n_el in frag_el.findall("n"):
            if not n_el.get("p"):
                continue
            nx_f, ny_f = [float(v) for v in n_el.get("p").split()[:2]]
            is_het = bool(n_el.get("Element") and n_el.get("Element") != "6")
            pts_f.append((nx_f, ny_f, is_het))
        if pts_f:
            max_y = max(p[1] for p in pts_f)
            bot_het = any((max_y - p[1]) < 3.0 and p[2] for p in pts_f)
            frag_bottoms.append((min(p[0] for p in pts_f), max(p[0] for p in pts_f), max_y, bot_het))
    label_gaps = []
    for t_el in root.iter("t"):
        txt = "".join(t_el.itertext()).strip()
        if txt in ("1", "2", "3", "E", "F", "G") and t_el.get("p"):
            lx, ly = [float(v) for v in t_el.get("p").split()[:2]]
            cands = [(ly - by, bh) for bx1, bx2, by, bh in frag_bottoms if bx1 - 15.0 <= lx <= bx2 + 15.0 and 0.0 < ly - by < 30.0]
            if cands:
                gap, bh = min(cands, key=lambda x: x[0])
                label_gaps.append((txt, gap, bh))
    assert label_gaps
    for txt, gap, bh in label_gaps:
        lim = 16.0 if bh else 12.0
        assert gap <= lim, f"Compound label {txt!r} too far below structure: {gap:.1f} pt > {lim} pt (het={bh})"
    # 9. No side connector arrow intersects any compound label box (e.g. leaving arrow never hits '3')
    label_boxes = []
    for t_el in root.iter("t"):
        txt = "".join(t_el.itertext()).strip()
        if txt in ("1", "2", "3", "A", "B", "C", "D", "E", "F", "G", "H") and t_el.get("BoundingBox"):
            b = [float(v) for v in t_el.get("BoundingBox").split()]
            label_boxes.append((txt, (b[0] - 1.5, b[1] - 1.5, b[2] + 1.5, b[3] + 1.5)))
    for a in side_arcs:
        pts_a = _sample_arrow_pts(a)
        for txt, lb in label_boxes:
            for p_a in pts_a:
                assert not (lb[0] <= p_a[0] <= lb[2] and lb[1] <= p_a[1] <= lb[3]), (
                    f"Side connector arrow hits compound label {txt!r} at {p_a} (box {lb})"
                )
    # 10. Paired SET arrowhead clears C's radical p-orbital lobe (>= 11.0 pt from radical carbon center,
    #     beyond the 8.6 pt shaded lobe tip)
    rad_centers = []
    for frag_el in root.iter("fragment"):
        for n_el in frag_el.findall("n"):
            if n_el.get("Radical") == "Doublet" and n_el.get("p"):
                rx_c, ry_c = [float(v) for v in n_el.get("p").split()[:2]]
                rad_centers.append((rx_c, ry_c))
    assert len(rad_centers) == 2
    paired_arrow = min(side_arcs, key=lambda a: min(math.dist(p, (rot_cx, rot_cy)) for p in _sample_arrow_pts(a)))
    p_head = [float(v) for v in (paired_arrow.get("Head3D") if paired_arrow.get("ArrowheadHead") == "Full" else paired_arrow.get("Tail3D")).split()[:2]]
    min_rad_head_dist = min(math.dist(p_head, rc) for rc in rad_centers)
    assert min_rad_head_dist >= 11.0, f"Paired SET arrowhead stabs C's radical lobe (only {min_rad_head_dist:.1f} pt from radical C)"
    # 11. Both C amide radicals share ACS carbonyl-upright (vertical C=O) horizontal backbone style
    co_vertical_ok = []
    for _fid, fm in frags_out:
        if fm.GetNumConformers() == 0:
            continue
        has_rad = any(at.GetNumRadicalElectrons() > 0 for at in fm.GetAtoms())
        if not has_rad:
            continue
        conf = fm.GetConformer()
        for b in fm.GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE:
                syms = {b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()}
                if syms == {6, 8}:
                    p1, p2 = conf.GetAtomPosition(b.GetBeginAtomIdx()), conf.GetAtomPosition(b.GetEndAtomIdx())
                    bl = math.hypot(p2.x - p1.x, p2.y - p1.y) or 1.0
                    co_vertical_ok.append(abs(p2.x - p1.x) / bl)
    assert len(co_vertical_ok) == 2 and max(co_vertical_ok) < 0.30, (
        f"Radical amide C=O bonds not vertical/uniform across left & right C: {co_vertical_ok}"
    )
    # 12. Expelled byproducts (-H+ / -CO2) sit snugly inside the concave crook of the SET arc (<= 38 pt from SET badge)
    co2_texts = [t for t in root.iter("t") if "CO" in "".join(t.itertext()) and t.get("BoundingBox")]
    assert co2_texts, "Expected -CO2 leave_text caption"
    cb = [float(v) for v in co2_texts[0].get("BoundingBox").split()]
    co2_cx, co2_cy = (cb[0] + cb[2]) / 2.0, (cb[1] + cb[3]) / 2.0
    co2_dist = math.dist((co2_cx, co2_cy), (rot_cx, rot_cy))
    assert co2_dist <= 38.0, f"-H+/-CO2 drifted too far from SET curve crook ({co2_dist:.1f} pt > 38 pt)"


def test_energy_profile_three_journal_variants_thick_bars_inplot_legend_and_label_polarity(tmp_path):
    """3 journal DFT energy-profile variants: thick bars, in-plot legend, consistent decimals, non-inverted labels."""
    base_brief = {
        "kind": "energy_profile",
        "unit": "kcal/mol",
        "energy_symbol": "ΔG",
        "y_label": "ΔG (M06-2X, kcal/mol)",
        "x_label": "Reaction Coordinate",
        "show_values": True,
        "label_bold": True,
        "ts_marker": "dagger",
        "pathways": [
            {
                "label": "Path Z-E (favored)",
                "color": "#2E7D32",
                "points": [
                    {"id": "CP1", "label": "CP1", "energy": 0.0, "x": 0.0, "structure": {"smiles": "COP(=O)(O)OC"}},
                    {"id": "CP3", "label": "CP3", "energy": -0.7, "x": 0.1429},
                    {"id": "TS1Z", "label": "TS1-Z", "kind": "ts", "energy": 17.6, "x": 0.2857, "leave": "H2O"},
                    {"id": "CP4Z", "label": "CP4-Z", "energy": 6.3, "x": 0.4286, "enter": "CP5",
                     "structure": {"smiles": "c1ccc(-c2ccc[nH]2)cc1"}},
                    {"id": "TS2ZE", "label": "TS2-Z-E", "kind": "ts", "energy": 13.1, "x": 0.5714},
                    {"id": "CP6E", "label": "CP6-E", "energy": 3.4, "x": 0.7143},
                    {"id": "TS3E", "label": "TS3-E", "kind": "ts", "energy": 13.0, "x": 0.8571, "leave": "CP7-E"},
                    {"id": "PROD", "label": "CP1", "energy": -4.9, "x": 1.0},
                ],
            },
            {
                "label": "Path E-E (disfavored)",
                "color": "#B83A2D",
                "dashed": True,
                "points": [
                    {"id": "CP1_e", "label": "CP1", "energy": 0.0, "x": 0.0},
                    {"id": "CP3_e", "label": "CP3", "energy": -0.7, "x": 0.1429},
                    {"id": "TS1E", "label": "TS1-E", "kind": "ts", "energy": 17.8, "x": 0.2857},
                    {"id": "CP4E", "label": "CP4-E", "energy": 8.3, "x": 0.4286},
                    {"id": "TS2EE", "label": "TS2-E-E", "kind": "ts", "energy": 20.0, "x": 0.5714},
                ],
            },
            {
                "label": "Path Z-Z",
                "color": "#1F4E9E",
                "dashed": True,
                "points": [
                    {"id": "CP4Z_b", "label": "CP4-Z", "energy": 6.3, "x": 0.4286},
                    {"id": "TS2ZZ", "label": "TS2-Z-Z", "kind": "ts", "energy": 18.2, "x": 0.5714},
                    {"id": "CP6Z", "label": "CP6-Z", "energy": 6.1, "x": 0.7143},
                    {"id": "TS3Z", "label": "TS3-Z", "kind": "ts", "energy": 12.1, "x": 0.8571},
                    {"id": "PROD_b", "label": "CP1", "energy": -4.9, "x": 1.0},
                ],
            },
        ],
        "arrows": [
            {"pathway": 2, "from": "TS2ZE", "to": "TS2ZZ", "label": "ΔΔG{sup:‡} = 5.1"},
        ],
    }

    bad = draw_figure({**base_brief, "variant": "nonexistent_variant"}, output_path=str(tmp_path / "bad.cdxml"))
    assert bad["ok"] is False

    def _caption_y(root, needle: str) -> float:
        for t in root.iter("t"):
            txt = "".join(t.itertext())
            if needle in txt and t.get("p"):
                return float(t.get("p").split()[1])
        raise AssertionError(f"Caption {needle!r} not found")

    def _color_table(root) -> dict[str, tuple[float, float, float]]:
        ct = root.find("colortable")
        if ct is None:
            return {}
        return {
            str(i + 2): (float(c.get("r", 0)), float(c.get("g", 0)), float(c.get("b", 0)))
            for i, c in enumerate(ct.findall("color"))
        }

    for variant in ("nature_levels", "jacs_classic", "angew_smooth"):
        rep = draw_figure({**base_brief, "variant": variant}, output_path=str(tmp_path / f"{variant}.cdxml"))
        assert rep["ok"] is True, f"{variant} failed: {rep.get('errors')}"
        assert rep["checks_passed"] is True, f"{variant} check failed: {rep.get('check')}"
        assert not [w for w in rep["check"]["warnings"] if w.get("code") == "text_over_ink"], (
            f"{variant} text_over_ink: {rep['check']['warnings']}"
        )
        root = _root(rep)
        all_texts = ["".join(t.itertext()) for t in root.iter("t")]

        # 1. Consistent 1-decimal precision (0.0, 20.0, 13.0 instead of 0, 20, 13)
        assert any("0.0" in s for s in all_texts), f"{variant}: missing 0.0 in {all_texts}"
        assert any("20.0" in s for s in all_texts), f"{variant}: missing 20.0 in {all_texts}"
        assert any("13.0" in s for s in all_texts), f"{variant}: missing 13.0 in {all_texts}"

        # 2. Non-inverted stacked-plateau polarity: higher energy label sits strictly higher (smaller y)
        y_ts1e = _caption_y(root, "TS1-E")
        y_ts1z = _caption_y(root, "TS1-Z")
        assert y_ts1e < y_ts1z, f"{variant}: TS1-E (17.8) y={y_ts1e:.1f} must sit above TS1-Z (17.6) y={y_ts1z:.1f}"
        y_ts2ee = _caption_y(root, "TS2-E-E")
        y_ts2zz = _caption_y(root, "TS2-Z-Z")
        y_ts2ze = _caption_y(root, "TS2-Z-E")
        assert y_ts2ee < y_ts2zz < y_ts2ze, (
            f"{variant}: TS2 stack inverted: E-E={y_ts2ee:.1f}, Z-Z={y_ts2zz:.1f}, Z-E={y_ts2ze:.1f}"
        )

        # 3. Compact legend: legend captions stay within horizontal canvas (no bloated 130+ pt right margin)
        bb = [float(v) for v in root.get("BoundingBox").split()]
        canvas_w = bb[2] - bb[0]
        assert canvas_w <= 640.0, f"{variant}: canvas width bloated to {canvas_w:.1f} pt (legend outside?)"

        # 4. Variant-specific geometry
        if variant in ("nature_levels", "jacs_classic"):
            thick_bars = [
                a for a in root.iter("arrow")
                if a.get("ArrowheadHead") == "None"
                and a.get("ArrowheadTail") in (None, "None")
                and float(a.get("LineWidth", "0.6")) >= 1.8
            ]
            assert len(thick_bars) >= 12, f"{variant}: expected >=12 thick horizontal level bars, got {len(thick_bars)}"
            # Shared CP1 bar (leftmost thick bar) must keep Pathway 0 green (#2E7D32), not overpainted red
            cmap = _color_table(root)
            left_bar = min(thick_bars, key=lambda a: float(a.get("Tail3D").split()[0]))
            rgb = cmap.get(left_bar.get("color", ""), (0, 0, 0))
            assert rgb[1] > rgb[0] and rgb[1] > rgb[2], f"{variant}: shared CP1 bar overpainted rgb={rgb}"

            connectors = [
                a for a in root.iter("arrow")
                if a.get("ArrowheadHead") == "None"
                and a.get("ArrowheadTail") in (None, "None")
                and float(a.get("LineWidth", "0.6")) < 1.5
                and abs(float(a.get("Head3D").split()[0]) - float(a.get("Tail3D").split()[0])) > 10.0
                and abs(float(a.get("Head3D").split()[1]) - float(a.get("Tail3D").split()[1])) > 1.0
            ]
            if variant == "nature_levels":
                # Favored pathway has solid connectors; disfavored pathways have dashed connectors
                solid_conns = [a for a in connectors if a.get("LineType") != "Dashed"]
                dashed_conns = [a for a in connectors if a.get("LineType") == "Dashed"]
                assert len(solid_conns) >= 5 and len(dashed_conns) >= 5, (
                    f"nature_levels: expected solid favored & dashed disfavored connectors, "
                    f"got solid={len(solid_conns)}, dashed={len(dashed_conns)}"
                )
            else:
                # jacs_classic: all diagonal connectors dashed
                assert connectors and all(a.get("LineType") == "Dashed" for a in connectors)
        else:
            # angew_smooth: smooth curves with bold stroke (>= 1.2 pt)
            smooth_curves = [c for c in root.iter("curve") if float(c.get("LineWidth", "0.6")) >= 1.2]
            assert len(smooth_curves) >= 3, f"angew_smooth: expected >=3 smooth curves, got {len(smooth_curves)}"








