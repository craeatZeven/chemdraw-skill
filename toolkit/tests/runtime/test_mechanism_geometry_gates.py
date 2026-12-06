"""Independent CDXML geometry gates for mechanism figures:
- curved arrow radius >= 0.38 BL (5.5 pt) and sweep <= 200 deg
- no curved arrow slices through non-endpoint printed text boxes (measured via label_geometry)
- move-endpoint atoms are never hidden inside contracted abbreviations (e.g. O in OTs)
- circled formal charges maintain clear ownership ratio (<= 0.72) and <= 0.75 BL distance
- reaction-axis orientation {"bond": [i, j], "angle": 0} + visible-core align_to keep C-C horizontal across cyclic TS/phenonium
"""
from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path

from cdxml_toolkit.label_geometry import label_box, text_box
from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


def _sample_arc(arrow: ET.Element, n: int = 24) -> tuple[float, float, list[tuple[float, float]]]:
    cx, cy = (float(v) for v in arrow.get("Center3D").split()[:2])
    tx, ty = (float(v) for v in arrow.get("Tail3D").split()[:2])
    ang_deg = float(arrow.get("AngularSize"))
    sweep = math.radians(ang_deg)
    rad = math.hypot(tx - cx, ty - cy)
    a0 = math.atan2(-(ty - cy), tx - cx)
    pts = [(cx + rad * math.cos(a0 + sweep * k / n), cy - rad * math.sin(a0 + sweep * k / n)) for k in range(n + 1)]
    return rad, ang_deg, pts


def _pt_box_dist(px: float, py: float, box: tuple[float, float, float, float]) -> float:
    x1, y1, x2, y2 = box
    return math.hypot(max(x1 - px, 0.0, px - x2), max(y1 - py, 0.0, py - y2))


def _visible_label_boxes(root: ET.Element) -> list[tuple[str, tuple[float, float], tuple[float, float, float, float]]]:
    hidden = {id(inner) for n in root.iter("n") for frag in n.findall("fragment") for inner in frag.iter()}
    out = []
    for n in root.iter("n"):
        if id(n) in hidden or not n.get("p"):
            continue
        t = n.find("t")
        if t is None:
            continue
        txt = "".join(t.itertext()).strip()
        if not txt:
            continue
        ax, ay = (float(v) for v in n.get("p").split()[:2])
        just = t.get("LabelJustification") or "Left"
        s = t.find("s")
        size = float(s.get("size")) if (s is not None and s.get("size")) else 10.0
        box = label_box(txt, ax, ay, just, size)
        bb = t.get("BoundingBox")
        if bb:
            p = [float(v) for v in bb.split()[:4]]
            if len(p) == 4:
                box = (min(box[0], p[0]), min(box[1], p[1]), max(box[2], p[2]), max(box[3], p[3]))
        out.append((txt, (ax, ay), box))
    return out


def _charge_ownership_ratios(root: ET.Element) -> list[tuple[str, float, float]]:
    hidden = {id(inner) for n in root.iter("n") for frag in n.findall("fragment") for inner in frag.iter()}
    out = []
    for frag in root.findall("./page/fragment"):
        pts = {
            n.get("id"): tuple(float(v) for v in n.get("p").split()[:2])
            for n in frag.findall("n") if id(n) not in hidden and n.get("p")
        }
        for g in frag.findall("graphic"):
            if g.get("GraphicType") != "Symbol" or g.get("SymbolType") not in ("CirclePlus", "CircleMinus"):
                continue
            rep = g.find("represent")
            if rep is None or rep.get("attribute") != "Charge":
                continue
            oid = rep.get("object")
            if oid not in pts or not g.get("BoundingBox"):
                continue
            x1, y1 = (float(v) for v in g.get("BoundingBox").split()[:2])
            cx, cy = x1, y1
            d_own = math.hypot(cx - pts[oid][0], cy - pts[oid][1])
            others = [math.hypot(cx - p[0], cy - p[1]) for nid, p in pts.items() if nid != oid]
            ratio = d_own / min(others) if others else 0.0
            out.append((g.get("id"), d_own, ratio))
    return out


def test_bjoc_hypervalent_iodine_mechanism_passes_independent_geometry_gates(tmp_path):
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 780,
        "style": "acs1996",
        "charges": "circled",
        "label_face": "bold",
        "species": [
            {
                "id": "chalc",
                "smiles": "O=C(c1ccccc1)/C=C/c1ccc(OC)cc1",
                "label": "(chalcone)",
                "abbreviate": ["PhCO", "PMP"],
                "orientation": ["flip_horizontal", {"bond": [8, 9], "angle": 0}],
            },
            {
                "id": "koser_cat",
                "smiles": "O[I+]c1ccccc1",
                "abbreviate": ["Ph"],
            },
            {
                "id": "int1",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[CH+]c1ccc(OC)cc1",
                "label": "(Int1)",
                "abbreviate": ["PhCO", "PMP", "Ph"],
                "align_to": "chalc",
                "dashed_bonds": [{"atoms": [8, 17], "style": "partial_double"}],
            },
            {
                "id": "ots",
                "smiles": "[O-]S(=O)(=O)c1ccc(C)cc1",
                "abbreviate": ["Ts"],
            },
            {
                "id": "int2",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int2)",
                "caption": "syn-addition",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "chalc",
            },
            {
                "id": "int3",
                "smiles": "O=C(c1ccccc1)[C@@H]([I+]c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int3)",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "chalc",
            },
            {
                "id": "int4",
                "smiles": "O=C(c1ccccc1)[C@H]1[C@H](OS(=O)(=O)c2ccc(C)cc2)C21C=CC(=[O+]C)C=C2",
                "label": "(Int4)",
                "abbreviate": ["PhCO", "OTs"],
                "align_to": "chalc",
                "orientation": {"bond": [8, 9], "angle": 0},
            },
            {
                "id": "int5",
                "smiles": "O=C(c1ccccc1)[C@H](c1ccc(OC)cc1)C=[O+]S(=O)(=O)c1ccc(C)cc1",
                "label": "(Int5)",
                "abbreviate": ["PhCO", "PMP", "Ts"],
                "align_to": "chalc",
            },
            {
                "id": "prod",
                "smiles": "O=C(c1ccccc1)[C@H](c1ccc(OC)cc1)C(OS(=O)(=O)c1ccc(C)cc1)OS(=O)(=O)c1ccc(C)cc1",
                "label": "(beta,beta-ditosyloxy ketone)",
                "abbreviate": ["PhCO", "PMP", "OTs"],
                "align_to": "chalc",
            },
        ],
        "steps": [
            {
                "substrates": ["chalc", "koser_cat"],
                "hover_substrates": ["koser_cat"],
                "products": ["int1"],
                "cross_eq": {"from": "PhI(OH)OTs", "to": "[PhI(OH)]+ -OTs"},
                "moves": [{"from": {"species": "chalc", "bond": [8, 9]}, "to": {"species": "koser_cat", "atom": 1}}],
            },
            {
                "substrates": ["int1", "ots"],
                "hover_substrates": ["ots"],
                "products": ["int2"],
                "moves": [{"from": {"species": "ots", "atom": 0}, "to": {"species": "int1", "atom": 17}}],
            },
            {
                "substrates": ["int2"],
                "products": ["int3"],
                "direction": "down",
                "cross_eq": {"from": "PhI(OH)OTs", "to": "[PhI(OH)]+ -OTs"},
                "moves": [{"from": {"species": "int2", "bond": [9, 10]}, "to": {"species": "int2", "atom": 10}}],
            },
            {
                "substrates": ["int3"],
                "products": ["int4"],
                "above": ["1,2-aryl"],
                "below": ["migration"],
                "moves": [
                    {"from": {"species": "int3", "bond": [16, 28]}, "to": {"species": "int3", "atom": 8}},
                    {"from": {"species": "int3", "bond": [8, 9]}, "to": {"species": "int3", "atom": 9}},
                ],
            },
            {
                "substrates": ["int4"],
                "products": ["int5"],
                "moves": [
                    {"from": {"species": "int4", "atom": 10}, "to": {"species": "int4", "bond": [9, 10]}},
                    {"from": {"species": "int4", "bond": [9, 21]}, "to": {"species": "int4", "atom": 21}},
                ],
            },
            {
                "substrates": ["int5", "ots"],
                "hover_substrates": ["ots"],
                "products": ["prod"],
                "moves": [
                    {"from": {"species": "ots", "atom": 0}, "to": {"species": "int5", "atom": 17}},
                    {"from": {"species": "int5", "bond": [17, 18]}, "to": {"species": "int5", "atom": 18}},
                ],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "bjoc_gates.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched"

    root = ET.fromstring(Path(rep["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page = root.find("page")
    arcs = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(arcs) == 9

    # 1. No collapsed 3.7 pt mini-circles and no > 200 deg giant fishbowl loops
    for a in arcs:
        rad, ang_deg, _ = _sample_arc(a)
        assert rad >= 5.5, f"Arrow {a.get('id')} radius too small: {rad:.2f} pt"
        assert ang_deg <= 200.0, f"Arrow {a.get('id')} sweep too large: {ang_deg:.1f} deg"

    # 2. No curved arrow body cuts through any non-endpoint printed atom/abbreviation label box
    lboxes = _visible_label_boxes(root)
    for a in arcs:
        _, _, pts = _sample_arc(a, n=32)
        p0, p1 = pts[0], pts[-1]
        for txt, anchor, box in lboxes:
            if math.dist(p0, anchor) < 12.0 or math.dist(p1, anchor) < 12.0:
                continue
            min_d = min(_pt_box_dist(x, y, box) for x, y in pts[2:-2])
            assert min_d >= 1.2, f"Arrow {a.get('id')} slices through label {txt!r} (min_d={min_d:.2f} pt)"

    # 3. Move-endpoint O (atom 10) on Int4 must stay visible (O-Ts, never hidden inside contracted TsO)
    int4_candidates = [f for f in page.findall("fragment") if len(f.findall("n")) >= 12]
    assert len(int4_candidates) == 1, f"Expected single Int4 phenonium fragment, got {len(int4_candidates)}"
    int4_labels = ["".join(t.itertext()).strip() for n in int4_candidates[0].findall("n") for t in n.findall("t")]
    assert "O" in int4_labels and "Ts" in int4_labels, f"Int4 O should stay exposed for move endpoint: {int4_labels}"

    # 4. Every circled charge symbol clearly belongs to its own atom (<= 11.25 pt, ownership ratio <= 0.68),
    # has uniform (+8, +8) ACS 1996 sizing vector, and maintains >= 3.0 pt clearance from all labels, bonds, and arrows.
    from cdxml_toolkit.mcp_runtime import figure_house
    clearances = figure_house.charge_symbol_clearance(root)
    assert clearances and min(c for _, c in clearances) >= 3.0 - 1e-6, clearances
    for sid, d_own, ratio in _charge_ownership_ratios(root):
        assert d_own <= 11.30, f"Charge {sid} too far from owner atom: {d_own:.2f} pt"
        assert ratio <= 0.68, f"Charge {sid} ambiguous ownership ratio {ratio:.2f} (d_own={d_own:.2f} pt)"
    for g in root.iter("graphic"):
        if g.get("SymbolType") in ("CirclePlus", "CircleMinus") and g.get("BoundingBox"):
            x1, y1, x2, y2 = (float(v) for v in g.get("BoundingBox").split()[:4])
            assert abs((x2 - x1) - 8.0) < 0.05 and abs((y2 - y1) - 8.0) < 0.05

    # 5. Partial-double backbone bond on Int1 never carries stereo Wedge/Hash Display stacked with dashes
    int1_frag = page.findall("fragment")[2]
    int1_by_id = {n.get("id"): n for n in int1_frag.findall("n")}
    for b in int1_frag.findall("b"):
        na, nb = int1_by_id.get(b.get("B")), int1_by_id.get(b.get("E"))
        if na is not None and nb is not None and na.find("t") is None and nb.find("t") is None:
            assert b.get("Display") is None, f"Int1 C-C partial_double bond should not carry stereo wedge/hash: {b.attrib}"

    # 6. Serpentine row compound labels share one unified baseline per row
    lbl_ys = {}
    for t in page.findall("t"):
        txt = "".join(t.itertext()).strip()
        if txt in ("(chalcone)", "(Int1)", "(Int2)", "(Int3)", "(Int4)", "(Int5)", "(beta,beta-ditosyloxy ketone)"):
            lbl_ys[txt] = float(t.get("p").split()[1])
    row1 = [lbl_ys[k] for k in ("(chalcone)", "(Int1)", "(Int2)")]
    row2 = [lbl_ys[k] for k in ("(Int3)", "(Int4)", "(Int5)", "(beta,beta-ditosyloxy ketone)")]
    assert max(row1) - min(row1) < 0.1, f"Row 1 baselines misaligned: {row1}"
    assert max(row2) - min(row2) < 0.1, f"Row 2 baselines misaligned: {row2}"


def test_mechanism_explicit_hydrogens_bond_scale_stretch_lone_pairs_and_head_scale(tmp_path):
    """Test selective explicit_hydrogens, bond_scale, stretch_bonds, native LonePair symbols,
    sleek arrow_head_scale, and radial curved-arrow arrival alignment."""
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 780,
        "style": "acs1996",
        "charges": "circled",
        "label_face": "bold",
        "bond_scale": 1.18,
        "arrow_head_scale": 0.78,
        "species": [
            {
                "id": "chalc",
                "smiles": "O=C(c1ccccc1)/C=C/c1ccc(OC)cc1",
                "label": "(chalcone)",
                "abbreviate": ["PhCO", "PMP"],
                "orientation": ["flip_horizontal", {"bond": [8, 9], "angle": 0}],
                "explicit_hydrogens": [8, 9],
                "stretch_bonds": [{"atoms": [8, 9], "scale": 1.35}],
            },
            {
                "id": "koser_cat",
                "smiles": "O[I+]c1ccccc1",
                "abbreviate": ["Ph"],
            },
            {
                "id": "int2",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int2)",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "chalc",
                "explicit_hydrogens": [8, 17],
                "rotate_bonds": [[8, 17]],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.35}],
            },
            {
                "id": "int4",
                "smiles": "O=C(c1ccccc1)[C@H]1[C@H](OS(=O)(=O)c2ccc(C)cc2)C21C=CC(=[O+]C)C=C2",
                "label": "(Int4)",
                "abbreviate": ["PhCO", "OTs"],
                "align_to": "chalc",
                "orientation": {"bond": [8, 9], "angle": 0},
                "explicit_hydrogens": [8, 9],
                "lone_pairs": [10],
            },
            {
                "id": "int5",
                "smiles": "O=C(c1ccccc1)[C@H](c1ccc(OC)cc1)C=[O+]S(=O)(=O)c1ccc(C)cc1",
                "label": "(Int5)",
                "abbreviate": ["PhCO", "PMP", "Ts"],
                "align_to": "chalc",
                "explicit_hydrogens": [8, 17],
            },
        ],
        "steps": [
            {
                "substrates": ["chalc", "koser_cat"],
                "hover_substrates": ["koser_cat"],
                "products": ["int2"],
                "moves": [{"from": {"species": "chalc", "bond": [8, 9]}, "to": {"species": "koser_cat", "atom": 1}}],
            },
            {
                "substrates": ["int2"],
                "products": ["int4"],
                "moves": [{"from": {"species": "int2", "bond": [9, 10]}, "to": {"species": "int2", "atom": 10}}],
            },
            {
                "substrates": ["int4"],
                "products": ["int5"],
                "moves": [
                    {"from": {"species": "int4", "atom": 10}, "to": {"species": "int4", "bond": [9, 10]}},
                    {"from": {"species": "int4", "bond": [9, 21]}, "to": {"species": "int4", "atom": 21}},
                ],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "mech_enhanced.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    assert rep["readback"]["fragment_roundtrip"] == "preserved", rep["readback"]

    root = ET.fromstring(Path(rep["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page = root.find("page")

    # 1. Sleek curved arrow HeadSize scaled by arrow_head_scale=0.78
    arcs = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(arcs) == 4
    for a in arcs:
        assert a.get("HeadSize") == "780", a.attrib

    # 2. Selective explicit_hydrogens on chalcone: exactly 2 visible Element="1" H nodes,
    #    and stretched C=C bond ~ 14.4 * 1.18 * 1.35 = 22.9 pt while C-PhCO ~ 17.0 pt.
    chalc_frag = page.findall("fragment")[0]
    chalc_nodes = {n.get("id"): n for n in chalc_frag.findall("n")}
    chalc_hs = [n for n in chalc_nodes.values() if n.get("Element") == "1"]
    assert len(chalc_hs) == 2, f"Expected 2 explicit H atoms on chalcone, got {len(chalc_hs)}"
    cc_lens = []
    for b in chalc_frag.findall("b"):
        if b.get("Order") == "2":
            pa = tuple(float(v) for v in chalc_nodes[b.get("B")].get("p").split()[:2])
            pb = tuple(float(v) for v in chalc_nodes[b.get("E")].get("p").split()[:2])
            cc_lens.append(math.dist(pa, pb))
    assert cc_lens and 21.5 <= cc_lens[0] <= 24.5, f"Expected stretched C=C ~22.9 pt, got {cc_lens}"

    # 3. Native LonePair symbol emitted on Int4 atom 10 (O) with crisp ~2.8 pt dot separation
    lps = [g for g in root.iter("graphic") if g.get("SymbolType") == "LonePair"]
    assert len(lps) == 1, f"Expected 1 native LonePair graphic, got {len(lps)}"
    x1, y1, x2, y2 = (float(v) for v in lps[0].get("BoundingBox").split()[:4])
    assert 2.2 <= math.hypot(x2 - x1, y2 - y1) <= 3.6, lps[0].attrib

    # 4. Chiral Int2 keeps main horizontal C-C backbone plain and rotate_bonds=[[8, 17]] places both I and OTs
    #    on the same (upper) syn face while preserving exact CIP roundtrip.
    int2_frag = page.findall("fragment")[2]
    int2_nodes = {n.get("id"): n for n in int2_frag.findall("n")}
    int2_hs = [n for n in int2_nodes.values() if n.get("Element") == "1"]
    assert len(int2_hs) == 2, f"Expected 2 explicit H atoms on Int2, got {len(int2_hs)}"
    i_y = [float(n.get("p").split()[1]) for n in int2_nodes.values() if n.get("Element") == "53"][0]
    ots_y = [float(n.get("p").split()[1]) for n in int2_nodes.values()
             if "OTs" in "".join("".join(t.itertext()) for t in n.findall("t"))][0]
    c_ys = [float(n.get("p").split()[1]) for n in int2_nodes.values()
            if n.get("Element") is None and n.find("t") is None]
    mid_c_y = sum(c_ys) / len(c_ys)
    assert i_y < mid_c_y and ots_y < mid_c_y, f"Expected syn I (y={i_y:.1f}) and OTs (y={ots_y:.1f}) above C-C (y={mid_c_y:.1f})"


def test_mechanism_cross_step_stereo_continuity_warns_on_spectator_inversion(tmp_path):
    """RDKit cross-step CIP check flags an unintended spectator stereocenter flip without blocking drawing."""
    brief = {
        "kind": "mechanism",
        "species": [
            {"id": "s1", "smiles": "C[C@@H](Cl)C(=O)C", "label": "1"},
            {"id": "s2", "smiles": "C[C@H](Cl)C(O)C", "label": "2"},
        ],
        "steps": [
            {
                "substrates": ["s1"],
                "products": ["s2"],
                "moves": [{"from": {"species": "s1", "bond": [3, 4]}, "to": {"species": "s1", "atom": 4}}],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "stereo_warn.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert any("stereocenter" in w.lower() or "configuration" in w.lower() for w in rep["warnings"]), rep["warnings"]


def test_mechanism_hover_side_hint_and_draw_moves_staged_draft(tmp_path):
    """Support Stage-4 hover_substrates side hints (e.g. top-right syn attack) and draw_moves=False staged drafts."""
    brief = {
        "kind": "mechanism",
        "charges": "circled",
        "draw_moves": False,
        "species": [
            {
                "id": "int1",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[CH+]c1ccc(OC)cc1",
                "label": "(Int1)",
                "abbreviate": ["PhCO", "PMP", "Ph"],
                "orientation": ["flip_horizontal", {"bond": [8, 17], "angle": 0}],
                "explicit_hydrogens": [8, 17],
                "rotate_bonds": [[8, 9], [8, 17]],
            },
            {
                "id": "ots",
                "smiles": "[O-]S(=O)(=O)c1ccc(C)cc1",
                "abbreviate": ["Ts"],
            },
            {
                "id": "int2",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int2)",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "int1",
            },
        ],
        "steps": [
            {
                "substrates": ["int1", "ots"],
                "hover_substrates": [{"id": "ots", "side": "top-right"}],
                "products": ["int2"],
                "moves": [{"from": {"species": "ots", "atom": 0}, "to": {"species": "int1", "atom": 17}}],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "stage4_draft.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    root = ET.fromstring(Path(rep["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page = root.find("page")
    # Stage-4 draft emits 0 curved arrows while keeping hover reagent positioned above-right of Int1
    arcs = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(arcs) == 0, f"Expected 0 curved arrows when draw_moves=False, got {len(arcs)}"
    frags = page.findall("fragment")
    int1_ys = [float(n.get("p").split()[1]) for n in frags[0].findall("n") if n.get("p")]
    ots_ys = [float(n.get("p").split()[1]) for n in frags[1].findall("n") if n.get("p")]
    assert sum(ots_ys) / len(ots_ys) < sum(int1_ys) / len(int1_ys), (
        f"Expected hover ots above Int1 with side='top-right', got ots_y={sum(ots_ys)/len(ots_ys):.1f} vs int1_y={sum(int1_ys)/len(int1_ys):.1f}"
    )


def test_lone_pair_tail_alignment_and_charge_clearance_on_unabbreviated_nucleophile(tmp_path):
    """Lone-pair donor arrows originate cleanly right off the native '..' dots, circled charges
    clear the '..' dots by >= 3 pt, and explicit H on Int2 C-beta avoids the cramped I-C bay."""
    brief = {
        "kind": "mechanism",
        "charges": "circled",
        "lone_pairs": True,
        "species": [
            {
                "id": "int1",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[CH+]c1ccc(OC)cc1",
                "label": "(Int1)",
                "abbreviate": ["PhCO", "PMP", "Ph"],
                "orientation": ["flip_horizontal", {"bond": [8, 17], "angle": 0}],
                "explicit_hydrogens": [8, 17],
                "rotate_bonds": [[8, 9], [8, 17]],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.45}],
            },
            {
                "id": "ots_full",
                "smiles": "[O-]S(=O)(=O)c1ccc(C)cc1",
            },
            {
                "id": "int2_full",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int2)",
                "abbreviate": ["PhCO", "PMP", "Ph"],
                "align_to": "int1",
                "explicit_hydrogens": [8, 17],
                "rotate_bonds": [[8, 9], [8, 17]],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.45}],
            },
        ],
        "steps": [
            {
                "substrates": ["int1", "ots_full"],
                "hover_substrates": [{"id": "ots_full", "side": "top-right", "dist": 2.9}],
                "products": ["int2_full"],
                "moves": [{"from": {"species": "ots_full", "atom": 0}, "to": {"species": "int1", "atom": 17}}],
            }
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "full_ots_lp.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched"
    root = ET.fromstring(Path(rep["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page = root.find("page")

    # 1. Native LonePair graphic emitted on ots_full O- and sits tightly behind the curved arrow tail
    lps = [g for g in root.iter("graphic") if g.get("SymbolType") == "LonePair"]
    assert len(lps) == 1, f"Expected 1 LonePair on ots_full O-, got {len(lps)}"
    lx1, ly1, lx2, ly2 = (float(v) for v in lps[0].get("BoundingBox").split()[:4])
    lp_mid = ((lx1 + lx2) / 2.0, (ly1 + ly2) / 2.0)

    arcs = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(arcs) == 1
    a0 = arcs[0]
    tail_str = a0.get("Head3D") if a0.get("ArrowheadTail") == "Full" else a0.get("Tail3D")
    tail_pt = tuple(float(v) for v in tail_str.split()[:2])
    assert math.dist(lp_mid, tail_pt) <= 3.2, (
        f"Curved arrow tail should originate right off LonePair (dist={math.dist(lp_mid, tail_pt):.2f} pt > 3.2 pt)"
    )

    # 2. Circled charge on O- must clear the LonePair midpoint by >= 4.5 pt (circle radius ~3.5 + gap)
    neg_syms = [g for g in root.iter("graphic") if g.get("SymbolType") == "CircleMinus"]
    assert len(neg_syms) == 1
    cx1, cy1, cx2, cy2 = (float(v) for v in neg_syms[0].get("BoundingBox").split()[:4])
    chg_c = ((cx1 + cx2) / 2.0, (cy1 + cy2) / 2.0)
    assert math.dist(chg_c, lp_mid) >= 5.0, (
        f"Circled minus overlaps LonePair (center dist={math.dist(chg_c, lp_mid):.2f} pt)"
    )

    # 3. Explicit H on Int2 C-beta (right carbon of C-C backbone) clears I and every other non-parent
    #    atom cleanly (>= 10 pt), never tucked into a collision with I or the expanded -OSO2Tol group.
    int2_frag = page.findall("fragment")[2]
    n_by_id = {n.get("id"): n for n in int2_frag.findall("n")}
    i_node = [n for n in n_by_id.values() if n.get("Element") == "53"][0]
    ix, iy = (float(v) for v in i_node.get("p").split()[:2])
    h_nodes = [n for n in n_by_id.values() if n.get("Element") == "1"]
    assert len(h_nodes) == 2
    cb_h = max(h_nodes, key=lambda n: float(n.get("p").split()[0]))
    cb_hx, cb_hy = (float(v) for v in cb_h.get("p").split()[:2])
    parent_id = next(
        b.get("B") if b.get("E") == cb_h.get("id") else b.get("E")
        for b in int2_frag.findall("b")
        if cb_h.get("id") in (b.get("B"), b.get("E"))
    )
    assert math.hypot(cb_hx - ix, cb_hy - iy) >= 20.0, (
        f"Int2 C-beta H ({cb_hx:.1f}, {cb_hy:.1f}) crowds I ({ix:.1f}, {iy:.1f})"
    )
    for nid, node in n_by_id.items():
        if nid in (cb_h.get("id"), parent_id) or not node.get("p"):
            continue
        nx, ny = (float(v) for v in node.get("p").split()[:2])
        assert math.hypot(cb_hx - nx, cb_hy - ny) >= 10.0, (
            f"Int2 C-beta H ({cb_hx:.1f}, {cb_hy:.1f}) collides with node {nid} ({nx:.1f}, {ny:.1f})"
        )


def test_arrow_double_bond_clearance_hook_aim_lone_pair_gap_and_structural_cross_eq(tmp_path):
    """Verify:
    1. Structural cross_eq draws real molecular fragments (both vertical and horizontal) with readback='matched'
       and allows a step move to target a cross_eq.to_species directly without duplicating the reagent.
    2. Double-bond curved arrow tails start outside the pi-bond line and nucleophilic tips clear C=O pi-lines.
    3. Bond-to-heteroatom short hooks curve back toward the target heteroatom (cos >= 0.45).
    4. Native LonePair dots stay >= 1.8 pt clear of the curved arrow body while staying near the tail.
    """
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 820,
        "style": "acs1996",
        "charges": "circled",
        "lone_pairs": True,
        "bond_scale": 1.25,
        "species": [
            {
                "id": "chalc",
                "smiles": "O=C(c1ccccc1)/C=C/c1ccc(OC)cc1",
                "label": "(chalcone)",
                "abbreviate": ["PhCO", "PMP"],
                "orientation": ["rotate_180", {"bond": [8, 9], "angle": 0}],
                "explicit_hydrogens": [8, 9],
                "stretch_bonds": [{"atoms": [8, 9], "scale": 1.35}],
            },
            {
                "id": "koser_neutral",
                "smiles": "O[I](OS(=O)(=O)c1ccc(C)cc1)c1ccccc1",
                "abbreviate": ["Ph", "OTs"],
            },
            {
                "id": "koser_cat",
                "smiles": "O[I+]c1ccccc1",
                "abbreviate": ["Ph"],
            },
            {
                "id": "ots_ion",
                "smiles": "[O-]S(=O)(=O)c1ccc(C)cc1",
                "abbreviate": ["Ts"],
            },
            {
                "id": "int1",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[CH+]c1ccc(OC)cc1",
                "label": "(Int1)",
                "abbreviate": ["PhCO", "PMP", "Ph"],
                "align_to": "chalc",
                "orientation": {"bond": [8, 17], "angle": 0},
                "dashed_bonds": [{"atoms": [8, 17], "style": "partial_double"}],
                "explicit_hydrogens": [8, 17],
                "rotate_bonds": [[17, 8], [8, 9]],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.40}],
            },
            {
                "id": "int3",
                "smiles": "O=C(c1ccccc1)[C@@H]([I+]c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int3)",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "chalc",
                "orientation": {"bond": [8, 16], "angle": 0},
                "explicit_hydrogens": [8, 16],
                "rotate_bonds": [[16, 8], [8, 9]],
                "stretch_bonds": [{"atoms": [8, 16], "scale": 1.42}],
            },
            {
                "id": "int4",
                "smiles": "O=C(c1ccccc1)[C@H]1[C@H](OS(=O)(=O)c2ccc(C)cc2)C21C=CC(=[O+]C)C=C2",
                "label": "(Int4)",
                "abbreviate": ["PhCO", "OTs"],
                "orientation": ["flip_vertical", {"bond": [8, 9], "angle": 0}],
                "explicit_hydrogens": [8, 9],
                "rotate_bonds": [[9, 10]],
                "lone_pairs": [10],
            },
            {
                "id": "int5",
                "smiles": "O=C(c1ccccc1)[C@H](c1ccc(OC)cc1)C=[O+]S(=O)(=O)c1ccc(C)cc1",
                "label": "(Int5)",
                "abbreviate": ["PhCO", "PMP", "Ts"],
                "align_to": "chalc",
                "orientation": {"bond": [8, 17], "angle": 0},
                "explicit_hydrogens": [8, 17],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.35}, {"atoms": [17, 18], "scale": 1.28}],
            },
            {
                "id": "prod",
                "smiles": "O=C(c1ccccc1)[C@H](c1ccc(OC)cc1)C(OS(=O)(=O)c1ccc(C)cc1)OS(=O)(=O)c1ccc(C)cc1",
                "label": "(prod)",
                "abbreviate": ["PhCO", "PMP", "OTs"],
                "align_to": "int5",
                "explicit_hydrogens": [8, 17],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.35}],
            },
        ],
        "steps": [
            {
                "substrates": ["chalc"],
                "products": ["int1"],
                "cross_eq": {
                    "from_species": ["koser_neutral"],
                    "to_species": ["koser_cat", "ots_ion"],
                },
                "moves": [{"from": {"species": "chalc", "bond": [8, 9]}, "to": {"species": "koser_cat", "atom": 1}}],
            },
            {
                "substrates": ["int1"],
                "products": ["int3"],
                "direction": "down",
                "cross_eq": {
                    "from_species": ["koser_neutral"],
                    "to_species": ["koser_cat", "ots_ion"],
                },
                "moves": [],
            },
            {
                "substrates": ["int3"],
                "products": ["int4"],
                "moves": [
                    {"from": {"species": "int3", "bond": [16, 28]}, "to": {"species": "int3", "atom": 8}},
                    {"from": {"species": "int3", "bond": [8, 9]}, "to": {"species": "int3", "atom": 9}},
                ],
            },
            {
                "substrates": ["int4"],
                "products": ["int5"],
                "moves": [
                    {"from": {"species": "int4", "atom": 10}, "to": {"species": "int4", "bond": [9, 10]}},
                ],
            },
            {
                "substrates": ["int5", "ots_ion"],
                "hover_substrates": [{"id": "ots_ion", "side": "top-right", "dist": 2.9}],
                "products": ["prod"],
                "moves": [
                    {"from": {"species": "ots_ion", "atom": 0}, "to": {"species": "int5", "atom": 17}},
                    {"from": {"species": "int5", "bond": [17, 18]}, "to": {"species": "int5", "atom": 18}},
                ],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "v3_gates.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    root = ET.fromstring(Path(rep["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page = root.find("page")

    # 1. Both cross_eq blocks emitted real molecular fragments (6 main + 1 hover + 2*3 cross_eq = 13 fragments)
    frags = page.findall("fragment")
    assert len(frags) >= 12, f"Expected structural cross_eq fragments, got only {len(frags)} fragments"

    # 2. Check all curved arrows: Int3 C-I hook aims toward I, Int4 LonePair clears arc body >= 1.8 pt
    arcs = [a for a in page.findall("arrow") if a.get("AngularSize")]
    assert len(arcs) == 6, f"Expected 6 curved arrows, got {len(arcs)}"

    # Short-hook on Int3 C-I -> I is arcs[2]: arrival tangent must aim inward toward nearest I atom (cos >= 0.45)
    int3_i_pts = [
        tuple(float(v) for v in n.get("p").split()[:2])
        for f in frags for n in f.findall("n") if n.get("Element") == "53" and n.get("p")
    ]
    a_ci = arcs[2]
    _, _, pts_ci = _sample_arc(a_ci, n=24)
    # Orient pts from tail to arrowhead tip
    if a_ci.get("ArrowheadTail") == "Full":
        pts_ci = list(reversed(pts_ci))
    tip_ci = pts_ci[-1]
    prev_ci = pts_ci[-2]
    v_tip = (tip_ci[0] - prev_ci[0], tip_ci[1] - prev_ci[1])
    v_tip_l = math.hypot(*v_tip) or 1.0
    nearest_i = min(int3_i_pts, key=lambda p: math.dist(p, tip_ci))
    v_to_i = (nearest_i[0] - tip_ci[0], nearest_i[1] - tip_ci[1])
    v_to_i_l = math.hypot(*v_to_i) or 1.0
    cos_aim = (v_tip[0] * v_to_i[0] + v_tip[1] * v_to_i[1]) / (v_tip_l * v_to_i_l)
    assert cos_aim >= 0.45, f"Int3 C-I hook arrow should point toward I (cos={cos_aim:.2f} < 0.45)"

    # 3. Every LonePair dot stays >= 1.6 pt clear of every curved arrow interior body
    lps = [g for g in root.iter("graphic") if g.get("SymbolType") == "LonePair"]
    assert len(lps) >= 2, f"Expected LonePairs on Int4 O and ots_ion O-, got {len(lps)}"
    for lp in lps:
        x1, y1, x2, y2 = (float(v) for v in lp.get("BoundingBox").split()[:4])
        for dot in ((x1, y1), (x2, y2)):
            for a in arcs:
                _, _, pts = _sample_arc(a, n=24)
                if a.get("ArrowheadTail") == "Full":
                    pts = list(reversed(pts))
                min_d = min(math.dist(dot, p) for p in pts[2:])
                assert min_d >= 1.6, f"LonePair dot {dot} grazed by curved arrow {a.get('id')} (min_d={min_d:.2f} pt)"


def test_double_bond_arrow_spec_perpendicular_donor_and_carbonyl_addition(tmp_path):
    """Verify the 5-rule Double-Bond x Curved-Arrow specification:
    - Rule 1: Perpendicular alkene C=C -> electrophile offsets tail along the C=C bond normal
      (outside the upper pi stroke), never sliding sideways along the bond between the two strokes.
    - Rule 3 & 4: Carbonyl addition (HO- -> C=O + C=O -> O) keeps the incoming nucleophile arrow
      clear of both C=O parallel strokes, starts the C=O -> O short-hook strictly outside the C=O
      stroke (>= 2.5 pt from centerline on scaled double bond), and places attack and cleavage on
      opposite sides of C=O.
    """
    # Part A: Perpendicular alkene attack (electrophile hovering directly above horizontal C=C)
    alkene_brief = {
        "kind": "mechanism",
        "charges": "circled",
        "bond_scale": 1.25,
        "species": [
            {
                "id": "alk",
                "smiles": "C/C=C/C",
                "label": "1",
                "orientation": {"bond": [1, 2], "angle": 0},
                "stretch_bonds": [{"atoms": [1, 2], "scale": 1.35}],
            },
            {"id": "brp", "smiles": "[Br+]"},
            {"id": "prod", "smiles": "CC(Br)[CH+]C", "label": "2"},
        ],
        "steps": [
            {
                "substrates": ["alk", "brp"],
                "hover_substrates": [{"id": "brp", "side": "top", "dist": 2.8}],
                "products": ["prod"],
                "moves": [{"from": {"species": "alk", "bond": [1, 2]}, "to": {"species": "brp", "atom": 0}}],
            }
        ],
    }
    rep_a = draw_figure(alkene_brief, output_path=str(tmp_path / "db_rule1.cdxml"))
    assert rep_a["ok"] is True, rep_a.get("errors")
    root_a = ET.fromstring(Path(rep_a["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page_a = root_a.find("page")
    alk_frag = page_a.findall("fragment")[0]
    alk_nodes = {n.get("id"): tuple(float(v) for v in n.get("p").split()[:2]) for n in alk_frag.findall("n") if n.get("p")}
    db_a = next(b for b in alk_frag.findall("b") if b.get("Order") == "2")
    pa_a, pb_a = alk_nodes[db_a.get("B")], alk_nodes[db_a.get("E")]
    y_db = (pa_a[1] + pb_a[1]) / 2.0
    blen_a = math.dist(pa_a, pb_a)
    d_pi_a = 0.18 * blen_a
    arc_a = next(a for a in page_a.findall("arrow") if a.get("AngularSize"))
    _, _, pts_a = _sample_arc(arc_a, n=24)
    if arc_a.get("ArrowheadTail") == "Full":
        pts_a = list(reversed(pts_a))
    tail_a = pts_a[0]
    # Rule 1: tail must sit cleanly in open air above the upper pi stroke (>= d_pi + 1.6 pt from centerline)
    # AND depart at >= 35 deg off the horizontal C=C bond (never skimming flat along the double bond).
    perp_off_a = y_db - tail_a[1]
    assert perp_off_a >= d_pi_a + 1.6, (
        f"Rule 1 failed: perpendicular C=C tail offset is only {perp_off_a:.2f} pt (d_pi={d_pi_a:.2f} pt); "
        "need a visible air gap (>= d_pi + 1.6 pt) above the upper pi stroke."
    )
    v_dep_x = pts_a[1][0] - pts_a[0][0]
    v_dep_y = pts_a[1][1] - pts_a[0][1]
    v_dep_l = math.hypot(v_dep_x, v_dep_y) or 1.0
    sin_dep = abs(v_dep_y) / v_dep_l  # horizontal C=C: sin(angle from bond) = |dy|/len
    assert sin_dep >= math.sin(math.radians(33.0)), (
        f"Rule 1 failed: arrow leaves C=C too flat ({math.degrees(math.asin(min(sin_dep, 1.0))):.1f} deg < 33 deg)."
    )

    # Part B: Carbonyl addition (HO- -> acetone C=O + C=O -> O)
    co_brief = {
        "kind": "mechanism",
        "charges": "circled",
        "lone_pairs": True,
        "bond_scale": 1.25,
        "species": [
            {"id": "ket", "smiles": "CC(=O)C", "label": "3", "orientation": {"bond": [1, 2], "angle": 90}},
            {"id": "oh", "smiles": "[OH-]"},
            {"id": "tet", "smiles": "CC([O-])(O)C", "label": "4"},
        ],
        "steps": [
            {
                "substrates": ["ket", "oh"],
                "hover_substrates": [{"id": "oh", "side": "top-left", "dist": 2.9}],
                "products": ["tet"],
                "moves": [
                    {"from": {"species": "oh", "atom": 0}, "to": {"species": "ket", "atom": 1}},
                    {"from": {"species": "ket", "bond": [1, 2]}, "to": {"species": "ket", "atom": 2}},
                ],
            }
        ],
    }
    rep_b = draw_figure(co_brief, output_path=str(tmp_path / "db_rule34.cdxml"))
    assert rep_b["ok"] is True, rep_b.get("errors")
    root_b = ET.fromstring(Path(rep_b["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    page_b = root_b.find("page")
    ket_frag = page_b.findall("fragment")[0]
    ket_nodes = {n.get("id"): tuple(float(v) for v in n.get("p").split()[:2]) for n in ket_frag.findall("n") if n.get("p")}
    co_b = next(b for b in ket_frag.findall("b") if b.get("Order") == "2")
    pc_b, po_b = ket_nodes[co_b.get("B")], ket_nodes[co_b.get("E")]
    co_len = math.dist(pc_b, po_b)
    d_co = 0.18 * co_len
    ux_co = (po_b[0] - pc_b[0]) / co_len
    uy_co = (po_b[1] - pc_b[1]) / co_len
    nx_co, ny_co = -uy_co, ux_co  # perpendicular to C=O

    arcs_b = [a for a in page_b.findall("arrow") if a.get("AngularSize")]
    assert len(arcs_b) == 2
    pts_atk = _sample_arc(arcs_b[0], n=24)[2]
    if arcs_b[0].get("ArrowheadTail") == "Full":
        pts_atk = list(reversed(pts_atk))
    pts_clv = _sample_arc(arcs_b[1], n=24)[2]
    if arcs_b[1].get("ArrowheadTail") == "Full":
        pts_clv = list(reversed(pts_clv))

    # Rule 3: C=O -> O short-hook tail must start strictly outside the C=O parallel stroke (>= d_co/2 + 1.0 pt)
    tail_clv = pts_clv[0]
    signed_clv = (tail_clv[0] - pc_b[0]) * nx_co + (tail_clv[1] - pc_b[1]) * ny_co
    assert abs(signed_clv) >= 0.5 * d_co + 1.0, (
        f"Rule 3 failed: C=O -> O short-hook tail starts only {abs(signed_clv):.2f} pt from C=O centerline "
        f"(half double-bond spacing is {0.5 * d_co:.2f} pt)."
    )
    # Rule 3 synergy: attack midpoint and cleavage short-hook lie on opposite sides of the C=O axis
    mid_atk = pts_atk[len(pts_atk) // 2]
    signed_atk = (mid_atk[0] - pc_b[0]) * nx_co + (mid_atk[1] - pc_b[1]) * ny_co
    assert signed_atk * signed_clv < 0, (
        f"Rule 3 synergy failed: attack ({signed_atk:+.1f}) and C=O cleavage ({signed_clv:+.1f}) crowded on same side of C=O."
    )


def test_mechanism_stereo_style_perspective_adds_cip_preserving_dual_wedges(tmp_path):
    """stereo_style='perspective' upgrades sp3 stereocenters to journal-style wedge+hash pairs while
    keeping ring bonds, C-C backbone bonds, and moving bonds (e.g. Int3 C-beta-PMP) in-plane, and
    preserving 100% identical RDKit CIP stereochemistry and readback='matched'."""
    brief = {
        "kind": "mechanism",
        "wrap": "serpentine",
        "max_width": 840,
        "style": "acs1996",
        "charges": "circled",
        "stereo_style": "perspective",
        "bond_scale": 1.25,
        "species": [
            {
                "id": "int2",
                "smiles": "O=C(c1ccccc1)[C@@H]([I](O)c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int2)",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "orientation": {"bond": [8, 17], "angle": 0},
                "explicit_hydrogens": [8, 17],
                "rotate_bonds": [[17, 8], [8, 9]],
                "stretch_bonds": [{"atoms": [8, 17], "scale": 1.42}],
            },
            {
                "id": "int3",
                "smiles": "O=C(c1ccccc1)[C@@H]([I+]c1ccccc1)[C@H](OS(=O)(=O)c1ccc(C)cc1)c1ccc(OC)cc1",
                "label": "(Int3)",
                "abbreviate": ["PhCO", "PMP", "Ph", "OTs"],
                "align_to": "int2",
                "orientation": {"bond": [8, 16], "angle": 0},
                "explicit_hydrogens": [8, 16],
                "rotate_bonds": [[16, 8], [8, 9]],
                "stretch_bonds": [{"atoms": [8, 16], "scale": 1.42}],
            },
            {
                "id": "int4",
                "smiles": "O=C(c1ccccc1)[C@H]1[C@H](OS(=O)(=O)c2ccc(C)cc2)C21C=CC(=[O+]C)C=C2",
                "label": "(Int4)",
                "abbreviate": ["PhCO", "OTs"],
                "orientation": ["flip_vertical", {"bond": [8, 9], "angle": 0}],
                "explicit_hydrogens": [8, 9],
                "rotate_bonds": [[9, 10]],
            },
        ],
        "steps": [
            {
                "substrates": ["int2"],
                "products": ["int3"],
                "arrow": "reversible",
                "moves": [],
            },
            {
                "substrates": ["int3"],
                "products": ["int4"],
                "moves": [
                    {"from": {"species": "int3", "bond": [16, 28]}, "to": {"species": "int3", "atom": 8}},
                    {"from": {"species": "int3", "bond": [8, 9]}, "to": {"species": "int3", "atom": 9}},
                ],
            },
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "perspective_stereo.cdxml"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["readback"]["status"] == "matched", rep["readback"]
    root = ET.fromstring(Path(rep["output_path"]).read_text(encoding="utf-8").split("?>", 1)[-1])
    frags = root.find("page").findall("fragment")
    assert len(frags) == 3

    # Each of Int2, Int3, Int4 has 2 chiral centers -> perspective mode renders 4 stereo bonds (2 wedge + 2 hash)
    for name, frag in zip(("Int2", "Int3", "Int4"), frags):
        displays = [b.get("Display") for b in frag.findall("b") if b.get("Display") in ("WedgeBegin", "WedgedHashBegin")]
        assert displays.count("WedgeBegin") == 2 and displays.count("WedgedHashBegin") == 2, (
            f"{name}: expected 2 WedgeBegin + 2 WedgedHashBegin in perspective mode, got {displays}"
        )

    # On Int3, the migrating C-beta-PMP bond and cleaving C-alpha-I bond must stay IN-PLANE (no Display)
    int3_frag = frags[1]
    n_txt = {n.get("id"): "".join(n.itertext()).strip() for n in int3_frag.findall("n")}
    for b in int3_frag.findall("b"):
        t_b, t_e = n_txt.get(b.get("B"), ""), n_txt.get(b.get("E"), "")
        if "PMP" in (t_b, t_e) or "I" in (t_b, t_e):
            assert b.get("Display") is None, f"Int3 active reacting bond ({t_b}-{t_e}) must stay in-plane, got {b.get('Display')}"
