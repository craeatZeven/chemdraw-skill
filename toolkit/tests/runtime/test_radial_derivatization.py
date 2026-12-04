"""Tests for universal radial derivatization hub layout, circular hub boxes, condition pills, and synthon dots."""
from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


def _root(report: dict) -> ET.Element:
    text = Path(report["output_path"]).read_text(encoding="utf-8")
    return ET.fromstring(text.split("?>", 1)[-1])


def test_radial_hub_with_circle_backdrop_pills_and_synthon_dot(tmp_path):
    # Inspired by Nature Communications 2026 (10.1038/s41467-026-77092-0) Fig. 7B: Synthetic applications
    brief = {
        "kind": "scheme",
        "layout": "radial",
        "style": "acs1996",
        "label_face": "bold",
        "title": "B. Synthetic applications",
        "condition_pill": {"fill": "#7B82B8", "text_color": "#FFFFFF"},
        "species": [
            {
                "id": "1c",
                "smiles": "O=C1N(c2ccccc2)c2ccccc2C2C1C1CCC2C1",
                "label": "1c",
                "abbreviate": ["Ph"],
                "orientation": ["rotate_90", "flip_horizontal"],
                "box": {"shape": "circle", "fill": "#ECEEF4"},
                "atom_badges": [{"atom": 14, "shape": "dot", "fill": "#001F7A", "radius": 2.4}],
            },
            {
                "id": "g",
                "smiles": "c1ccc(N2CC3C4CCC(C4)C3c3ccccc32)cc1",
                "label": "g, 77%",
                "abbreviate": ["Ph"],
            },
            {
                "id": "h",
                "smiles": "CC1(C)N(c2ccccc2)c2ccccc2C2C1C1CCC2C1",
                "label": "h, 72%",
                "abbreviate": ["Ph"],
            },
            {
                "id": "i",
                "smiles": "c1ccc(N2c3ccccc3C3C4CCC(C4)C3C23CC3)cc1",
                "label": "i, 80%",
                "abbreviate": ["Ph"],
            },
            {
                "id": "j",
                "smiles": "[Cl-].c1ccc([N+]2=CC3C4CCC(C4)C3c3ccccc32)cc1",
                "label": "j, 64%",
                "abbreviate": ["Ph"],
            },
        ],
        "steps": [
            {"substrates": ["1c"], "products": ["g"], "above": ["LiAlH4"]},
            {"substrates": ["1c"], "products": ["h"], "above": ["MeLi"]},
            {"substrates": ["1c"], "products": ["i"], "below": ["Ti(OiPr)4", "EtMgBr"]},
            {"substrates": ["1c"], "products": ["j"], "below": ["DIBAL-H", "HCl"]},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "radial_hub.cdxml"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True, report.get("warnings")
    assert report["readback"]["status"] == "matched"
    assert report["layout"] == "radial"

    root = _root(report)
    page = root.find("page")

    # 1. Circular hub backdrop + small synthon dot (both native Circle Filled ovals)
    circle_ovals = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Oval" and g.get("OvalType") == "Circle Filled"
    ]
    assert len(circle_ovals) == 2, f"Expected 1 hub disc + 1 synthon dot, got {len(circle_ovals)}"
    radii = sorted(
        abs(float(g.get("MajorAxisEnd3D").split()[0]) - float(g.get("Center3D").split()[0]))
        for g in circle_ovals
    )
    assert radii[0] == pytest.approx(2.4, abs=0.2)
    assert radii[1] >= 40.0

    # 2. Four native filled rounded condition pills (RectangleType="RoundEdge Filled")
    pills = [
        g for g in page.findall("graphic")
        if g.get("GraphicType") == "Rectangle" and g.get("RectangleType") == "RoundEdge Filled"
    ]
    assert len(pills) == 4, f"Expected 4 condition pills, got {len(pills)}"

    # 3. Four 90-degree smooth elbow arcs + four horizontal arrow shafts with arrowheads
    elbow_arcs = [
        a for a in page.findall("arrow")
        if a.get("AngularSize") and abs(float(a.get("AngularSize")) - 90.0) <= 1.0
    ]
    assert len(elbow_arcs) == 4, f"Expected 4 90-degree elbow arcs, got {len(elbow_arcs)}"

    h_arrows = []
    for a in page.findall("arrow"):
        if a.get("AngularSize") or not (a.get("ArrowheadHead") and a.get("ArrowheadHead") != "None"):
            continue
        hx, hy = (float(v) for v in a.get("Head3D").split()[:2])
        tx, ty = (float(v) for v in a.get("Tail3D").split()[:2])
        if abs(hy - ty) < 1.0 and abs(hx - tx) > 20.0:
            h_arrows.append((tx, ty, hx, hy))
    assert len(h_arrows) == 4, f"Expected 4 horizontal branch arrows, got {len(h_arrows)}"

    # Top two arrows share identical y; bottom two arrows share identical y; and both sit symmetrically around hub circle center
    ys = sorted(a[1] for a in h_arrows)
    assert abs(ys[1] - ys[0]) <= 0.5, f"Top row arrows misaligned in y: {ys}"
    assert abs(ys[3] - ys[2]) <= 0.5, f"Bottom row arrows misaligned in y: {ys}"
    hub_circle = max(circle_ovals, key=lambda g: abs(float(g.get("MajorAxisEnd3D").split()[0]) - float(g.get("Center3D").split()[0])))
    hub_cy = float(hub_circle.get("Center3D").split()[1])
    assert abs((ys[0] + ys[3]) / 2.0 - hub_cy) <= 0.25, f"Arrows vertically asymmetric vs hub circle: {ys[0]}, {ys[3]} vs {hub_cy}"

    # Left two arrow heads align in x; right two arrow heads align in x
    left_heads = sorted(a[2] for a in h_arrows if a[2] < a[0])
    right_heads = sorted(a[2] for a in h_arrows if a[2] > a[0])
    assert len(left_heads) == 2 and abs(left_heads[1] - left_heads[0]) <= 0.5
    assert len(right_heads) == 2 and abs(right_heads[1] - right_heads[0]) <= 0.5

    # 4. Disconnected counterion (Cl- in salt j) must sit cleanly beside its cation, keeping landscape aspect ratio
    salt_frags = [
        f for f in page.findall("fragment")
        if any(n.get("Element") == "17" for n in f.findall("n"))
    ]
    assert len(salt_frags) == 1
    cl_node = next(n for n in salt_frags[0].findall("n") if n.get("Element") == "17")
    n_node = next(n for n in salt_frags[0].findall("n") if n.get("Element") == "7")
    cl_x, cl_y = (float(v) for v in cl_node.get("p").split()[:2])
    n_x, n_y = (float(v) for v in n_node.get("p").split()[:2])
    assert math.hypot(cl_x - n_x, cl_y - n_y) <= 45.0, f"Cl- too far from [N+]: {math.hypot(cl_x - n_x, cl_y - n_y):.1f} pt"

    # Overall radial 2x2 hub must be compact landscape (~1.75:1, width >> height)
    all_xs, all_ys = [], []
    for n in page.iter("n"):
        if n.get("p"):
            nx, ny = (float(v) for v in n.get("p").split()[:2])
            all_xs.append(nx); all_ys.append(ny)
    span_w = max(all_xs) - min(all_xs)
    span_h = max(all_ys) - min(all_ys)
    assert span_w / span_h >= 1.70, f"Radial 2x2 hub too tall (ratio {span_w / span_h:.2f}): {span_w:.1f} x {span_h:.1f} pt"

    # 5. All 5 compounds (including iminium salt j) keep identical scaffold orientation (N on same side of ring)
    n_offsets = []
    for f in page.findall("fragment"):
        pts = [(float(n.get("p").split()[0]), n) for n in f.findall("n") if n.get("p") and n.get("Element") != "17"]
        fx_mid = (min(x for x, _ in pts) + max(x for x, _ in pts)) / 2.0
        n_x_here = next(x for x, n in pts if n.get("Element") == "7")
        n_offsets.append(n_x_here - fx_mid)
    assert all(off >= -3.0 for off in n_offsets) or all(off <= 3.0 for off in n_offsets), (
        f"Scaffold mirrored on one derivative: N offsets from frag center = {n_offsets}"
    )

    # 6. Fused norbornane cage must have a textbook ~126° perspective C7 roof peak (not flat 159° or pinched <30°)
    for f in page.findall("fragment"):
        n_pts = {n.get("id"): tuple(map(float, n.get("p").split()[:2])) for n in f.findall("n") if n.get("p")}
        adj: dict[str, list[str]] = {}
        for b in f.findall("b"):
            u, v = b.get("B"), b.get("E")
            if u in n_pts and v in n_pts:
                adj.setdefault(u, []).append(v)
                adj.setdefault(v, []).append(u)
        c7_angles = []
        for nid, nbs in adj.items():
            if len(nbs) < 2:
                continue
            px, py = n_pts[nid]
            vecs = [(n_pts[nb][0] - px, n_pts[nb][1] - py) for nb in nbs]
            for a_i in range(len(vecs)):
                for b_i in range(a_i + 1, len(vecs)):
                    v1, v2 = vecs[a_i], vecs[b_i]
                    l1, l2 = math.hypot(*v1), math.hypot(*v2)
                    if l1 > 1e-3 and l2 > 1e-3:
                        cos_t = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (l1 * l2)))
                        ang_deg = math.degrees(math.acos(cos_t))
                        assert ang_deg >= 30.0, f"Pinched bond angle {ang_deg:.1f}° at node {nid}"
                        if len(nbs) == 2 and all(len(adj.get(nb, [])) == 3 for nb in nbs):
                            c7_angles.append(ang_deg)
        assert c7_angles and all(115.0 <= a <= 135.0 for a in c7_angles), f"Norbornane C7 roof angle out of textbook range: {c7_angles}"

    # 7. Ti(OiPr)4 italicizes 'i' in OiPr
    ti_texts = [t for t in page.findall("t") if "Ti(" in "".join(t.itertext())]
    assert len(ti_texts) == 1
    assert any(s.get("face") == "2" and (s.text or "") == "i" for s in ti_texts[0].iter("s")), (
        [(s.get("face"), s.text) for s in ti_texts[0].iter("s")]
    )

    # 8. Charged [N+] on j uses a clear overhead Plus symbol and standalone [Cl-] uses a crisp native Minus symbol
    plus_syms = [
        g for g in salt_frags[0].findall("graphic")
        if g.get("GraphicType") == "Symbol" and g.get("SymbolType") == "Plus"
    ]
    assert len(plus_syms) == 1, "Expected native overhead Plus symbol on [N+] in j"
    minus_syms = [
        g for g in salt_frags[0].findall("graphic")
        if g.get("GraphicType") == "Symbol" and g.get("SymbolType") == "Minus"
    ]
    assert len(minus_syms) == 1, "Expected native Minus symbol on standalone [Cl-] in j"
    assert "-" not in "".join(cl_node.itertext()), "Inline hyphen should be replaced by native SymbolType=Minus"
    assert not any("Charge symbol" in w for w in report.get("warnings", [])), report.get("warnings")


def test_radial_hub_validation_rejects_bad_inputs(tmp_path):
    bad_pill = {
        "kind": "scheme",
        "layout": "radial",
        "condition_pill": {"fill": "not-a-hex"},
        "species": [
            {"id": "A", "smiles": "CC=O"},
            {"id": "B", "smiles": "CCO"},
            {"id": "C", "smiles": "CC(=O)O"},
        ],
        "steps": [
            {"substrates": ["A"], "products": ["B"], "above": ["NaBH4"]},
            {"substrates": ["A"], "products": ["C"], "above": ["[O]"]},
        ],
    }
    rep = draw_figure(bad_pill, output_path=str(tmp_path / "bad_pill.cdxml"))
    assert rep["ok"] is False

    bad_shape = {
        "kind": "scheme",
        "species": [
            {"id": "A", "smiles": "CC=O", "box": {"shape": "triangle"}},
            {"id": "B", "smiles": "CCO"},
        ],
        "steps": [{"substrates": ["A"], "products": ["B"], "above": ["NaBH4"]}],
    }
    rep2 = draw_figure(bad_shape, output_path=str(tmp_path / "bad_shape.cdxml"))
    assert rep2["ok"] is False
