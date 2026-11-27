"""TDD tests for publication-grade substrate scope polish derived from cross-journal corpus analysis."""
from __future__ import annotations

import xml.etree.ElementTree as ET

import pytest

from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")


def _root(report) -> ET.Element:
    text = open(report["pages"][0]["path"], encoding="utf-8").read()
    return ET.fromstring(text[text.index("<CDXML"):])


def _texts(root: ET.Element) -> list[str]:
    return ["".join(t.itertext()) for t in root.iter("t")]


def test_empty_title_omits_title_element(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "species": [
            {"id": "3a", "smiles": "Cc1ccccc1", "label": "3a", "values": {"yield": "85%"}},
            {"id": "3b", "smiles": "COc1ccccc1", "label": "3b", "values": {"yield": "78%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "no-title"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    texts = _texts(_root(report))
    assert "Substrate scope" not in texts


def test_centered_header_and_colored_header_substrates(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "width_mm": 180,
        "columns": 4,
        "row_align": "left",
        "header": {
            "substrates": [
                {"smiles": "c1ccc([*:1])cc1", "label": "1", "color": "#0B4F8A"},
                {"smiles": "BrC1CCCCC1", "label": "2", "color": "#8B1E24"},
            ],
            "products": [
                {"smiles": "c1ccc(C2CCCCC2)cc1", "label": "3"},
            ],
            "above": ["Fe(acac)3 (5 mol%)"],
            "below": ["MCH/TMEDA, 0 °C, 1 h"],
        },
        "species": [
            {"id": f"3{c}", "smiles": smi, "label": f"3{c}", "values": {"yield": f"{70+i}%"}}
            for i, (c, smi) in enumerate([
                ("a", "Cc1ccc(C2CCCCC2)cc1"),
                ("b", "CCc1ccc(C2CCCCC2)cc1"),
                ("c", "COc1ccc(C2CCCCC2)cc1"),
                ("d", "Fc1ccc(C2CCCCC2)cc1"),
            ])
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "header-color"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    root = _root(report)
    page_w = float(root.get("BoundingBox").split()[2])
    # Header arrow should be roughly centered over the page (within 25% of center, not flush left)
    arrows = [a for a in root.iter("arrow") if a.get("ArrowheadHead") == "Full"]
    assert len(arrows) == 1
    head_x = float(arrows[0].get("Head3D").split()[0])
    tail_x = float(arrows[0].get("Tail3D").split()[0])
    arrow_mid = (head_x + tail_x) / 2.0
    assert abs(arrow_mid - page_w / 2.0) < page_w * 0.25
    # Both header colors should appear in the colortable
    colors = root.find("colortable").findall("color")
    rgbs = {(round(float(c.get("r", 0)) * 255), round(float(c.get("g", 0)) * 255), round(float(c.get("b", 0)) * 255))
            for c in colors}
    assert (11, 79, 138) in rgbs  # #0B4F8A
    assert (139, 30, 36) in rgbs  # #8B1E24


def test_row_baseline_alignment_columns_and_centered_last_row(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "columns": 3,
        "row_align": "center",
        "species": [
            # Row 1: markedly different vertical heights (tall biphenyl-naphthyl vs short benzene)
            {"id": "3a", "smiles": "c1ccccc1", "label": "3a", "values": {"yield": "90%"}},
            {"id": "3b", "smiles": "c1ccc2cc3ccccc3cc2c1", "label": "3b", "values": {"yield": "85%"}},
            {"id": "3c", "smiles": "Cc1ccccc1", "label": "3c", "values": {"yield": "82%"}},
            # Row 2: 1 compound only -> should be horizontally centered!
            {"id": "3d", "smiles": "COc1ccccc1", "label": "3d", "values": {"yield": "77%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "aligned-rows"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    root = _root(report)
    page_w = float(root.get("BoundingBox").split()[2])
    label_pos = {}
    for t in root.iter("t"):
        txt = "".join(t.itertext()).strip()
        if txt in {"3a", "3b", "3c", "3d"}:
            x, y = map(float, t.get("p").split()[:2])
            label_pos[txt] = (x, y)
    assert set(label_pos) == {"3a", "3b", "3c", "3d"}
    # Row 1 labels share the exact same Y baseline!
    assert abs(label_pos["3a"][1] - label_pos["3b"][1]) < 0.5
    assert abs(label_pos["3b"][1] - label_pos["3c"][1]) < 0.5
    # Row 2 single compound is on a lower row AND horizontally centered (x far right of 3a's x)
    assert label_pos["3d"][1] > label_pos["3a"][1] + 20
    assert label_pos["3d"][0] > label_pos["3a"][0] + 40
    assert abs(label_pos["3d"][0] - page_w / 2.0) < 40


def test_scope_header_combines_text_rotation_color_and_ring_marks(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "columns": 3,
        "rmark_in_ring": True,
        "header": {
            "substrates": [
                {"smiles": "c1ccc([*:1])cc1", "rotation": 180, "color": "#0B4F8A"},
                {"text": "S8"},
            ],
            "products": [{"smiles": "Cc1ccccc1"}],
        },
        "species": [{"id": "3a", "smiles": "Cc1ccccc1", "values": {"yield": "88%"}}],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "combined-header"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"
    assert report["pages"][0]["grid"]["columns"] == 3
    root = _root(report)
    assert "S8" in _texts(root)
    assert any(n.get("NodeType") == "VariableAttachment" and n.get("Attachments") for n in root.iter("n"))
    assert any(n.get("GenericNickname") == "R1" and n.get("Visible") != "no" for n in root.iter("n"))
    assert any(
        tuple(round(float(c.get(key, 0)) * 255) for key in ("r", "g", "b")) == (11, 79, 138)
        for c in root.findall("colortable/color")
    )


def test_fragment_colors_multi_synthon_and_secondary_stays_grey(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "highlight_varying": "#D55E00",
        "fragment_colors": [
            {"smarts": "C1CCCCC1", "color": "#8B1E24"},
            {"smarts": "c1ccccc1", "color": "#0B4F8A"},
        ],
        "species": [
            {"id": "3a", "smiles": "Cc1ccc(C2CCCCC2)cc1", "label": "3a", "values": {"yield": "82%"}},
            {"id": "3b", "smiles": "COc1ccc(C2CCCCC2)cc1", "label": "3b", "values": {"yield": "76%"}},
            {"id": "3b'", "smiles": "COc1cccc(C2CCCCC2)c1", "label": "3b'", "secondary_of": "3b",
             "values": {"yield": "8%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "synthon-colors"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    root = _root(report)
    colors = root.find("colortable").findall("color")
    rgbs = {(round(float(c.get("r", 0)) * 255), round(float(c.get("g", 0)) * 255), round(float(c.get("b", 0)) * 255))
            for c in colors}
    assert (139, 30, 36) in rgbs   # #8B1E24 cyclohexyl
    assert (11, 79, 138) in rgbs   # #0B4F8A phenyl
    # Secondary product 3b' must stay grey (#808080) and NOT carry #D55E00 or #8B1E24
    color_idx_to_rgb = {
        str(k + 2): (round(float(c.get("r", 0)) * 255), round(float(c.get("g", 0)) * 255), round(float(c.get("b", 0)) * 255))
        for k, c in enumerate(colors)
    }
    groups = list(root.find("page").findall("group"))
    sec_group = next(g for g in groups if any("3b'" in "".join(t.itertext()) for t in g.findall("t")))
    sec_frag = sec_group.find("fragment")
    sec_colors = {color_idx_to_rgb.get(el.get("color")) for el in list(sec_frag.findall("n")) + list(sec_frag.findall("b"))
                  if el.get("color")}
    assert sec_colors <= {(128, 128, 128)}


def test_footnote_superscripts_subscripts_and_italic_notes(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "footnotes": [
            "a Isolated yield in H2O at 80 °C.",
            "b Determined by chiral HPLC.",
        ],
        "species": [
            {"id": "3a", "smiles": "Cc1ccccc1", "label": "3a^a", "note": "*from thymol*",
             "values": {"yield": "84%"}},
            {"id": "3b", "smiles": "COc1ccccc1", "label": "3b^b", "note": "*from carvacrol*",
             "values": {"yield": "79%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "typography"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    root = _root(report)
    # Footnote element should have italic superscript 'a' (face bit 64|2 = 66) and subscript '2' (face bit 32)
    foot_t = next(t for t in root.iter("t") if "Isolated yield" in "".join(t.itertext()))
    runs = foot_t.findall("s")
    assert any((r.text or "") == "a" and (int(r.get("face", "0")) & 64) for r in runs)
    assert any((r.text or "") == "2" and (int(r.get("face", "0")) & 32) for r in runs)
    # Italic note "*from thymol*" renders as "from thymol" with italic bit (face & 2)
    note_t = next(t for t in root.iter("t") if "from thymol" in "".join(t.itertext()))
    assert "*" not in "".join(note_t.itertext())
    assert any("from thymol" in (r.text or "") and (int(r.get("face", "0")) & 2) for r in note_t.findall("s"))


def test_band_style_pill_and_panel_border(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "band_style": "pill",
        "border": True,
        "group_colors": {"Aryl halides": "#1B4D89", "Heteroaryl halides": "#8B1E24"},
        "species": [
            {"id": "3a", "smiles": "Cc1ccccc1", "label": "3a", "group": "Aryl halides", "values": {"yield": "88%"}},
            {"id": "3b", "smiles": "c1ccncc1", "label": "3b", "group": "Heteroaryl halides", "values": {"yield": "75%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "pill-border"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    root = _root(report)
    graphics = list(root.iter("graphic"))
    rects = [g for g in graphics if g.get("GraphicType") == "Rectangle"]
    # Expect at least 2 pill rectangles (one per group) + 1 outer border rectangle = 3
    assert len(rects) >= 3


def test_definition_contracted_group_with_highlight_varying_has_no_bond_warnings(tmp_path):
    brief = {
        "kind": "scope",
        "title": "",
        "highlight_varying": "#C81E1E",
        "species": [
            {"id": "3a", "smiles": "Cc1ccc(NC(=O)c2nc3ccccc3s2)cc1", "label": "3a", "values": {"yield": "64%"}},
            {"id": "3p", "smiles": "CCCCCCCNC(=O)c1nc2ccccc2s1", "label": "3p", "definition": "Alk = C7H15",
             "values": {"yield": "63%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "def-highlight"))
    assert report["ok"] is True, report.get("errors")
    assert report["checks_passed"] is True
    assert not any("not bonded" in w for w in report["warnings"]), report["warnings"]


def test_check_cdxml_accepts_scope_caption_size_when_in_allow_sizes(tmp_path):
    from cdxml_toolkit.cdxml_check import check_cdxml

    brief = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "species": [
            {"id": "3a", "smiles": "Cc1ccccc1", "label": "3a", "values": {"yield": "85%"}},
            {"id": "3b", "smiles": "COc1ccccc1", "label": "3b", "values": {"yield": "78%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "nature-scope"))
    assert report["ok"] is True
    chk = check_cdxml(report["pages"][0]["path"], profile="nature_portfolio", palette=None, allow_sizes=(7.0, 8.0, 10.0))
    assert chk["ok"] is True, chk["errors"]


def test_top_level_abbreviate_precedence_and_empty_list_disable(tmp_path):
    """Precedence: species.abbreviate > brief.abbreviate > house style; [] disables at that layer."""
    brief = {
        "kind": "scope",
        "title": "",
        "abbreviate": ["CF3", "OMe"],
        "species": [
            {"id": "s1", "smiles": "COc1ccc(C(F)(F)F)cc1", "label": "1", "values": {"yield": "90%"}},
            {"id": "s2", "smiles": "COc1ccc(C(F)(F)F)cc1", "label": "2", "abbreviate": [], "values": {"yield": "85%"}},
            {"id": "s3", "smiles": "COc1ccc(C(F)(F)F)cc1", "label": "3", "abbreviate": ["CF3"], "values": {"yield": "80%"}},
        ],
    }
    report = draw_figure(brief, output_path=str(tmp_path / "abbrev-prec"))
    assert report["ok"] is True, report.get("errors")
    assert report["readback"]["status"] == "matched"
    root = _root(report)
    groups = list(root.find("page").findall("group"))
    by_label = {}
    for g in groups:
        for t in g.findall("t"):
            txt = "".join(t.itertext()).strip()
            for lbl in ("1", "2", "3"):
                if txt.startswith(lbl + ",") or txt == lbl:
                    by_label[lbl] = g.find("fragment")
    abbr_nodes = lambda frag: ["".join(n.itertext()).strip() for n in frag.findall("n") if n.get("NodeType") == "Fragment"]
    assert len(abbr_nodes(by_label["1"])) == 2  # both OMe and CF3 contracted via top-level
    assert len(abbr_nodes(by_label["2"])) == 0  # explicit [] disabled abbreviation on s2
    assert len(abbr_nodes(by_label["3"])) == 1  # species override kept only CF3


def test_abbreviated_group_color_inheritance_and_deterministic_tie_breaking():
    """Verify majority non-black vote + head tie-break + lexicographic fallback + traversal invariance."""
    from cdxml_toolkit.mcp_runtime.figure_house import _Colors, _pick_abbreviated_group_color

    root = ET.Element("CDXML")
    colors = _Colors(root)
    idx_blue = colors.index("#0055AA")
    idx_red = colors.index("#CC2200")
    idx_green = colors.index("#118833")

    def _node(col_idx):
        return ET.Element("n", {"color": col_idx} if col_idx else {})

    # 1. All black -> None (stays black)
    n_blk = [_node(None), _node("0")]
    assert _pick_abbreviated_group_color(n_blk, n_blk[0], colors) is None

    # 2. Unique non-black majority (2 red, 1 blue, 1 black) -> red
    n_maj = [_node(None), _node(idx_red), _node(idx_red), _node(idx_blue)]
    assert colors.hex_of(_pick_abbreviated_group_color(n_maj, n_maj[0], colors)) == "#CC2200"

    # 3a. Tie (1 red, 1 blue), head is in tied set (#CC2200) -> head wins (#CC2200)
    h_red, o_blue = _node(idx_red), _node(idx_blue)
    assert colors.hex_of(_pick_abbreviated_group_color([h_red, o_blue], h_red, colors)) == "#CC2200"
    assert colors.hex_of(_pick_abbreviated_group_color([o_blue, h_red], h_red, colors)) == "#CC2200"

    # 3b. Tie (1 red, 1 blue), head is black -> lexicographically smallest (#0055AA < #CC2200)
    h_blk = _node(None)
    assert colors.hex_of(_pick_abbreviated_group_color([h_blk, h_red, o_blue], h_blk, colors)) == "#0055AA"
    assert colors.hex_of(_pick_abbreviated_group_color([o_blue, h_red, h_blk], h_blk, colors)) == "#0055AA"

    # 3c. Tie (2 red, 2 blue), head is lower-vote 3rd color (1 green) -> lexicographically smallest (#0055AA)
    h_grn = _node(idx_green)
    grp = [h_grn, _node(idx_red), _node(idx_red), _node(idx_blue), _node(idx_blue)]
    assert colors.hex_of(_pick_abbreviated_group_color(grp, h_grn, colors)) == "#0055AA"
    assert colors.hex_of(_pick_abbreviated_group_color(list(reversed(grp)), h_grn, colors)) == "#0055AA"


def test_abbreviate_with_fragment_colors_and_expanded_inchikey_fidelity(tmp_path):
    """Contracted Fragment node, label, and attaching bond inherit fragment color while core stays black,
    and canonical SMILES / InChIKey match the expanded version identically."""
    from rdkit import Chem
    from cdxml_toolkit.chemistry_semantics import read_fragments
    from cdxml_toolkit.mcp_runtime.figure_house import _Colors

    brief_abbr = {
        "kind": "scope",
        "title": "",
        "style": "nature_portfolio",
        "abbreviate": ["Boc", "CF3", "OMe", "Me"],
        "fragment_colors": [
            {"smarts": "COc1cc[c;$(c[C;R](C)C(=O))]cc1", "color": "#6E6E6E", "include_attaching_bond": True},
            {"smarts": "FC(F)(F)c1ccc[c;$(c[C;R](C)C(=O))]c1", "color": "#6E6E6E", "include_attaching_bond": True},
            {"smarts": "CC(C)(C)OC(=O)n1cc[c;$(c[C;R](C)C(=O))]c1", "color": "#6E6E6E", "include_attaching_bond": True},
        ],
        "species": [
            {"id": "5bf", "smiles": "COc1ccc(C2(C)CCCCC2=O)cc1", "label": "5bf", "values": {"yield": "81%"}},
            {"id": "5bh", "smiles": "CC1(c2cccc(C(F)(F)F)c2)CCCCC1=O", "label": "5bh", "values": {"yield": "90%"}},
            {"id": "5bq", "smiles": "CC(C)(C)OC(=O)n1ccc(C2(C)CCCCC2=O)c1", "label": "5bq", "values": {"yield": "94%"}},
        ],
    }
    brief_exp = {**brief_abbr, "abbreviate": []}

    rep_a = draw_figure(brief_abbr, output_path=str(tmp_path / "abbr"))
    rep_e = draw_figure(brief_exp, output_path=str(tmp_path / "exp"))
    assert rep_a["ok"] is True and rep_a["readback"]["status"] == "matched"
    assert rep_e["ok"] is True and rep_e["readback"]["status"] == "matched"

    root_a = _root(rep_a)
    root_e = _root(rep_e)
    assert not [n for n in root_e.iter("n") if n.get("NodeType") == "Fragment"]

    colors = _Colors(root_a)
    grey_abbr_found = set()
    black_me_found = 0
    for frag in root_a.iter("fragment"):
        bonds = list(frag.findall("b"))
        for n in frag.findall("n"):
            if n.get("NodeType") != "Fragment":
                continue
            assert any(inner.get("NodeType") == "ExternalConnectionPoint" for inner in n.iter("n"))
            txt = "".join(n.itertext()).strip()
            col = colors.hex_of(n.get("color"))
            run_cols = {colors.hex_of(s.get("color")) for s in n.iter("s")}
            ext_bonds = [b for b in bonds if n.get("id") in (b.get("B"), b.get("E"))]
            assert ext_bonds
            if any(tok in txt for tok in ("OMe", "MeO", "CF3", "F3C", "Boc")):
                assert col == "#6E6E6E", f"{txt} should inherit #6E6E6E, got {col}"
                assert run_cols == {"#6E6E6E"}, f"{txt} label runs should be #6E6E6E, got {run_cols}"
                assert all(colors.hex_of(b.get("color")) == "#6E6E6E" for b in ext_bonds)
                grey_abbr_found.add(txt)
            elif txt == "Me":
                assert col == "#000000"
                black_me_found += 1
    assert len(grey_abbr_found) == 3, f"Expected OMe, CF3, Boc in grey, got {grey_abbr_found}"
    assert black_me_found == 3, f"Expected 3 black alpha-Me groups on core scaffold, got {black_me_found}"

    # Verify canonical SMILES & InChIKey match 1:1 between abbreviated and expanded CDXML
    from pathlib import Path
    keys_a = sorted((Chem.MolToSmiles(m, canonical=True), Chem.MolToInchiKey(m)) for _, m in read_fragments(Path(rep_a["pages"][0]["path"])))
    keys_e = sorted((Chem.MolToSmiles(m, canonical=True), Chem.MolToInchiKey(m)) for _, m in read_fragments(Path(rep_e["pages"][0]["path"])))
    assert keys_a == keys_e


def test_quaternary_alpha_me_alignment_clearance_5d():
    """Template alignment of cyclopentanone 5d onto cyclohexanone 5c must not compress
    the quaternary alpha-Me bond onto the C2-Ar bond."""
    import math
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from cdxml_toolkit.publication.layout import molecule_coordinates

    bond_length = 14.4
    ref = Chem.MolFromSmiles("Cc1ccc(C2(C)CCCCC2=O)cc1")
    rdDepictor.Compute2DCoords(ref)
    target = Chem.MolFromSmiles("Cc1ccc(C2(C)CCCC2=O)cc1")
    mol, xy, _warn = molecule_coordinates(target, bond_length, reference=ref)
    # Locate quaternary alpha-C (ring C with degree 4) and its degree-1 methyl carbon
    quat_idx = next(
        a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 6 and a.IsInRing() and a.GetDegree() == 4
    )
    me_idx = next(
        nb.GetIdx() for nb in mol.GetAtomWithIdx(quat_idx).GetNeighbors()
        if nb.GetAtomicNum() == 6 and nb.GetDegree() == 1
    )
    qx, qy = xy[quat_idx]
    mx, my = xy[me_idx]
    me_bond_len = math.hypot(mx - qx, my - qy)
    min_nonbonded = min(
        math.hypot(mx - xy[k][0], my - xy[k][1])
        for k in range(mol.GetNumAtoms())
        if k not in (me_idx, quat_idx)
    )
    assert me_bond_len >= 0.85 * bond_length, f"5d alpha-Me bond compressed: {me_bond_len:.2f} pt"
    assert min_nonbonded >= 0.75 * bond_length, f"5d alpha-Me crowds non-bonded atom: {min_nonbonded:.2f} pt"
