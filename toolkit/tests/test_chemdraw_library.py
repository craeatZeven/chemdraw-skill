"""TDD tests for local ChemDraw template (.ctp/.cds) and Nicknames/*.cdxml discovery and loading."""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from rdkit import Chem


_SAMPLE_NICKNAME_PMB = """<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30">
<page id="1"><fragment id="2">
  <n id="10" p="0 0" NodeType="ExternalConnectionPoint"/>
  <n id="11" p="30 0"/>
  <n id="12" p="55.98 -15"/>
  <n id="13" p="81.96 0"/>
  <n id="14" p="81.96 30"/>
  <n id="15" p="55.98 45"/>
  <n id="16" p="30 30"/>
  <n id="17" p="107.94 45" Element="8" NumHydrogens="0"/>
  <n id="18" p="133.92 30"/>
  <b id="20" B="10" E="11"/>
  <b id="21" B="11" E="12"/>
  <b id="22" B="12" E="13" Order="2"/>
  <b id="23" B="13" E="14"/>
  <b id="24" B="14" E="15" Order="2"/>
  <b id="25" B="15" E="16"/>
  <b id="26" B="16" E="12"/>
  <b id="27" B="14" E="17"/>
  <b id="28" B="17" E="18"/>
</fragment></page></CDXML>
"""
# Note: para-methoxybenzyl (PMB) is -CH2-c1ccc(OC)cc1; let's make 12-13-14-15-16-19 a proper 6-ring!
_SAMPLE_NICKNAME_PMB_VALID = """<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30">
<page id="1"><fragment id="2">
  <n id="10" p="0 0" NodeType="ExternalConnectionPoint"/>
  <n id="11" p="30 0"/>
  <n id="12" p="55.98 -15"/>
  <n id="13" p="81.96 0"/>
  <n id="14" p="107.94 -15"/>
  <n id="15" p="133.92 0"/>
  <n id="16" p="133.92 30"/>
  <n id="17" p="107.94 45"/>
  <n id="18" p="81.96 30"/>
  <n id="19" p="159.90 -15" Element="8" NumHydrogens="0"/>
  <n id="20" p="185.88 0"/>
  <b id="30" B="10" E="11"/>
  <b id="31" B="11" E="13"/>
  <b id="32" B="13" E="14" Order="2"/>
  <b id="33" B="14" E="15"/>
  <b id="34" B="15" E="16" Order="2"/>
  <b id="35" B="16" E="17"/>
  <b id="36" B="17" E="18" Order="2"/>
  <b id="37" B="18" E="13"/>
  <b id="38" B="16" E="19"/>
  <b id="39" B="19" E="20"/>
</fragment></page></CDXML>
"""

_SAMPLE_NICKNAME_MOM = """<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30">
<page id="1"><fragment id="2">
  <n id="10" p="0 0" NodeType="ExternalConnectionPoint"/>
  <n id="11" p="30 0"/>
  <n id="12" p="55.98 -15" Element="8" NumHydrogens="0"/>
  <n id="13" p="81.96 0"/>
  <b id="20" B="10" E="11"/>
  <b id="21" B="11" E="12"/>
  <b id="22" B="12" E="13"/>
</fragment></page></CDXML>
"""

_SAMPLE_MULTI_PAGE_CTP_CDXML = """<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30">
<page id="1"><fragment id="2">
  <n id="10" p="30 30"/>
  <n id="11" p="60 30"/>
  <n id="12" p="75 55.98"/>
  <n id="13" p="60 81.96"/>
  <n id="14" p="30 81.96"/>
  <n id="15" p="15 55.98"/>
  <b id="20" B="10" E="11" Order="2"/>
  <b id="21" B="11" E="12"/>
  <b id="22" B="12" E="13" Order="2"/>
  <b id="23" B="13" E="14"/>
  <b id="24" B="14" E="15" Order="2"/>
  <b id="25" B="15" E="10"/>
</fragment></page>
<page id="3"><fragment id="4">
  <n id="30" p="0 0"/>
  <n id="31" p="30 0"/>
  <n id="32" p="45 25.98"/>
  <n id="33" p="30 51.96"/>
  <n id="34" p="0 51.96"/>
  <n id="35" p="-15 25.98" Element="7" NumHydrogens="0"/>
  <b id="40" B="30" E="31" Order="2"/>
  <b id="41" B="31" E="32"/>
  <b id="42" B="32" E="33" Order="2"/>
  <b id="43" B="33" E="34"/>
  <b id="44" B="34" E="35" Order="2"/>
  <b id="45" B="35" E="30"/>
</fragment></page>
</CDXML>
"""


def _make_fake_items_dir(tmp_path: Path) -> Path:
    items = tmp_path / "ChemDraw Items"
    nick_dir = items / "Nicknames"
    nick_dir.mkdir(parents=True)
    (items / "ACS Document 1996.cds").write_bytes(b"VjCD0100")
    (items / "Bicyclics.ctp").write_bytes(b"VjCD0100")
    (items / "Clipware, part 1.ctp").write_bytes(b"VjCD0100")
    (nick_dir / "MOM.cdxml").write_text(_SAMPLE_NICKNAME_MOM, encoding="utf-8")
    (nick_dir / "PMB.cdxml").write_text(_SAMPLE_NICKNAME_PMB_VALID, encoding="utf-8")
    return items


def test_discover_chemdraw_templates_from_env_override(tmp_path, monkeypatch):
    from cdxml_toolkit.templates.chemdraw_library import (
        discover_chemdraw_templates,
        find_chemdraw_items_dir,
    )

    items = _make_fake_items_dir(tmp_path)
    monkeypatch.setenv("CHEMDRAW_ITEMS_DIR", str(items))
    assert find_chemdraw_items_dir() == items

    info = discover_chemdraw_templates()
    assert info["available"] is True
    assert info["items_dir"] == str(items)
    assert "ACS Document 1996" in info["style_sheets"]
    assert "Bicyclics" in info["structure_templates"]
    assert "Clipware, part 1" in info["artwork_templates"]
    assert set(info["nicknames"]) == {"MOM", "PMB"}


def test_discover_chemdraw_templates_missing_dir_is_graceful(tmp_path, monkeypatch):
    from cdxml_toolkit.templates.chemdraw_library import discover_chemdraw_templates

    missing = tmp_path / "does_not_exist"
    monkeypatch.setenv("CHEMDRAW_ITEMS_DIR", str(missing))
    info = discover_chemdraw_templates()
    assert info["available"] is False
    assert info["nicknames"] == []
    assert info["structure_templates"] == []


def test_load_nickname_definition_matches_rdkit_substructure(tmp_path, monkeypatch):
    from cdxml_toolkit.templates.chemdraw_library import load_nickname_definition

    items = _make_fake_items_dir(tmp_path)
    monkeypatch.setenv("CHEMDRAW_ITEMS_DIR", str(items))

    mom = load_nickname_definition("MOM")
    assert mom is not None
    smarts, expansion, left_label, right_label = mom
    assert left_label == "MOM" and right_label == "MOM"
    pat = Chem.MolFromSmarts(smarts)
    assert pat is not None
    # MOM-protected phenol: COc1ccccc1? No, COCOc1ccccc1
    mol = Chem.MolFromSmiles("COCOc1ccccc1")
    matches = mol.GetSubstructMatches(pat)
    assert len(matches) == 1
    assert len(matches[0]) == 3  # -CH2-O-CH3
    # Attachment atom must be the CH2 carbon bonded to the phenolic oxygen
    attach_atom = mol.GetAtomWithIdx(matches[0][0])
    assert attach_atom.GetSymbol() == "C" and attach_atom.GetTotalNumHs() == 2
    assert Chem.MolFromSmiles("*" + expansion) is not None


def test_load_nickname_with_nested_fragment_expands_cleanly(tmp_path, monkeypatch):
    from cdxml_toolkit.templates.chemdraw_library import load_nickname_definition

    items = _make_fake_items_dir(tmp_path)
    nested_pmb = """<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="30">
<page id="1"><fragment id="2">
  <n id="10" p="0 0" NodeType="ExternalConnectionPoint"/>
  <n id="11" p="30 0"/>
  <n id="12" p="55.98 15"/>
  <n id="13" p="81.96 0"/>
  <n id="14" p="107.94 15"/>
  <n id="15" p="107.94 45"/>
  <n id="16" p="81.96 60"/>
  <n id="17" p="55.98 45"/>
  <n id="18" p="133.92 60" NodeType="Fragment"><fragment id="99">
    <n id="101" p="107.94 45" NodeType="ExternalConnectionPoint"/>
    <n id="102" p="133.92 60" Element="8" NumHydrogens="0"/>
    <n id="103" p="159.90 45"/>
    <b id="104" B="101" E="102"/>
    <b id="105" B="102" E="103"/>
  </fragment></n>
  <b id="20" B="10" E="11"/>
  <b id="21" B="11" E="12"/>
  <b id="22" B="12" E="13" Order="2"/>
  <b id="23" B="13" E="14"/>
  <b id="24" B="14" E="15" Order="2"/>
  <b id="25" B="15" E="16"/>
  <b id="26" B="16" E="17" Order="2"/>
  <b id="27" B="17" E="12"/>
  <b id="28" B="15" E="18"/>
</fragment></page></CDXML>
"""
    (items / "Nicknames" / "PMB.cdxml").write_text(nested_pmb, encoding="utf-8")
    monkeypatch.setenv("CHEMDRAW_ITEMS_DIR", str(items))

    pmb = load_nickname_definition("PMB")
    assert pmb is not None
    smarts, expansion, left_label, right_label = pmb
    assert left_label == "PMB"
    mol = Chem.MolFromSmiles("COc1ccc(COC(=O)c2ccccc2)cc1")
    matches = mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
    assert len(matches) == 1
    assert len(matches[0]) == 9  # -CH2-C6H4-OCH3
    assert Chem.MolFromSmiles("*" + expansion) is not None


def test_draw_figure_scope_uses_local_nickname_fallback(tmp_path, monkeypatch):
    from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure

    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")
    items = _make_fake_items_dir(tmp_path)
    monkeypatch.setenv("CHEMDRAW_ITEMS_DIR", str(items))

    brief = {
        "kind": "scope",
        "title": "",
        "abbreviate": ["MOM"],
        "species": [
            {"id": "1a", "smiles": "COCOc1ccc(C)cc1", "label": "1a", "values": {"yield": "88%"}},
            {"id": "1b", "smiles": "COCOc1ccc(Cl)cc1", "label": "1b", "values": {"yield": "82%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "mom_scope"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
    txt = Path(rep["pages"][0]["path"]).read_text(encoding="utf-8")
    root = ET.fromstring(txt[txt.index("<CDXML"):])
    frag_labels = [
        "".join(n.find("t").itertext())
        for n in root.iter("n")
        if n.get("NodeType") == "Fragment" and n.find("t") is not None
    ]
    assert frag_labels.count("MOM") == 2


def test_extract_template_structures_and_build_core_template(tmp_path, monkeypatch):
    from cdxml_toolkit.mcp_runtime.figure_draw import draw_figure
    from cdxml_toolkit.templates.chemdraw_library import (
        extract_template_structures,
        template_page_to_core_template,
    )

    monkeypatch.setenv("CHEMDRAW_OFFLINE", "1")
    lib_path = tmp_path / "Aromatics.cdxml"
    lib_path.write_text(_SAMPLE_MULTI_PAGE_CTP_CDXML, encoding="utf-8")

    entries = extract_template_structures(lib_path)
    assert len(entries) == 2
    assert entries[0]["page"] == 0 and entries[0]["num_atoms"] == 6
    assert entries[1]["page"] == 1 and "n" in entries[1]["smiles"].lower()

    core_tpl = template_page_to_core_template(lib_path, page_index=1)
    assert core_tpl["smiles"]
    assert len(core_tpl["coords"]) == 6
    # Verify normalized to unit bond length (~1.0)
    import math
    x0, y0 = core_tpl["coords"][0]
    x1, y1 = core_tpl["coords"][1]
    assert abs(math.hypot(x1 - x0, y1 - y0) - 1.0) < 0.05

    # Must plug straight into draw_figure(kind="scope", core_template=...)
    brief = {
        "kind": "scope",
        "title": "",
        "core_template": core_tpl,
        "species": [
            {"id": "2a", "smiles": "Cc1ccccn1", "label": "2a", "values": {"yield": "91%"}},
            {"id": "2b", "smiles": "Clc1ccccn1", "label": "2b", "values": {"yield": "84%"}},
        ],
    }
    rep = draw_figure(brief, output_path=str(tmp_path / "tpl_scope"))
    assert rep["ok"] is True, rep.get("errors")
    assert rep["checks_passed"] is True, rep.get("warnings")
    assert rep["readback"]["status"] == "matched"
