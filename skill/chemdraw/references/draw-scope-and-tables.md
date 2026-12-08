# Substrate Scope Grids & Optimization Tables

Load this module only when drawing substrate-scope panels (`kind: "scope"`) or condition optimization / screening tables (`kind: "table"`) via `cdx.py draw brief.json out.cdxml --render` (`draw_figure`). For table-driven updates from CSV/XLSX or after hand-editing in ChemDraw, see [data-driven-figures.md](data-driven-figures.md).

## Substrate-scope panel (`kind: "scope"`)

`"kind": "scope"` draws a complete, editable substrate-scope figure from a coordinate-free JSON brief, packed onto one or more CDXML pages with full chemical readback verification.

### Standard scope drawing workflow

1. **Start from pure ACS Document 1996**: set `"style": "acs1996"` (`14.4` pt bonds, `10.0` pt Arial, `0.6` pt lines, `2.0` pt bold wedges, `2.5` pt hash spacing) without ad-hoc font/stroke overrides unless matching a specific journal sheet (`wiley`, `nature`, `rsc`, etc.).
2. **Design the general reaction `header` first**:
   - Mark varying sites with numbered dummies (`[*:1]`, `[*:2]`) on both substrate and product so the product anchors the entire table's orientation and color highlights.
   - Choose placeholder formatting: `"rgroup_label_style": "formula"` for native ChemDraw subscripts (**R₁/R₂**, `face="96"`), default `"superscript"` (**R¹/R²**), or `"placeholder_style": "dot" | "badge"` (solid dot or 3D `Circle Shaded` sphere behind black `R`).
   - For electrochemical, photochemical, or dual-catalytic arrows, declare `"arrow_badges": [{"text": "e", "color": "#336699", "style": "cycle"}, {"text": "γ", "color": "#FF6600", "style": "cycle"}]` to emit native 356° cycle-arrow badges flanked by a left stem and right arrow.
3. **Lock series orientation with `core_exit` (never per-compound coordinate hacks)**:
   - Set `"core_exit": "left" | "right" | "up" | "down"` whenever all products share a cyclic core with a primary varying substituent: the engine rotates the header product core onto the hexagonal grid, locks every band and compound to that exact core orientation, and unfolds elongated achiral chains horizontally along the exit axis.
   - Leave `core_exit` unset for specialized scaffolds handled automatically by the mutually exclusive policy hierarchy (`allene` > `four_ring` > `acyclic_quaternary_aryl` > `acyclic_carbonyl_or_imine` > `acyclic_y_hub` > `general`).
4. **Pick band framing, grid density, and caption layout**:
   - `"band_style"`: `"centered_rule"` (classic ACS bold `#808080` rules split around centered bold colored headings + bottom closing rule), `"frame"` (clean open-gap rectangular frames), `"boxed"` (with soft grey heading pill; combine with `"band_layout": "tiled"` for dense stepped multi-band grids), `"overline"`, `"rule"`, or `"pill"`.
   - Set fixed `"columns"` (`4–6`), `"density": "compact"` or `"balanced"`, and `"fields": [{"key": "yield", "label": "", "show_label": false, "inline": false}]` when bold compound numbers should stand centered on their own line above yields/dr/ee.
   - Use `"width_mm"` / `"height_mm"` (never shrinking bonds below `14.4` pt) so wide late-stage bands pack onto one balanced full-width row (`3`-across on a `5`-column panel).
5. **Ground chemistry, abbreviations, and families**:
   - Supply verified canonical SMILES for every compound (use `"drawn_with"` + `"definition"` for shared Markush cells, `"secondary_of"` for grey side-by-side minor isomers/by-products).
   - Pick intentional abbreviations: `"OMe"` contracts ethers only (leaving methyl esters intact unless `"CO2Me"` is also listed); `"MeO"` contracts both ether and ester methoxy (`MeO–C(=O)–`); equal-size ties (`CO2tBu` vs `Boc`, `COMe` vs `Ac`) follow list order; per-species `"abbreviate"` overrides the global list.
   - Add `"highlight_varying": true | "#RRGGBB"` with `"group_colors"` for automatic per-color-cluster synthon highlighting, and optional `"fragment_colors"` for multi-color conserved synthons.
6. **Verify natively before delivering**: confirm `ok: true`, `checks_passed: true`, `readback.status == "matched"`, and `warnings == []`, then render with `cdx.py render` and visually inspect zoomed crops.

```json
{
  "kind": "scope",
  "style": "acs1996",
  "band_style": "centered_rule",
  "core_exit": "left",
  "rgroup_label_style": "formula",
  "density": "compact",
  "columns": 5,
  "width_mm": 300,
  "height_mm": 470,
  "abbreviate": ["Me", "MeO", "CF3", "CN"],
  "header": {
    "bond_scale": 1.1,
    "substrates": [{"smiles": "C(=C\\[*:2])/[*:1]"}],
    "products": [{"smiles": "CC1=N[C@H]([*:1])[C@@H]([*:2])O1", "abbreviate": ["Me"]}],
    "above": ["H2O"],
    "arrow_badges": [
      {"text": "e", "color": "#336699", "style": "cycle"},
      {"text": "γ", "color": "#FF6600", "style": "cycle"}
    ]
  },
  "fields": [{"key": "yield", "label": "", "show_label": false, "inline": false}],
  "species": [
    {"id": "1", "smiles": "CC1=N[C@H](c2ccccc2)[C@@H](C)O1", "label": "1", "group": "disubstituted alkenes", "values": {"yield": "60% yield"}}
  ]
}
```

### Scope options reference

- **`header` & `sub_schemes`**: `header` draws substrates (`+`), arrow with `above`/`below`, and products at the top (`[*:1]`/`[*:2]` R marks, `atom_labels`, `color`/`atom_colors`/`bond_colors`, multiline `label`, `abbreviate`). `"sub_schemes"` (`[{"title", "substrates", "products", "alongside"?, "above"?, "below"?}]`) appends bottom synthetic-application or derivatization schemes with full readback.
- **`fields`, `definition`, `note`, `^` & `_{...}`**: `fields` defines display columns (`unit`, `show_label`, `optional`, `inline: false`); `definition` (e.g. `"Alk = C7H15"`) joins the number's line and contracts the matching substituent cleanly; `note` adds an annotation under one compound; `^b` sets italic superscript footnote letters; `_{...}` sets explicit subscripts; formula digits (`C7H15`, `Pd2(dba)3`) subscript automatically while `L1`/yields stay plain.
- **`highlight_varying` & `group_colors`**: highlights everything outside the shared cyclic MCS core in `#FF6600` (or custom hex). With `"group_colors"` (dict or `"auto"`), each colour cluster highlights its own varying partner and colours its band rule and heading.
- **`secondary_of` & `drawn_with`**: `"secondary_of": "14a"` draws a minor isomer/by-product in grey beside its main product with `+`. `"drawn_with": "3p"` shares one structure across a family (`family_layout`: `"auto" | "beside" | "below"`), inferring explicit `—G` or endocyclic `X` markers when `"definition"` names them.
- **Grid, pagination & readability-first scale**: `columns` (1–8 fixed, or 1–10 with `row_align: "left"|"center"|"justify"`), `width_mm` / `height_mm` (default 180 × 240 mm, up to 400 × 650 mm), wide composite/bioactive cells span multiple columns automatically, and `"band_layout": "tiled"` packs trailing columns beside the next boxed band with stepped orthogonal borders. Keep `bond_length >= 14.4` pt; solve tight packing via `tiled`, `height_mm`, or multi-page pagination. Optional `"allene_stereo": "H_wedge" | "H_hash"` and `"clean_up": true` (ChemScript + Kabsch re-alignment) are supported.
- **Output**: `output_path` is a new folder (`page-001.cdxml`, ..., `png/page-001.png`); report includes `pages`, `checks.data_binding`, `readback`, `lint`, and `warnings`.

## Condition optimization & screening tables (`kind: "table"`)

`"kind": "table"` draws a publication-grade booktabs (heavy outer rules + thin midrule/cmidrules) or full-grid (`"table_style": "grid"`) optimization or screening table. Run `cdx.py schema table` for the compact JSON schema.

```json
{
  "kind": "table",
  "panel_label": "Table 1.",
  "title": "Optimization of Pd-Catalyzed Asymmetric C-O Cross-Coupling",
  "max_width": 480,
  "header": {
    "substrates": [{"smiles": "Brc1ccccc1", "label": "1a"}, {"smiles": "CC(O)c1ccccc1", "label": "2a"}],
    "products": [{"smiles": "CC(Oc1ccccc1)c1ccccc1", "label": "3a"}],
    "above": ["[Pd(allyl)Cl]2 (2.5 mol %), L (6 mol %)"],
    "below": ["Cs2CO3 (1.5 equiv), solvent, 60 °C, 12 h"]
  },
  "ligands": [
    {"id": "L1", "smiles": "c1ccc(P(c2ccccc2)c2ccccc2)cc1", "label": "L1 (PPh3)"},
    {"id": "L2", "smiles": "CC(C)P(C(C)C)c1ccccc1", "label": "L2"}
  ],
  "column_groups": [
    {"label": "Yield (%)^a", "columns": ["y3a", "y4a"]}
  ],
  "columns": [
    {"key": "entry", "label": "Entry", "align": "center"},
    {"key": "ligand", "label": "Ligand", "align": "center"},
    {"key": "dev", "label": "Deviation from standard conditions", "align": "left"},
    {"key": "y3a", "label": "3a", "align": "center"},
    {"key": "y4a", "label": "4a", "align": "center"},
    {"key": "ee", "label": "ee\n(%)", "align": "center"}
  ],
  "rows": [
    {"section": "Ligand screening"},
    {"entry": "1", "ligand": "L1", "dev": "none (standard conditions)", "y3a": "42", "y4a": "15", "ee": "64"},
    {"entry": "2", "ligand": "L2", "dev": "none (optimal)", "y3a": {"text": "95^b", "bold": true}, "y4a": "<2", "ee": "97", "highlight": "shaded"},
    {"divider": "dashed"},
    {"section": "Control experiments"},
    {"entry": "3", "ligand": "-", "dev": "without [Pd] or ligand", "y3a": "n.d.", "y4a": "-", "ee": "-"}
  ],
  "footnotes": [
    "^a Standard conditions: 1a (0.20 mmol), 2a (0.30 mmol), Cs2CO3 (1.5 equiv), toluene (2.0 mL), 60 °C, 12 h.",
    "^b Isolated yield (93% on 2.0 mmol scale)."
  ]
}
```

### Table features

- **`variant` (journal layout presets for the same chemistry brief)**:
  - `"nature_compact"` (*Nature / Nature Communications* single-column compact style): compact header (`bond_scale: 0.85`, 8.5 pt conditions), tight column spacing (`Entry` snugly beside `Variation`, extra width absorbed into left-aligned description columns), heavy outer / thin inner booktabs rules, soft pastel `#EBF3FB` highlighted optimal row, and title/footnote wrapping aligned to the table width.
  - `"jacs_booktabs"` (*JACS / Org. Lett. / JOC* classic ACS style): monochrome three-line academic booktabs (`1.15 pt` heavy outer rules, solid subtle dividers, generous classic vertical rhythm, bold-black optimal row without background fills unless explicitly overridden).
  - `"angew_banded"` (*Angew. Chem. / Chem. Sci. / Wiley* modern banded style): soft navy-slate `#E8EEF5` tinted column-header band with `#163A5F` rules and bold headings, subtle `#F7F9FC` alternating zebra rows for wide-table readability, and `#DCEBFA` optimal-row fill.
- **`panel_label` & `title`**: bold title/panel header word-wrapped cleanly to the table width.
- **Centered `header` & inline `ligands` strip**: `header` renders a centered general reaction scheme (honoring `header.bond_scale`, `rotation`, native `abbreviate` contractions including `CO2Et`/`CF3`/`CF2H`/`CHF2`, `bond_colors` / `atom_colors` with `"bold": true` for newly formed bonds and accented functional groups, and styled text-only reagents like `{"text": "CF2HCO2K", "color": "#1F4E9E", "bold": true}`); `ligands` renders a horizontal row of editable ligand/catalyst structures at full 14.4 pt ACS bond length with bold labels and full RDKit chemical readback between the header and table.
- **`column_groups` + `cmidrule`**: grouped super-headers spanning contiguous columns with trimmed booktabs `cmidrule` lines underneath.
- **Sections, dividers & highlighting**:
  - `{"section": "Ligand screening"}` draws a bold-italic subheading banner row.
  - `{"divider": true | "dashed"}` draws a subtle horizontal rule between row blocks.
  - Row `"highlight"`: `true` (follows `variant` default), `"shaded"` (soft pastel background fill + bold coloured text), `"boxed"` (crisp border frame), `"bold"`, `"color"`, or explicit `"#RRGGBB"`.
  - Per-cell overrides: `{"text": "95^b", "bold": true, "italic": false, "color": "#005AB5"}`.
- **Wrapping, chemistry typography & footnotes**: multi-line cells (`\n`) and automatic word-aware column wrapping fit `max_width`; chemical formulas (`K2CO3`, `Cs2CO3`) subscript automatically; `_{...}` sets explicit subscripts (`*E*_{cell}`), `^{...}` sets explicit superscripts (`^{19}F`, `*^{t}*Bubpy`), `*text*` sets italics, and `^a`/`^b` render as italic superscripts; footnotes word-wrap cleanly below the heavy bottom rule.
