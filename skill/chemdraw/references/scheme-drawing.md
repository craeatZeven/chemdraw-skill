# Drawing a new reaction scheme (`kind: "scheme"`)

Use this module when structures are known and you are drawing a single reaction, linear or multi-step total-synthesis route, convergent/divergent/radial route, or styled scheme via `cdx.py draw` (`draw_figure`) or `render_scheme`. For specialized figure kinds, load **only** the matching module below instead of reading everything at once:

| Specialized figure | Load only this module |
| --- | --- |
| Curved-arrow mechanisms, conformers (`chair`, `boat`, `zimmerman_traxler`, `newman`, ...), `electrochemical_cell` | [Mechanisms & electrochemistry](draw-mechanism.md) |
| Single catalytic cycles (`catalytic-cycle`) or coupled dual catalytic cycles (`dual_cycle`) | [Catalytic cycles](draw-catalytic-cycles.md) |
| Substrate-scope grids (`kind: "scope"`) or condition optimization tables (`kind: "table"`) | [Scope grids & tables](draw-scope-and-tables.md) |
| Multi-panel figures (`kind: "panels"`), TOC / Graphical Abstracts (`toc`), or DFT free-energy profiles (`energy_profile`) | [Multi-panel, TOC & energy profiles](draw-panels-and-toc.md) |
| Exam/lecture drawings with C10H21, Chinese notes, compound codes | [ACS 1996 drawings](acs1996-drawings.md) (`cdx.py build`) |
| Exact coordinates, hand-placed arrows, native template edits | [Figure manifest](publication-figures.md) |
| CSV/XLSX scope/SAR tables or hand-edited updates | [Data-driven figures](data-driven-figures.md) |
| Copying an existing publication image | [Image reconstruction](image-visual-review.md) |

## One call: `draw_figure` (`kind: "scheme"`)

Turn the request into a brief, then run `cdx.py draw brief.json out.cdxml --render` (or `draw_figure(brief=..., output_path=..., render=true)`). Run `cdx.py schema <kind>` (`scheme`, `scope`, `mechanism`, `panels`, `table`, `energy_profile`, `build`) for a compact JSON schema and minimal example.

```json
{
  "species": [
    {"id": "SA", "smiles": "OC(=O)c1ccccc1O", "label": "1"},
    {"id": "Ac2O", "name": "Ac2O"},
    {"id": "ASP", "smiles": "CC(=O)Oc1ccccc1C(=O)O", "label": "2"}
  ],
  "steps": [
    {"substrates": ["SA", "Ac2O"], "products": ["ASP"],
     "above": ["H2SO4 (cat.)"], "below": ["rt, 2 h"], "yield": "85%"}
  ],
  "max_width": 504
}
```

### Species and chemistry grounding

- `species` lists every structure with an `id` and exactly one of `smiles` (used as given), `name` (curated reagent table, then PubChem unless `CHEMDRAW_OFFLINE=1`), or `conformer` (nine templates: `chair`, `boat`, `zimmerman_traxler`, `newman`, `haworth`, `fischer`, `norbornane`, `bicyclo_222`, `adamantane`; details in [draw-mechanism.md](draw-mechanism.md#conformer--transition-state-templates)). An unresolvable name stops the run; give a SMILES instead of guessing.
- **Double-bond geometry**: write `/` and `\` in SMILES (`C/C(=N\O)c1ccccc1`) whenever E/Z geometry matters; fixed geometry must round-trip identically.
- **Dative bonds & radicals**: transition-metal complexes and Lewis adducts support native `Order="dative"` via `->` in SMILES or explicit `dative_bonds: [[donor_idx, acceptor_idx], ...]`; open-shell radicals preserve `Radical="Doublet"|"Singlet"|"Triplet"` with visible radical dots (`SymbolType="Electron"`).

### Route layouts & multi-step total synthesis

`steps` take `substrates`, `products`, `above` / `below` (text lines or styled run dicts), `yield`, and `arrow` (`solid`, `dashed`, `failed`, `reversible`, `resonance`, `retro`). Put in `above`/`below` only what the user gave.

- **Linear & multi-step total synthesis (`wrap`, `abbreviate`, `condition_key`)**:
  - `max_width` sets the row budget in points (default `504`). Longer routes wrap by `"wrap": "continue"` (default: next row starts with the arrow leaving the previous row's last structure), `"repeat"` (redraws the turning intermediate), or `"serpentine"` (zigzag L→R / vertical down / R→L, preserving vertical transition arrow styles, multi-line conditions, and co-substrates).
  - Top-level `"abbreviate": [...]` contracts common and total-synthesis protecting groups (`TBS`/`OTBS`, `TES`/`OTES`, `TBDPS`/`OTBDPS`, `PMB`/`OPMB`, `MOM`/`OMOM`, `MEM`/`OMEM`, `SEM`/`OSEM`, `THP`/`OTHP`, `OPiv`, `BOM`/`OBOM`, `Alloc`, `Troc`, `Fmoc`/`NHFmoc`, `Tr`/`OTr`, `Ns`, `NHTFA`, plus `CO2Me`, `OMe`, `Boc`, `Cbz`, `Bn`, `Ts`, `Tf`, `Bpin`, `CF3`, etc., and local ChemDraw `Nicknames/*.cdxml` on hosts with desktop ChemDraw). Layout uses post-abbreviation visible footprints across linear, serpentine, and convergent routes.
  - Top-level `"condition_key": {"a": "...", "b": "..."}` pairs with lettered step labels (`(a)`, `(b)`) and yields to render an italic-letter legend block below the route.
- **Convergent routes (`layout: "convergent"`)**: two synthesis arms merge into a shared coupling step via native Y-junction / T-junction branch-merge arrows or stacked merge rows.
- **Divergent & fan routes (`layout: "divergent"` | `"fan"`)**: one substrate branching to several products; `"divergent"` stacks rows joined by a shared vertical spine, while `"fan"` centres the substrate with 2–4 radiating branches (auto-used for 1→2 when within `max_width`).
- **Radial derivatization hubs (`layout: "radial"`)**: one central hub surrounded by 2–6 derivatives in symmetric left/right columns with 90°-elbow curved arrows and automatic MCS orientation alignment; pair with hub `box: {"shape": "circle", "fill": "#ECEEF4"}` and `"condition_pill"` / per-step `"pill"`.

### House styles & per-species styling

- `style`: stock ChemDraw preset (`acs1996` default, `wiley`, `adv_synth_catal`, `rsc`, `rsc_1col`, `nature`, `synthesis`; `cdx.py styles` lists all) or measured **house style** (`cdx.py styles NAME` prints conventions and evidence; `chemdraw://style-guide/{name}` for MCP).
- Supported house conventions: `compound_label_face`, `compound_label_color`, `yield_placement` (`under_arrow`, `under_product_label`, `after_product_label`, `after_product_label_parenthesised`), `substrate_layout` (`inline_plus`, `stacked_plus`), `abbreviate_groups`, `new_bond_color`, `substrate_colors`, `highlight_fill`, `reagent_text_color`, `arrow_style`, `show_plus_sign`, `conditions_split`, and measured bond/label ratios. See the [style gallery](../assets/house-styles/gallery/README.md).
- Brief-level & per-species styling (overrides house style):
  - `color`, `atom_colors` (`[{"atoms": [0, 1], "color": "#0072B2"}]`), `bond_colors` (`[{"bonds": [[7, 8]], "color": "#D55E00", "bold"?: true}]`), `abbreviate` (left-flowing labels like `F3C`/`MeO` set `LabelDisplay="Right"`), `orientation` (`flip_horizontal`, `flip_vertical`, `rotate_90`/`180`/`270`, or 1–2 step list).
  - `title`, `panel_label`, `"label_face": "bold"|"plain"`, `"charges": "circled"|"superscript"`, per-species `label` (compound numbers stay plain; pure formulas subscript automatically) and `caption`.
  - `box`: `true` or `{"shape": "rect"|"circle", "color", "fill", "style": "dashed", "rounded": true, "line_width"}`.
  - `ring_fills`, `atom_halos`, `atom_badges`, `multi_attachments` ($\eta^2$/$\eta^5$-Cp), `ts_bracket` (`true` on species or `"<species_id>"` on step), `dashed_bonds`, `disconnections` (wavy/dashed/colored retrosynthesis cuts), `generic_rings` (`[{"atoms": [3, 4], "members": 6}]`), and top-level `overlays` (`[{"fragment": "c1ccccc1", "species": [...], "shape": "circle"|"outline"}]`).
  - Condition runs in `above`/`below`/`title`/`caption`: plain text, `{"text", "color"?, "bold"?, "italic"?}`, or a list of runs.

### Reading the report

| Field | Meaning |
| --- | --- |
| `species[].source` | `user` for given SMILES, otherwise the resolver/table |
| `steps[].balanced`, `missing` | Atom and charge balance per step (missing by-products named, never invented) |
| `layout` | Resolved route geometry (`linear`, `sequential`, `convergent`, `divergent`, `catalytic-cycle`, ...) |
| `lint` | Overlaps, `< 6 pt` text, overflow past `max_width`, automatic `relayout` details |
| `readback` | Saved file compared against brief (`matched` or `mismatch`) |
| `native` | `rendered` with `png_path`, or `not_run` (unrendered draft) |
| `notes`, `warnings` | Missing conditions, unused species, balance or layout warnings |

`ok` means a file was written; `checks_passed` means layout and readback passed. Always inspect the rendered PNG visually.

### Substrate-scope panel

Moved to [draw-scope-and-tables.md](draw-scope-and-tables.md#substrate-scope-panel-kind-scope). Load that module only when drawing `kind: "scope"`.

### Optimization and screening tables

Moved to [draw-scope-and-tables.md](draw-scope-and-tables.md#condition-optimization--screening-tables-kind-table). Load that module only when drawing `kind: "table"`.

### Mechanism

Moved to [draw-mechanism.md](draw-mechanism.md). Load that module only when drawing `kind: "mechanism"`, conformers, or electrochemical cells.

## `render_scheme` (Compact Scheme DSL)

Pass one of `compact_text`, `yaml_text`, or `json_path` (`parse_reaction` output). Ground every structure first (`name "..."` checks only the local reagent table).

```text
"1"{OC(=O)c1ccccc1O} + Ac2O{CC(=O)OC(C)=O} --> "2"{CC(=O)Oc1ccccc1C(=O)O} (85%)
  above: "H2SO4 (cat.)"
  below: "rt, 2 h"
```

- `ID{SMILES}` defines a structure inline (quoted ID becomes its compound label); arrows: `-->` solid, `..>` dashed, `<=>` equilibrium, `<->` resonance, `X>` failed; `(85%)` yield; `above:`/`below:` text or reagent IDs; `run: "2.15 g" -> "1.60 g, 72%"` or `run[1]: 85%`.
- Directives: `@layout linear|sequential|stacked|divergent|convergent|stacked-rows|catalytic-cycle`, `@wrap repeat|serpentine|none`, `@steps_per_row N`, `@max_row_width PT`, `@title "..."`.
- Condition lines auto-format temperatures (`80 C` -> `80 °C`), `rt`, `h`, formula subscripts, and italic prefixes (`n-`, `tert-`).

## Checks

1. Verify `chemistry_validation == "preserved"` (or `readback.status == "matched"`).
2. Run `check_reaction_balance` when stoichiometry matters.
3. Render with `cdx.py render FILE.cdxml` and visually inspect labels, arrows, wedges, and plus signs.
