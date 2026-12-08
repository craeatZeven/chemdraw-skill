# Multi-Panel Figures, TOC / Graphical Abstracts & DFT Energy Profiles

Load this module only when composing multi-panel composite figures (`kind: "panels"`), journal TOC / Graphical Abstracts (`toc`), or quantitative DFT free-energy profiles (`kind: "energy_profile"`) via `cdx.py draw brief.json out.cdxml --render` (`draw_figure`). For other non-reaction physical-chemistry diagrams (Jablonski, MO, crystal field, Pourbaix, unit cells, phase diagrams), see [diagrams.md](diagrams.md).

## Multi-panel composite figures (`kind: "panels"`)

`"kind": "panels"` composes multiple schemes, mechanisms, optimization tables, DFT energy profiles, dual catalytic cycles, structure galleries, or review sections onto one editable page via `cdxml_compose.merge_cdxml`.

```json
{
  "kind": "panels",
  "title": "Figure 1. Reaction Discovery, Optimization, and Mechanistic Energy Profile",
  "columns": 2,
  "column_width": "double",
  "title_style": "badge",
  "panels": [
    {"title": "A  Model Cross-Coupling Reaction", "span": 2, "color": "#1F4E9E", "brief": {"kind": "scheme", "...": "..."}},
    {"title": "B  Key Optimization Entries", "brief": {"kind": "table", "...": "..."}},
    {"title": "C  Computed Free-Energy Profile", "brief": {"kind": "energy_profile", "...": "..."}}
  ],
  "legend": ["Standard conditions: 0.2 mmol scale, 60 °C, 12 h."]
}
```

### Multi-panel options

- **Grid & asymmetric rows**: `layout: "stacked" | "side_by_side"`, `columns: 1..4`, and per-panel `span: 1..columns` (e.g. a full-width `span: 2` scheme across the top row with two half-width panels side-by-side beneath).
- **Journal column widths**: `column_width: "single"` (`240 pt` = 3.33 in ACS single column), `"double"` (`504 pt` = 7.0 in ACS double column), or an explicit point width; propagates per-slot `max_width` to inner briefs and reports `column_width.fits`.
- **Panel headers**:
  - `title_style`: `"box"` (default rectangular header), `"rule"` (bold centered title flanked by horizontal rules), `"plain"` (bold text only), or `"badge"` (JACS/Nature rounded accent letter pill **`A`** / **`(a)`** + bold subtitle).
  - `color: "#RRGGBB"` or `accent: true` (uses house style's `concept_panel.this_work_color` or palette primary).
  - Optional top-level `title` centered above all panels, and `legend` lines below.
- **Inner content per panel** (exactly one of):
  - `brief`: any `scheme`, `mechanism`, `table`, `energy_profile`, or `dual_cycle` brief (`style` and `charges` inherit from top level).
  - `gallery`: `[{"id", "smiles"|"name", "caption"?, "atom_colors"?, ...}]` — structures with centred captions packed into balanced rows (no arrows).
  - `sections`: `[{"title": "Author 2009 [35]", "brief": {...}}, ...]` — stacked sub-schemes separated by boxed titles on dashed horizontal rules.

## TOC / Graphical Abstract (`toc`)

Add `"toc"` to a `kind: "panels"` brief to enforce journal TOC canvas dimensions, optionally draw a clean border/banner, and auto-scale proportionally to fit:

```json
{
  "kind": "panels",
  "title_style": "plain",
  "toc": {
    "preset": "acs",
    "border": true,
    "border_color": "#1F4E9E",
    "banner": "Visible-Light Photoredox / Ni Cross-Coupling",
    "banner_color": "#1F4E9E",
    "auto_fit": true
  },
  "panels": [
    {"title": "Mild room-temperature C(sp2)-O coupling • 36 examples • up to 97% ee", "brief": {"kind": "scheme", "...": "..."}}
  ]
}
```

| `toc.preset` | Max size (pt) | Journal specification |
| --- | --- | --- |
| `"acs"` (default) | `234 × 126` | `82.5 × 44.5 mm` (`3.25 × 1.75 in`, JACS / Org. Lett. / JOC) |
| `"wiley"` | `156 × 142` | `5.5 × 5.0 cm` (Angew. Chem. / Chem. Eur. J.) |
| `"rsc"` | `227 × 113` | `8.0 × 4.0 cm` (Chem. Sci. / Chem. Commun.) |
| `"nature"` | `255 × 170` | `90 × 60 mm` |

- `toc: true` is shorthand for `{"preset": "acs"}` (measures and warns if oversized).
- `auto_fit: true` proportionally scales coordinates and fonts (keeping font size ≥ 6.0 pt for legibility) to fit inside the exact preset box while keeping every object editable in ChemDraw.
- `border` / `border_color` draws a crisp frame; `banner` / `banner_color` adds a top header bar with bold white text. Report includes `toc: {preset, width_pt, height_pt, max_pt, fits, fits_acs_toc, scale}`.

## DFT free-energy profiles (`kind: "energy_profile"`)

`"kind": "energy_profile"` draws a quantitative multi-pathway reaction free-energy profile directly via `cdx.py draw` (and embeds cleanly inside `kind: "panels"`). Run `cdx.py schema energy_profile` for the compact schema.

```json
{
  "kind": "energy_profile",
  "profile_style": "levels",
  "unit": "kcal/mol",
  "energy_symbol": "ΔG",
  "y_label": "ΔG (kcal/mol)",
  "x_label": "Reaction Coordinate",
  "show_values": true,
  "label_bold": true,
  "ts_marker": "dagger",
  "pathways": [
    {
      "label": "Path A (syn, favored)",
      "color": "#1F4E9E",
      "points": [
        {"id": "SM", "label": "SM", "energy": 0.0, "structure": {"smiles": "O=Cc1ccccc1"}},
        {
          "id": "TS1", "label": "TS1", "kind": "ts", "energy": 14.2,
          "structure": {
            "template": "zimmerman_traxler", "metal": "Li", "bond_length": 17.5, "ts_bracket": true,
            "substituents": {"3": {"eq": "tBu"}, "4": {"eq": "Me"}, "5": {"eq": "Ph"}}
          }
        },
        {"id": "INT1", "label": "INT1", "energy": -6.5},
        {"id": "P_syn", "label": "syn-1", "energy": -18.4,
         "structure": {"smiles": "CC(C)(C)C(=O)[C@@H](C)[C@H](O)c1ccccc1", "abbreviate": ["tBu", "Ph"]}}
      ]
    },
    {
      "label": "Path B (anti, disfavored)", "color": "#B83A2D", "dashed": true,
      "points": [
        {"id": "SM_b", "label": "SM", "energy": 0.0},
        {"id": "TS1_b", "label": "TS1'", "kind": "ts", "energy": 19.8},
        {"id": "INT1_b", "label": "INT1'", "energy": -3.1},
        {"id": "P_anti", "label": "anti-1", "energy": -15.2}
      ]
    }
  ],
  "arrows": [
    {"from": "SM", "to": "TS1", "label": "ΔG{sup:‡} = 14.2"},
    {"pathway": 1, "from": "TS1", "to": "TS1_b", "label": "ΔΔG{sup:‡} = 5.6"}
  ]
}
```

### Energy-profile features

- **Inline stationary-point structures (`point.structure`)**: accepts:
  - Inline molecule dict: `{"smiles": "..." | "name": "...", "abbreviate"?, "bond_scale"? (default 1.0), "color"?, "atom_colors"?, "bond_colors"?, "ts_bracket"?, "side"?: "above"|"below"}`;
  - Conformer template dict: `{"template": "zimmerman_traxler"|"chair"|"boat"|"newman"|..., "ts_bracket"?: true, ...}`;
  - Or a relative `.cdxml` file path.
  - Placement automatically tests non-overlapping candidates inside the plot area (above the x-axis) and wraps `ts_bracket: true` in native ChemDraw square `[...]‡` brackets using tight visible bounds.
- **Cross-pathway `ΔΔG‡` arrows & side entries/exits**: `arrows` resolve `from` and `to` across pathways when comparing competing transition states (e.g. `TS1` vs `TS1_b`), automatically routing labels clear of descending connectors. Any point may also specify `"enter": "CP5"` or `"leave": "H2O"` (string or list) to draw compact native ChemDraw curved peel-in/peel-out arrows along the adjoining connector segment.
- **Journal variants (`variant`)**: choose one of three publication-ready presets on the exact same chemistry brief (`variant` sets journal-authentic defaults while explicit keys still override):
  - `"nature_levels"`: *Nature / Nat. Commun.* style — bold `2.4 pt` thick horizontal energy bars, solid favored-pathway connectors vs dashed competing connectors (`connector_style: "auto"`), clean minimal top-left `↑ ΔG` axis (`axis_style: "minimal_y"`), unparenthesized values (`17.8`), and compact `top_inline` legend.
  - `"jacs_classic"`: *JACS / Org. Lett.* style — bold `2.0 pt` bars, classic all-dashed diagonal connectors (`connector_style: "dashed"`), full L-shaped arrowed `ΔG` + `Reaction Coordinate` axes (`axis_style: "arrows"`), parenthesized energies `(17.8)`, and boxed `inside_top_right` legend (automatically falling back to `top_inline` when crowded).
  - `"angew_smooth"`: *Angew. Chem. / Chem. Sci.* style — bold `1.5 pt` smooth cosine-spline energy curves (`profile_style: "smooth"`), trimmed interior branch starts (no awkward backward stubs when a competing pathway branches from an intermediate), centered peak-arch labels, full L-shaped arrowed axes, and compact `top_inline` legend.
- **Styles, typography & validation**: `profile_style: "levels"` (bold thick horizontal step bars via headless `<arrow LineWidth="...">`, `bar_thickness`, `connector_width`, `connector_style: "auto"|"dashed"|"solid"`) or `"smooth"` (`curve_width`); optional `axis_style: "arrows"|"minimal_y"`, `legend_position: "auto"|"inside_top_right"|"inside_top_left"|"top_inline"|"outside_right"|"none"`, and `zero_line: true`. Automatically infers consistent decimal precision across all energy labels (`0.0`, `20.0`, `13.0` whenever fractional values exist), enforces chemical vertical polarity on vertically stacked competing transition states/intermediates (higher-energy bar always claims the upper label slot), preserves primary-pathway color ownership on shared bars, inherits pathway colours from `style` or `palette` (`"okabe_ito"`, `"nature"`, `"houk_group"`), allows truncated disfavored branches terminating at a high-energy `"kind": "ts"` above its neighbour while refusing non-maximum interior TS points, and reports `readback.structures_drawn` and `cdx.py check` status.
