# Single & Dual Catalytic Cycles

Load this module only when drawing single catalytic cycles (`layout: "catalytic-cycle"`) or coupled dual catalytic cycles (`kind: "dual_cycle"` / `layout: "dual-catalytic-cycle"`) via `cdx.py draw brief.json out.cdxml --render` (`draw_figure`). For linear/total-synthesis routes see [scheme-drawing.md](scheme-drawing.md); for curved-arrow mechanisms see [draw-mechanism.md](draw-mechanism.md).

## Single catalytic cycle (`layout: "catalytic-cycle"`)

Set `"layout": "catalytic-cycle"` on a `kind: "scheme"` brief (also auto-detected when steps form a closed catalytic loop). Ring intermediates are detected automatically from the cycle graph regardless of substrate list order and placed around a circle widened (up to 24 steps) until no structures overlap.

```json
{
  "kind": "scheme",
  "layout": "catalytic-cycle",
  "connector_style": "curved",
  "label_face": "bold",
  "cycle_center_text": ["Photoredox / Ni", "Cross-Coupling"],
  "species": [
    {"id": "precat", "smiles": "Cl[Ni]Cl", "label": "NiCl2·glyme"},
    {"id": "ni0", "smiles": "[Ni]", "label": "Ni(0)", "atom_halos": [{"atom": 0, "color": "#1F4E9E"}]},
    {"id": "ni2", "smiles": "COc1ccc([Ni]Br)cc1", "label": "Ni(II)", "atom_halos": [{"atom": 6, "color": "#1F4E9E"}]},
    {"id": "ni3", "smiles": "COc1ccc([Ni](C)Br)cc1", "label": "Ni(III)", "atom_halos": [{"atom": 6, "color": "#D55E00"}]},
    {"id": "off", "smiles": "Br[Ni]Br", "label": "off-cycle"},
    {"id": "arbr", "smiles": "Brc1ccc(OC)cc1", "label": "1"},
    {"id": "prod", "smiles": "Cc1ccc(OC)cc1", "label": "2"}
  ],
  "steps": [
    {"substrates": ["precat"], "products": ["ni0"], "above": ["SET (+2e-)"], "entry": true},
    {"substrates": ["ni0", "arbr"], "products": ["ni2"], "above": ["oxidative addition"]},
    {"substrates": ["ni2"], "products": ["off"], "above": ["comprop."], "arrow": "reversible", "off_cycle": true},
    {"substrates": ["ni2"], "products": ["ni3"], "above": ["radical capture"], "enter_text": ["Me• (hv, [Ir])"]},
    {"substrates": ["ni3"], "products": ["ni0", "prod"], "above": ["reductive elim."], "leave_text": ["-e-"]}
  ]
}
```

### Single-cycle features

- **`connector_style: "curved"`**: tangential peel-in/peel-out curved arcs for entering substrates and leaving products; multiple species on one arc fan out along distinct attachment fractions and radial rays with bulge collision checks against all labels and structures.
- **`direction`, `start_angle` & `compact`**: `"direction": "cw"` (default) or `"ccw"` (counter-clockwise, ideal for the right ring of a coupled dual cycle so its redox step faces the left ring); `"start_angle"` shifts the first intermediate in degrees clockwise from 12 o'clock (e.g. `-36` places it near 10:45); `"compact": true` tightens initial ring radius and peripheral arcs to publication density.
- **Formula-text catalyst nodes**: any cycle species may use `"text": "Ir^{III*}"` / `"Ni^{0}L_{n}"` (with optional `"color": "#0072B2"` and `"label": "A"`) instead of `"smiles"` to draw crisp colored bold oxidation-state formulas directly on the cycle ring (automatically formatting `^{...}` superscripts and `_{...}` subscripts; compound codes under text nodes honor `label_face: "bold"`).
- **Publication accents (layer after verifying the skeleton)**:
  - `atom_dots`: `[{"atom": idx, "color": "#FF8C00", "radius"?: 2.8}]` on any species places crisp foreground color tracking dots directly on reacting carbon vertices across substrates, intermediates, and products.
  - `atom_labels`: `{"10": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": true}}` replaces a drawn metal atom's display text with formatted oxidation-state/ligand markup while preserving its native `Element` for RDKit readback.
  - `steps[].pill`: `{"fill": "#1A1A1A", "text_color": "#FFFFFF", "target": "above", "min_width": 28}` puts a compact solid or pastel badge behind a single cycle step's label (e.g., `SET`).
- **`cycle_center_text`**: `["line 1", "line 2"]` centered inside the ring; step labels automatically reserve clearance around it.
- **`enter_text` / `leave_text`**: text-only curved peel-in/peel-out arcs on any cycle step (e.g. `["Me• (hv, [Ir])"]`, `["-e-"]`, `["CO2"]`) without requiring a full drawn structure.
- **`entry: true` & `off_cycle: true`**: place pre-catalyst activation steps (`entry`) or off-cycle resting-state/deactivation equilibria (`off_cycle`, supporting `"arrow": "reversible"`) along the target intermediate's outward radial ray at any clock angle, reserved before side connectors so labels never collide.
- **Reversible & short steps**: `"arrow": "reversible"` draws concentric half-headed arcs 3 pt apart; failed steps keep a straight chord arrow.
- **Organometallic hapticity & electron arrows**: pass `"multi_attachments": [{"atoms": [...], "to": metal_idx, "dative"?: true}]` on species for native $\eta^2$/$\eta^5$-Cp centroids, `"overlays"` to circle a conserved fragment across intermediates, and `"moves"` on cycle steps for native curved electron-pushing arrows.

## Dual catalytic cycles (`kind: "dual_cycle"`)

For cooperative photoredox/metal (e.g., Ir + Ni/Pd/Cu) or organocatalytic/metal manifolds, use `"kind": "dual_cycle"` (or `"layout": "dual-catalytic-cycle"` on `kind: "scheme"`). Both cycles are drawn and checked independently by `draw_figure`, vertically centred, separated by a dynamically sized bridge corridor, and linked by native transfer/redox bridge arrows.

```json
{
  "kind": "dual_cycle",
  "title": "Photoredox / Ni Dual Catalytic Cross-Coupling",
  "cycles": [
    {
      "cycle_center_text": ["Photoredox", "Cycle"],
      "connector_style": "curved",
      "species": [
        {"id": "ir3", "smiles": "[Ir+3]", "label": "Ir(III)", "atom_halos": [{"atom": 0, "color": "#1F4E9E"}]},
        {"id": "ir3s", "smiles": "[Ir+3]", "label": "*Ir(III)", "atom_halos": [{"atom": 0, "color": "#2E7D32"}]},
        {"id": "ir2", "smiles": "[Ir+2]", "label": "Ir(II)", "atom_halos": [{"atom": 0, "color": "#B83A2D"}]}
      ],
      "steps": [
        {"substrates": ["ir3"], "products": ["ir3s"], "above": ["hv (blue LED)"]},
        {"substrates": ["ir3s"], "products": ["ir2"], "above": ["oxidation"], "enter_text": ["R-CO2-"], "leave_text": ["R• + CO2"]},
        {"substrates": ["ir2"], "products": ["ir3"], "above": ["SET"]}
      ]
    },
    {
      "cycle_center_text": ["Ni Cycle"],
      "connector_style": "curved",
      "species": [
        {"id": "ni0", "smiles": "[Ni]", "label": "Ni(0)", "atom_halos": [{"atom": 0, "color": "#1F4E9E"}]},
        {"id": "ni2", "smiles": "COc1ccc([Ni]Br)cc1", "label": "Ni(II)", "atom_halos": [{"atom": 6, "color": "#1F4E9E"}]},
        {"id": "ni3", "smiles": "COc1ccc([Ni](C)Br)cc1", "label": "Ni(III)", "atom_halos": [{"atom": 6, "color": "#B83A2D"}]},
        {"id": "arbr", "smiles": "Brc1ccc(OC)cc1", "label": "1"},
        {"id": "prod", "smiles": "Cc1ccc(OC)cc1", "label": "2"}
      ],
      "steps": [
        {"substrates": ["ni0", "arbr"], "products": ["ni2"], "above": ["oxidative addition"]},
        {"substrates": ["ni2"], "products": ["ni3"], "above": ["radical capture"], "enter_text": ["R•"]},
        {"substrates": ["ni3"], "products": ["ni0", "prod"], "above": ["reductive elim."]}
      ]
    }
  ],
  "bridges": [
    {"from_cycle": 0, "to_cycle": 1, "y_fraction": 0.36, "label": "R• transfer", "color": "#2E7D32", "pill": true},
    {"from_cycle": 0, "to_cycle": 1, "y_fraction": 0.64, "label": "SET (e-)", "color": "#1F4E9E", "arrow": "dashed"}
  ]
}
```

### Dual-cycle options

- `variant`: choose a journal drawing layout for the same chemistry:
  - `"tangent_badge"` (*Nature / MacMillan* style): compact rings with Cycle 2 auto-set to `"ccw"` and kissing across a solid bold center badge (e.g., `#1A1A1A` `SET`).
  - `"bridge_corridor"` (*JACS / Chem. Sci.* style): compact rings linked by horizontal transfer/redox bridge arrows with pastel pills.
  - `"stacked_vertical"` (*Angew. / single-column* style): Cycle 1 stacked above Cycle 2 with vertical transfer arrow/badge between them.
- `cycles`: `[left_cycle_brief, right_cycle_brief]`, each inheriting top-level `style`, `charges`, and `label_face` (and supporting per-cycle `direction: "cw"|"ccw"`, `start_angle`, `compact`, and formula-text catalyst nodes).
- `coupling`: `"bridge"` (default) or `"tangent"` (tight contact zone; set automatically by `variant: "tangent_badge"`).
- `bridges`: list of central coupling transfers or tangent badges:
  - `from_cycle` (`0` or `1`, default `0`) and `to_cycle` (`0` or `1`, default `1`).
  - `y_fraction` (`0.1`–`0.9`; auto-spaced vertically when omitted).
  - `label` (auto-formatted for `hv -> hν`, `e- -> e⁻`, subscripts/superscripts) and optional `sublabel` below the arrow/badge.
  - `arrow`: `"solid"` (default in `"bridge"`), `"dashed"`, `"reversible"`, or `"none"` (default for pill badges in `"tangent"` coupling).
  - `color`: `#RRGGBB` hex accent colour.
  - `pill` & `pill_style`: `pill: true` or `"#RRGGBB"` fill colour; `pill_style: "pastel"` (default soft tint + coloured text) or `"solid"` (dark/accent fill with bold white text, e.g. `#1A1A1A` `SET` badge).
- `bridge_gap`: optional override in pt (auto-widened from the widest bridge label by default).
- `title` and `legend`: centered figure title above both cycles and optional legend lines below.
- `kind: "dual_cycle"` can also be embedded directly inside a multi-panel figure (`kind: "panels"`, see [draw-panels-and-toc.md](draw-panels-and-toc.md)).

## Compact DSL (`render_scheme`)

A quick single catalytic cycle can also be written in `compact_text` via `render_scheme`:

```text
@layout catalytic-cycle
Cat: {[Pd]} "Pd(0)"
Int1: {c1ccccc1[Pd]Br} "Ar-Pd-Br"
Int2: {c1ccccc1[Pd]c2ccccc2} "Ar-Pd-Ar'"
Cat -->|a| Int1
  above: "ArBr, oxidative addition"
Int1 -->|b| Int2
  above: "Ar'B(OH)2, base"
Int2 -->|c| Cat
  above: "reductive elimination"
  run[1]: 85%
```
