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

### Publication rules for catalytic cycles

Apply these four deterministic rules when authoring any single or dual catalytic cycle:

1. **Core-scaffold-centered horizontal orientation & upright rings**:
   - *Fused bicyclic/polycyclic cores* (e.g., indane 6+5, naphthalene 6+6, indole 6+5): align the two fused ring centroids strictly horizontal (`0.0°` tilt) with the aromatic/larger ring on the left, the fused partner ring directly to its right, the shared C–C fusion bond vertical, and achiral exocyclic substituents positioned upward on the top-right.
   - *Single 6-membered aromatic rings*: snap ring edges upright onto the ACS `30°/90°/150°` grid (`0°` tilt, vertical left/right C–C bonds).
   - *Conserved scaffold, pendant chains & acyclic side reagents*: lock the conserved aryl/fused core on the left from substrate through intermediates to product via `orientation_ref` (catalytic cycles default to the largest organic leaving product; rigid 180° rotation preserves stereochemistry), keep unbranched achiral acyclic pendant chains on upright rings in an alternating horizontal `±30°` trans-zigzag rather than drooping vertically, and keep acyclic carbonyl/amide side reagents with `C=O` strictly vertical (`±90°`, oxygen up) and a horizontal backbone with `anchor_atom` facing the cycle arc (removing any residual tilt inherited from 5-membered-ring MCS alignment). Never leave tilted aromatic/fused rings or flip the scaffold mid-cycle.
2. **G¹-tangent compact side-arrow merge-in, peel-out & paired-conversion geometry**:
   - *Single entering reagent*: approach with a compact **headless** `G¹`-tangent circular arc (`0°` tangent kink at the cycle join, tucked into the adjacent pocket via per-atom/label sub-box placement) starting cleanly off `anchor_atom` (cleared past `OH`/`NH`/`Br` and any `radical_lobe` tip reach).
   - *Single leaving product*: peel off with a compact **full-headed** `G¹`-tangent circular arc (`0°` tangent kink at the cycle join) ending cleanly clear of heteroatom labels, p-orbital lobes, and the product's own compound number.
   - *Paired 1-in + 1-out conversion on one step* (e.g., photoredox decarboxylation `2 -> C` across `SET`): draw **one continuous full-headed curved arrow** passing dead-center through the cycle-arc midpoint (behind any rotated `on_arc` badge, with obtuse inscribed angle `>= 108°` keeping `AngularSize <= 150°` and keeping the outgoing leg clear of the downstream cycle arc) from the entering reagent to the leaving product, with expelled small-molecule byproducts (`leave_text`, e.g., `−H⁺`, `−CO₂`) nestled inside the concave crook of the curve (checked against polyline segments rather than a solid outer box) rather than adding a third stub arrow.
   - *Snug compound numbering*: center compound codes tightly beneath each structure's lowest structural core band (accounting for bottom heteroatoms and ChemDraw's vertically stacked `NH` labels) so labels hug their structures without overlapping bonds or arrowheads.
3. **Ring density, tangent coupling & sleek rotated step badges**:
   - Use `node_angles` (degrees CW from 12 o'clock, e.g. `[0, 180, 265]` for a 3-node photoredox ring and `[320, 220, 165, 95, 25]` CCW for a 5-node metal ring) so coupled redox arcs face each other symmetrically and kiss with zero gap behind a tight, crisp solid micro-rounded center `SET` badge (`variant: "tangent_badge"`, `pill_style: "solid"`).
   - Keep both rings compact and closely matched in radius (~0.85–1.0x) with per-atom arc clipping and slight outward rim placement for bulky organometallic intermediates, eliminating wasted interior whitespace.
   - Set `steps[].pill.on_arc: true` for in-line step badges (`SET`): the engine automatically draws a tight micro-rounded solid badge with pixel-centered bold white text rotated along the underlying arc's tangent.
4. **Atom color-tracking (`atom_dots`) & metal color coding**:
   - Add `atom_dots` **only** when tracing bond-forming carbons across cyclizations, difunctionalizations, cascades, or rearrangements (omit them for trivial single-bond couplings).
   - Assign one distinct colorblind-safe hue per tracked carbon (typically 2–3 hues, e.g., `#FF8C00`, `#0088FF`, `#B5179E`) and preserve that exact color on that exact atom from starting material through every intermediate to product, except where a `radical_lobe` already occupies the carbon vertex.
   - Assign one consistent catalyst color per cycle across both formula nodes (`Ir^{II}` / `Ni^{0}L_{n}`) and custom horizontal `atom_labels` (`Ni^{II}L_{n}` / `Ni^{III}L_{n}`).

### Publication workflow (skeleton first, accents second)

Build complex catalytic cycles in three passes:

1. **Chemical narrative & scaffold plan**: list ring intermediates with `node_angles`, conserved scaffold (`orientation_ref`), side species with `anchor_atom`, reversible steps (`"arrow": "reversible"`), and expelled byproducts (`leave_text`).
2. **Zero-warning skeleton**: draw with `connector_style: "curved"`, `compact: true`, and `variant: "tangent_badge" | "bridge_corridor" | "stacked_vertical"`, confirming the `check` report has zero errors and zero `arrows_collide` / `text_size` / `arc_angle_range` / `text_over_ink` warnings.
3. **Publication accents & zoomed visual audit**: layer `atom_dots`, horizontal `atom_labels` (auto-rotating colliding ligands like `Br` or acyl/amide arms cleanly clear of metal labels), `radical_lobe`, `steps[].pill` (`on_arc: true`), and `label_face: "bold"`; render natively via ChemDraw and inspect both the full 300 dpi PNG and 2× zoomed crops around dense junctions (rotated `SET` badges, p-orbital lobes, stacked `NH` labels, and metal–ligand clusters). See [arrow & layout rules](arrow-and-layout-rules.md#7-catalytic-cycle-geometry--scaffold-rules) and [lessons](lessons.md#mechanism--catalytic-cycle) for verified ChemDraw geometry details.

### Single-cycle features

- **`connector_style: "curved"`**: tangential peel-in/peel-out curved arcs for entering substrates and leaving products; the ring solver clips arcs against per-atom/bond geometry (avoiding wasted whitespace on L-shaped intermediates) and checks connector curvature against all structures, labels, and neighboring arcs.
- **`node_angles`, `direction`, `start_angle` & `compact`**: `"direction": "cw"` (default) or `"ccw"` (counter-clockwise, ideal for the right ring of a coupled dual cycle so its redox step faces the left ring); `"node_angles": [deg0, deg1, ...]` sets explicit clock positions in degrees clockwise from 12 o'clock for each ring intermediate (ideal when a 3-node photoredox ring spans a 180° right semicircle to kiss a 5-node metal ring); `"start_angle"` shifts an evenly spaced ring clockwise from 12 o'clock; `"compact": true` tightens peripheral arcs to publication density.
- **`orientation_ref` & `anchor_atom`**: set `"orientation_ref": "<product_id>"` on a cycle brief to lock all MCS-matched substrates, intermediates, and products to one consistent scaffold orientation (with aromatic rings placed on the left via stereochemistry-preserving 180° rotation; catalytic cycles also default to the largest organic leaving product when omitted). Set `"anchor_atom": idx` on entering/leaving side species (auto-defaulted for single-atom radicals) so the molecule orients on the ACS 60° grid with its reacting atom facing the cycle arc and its connector clipped cleanly outside `OH`/`NH`/`Br` label boxes.
- **Formula-text catalyst nodes**: any cycle species may use `"text": "Ir^{III*}"` / `"Ni^{0}L_{n}"` (with optional `"color": "#0072B2"` and `"label": "A"`) instead of `"smiles"` to draw crisp colored bold oxidation-state formulas directly on the cycle ring (automatically formatting `^{...}` superscripts and `_{...}` subscripts; compound codes under text nodes honor `label_face: "bold"`).
- **Publication accents (layer after verifying the skeleton)**:
  - `atom_dots`: `[{"atom": idx, "color": "#FF8C00", "radius"?: 2.8}]` on any species places crisp foreground color tracking dots directly on reacting carbon vertices across substrates, intermediates, and products.
  - `atom_labels`: `{"10": {"text": "Ni^{II}L_{n}", "color": "#D55E00", "bold": true}}` replaces a drawn metal atom's display text with strictly horizontal formatted oxidation-state/ligand markup (`LabelAlignment="Left"|"Right"`) while preserving its native `Element` for RDKit readback and rotating any colliding degree-1 terminal ligand (e.g., `Br`) to a clear bond angle.
  - `radical_lobe`: `{"atom": idx, "size"?: 8.6, "color"?: "#000000"}` draws a native two-lobe p-orbital (hollow lobe with single-electron dot + solid shaded lobe) directly on a carbon radical center while suppressing redundant `CH2•` auto-text and preserving `Radical="Doublet"` for RDKit readback.
  - `steps[].pill`: `{"fill": "#1A1A1A", "text_color": "#FFFFFF", "target": "above", "min_width": 26, "on_arc": true}` puts a compact solid or pastel badge behind a single cycle step's label (`"on_arc": true` seats the badge directly on top of the arc midpoint so entering/leaving connectors flow cleanly into and out of it).
- **Typography & `cycle_center_text`**: `cycle_center_text: ["line 1", "line 2"]` renders in bold italic (`face="3"`) centered inside the ring; `hν` renders as italic Arial `h` + Symbol Greek `ν`; raw Unicode sub/superscripts (`⁺`, `⁻`, `₂`) convert automatically into native CDXML `face` runs, and all compound numbers sit uniformly below their structures.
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
