# Mechanisms, Conformers & Electrochemistry (`kind: "mechanism"`)

Load this module only when drawing curved-arrow mechanisms, stereochemical conformer/transition-state models, or electrochemical / electrophotochemical cell diagrams via `cdx.py draw brief.json out.cdxml --render` (`draw_figure`). For plain reaction schemes, see [scheme-drawing.md](scheme-drawing.md); for catalytic cycles, see [draw-catalytic-cycles.md](draw-catalytic-cycles.md).

`"kind": "mechanism"` draws the structures of a mechanism and one native ChemDraw arc arrow (`<arrow AngularSize=... Center3D=...>`) for every electron move you list. You decide which electrons move; the tool places the structures, routes each arrow from drawn coordinates, and checks the result. A step without `moves` is refused except for projection/conformer steps, TS-bracket steps, reversible/resonance arrows, `above_arc`/`side_arc`/`cross_eq` steps, or `electrochemical_cell` steps.

## Standard 5-stage iterative mechanism workflow

Build complex multi-step mechanisms in five short inspectable stages, fixing geometry at its root stage rather than forcing contorted curved arrows:

1. **Stage 1 — Ground chemistry, abbreviations, and stereochemistry**: verify canonical SMILES and CIP `(R)/(S)` stereochemistry across every step; contract non-focus rings (`PhCO`, `PMP`, `Ph`, `OTs`, `Ts`) so the reactive core sits at the visual center; expand only reactive-center hydrogens via per-species `explicit_hydrogens: [atom_idx, ...]`. Gate: `readback.status == "matched"`, `fragment_roundtrip == "preserved"`, and zero unintended spectator stereocenter inversions in `warnings`.
2. **Stage 2 — Pose the main pathway first (`draw_moves: false`, no hover reagents)**: lock the reaction bond horizontal across consecutive intermediates (`orientation: {"bond": [i, j], "angle": 0}` + `align_to`), use exact 180° single-bond dihedral rotation (`rotate_bonds: [[i, j], ...]`, mathematically CIP-preserving) so *syn*-addition and *anti*-periplanar migration conformations match the chemical narrative, and elongate crowded acyclic reaction cores with `stretch_bonds: [{"atoms": [i, j], "scale": 1.35}]`. Gate: render the main-pathway draft and verify every species has a wide-open steric sector on its upcoming attack/leaving face before adding reagents or curved arrows.
3. **Stage 3 — Lock route layout and visual scale (`draw_moves: false`)**: arrange the route (`wrap: "serpentine"` or `"direction": "down"`), straight reaction arrows, `cross_eq`/`above_arc`/`side_arc`, conditions, captions, and unified labels. Set journal-proportioned `bond_scale` (`1.15–1.28`) and monochrome or restrained accent ink.
4. **Stage 4 — Place participating reagents, charges, and lone pairs (`draw_moves: false`)**: park attacking co-reagents on the open mechanistic face using `hover_substrates: [{"id": "ots", "side": "top"|"top-right"|..., "dist": 2.8}]`, enable `"charges": "circled"`, and attach native ChemDraw lone-pair dots (`lone_pairs: [atom_idx]` or brief-level `lone_pairs: true`). Gate: confirm every attack corridor from donor to target is unobstructed and no `⊕`/`⊖` sits inside an attack path.
5. **Stage 5 — Draw curved arrows and inspect 2× per-species zooms (`draw_moves: true`)**: set crisp `arrow_head_scale` (`1.0–1.15` for 2e⁻; `1.3–1.65` for 1e⁻ fishhooks on dense schemes), render natively, and inspect 2× zoomed crops of each active intermediate. If any curved arrow crowds a bond, label, or charge, fix the pose in Stage 2 (`rotate_bonds` / `orientation`) or hover face in Stage 4 (`hover_substrates[].side`).

## Minimal example

```json
{
  "kind": "mechanism",
  "species": [
    {"id": "ald", "smiles": "CC=O", "label": "1"},
    {"id": "hyd", "smiles": "[OH-]"},
    {"id": "alk", "smiles": "CC([O-])O", "label": "2"}
  ],
  "steps": [
    {"substrates": ["ald", "hyd"], "products": ["alk"], "above": ["H2O"],
     "moves": [
       {"from": {"species": "hyd", "atom": 0}, "to": {"species": "ald", "atom": 1}},
       {"from": {"species": "ald", "bond": [1, 2]}, "to": {"species": "ald", "atom": 2}}
     ]}
  ]
}
```

## Curved arrows (`moves`) and step routing

- **Move endpoints**: `from` / `to` targets an `atom` index (0-based in SMILES order, hydrogens not counted; set `show_atom_numbers: true` on a draft to inspect indices) or a `bond` `[i, j]` on a step's substrate or `cross_eq.to_species`.
- **Arrow options**:
  - `electrons`: `2` (full head, default) or `1` (half-headed fishhook at 0.6× full size).
  - `color`: hex colour (`"#2E7D32"`, `"#C62828"`) overriding house colour.
  - `side`: optional `"auto"` (default), `"outside"`, or `"inside"` to bias intramolecular arcs away from or toward the molecule centre.
  - `bulge`: optional `0.2`–`2.5` arc-height multiplier; `head_scale`: optional `0.4`–`2.0` per-arrow head scale. When neither `head_scale` nor top-level `arrow_head_scale` is set, short arcs under 18 pt automatically scale their arrowhead down (`0.66`–`1.0`) for clean ring/TS readability.
- **Collision & layout controls**: arrows are routed in order, keeping two heads 6 pt apart, two bodies 3 pt apart, and avoiding bonds, partial-double `pi_rail`s, labels, and circled charges. Top-level `"bond_scale"` (`0.6–2.0`), `"arrow_head_scale"` (`0.4–1.8`), `"lone_pairs": true|false`, `"draw_moves": true|false`, `"charges": "circled"|"superscript"`, and `"stereo_style": "minimal" | "perspective"` (default `"minimal"` single wedge per stereocenter; `"perspective"` for side-on dual wedge+hash pairs verified by RDKit CIP readback; also accepted per species) control global mechanism styling.
- **Step layout & auxiliary arcs**:
  - Default `"wrap": "repeat"` repeats turning intermediates; `"wrap": "serpentine"` turns via a downward arrow without repeating; `"direction": "down"` drops a competing branch beneath an already-drawn species.
  - `"hover_substrates"`: `["ots"]` or `[{"id": "ots", "side": "top"|"top-right"|"top-left"|"bottom"|"bottom-right"|"bottom-left"|"left"|"right", "dist": 2.8}]` parks secondary reagents beside the attacked site without `+`.
  - `"above_arc": {"from": "B:", "to": "BH+ + I-"}` draws a co-reagent arc over a horizontal step arrow; `"side_arc": {"text": "1/2 I2", "kind": "out"|"in", "side": "left"|"right"}` branches off a vertical arrow; `"cross_eq": {"from": "PhI(OH)OTs", "to": "[PhI(OH)]+ -OTs"}` (or structural `"from_species"` / `"to_species"`) draws an orthogonal `⇌` pre-equilibrium across the step arrow.
  - Step `arrow`: `"solid"`, `"reversible"`, or `"resonance"`.
- **Species decorations**: accepts `color`, `atom_colors`, `bond_colors` (with optional `"bold": true`), `abbreviate` (hidden atoms ignored during arrow routing), `align_to`, `orientation` (`flip_horizontal`, `flip_vertical`, `rotate_90`/`180`/`270`, `{"bond": [i, j], "angle": deg}`, `{"rotate": deg}`, or a 1–3 step list), `explicit_hydrogens`, `rotate_bonds`, `stretch_bonds`, `lone_pairs`, `caption`, `box`, `ts_bracket`, `dashed_bonds`, `atom_badges`, `ring_fills`, `atom_halos`, `overlays`, `generic_rings`, `clashes` (`[{"between": [1, 10], "color"?: "#FF0000"}]`), `panel_label`, `label_face: "bold"`, and `condition_pill` / per-step `pill`.
- **Radicals & charges**: open-shell radicals (`Radical="Doublet"`) automatically attach native `SymbolType="Electron"` dots; circled `⊕`/`⊖` clear bonds, labels, dashed partial bonds, and curved arrows by ≥ 3 pt.

## Conformer & transition-state templates

`species[].conformer` supports nine deterministic projections:

| Template | Key options | Notes |
| --- | --- | --- |
| `chair` / `boat` | `flip`, `substituents: {1..6: {ax?, eq?}}` | Flagpole/bowsprit on `boat`; supports curved `moves` |
| `zimmerman_traxler` | `metal` (default `"Li"`), `ring_atoms`, `forming_bonds`, `breaking_bonds`, `partial_bonds`, `substituents`, `flip`, `bond_length` (default 26 pt) | Open 6-membered chair TS (`-73° / ±10°`), inward `DoublePosition` on all partial-double `Display2="Dash"` bonds, supports `ts_bracket` and curved `moves` |
| `newman` | `front` (3), `rear` (3), `conformation` (`staggered`/`eclipsed`), `dihedral_offset`, `attach: {"smiles": "...[*]..."}`, `charges: {"rear": [...]}` | 1.4× spoke length; no numbered `moves` (use `clashes` with `"front:0"`..`"rear:2"`, `"attach:<n>"`) |
| `haworth` | `anomer`, `substituents: {pos: {up?, down?}}` | Pyranose ring; supports curved `moves` |
| `fischer` | `centers`, `top`, `bottom` | Cross projection; supports curved `moves` |
| `norbornane`, `bicyclo_222`, `adamantane` | `substituents: {pos: ...}` | 3D perspective bridged cages with exact `CrossingBonds` |

Substituents accept a string or `{"label": "Br", "display": "Bold"|"WedgeBegin"|"WedgeEnd"|"WedgedHashBegin"|"WedgedHashEnd"}`. Conformer steps skip atom-balance checking.

## Electrochemical & electrophotochemical cells (`electrochemical_cell`)

Wrap a mechanism in a native ChemDraw electrochemical cell:

```json
{
  "electrochemical_cell": {
    "source_label": "I = 10 mA (C+ | Pt-)",
    "electron_flow": true,
    "divided": {"label": "membrane", "style": "dashed"},
    "anode": {
      "label": "anode", "color": "#1F4E9E", "full_height": true,
      "events": [
        {"from": "ArOMe", "to": "[ArOMe]+ (-e-)", "y_frac": 0.28},
        {"from": "Int1", "to": "Int2+ (-e-)", "y_frac": 0.72}
      ]
    },
    "cathode": {
      "label": "cathode", "color": "#B83A2D", "full_height": true,
      "events": [{"from": "2 MeOH + 2e-", "to": "2 MeO- + H2", "y_frac": 0.50}]
    },
    "legend": {"text": "n-Bu4NPF6, MeCN", "fill": "#E8F4FA", "color": "#1F4E9E"}
  }
}
```

- Shaded anode/cathode bars automatically clear species by dynamic horizontal padding; the top DC wire carries `source_label` and `e⁻` flow indicator (`electron_flow: true`).
- `divided` places a dashed or double membrane line automatically in an open inter-fragment corridor (behind condition pills so solid pills mask it cleanly).
- `hv` normalizes to `hν` and `e-` renders with a superscript minus (`e⁻`); top-level `"condition_pill"` and per-step `"pill"` are clamped clear of reaction arrows.

## Report checks

Inspect `moves[].checks` (flags 2e⁻ arrows leaving an atom without a lone pair or negative charge, or 1e⁻ arrows from an impossible source), `arrows.crossings`, `readback`, and `warnings`. Always inspect the native 300 dpi PNG (and 2× zooms for dense multi-step mechanisms).
