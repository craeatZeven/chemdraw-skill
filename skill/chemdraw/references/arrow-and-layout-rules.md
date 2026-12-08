# Arrow, Mark and Layout Rules

Consolidated native-object and publication-layout standards distilled from textbook mechanisms and journal figure parity checks.

## 1. Four arrow classes (never mix)

| Class | Native CDXML object | Meaning |
| --- | --- | --- |
| Electron-pushing (2e-) | `<arrow>` with `AngularSize`, `Center3D`, `ArrowheadHead="Full"` (or single-segment 12-number `<curve CurveType="8">` only for S-curves) | Pair of electrons moving from electron source to electron sink |
| Single-electron fishhook (1e-) | `<arrow>` with `AngularSize`, `Center3D`, `ArrowheadHead="HalfLeft"` (`HeadSize="600"`) (or `<curve CurveType="32">` for S-curves) | Single electron moving (radical mechanisms) |
| Reaction step arrow | Straight `<arrow>` (`Head3D`/`Tail3D`, no `Center3D`), `LineWidth="0.6"`, length ≥ 60 pt | Reactants -> products (reagents/catalysts above; solvent/temp/time below; yield under product) |
| Resonance / equilibrium | Double-headed `<arrow>` (`↔`) or paired half-headed `<arrow>` (`⇌`, equal shaft lengths) | Resonance forms or reversible equilibrium |

Never use a curved electron-pushing arrow as a reaction step arrow, and never draw multi-anchor polylines as curved arrows.

## 2. Electron-pushing chemistry rules

1. **Source to sink only**: tail on an electron source (lone pair, pi bond, polarized/strained sigma bond, radical); head on an electron sink (empty orbital, acidic H, electrophilic carbon, weak single bond). Never start a tail at a positive charge.
2. **Account for every move**: each arrow must create one new bond or one new lone pair; preserve net formal charge and obey the octet rule (no pentavalent carbon).
3. **Do not collapse multi-step mechanisms**: if one structure carries more than four curved arrows, split into discrete steps.

## 3. Native curved-arrow geometry (checkable)

- **Native editable object first**: prefer ChemDraw's native arc `<arrow>` (`AngularSize`, `Center3D`, `MajorAxisEnd3D`, `MinorAxisEnd3D`) so endpoints and curvature remain directly draggable in ChemDraw. Reserve single-segment 12-number `<curve>` (`CurveType="8"` or `"32"`) for non-circular S-curves.
- **Arc sweep**: target **90°–150°**; arcs below 45° read as straight lines, and arcs above 180° loop back on themselves (`cdx.py check` flags `AngularSize > 180°` as an error).
- **Outward bulge rule**: the convex side of every arc must bulge **outward away from the structure** into open space, never inward across bonds or atom labels. Quick test: draw the chord between tail and head — the arc must lie on the side facing away from the molecular center.
- **Clearances**:
  - Arc body to any bond, atom label, or charge symbol: **>= 2 pt** (~8 px at 300 dpi).
  - Tail to donor atom/bond midpoint and head to acceptor atom/bond midpoint: **<= 6 pt** (no dangling arrows), with the arrowhead tip resting **1.5–4 pt** outside the target atom symbol (never inside text).
  - Curved arrows must not cross each other or span unrelated structures.

### Multiple-bond (double/triple) × curved-arrow interaction specification

ChemDraw draws every multiple bond as two (or three) parallel strokes spaced by `d = 0.18 × bond_len` (ACS 1996 `BondSpacing`), positioned by `DoublePosition` (`Center`: `±d/2`; `Left`/`Right` or ring interior: `0` and `±d`; triple bond: `-d, 0, +d`). Route and check every curved arrow against the **rendered outer strokes**, never just the mathematical centerline:

1. **Multiple bond as electron donor (`C=C → E⁺`, conjugated shift)**: offset the arrow tail along the **bond's own normal** (never the chord normal) to **outer stroke + 2.2 pt** (leaving a visible air gap above/outside the pi stroke) on the side facing the acceptor, and depart at **>= 35°** off the bond axis so the arrow lifts cleanly rather than skimming flat along the double bond. Never start inside the gap between two parallel strokes or cross the second pi stroke.
2. **Bond as electron acceptor (new pi bond formation, `O: → C–O`, `C=C → C–C`)**: land the arrowhead along the target bond's own normal at **outer stroke + 2.2 pt** (for multiple bonds, `+ 1.6 pt` for single bonds), arriving approximately perpendicular to the bond midpoint (`cos >= 0.65`, `>= 35°` off the bond axis) rather than sliding parallel along it.
3. **Multiple-bond cleavage to a heteroatom (`C=O → O`, `C=N → N`)**: start the short-hook arc strictly outside the outer parallel stroke on the hook side with a clean air gap (**outer stroke + 2.0 pt**), with a full hook sweep (`120°–145°`) whose tip curves visibly inward toward the heteroatom label (`cos >= 0.55`). When the same `C=X` bond simultaneously undergoes nucleophilic attack (`Nu⁻ → C=O`), place the attack arrow and the `C=X → X` cleavage hook on **opposite sides** of the `C=X` axis.
4. **Nucleophilic attack on an `sp²` carbon (`Nu⁻ → C=O`, `Nu⁻ → C=C`, Bürgi–Dunitz angle)**: treat **all parallel strokes** of the double/triple bond as hard obstacles (`>= 2.2 pt` clearance from both arrowhead and body); approach the `sp²` carbon vertex (`3.0–4.5 pt` standoff) through the open single-bond sector away from the double bond.
5. **Conjugated ring relays (e.g., phenonium / aromatic resonance cascades)**: recognize ring-interior double-bond strokes and keep sequential ring arrows cleanly aligned on one consistent side (exterior by default when unobstructed, `>= 3.0 pt` clearance between consecutive arrows), never crisscrossing in and out of the ring. For partial double bonds (`Order="2" Display2="Dash"` or dashed curves), keep circled formal charges clear of the dashed stroke as well.

## 4. Native marks, brackets and spin arrows

- **Radicals**: pair `<n Radical="Doublet">` (`Singlet`/`Triplet`) with native `<graphic GraphicType="Symbol" SymbolType="Electron">` — `<n Radical="Doublet">` alone sets chemistry semantics without drawing a visible dot in native ChemDraw. Prefer placement directly above the atom when unobstructed (avoiding C-H bonds); never use Unicode text bullets or tiny `<graphic GraphicType="Oval">`.
- **Lone pairs & charges**: use native `<graphic GraphicType="Symbol">` (`LonePair`, `CirclePlus`, `CircleMinus`), never bold colon text (`:`) or decorative ovals. Keep `>= radius + 0.6` pt to bonds, `>= radius + 1.5` pt to captions, and zero mark-to-mark overlap.
- **Vertical brackets**: `<graphic GraphicType="Bracket">` must have equal `x` coordinates in `BoundingBox` (`y2 -> y1` opens right `[`, `y1 -> y2` opens left `]`), otherwise ChemDraw renders slanted vertical bars.
- **Energy-level spin arrows (up/down)**: stand **2 pt above** the level line (never crossing the bar), 11 pt tall, 9.6 pt center-to-center spacing, using `ArrowheadHead="Full"` and `ArrowheadType="Solid"` (never `HalfLeft`, which denotes 1e- transfer).

## 5. Journal layout and aesthetic pairing

- **Consistent core orientation**: align every product in a reaction scheme or substrate-scope table to the same core orientation as the general reaction header (never mirror-flip products randomly).
- **Clean functional-group abbreviations**: use `GenericNickname` abbreviations (`Me`, `OMe`, `CF3`, `Boc`, `NO2`, `CO2Me`, `C10H21`) with right-side label reversal (`H21C10`, `MeO2C`) rather than sprawling expanded skeletons.
- **Condition & yield typography**: reagents/catalysts above the arrow, solvent/temperature/time below the arrow, yields under the product number; keep at least ~25 pt clearance between molecule boxes and condition text.
- **Native 300 dpi verification**: accept a figure only on the native ChemDraw 300 dpi PNG rendered from the delivered CDXML, and inspect the PNG (plus 2× per-species zooms for multi-step mechanisms) for clipped labels, misplaced arrow tips, and mark collisions. For multi-step mechanisms, follow the staged pose-first workflow (`main pathway poses` → `layout & scale` → `hover reagents & charges` → `curved arrows`) in [draw-mechanism.md](draw-mechanism.md#standard-5-stage-iterative-mechanism-workflow) rather than forcing curved arrows around unposed structures.

## 5. Aromatic Variable R-Groups & Journal Scope Conventions

- **Use native `VariableAttachment` for floating aromatic R-groups**: when an aromatic ring carries a variable-position substituent (`R¹`, `R²`, etc. across ortho/meta/para positions in a general reaction or scope header), emit `<n NodeType="VariableAttachment" Attachments="..."/>` inside the ring bonded to a visible `<n NodeType="GenericNickname" GenericNickname="R1">` outside the ring edge. ChemDraw renders the crossing bond with an automatic gap break across the ring double bond, keeps the R-group attached when dragged, and round-trips through CDX cleanly without fake overlay lines or white mask rectangles.
- **Automatic default in scope headers**: substrate-scope headers containing numbered aromatic R-groups (`[*:1]`, `[*:2]`) automatically draw native `VariableAttachment` crossing bonds by default; pass `"rmark_in_ring": false` only when a substituent is strictly fixed at one ring carbon.
- **Align core orientation across header and grid**: pass `"depiction_rotation": 180` (or per-reagent `"rotation"` in header items) so the common core faces the same left-to-right reading direction as the published journal scheme, and use `"abbreviate"` (`Me`, `OMe`, `CF3`, `NO2`, `Boc`, `Ts`) so standard substituents never expand into bulky explicit trees.
- **Custom schemes via `acs_builder.py`**: pass `variable_attachments=[{"label": "R¹", "ring_index": 0, "side": "left", "color": "#DC3220"}]` to `Fig.mol(...)` to emit the same native `VariableAttachment` object directly inside custom ACS 1996 figures.

## 6. Complex Mechanism Primitives (Resonance Bonds, Generic Rings, Off-Arrows & Newman TS)

- **Delocalized / resonance partial double bonds**: emit `Order="2" Display2="Dash"` (via `bond_orders={idx: "1.5"}` in `acs_builder.py`) so ChemDraw renders a native solid-plus-dashed partial double bond cleanly and RDKit readback remains valid.
- **Unspecified fused rings & π-coordination**: use a native dashed open Bezier ring arc (`LineType="Dashed" CurveType="2"`) via `Fig.generic_ring(...)` for generic fused rings (`X`/`Y` substrates), and a native dashed line from the multiple-bond midpoint to the metal label via `Fig.pi_coord(...)` for alkyne/alkene π-activation (never float `[Au]`/`[Pd]` disconnected from the multiple bond).
- **Curved leaving/entering off-arrows & forked equilibria**: draw leaving groups such as `[Au]`, `N₂`, or `[Rh]` with a native editable arc arrow branching off the main reaction arrow (`Fig.branch_arrow(...)`) rather than plain minus-text, and use `Fig.bifurcated_eq_arrow(...)` for Y-forked stereochemical equilibria.
- **Newman transition states & steric clashes**: draw Newman projections with `Fig.newman(...)` (remember canvas `y` points down: `270°` = up, `90°` = down, `150°` = down-left, `30°` = down-right) and mark crowding interactions with opposing red arcs (`Fig.steric_clash(...)`).

## 7. Catalytic-Cycle Geometry & Scaffold Rules

1. **Core-scaffold horizontal locking**: align fused bicyclic/polycyclic cores so the two fused ring centroids are strictly `0.0°` horizontal (aromatic/larger ring on the left, partner ring directly right, shared fusion bond vertical); snap single 6-membered aromatic rings onto the upright `30°/90°/150°` Kekule grid; straighten unbranched achiral acyclic pendant chains on upright rings into alternating horizontal `±30°` trans-zigzags whenever clear (`≥ 1.15` bond lengths); keep acyclic carbonyl/amide side reagents with vertical `C=O` (`±90°`, oxygen up) and horizontal backbone.
2. **`G¹`-tangent compact side connectors**: entering (headless) and leaving (full-headed) catalytic-cycle side arrows use the exact `G¹`-tangent circular arc (`center = P_join + R·N_out`, `R = (u² + v²) / (2v)`) for `0°` tangent kink at the cycle join, placed via per-atom/label sub-boxes so L-shaped species tuck into adjacent pockets with short arcs (`~20–45 pt`) that never cross their own or neighboring compound labels.
3. **Paired tangent kiss arcs & byproduct crooks**: a 1-in + 1-out conversion across a cycle arc (`2 → [SET] → C`) is drawn as one continuous full-headed curved arrow whose endpoints form an obtuse angle (`≥ 108°`) at the cycle midpoint so the 3-point circumcircle passes dead-center (`0.0 pt`) behind the rotated `SET` badge with `AngularSize ≤ 150°`; expelled small-molecule captions (`leave_text`) are placed against the polyline segments rather than a solid bounding box so they sit snugly inside the concave crook.
4. **Radical-lobe & stacked-`NH` clearances**: reserve the full p-orbital tip reach (`±9.8 pt`) in connector clipping so arrowheads stop cleanly outside shaded radical lobes, and center compound codes tightly beneath each structure's lowest structural core band with automatic extra clearance under bottom heteroatoms and ChemDraw's vertically stacked `NH`.
