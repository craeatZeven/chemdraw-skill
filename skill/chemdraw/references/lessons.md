# Lessons and fixes

Observed failures and the fix that worked. Read only the relevant row.

## Everyday drawing

| Symptom | Fix |
| --- | --- |
| `No module named cdxml_toolkit.mcp_runtime`, or old toolkit behaviour | A script ran on the wrong interpreter. Start everything through `cdx.py` (it re-launches in the runtime); run other scripts as `cdx.py py SCRIPT`. |
| Re-rendered PNG did not change | The renderer refuses to overwrite. `cdx.py render` replaces a PNG it rendered before, and only after a successful render; a same-named PNG it did not write is refused (render to `--out-dir NEW_DIR`, or pass `--replace` when the user wants it replaced). Other routes must use a new name. |
| Chinese text shows as boxes | The run needs a CJK font entry (SimSun, font 5). `acs_builder` puts CJK characters in SimSun and keeps Latin text in Arial automatically. |
| Abbreviation reads "C10H21" on the wrong side of the bond, or digits not subscripted | Use a `GenericNickname` node with a reversed label (H21C10) when the bond leaves to the right; put digits in subscript runs. `acs_builder` does both. |
| Ylide or resonance form "corrected" by RDKit | Write the nodes explicitly (`coords`/`label_text`, or raw fragment XML) instead of going through SMILES. |
| Condition text collides with a molecule | Leave about 25 pt between the molecule box and the text; long abbreviations widen the box. |
| Figures look inconsistent in a Word document | Insert every 300 dpi PNG at native size (px / 300 × 2.54 cm) so bond length and font size match across figures. |
| A figure "looked fine" in the log but was wrong | Open every rendered PNG and look at it before reporting. |
| An SVG preview shows objects the native render does not | An SVG or other non-native preview draws objects ChemDraw drops (a curve with hand-computed points, an unknown attribute value). Accept a figure on the native `cdx.py render` PNG only. |
| A `<curve>` vanished from the native render | ChemDraw silently drops curves whose `CurvePoints` are not whole (handle, point, handle) triples. Let a tool write them (`curved_arrow` in `cdx.py build`, the diagram generators); `cdx.py check` reports malformed curves. |
| Edited a build spec, the figure did not change | Older `cdx.py build` refused to replace any existing output, so a stale file survived next to the error. It now rebuilds its own unchanged output in place and still refuses a hand-edited or foreign file (`--replace` to force). |
| A spec parameter seemed to do nothing | Compare PNG (or CDXML) hashes before and after the change, not the spec. Unknown keys are now an error naming the keys an object reads; older builds ignored a conformer `kind` and an orbital `angle` without a word. |
| Methane, methanal or bromomethane came out blank or as a bare bond end | A one- or two-atom molecule whose carbon has no label has no skeleton to draw. `acs_builder` labels such carbons (`carbon_labels`, default `auto`); in hand-written CDXML give the carbon a label (CH{sub:3}, H{sub:2}C). `cdx.py check` reports lone unlabelled carbons. |
| A molecule from SMILES has the right connectivity but a poor layout | SMILES fixes topology, not the 2D layout. For a textbook layout give `coords` (one point per heavy atom) or a conformer template. |
| `Invalid class string` when ChemDraw starts | Some installations register only `ChemDraw_x64.Application`. The toolkit tries both ProgIDs; set `CHEMDRAW_PROGID` to force one. |
| A diagram generator refused the spec | It found a contradiction (a transition state below its neighbours, a cycle that breaks Hess's law, electrons that do not add up). Fix the numbers; see [chemistry diagrams](diagrams.md). |
| The house-rule check passed but the figure is chemically wrong | `cdx.py check` sees settings, fonts, colours and references only. Ring sizes, electron counts and isomers need a person to look at the native render. |

| A mark (radical dot, charge, stereo symbol) sits on a bond or drifts in blank space | A decorative `<graphic GraphicType="Oval">` is not drawn by ChemDraw at all, a text glyph used as the mark (`·` in Arial renders as a tofu square) has no stable size, and `<n Radical="Doublet">` alone sets chemistry semantics without drawing a visible dot. Pair `<n Radical="Doublet">` with native `<graphic GraphicType="Symbol" SymbolType="Electron">`, and put lone pairs/charges on `GraphicType="Symbol"` (`LonePair`, `CirclePlus`, `CircleMinus`); keep >= `radius + 0.6` units to every bond and >= `radius + 1.5` to every caption, preferring directly above the atom because upper-right is often occupied by a C-H bond. |
| "Round-trip matched" but the native render is missing an element | Readback only proves the node exists in XML, not that ChemDraw draws it. Accept a figure only on the native render of the *delivered* CDXML, diffed against the delivered PNG; tag any patched raster (`render_source: patch`). |
| A 300 dpi PNG cannot be re-exported at print size | The image export path and the resolution setting are different controls: generic image export calls may stay at a fixed size while `Preferences.PNGResolution` + `Document.SaveAs("x.png")` honours 300/600. `SaveAs` also produces nothing, without error, for formats it does not support (`pdf`). |
| An electron-push arrow points the wrong way or lands in empty space | Check the geometry, not the label: head within 2 units of the intended atom or bond midpoint, tail at the electron source; a rotation arrow built from `<curve>` carries no arrowhead semantics. |

## Reconstruction

| Symptom | Fix |
| --- | --- |
| A C–N bridge shows as two segments and is taken for a dashed bond | It is occlusion: keep one single bond, remove `Display="Dash"`, set depth with `crossings`. Never add an intersection atom. |
| One crossing has a gap, the matching one does not | Give explicit front/back pairs to the figure composer; remove old hand-drawn cover lines. `Z` alone or a white overlay did not fix it. |
| DECIMER returns a parseable but wrong bridged structure | Check connectivity, carbonyls, N-ethyl, protecting-group abbreviations and charges before any styling. |
| MCS is null but the change lists are empty | Read the comparison status; an incomplete mapping is not "no change". |
| Native save adds bridgehead configurations | Compare the saved file with `cdx.py chemscript-info`; do not delete stereo or reverse wedges to make readers agree. |
| Native open fails with no output or `NoneType ... SaveAs` | The XML declaration said `utf8`; it must be `UTF-8`. |
| Time lost restyling | Settle structure and depth before typography; reuse unchanged crops. |

## Markush

| Symptom | Fix |
| --- | --- |
| Read-back of a Markush CDXML shows carbon for R groups, or loses the variable attachment | Readers turn generic labels into carbon and ignore `MultiAttachment`. Take chemistry from `markush.json` or the CXSMILES, not from the CDXML. |
| `m:` missing from CXSMILES | RDKit drops `m:` on write. Use `markush_compile`, which writes the CXSMILES itself. |
| NH label shows as "HN" or the H lands on the wrong side | Use an `N` atom with `h: 1`; the writer adds the H as its own caption on the side of the drawing. |
| Label flips to the other side of its bond | Set the label display (Left or Right) from the bond direction; the writer does this from the source layout. |
| `(R^C)_p` or `R^B` sits shifted from its bond end | ChemDraw centres the first character (Left) or the last (Right) on a near-horizontal single bond; `markush_compile` compensates for this. Steep bonds keep the stored position. |
| A bond drawn hugging a ring circle is lost | The detector reads it as part of the circle. Answer the review task with `missing_bonds` for the two marks. |
| A short double bond between two labels reads as single | Check `bond_orders` in review; short pairs near text are easy to miss. |

## Substrate scope & universal 2D rules

| Symptom | Fix |
| --- | --- |
| Scope table looks visually mismatched from a reference even though stereochemistry is right | Check the shared core's **varying-substituent exit direction** first. Set `"core_exit": "left" \| "right" \| "up" \| "down"` so the header product anchors a single pure-rotation core template for every band and unfolds elongated achiral substituents horizontally along that exit. |
| Individual bulky compounds flip, mirror, or tilt away from the shared core | Never rotate or mirror asymmetric locked core atoms during clash resolution. Keep `locked_atoms` protected (only reflection-symmetric pendant rings such as an ortho-substituted phenyl may flip 180° around their attaching bond), and evaluate rotatable-bond flips **after** gem-dialkyl splaying so printed label gaps (`Ph`/`Me`, `S`/`Me`) are measured on final positions. |
| Long drug-like derivatives bend 90° into vertical U-turns and inflate row height | Set `"core_exit"` so the engine straightens achiral downstream subtrees along acyclic single bonds while preserving exact bond lengths, angles, and stereochemistry; wide bands of 3 drug derivatives then pack onto one full-width equal-slot row automatically. |
| Wedges look heavy, stubby, or inconsistent with ACS journals | Prefer pure `"style": "acs1996"` (`14.4 / 10.0 / 0.6 / 2.0 / 2.5`) over ad-hoc stroke overrides; keep explicit axial `C–H` wedges at full `1.0 × bond_length`, and prefer exocyclic or short 5/6-ring heteroatom bonds (`C–O`, `C–N`) over large-ring edges on fused bridgeheads (always roundtrip-verified through `MolsFromCDXML`). |
| Bridged bicyclo[2.2.1] (norbornene) draws flat with messy internal bridgehead wedges | Use the perspective bicyclo[2.2.1] template with native `CrossingBonds` and clean `Geometry="Tetrahedral"` + `BondOrdering` + `AS` encoding so internal cage wedges vanish while `MolsFromCDXML` stereochemical readback stays 100% exact. |
| Methyl ester methoxy did not contract when `"OMe"` was listed | `"OMe"` is intentionally ether-only so `"CO2Me"` owns methyl esters. Use `"MeO"` when you want `MeO–C(=O)–` with the carbonyl drawn out, or `"CO2Me"` to contract the whole ester. |
| `R¹`/`R²` or `γ` renders with wrong weight or `??` in ChemDraw Arial | Set `"rgroup_label_style": "formula"` for native ChemDraw `face="96"` subscripts (`R₁`/`R₂`) instead of Unicode superscripts, and use standard Unicode Greek (`γ`, `U+03B3`) rather than Mathematical Bold (`𝛄`, `U+1D6FE`) which Arial lacks. |
| Decorative 3D R-group badges trigger `text_over_ink` lint warnings | Never stack two `<t>` text elements for drop-shadow text. Use native `<graphic GraphicType="Oval" OvalType="Circle Shaded" FillType="Shaded">` at `Z="1"` behind a single native `GenericNickname` `<n>` (`placeholder_style: "badge"`). |
| Multi-line scope captions look cramped or wrap the last word onto an orphan line | Always emit explicit `LineHeight` (`~1.38 × font_size`) on multi-line `<t>` elements and size caption wrap width to the cell's full usable width (`width - cap_pad`). |
| Native ChemDraw COM PNG export fails (`native_output_invalid`) on an ultra-tall multi-page CDXML | ChemDraw's raster export hits a pixel-height ceiling on multi-page vertical canvases (~3000+ pt tall). Split into per-panel CDXML chunks before rendering PNGs. |

## Mechanism & catalytic cycle

| Symptom | Fix |
| --- | --- |
| Dashed forming/breaking TS bond curve fails to open in ChemDraw (`NoneType ... SaveAs`) or renders invisibly | ChemDraw `<curve>` elements require `CurvePoints` as whole `(in-handle, anchor, out-handle)` triples (`6` floats per anchor; `12` floats for a straight segment) and `CurveType="2"` (dashed bit) alongside `LineType="Dashed"`. Use `species[].dashed_bonds` rather than hand-crafting `<curve>` tags. |
| Bold compound labels or species styling silently skip a molecule containing `N=N` or `C=C` | When an unspecified double-bond SMILES receives 2D E/Z geometry on layout, exact `semantic_key` differs from the unstereotyped source SMILES. Match exact `semantic_key` first and fall back to `isomericSmiles=False` matching. |
| Bare main-group metal SMILES (`[Al]`) fails readback (`[Al]` vs `[AlH3]`) | Main-group metals have non-zero default valence in RDKit, so unbonded `[Al]` picks up implicit hydrogens on round-trip; use a grounded oxidation/coordinated state (`[Al+]`, `[Al]Cl`, `[Al]O...`) and pair with `atom_badges` (`circle` or `rounded_box`) for clean journal metal badges. |
| A downward competing mechanism branch (`direction: "down"`) cuts across an intervening wrapped row | Insert the branch row immediately after its parent row (and keep main-chain `max_width` wide enough for the horizontal path) so vertical branch arrows stay clear of every other fragment. |
| Catalytic-cycle entering/leaving arrows look stiff as straight radial sticks, or cycle intermediates need curved electron pushing | Set `"connector_style": "curved"` for smooth tangent peel-in/peel-out arcs, attach `"moves": [...]` directly on catalytic-cycle steps (dot-separated SMILES like `[Br-].[Al]O1CC1C` place encounter-complex ion pairs naturally beside the active site), and mark pre-catalyst activation steps with `"entry": true`. |
| A filled legend box or pastel pill renders in native ChemDraw as a thin border with a white interior | ChemDraw `<graphic GraphicType="Rectangle">` ignores `FillType="Solid"` alone; emit `RectangleType="Filled"` (sharp) or `RectangleType="RoundEdge Filled"` (rounded pill) together with `Center3D`, `MajorAxisEnd3D`, and `MinorAxisEnd3D` (and place it at low `Z` before the text) for a true borderless solid fill. |
| Stoichiometric fractions (`1/2 I2`) render as `1/₂ I₂`, or abbreviated `N–Ts` / `N–Boc` draws an awkward short stub bond | Never put numeric fractions (`1/2`, `3/2`) inside ChemDraw Formula `face="96"` (it subscripts digits after `/`); keep fractions in plain `face="0"`. For protected nitrogens (`–NHTs`, `–N(I)Ts`, `–N•Ts`, ring `TsN`), list condensed nitrogen abbreviations (`"NHTs"`, `"NTs"`, `"NBoc"`, `"NMs"`, `"NAc"`, `"NCbz"`) in `abbreviate` so divalent and radical nitrogens contract into a single native `Fragment` node with `ConnectionOrder`/`BondOrdering` and exact RDKit readback. |
| A racemic fused norbornane / bicyclo[2.2.1] scaffold loses readback when styled with stereo wedges, or a salt counterion (`[Cl-]`) drifts far away after MCS alignment | Never use `WedgeBegin`/`WedgeEnd` for 3D perspective on racemic bridged cages (it injects single-enantiomer stereochemistry); use `bond_colors` with `"bold": true` on the front methano bridge bonds so `semantic_key` stays 100% matched. For salt counterions and oxidized/reduced ring derivatives (`C(=O)–N` → `C=[N+]`), MCS alignment uses bond-order-flexible matching (`CompareAny`) and automatically places unmapped counterions beside their oppositely charged partner atom. |

For perspective-bond disagreement and abbreviation hydrogen loss, see [stereo diagnosis](stereo-reconstruction.md). Workflows: [image reconstruction](image-visual-review.md), [figure manifest](publication-figures.md), [saved-file validation](figure-validation.md).
