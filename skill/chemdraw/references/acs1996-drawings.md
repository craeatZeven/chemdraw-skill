# ACS Document 1996 drawings (exams, lectures, papers)

Use `scripts/acs_builder.py` when a figure needs things a plain molecule drawing does not give: abbreviation nodes such as C10H21 or C6H13 with correct subscripts, Chinese annotations, bold compound codes in boxes, reaction arrows with conditions, resonance pairs, charges, radicals and lone pairs. For a single unlabeled molecule `draw_molecule` is enough; for exact reproduction of a paper figure use the [figure manifest](publication-figures.md).

The style is fixed to ACS Document 1996: bond 14.4 pt, line 0.6, bold 2.0, hash spacing 2.5, margin 1.6, Arial 10 pt labels and captions. Coordinates are points, x right, y down.

## From a JSON spec

```bash
cdx.py build spec.json out.cdxml --render
```

```json
{"objects": [
  {"type": "molecule", "smiles": "[*:1]/C=C/C(=O)OCC", "at": [80, 60], "labels": {"1": "C10H21"}},
  {"type": "label_box", "at": [80, 100], "text": "A"},
  {"type": "arrow", "from": [175, 60], "to": [245, 60]},
  {"type": "text", "at": [210, 50], "text": "H{sub:2}, Pd/C"},
  {"type": "text", "at": [210, 76], "text": "EtOH，25 °C"},
  {"type": "molecule", "smiles": "[*:1]CCC(=O)OCC", "at": [325, 60], "labels": {"1": "C10H21"}},
  {"type": "label_box", "at": [325, 100], "text": "B"}
]}
```

This is [assets/acs1996/example.json](../assets/acs1996/example.json); its native render is `assets/acs1996/example.png`.

This build spec is not the figure manifest of [publication figures](publication-figures.md), although both list typed objects: the build spec places objects with `at` and rich text with `{sub:...}` markup, while the manifest uses `position`, `runs` and a `version` field. Do not mix fields between them.

A key an object does not read is an error that names the keys it does read; the aliases above are the only other names accepted. Before this check an unknown key (a conformer `kind`, an orbital `angle`) was ignored and the figure came out unchanged, byte for byte.

| Object | Fields |
| --- | --- |
| `molecule` | `smiles`; `at` (centre); `labels` map from dummy-atom map number to abbreviation; optional `rotate` (degrees), `flip`, `displays` (bond index → `WedgeBegin`/`WedgedHashBegin`/`Bold`/…), `radicals` (atom indices), `lone_pairs` (`[atom, "left"|"right"|"up"|"down"]`), `hide_charge_label`, `ring_fills`, `atom_halos`, `multi_attachments`, `carbon_labels` (`auto` labels the carbon of one- and two-atom molecules such as CH{sub:4}, `all`, `none`), `aromatic_circles` |
| `conformer` | `template` (`chair`, `newman`, `haworth`, `fischer`, `norbornane`, `bicyclo_222`, `adamantane`; alias `kind`), `at`, plus template parameters: `substituents`, `flip`, `bond_length`; Newman `conformation`, `dihedral_offset` (alias `dihedral_deg`), `front`, `rear` (alias `back`); Haworth `anomer` (alias `anomeric`); Fischer `centers` (alias `chiral_centers`), `top`, `bottom`. `"type": "chair"` etc. is a shorthand |
| `ts_bracket` | `box` `[x1, y1, x2, y2]` (alias `bbox`) or `from`/`to` corners; optional `superscript` (default `\u2021`; alias `label`), `bracket_type`, `lip_size` |
| `polymer_bracket` | `box` or `from`/`to`; `label` (default `n`) set as a subscript after the closing bracket; visual only |
| `orbital` | `at`, `kind` (`s`, `p`, `sp3`/`sp2`/`sp`/`hybrid`, `hybrid_minus`, `dz2`, `dz2_minus`, `dxy`, `lobe`, `oval`), `shaded` (`filled`/`shaded`/`unfilled`; hybrid and d lobes have no shaded form and use filled), `angle_deg` (alias `angle`; 0 points right, −90 up), `length` (alias `size`), `width`, `color` (default #336699). A native `orbital_type` such as `pShaded` replaces `kind`/`shaded` |
| `lobe` | `at` (nucleus), `angle_deg` (alias `angle`), full-axis `size` (alias `length`) and `width`, `coefficient` (scales both axes), `phase` (1 = #C0392B, −1 = #0072B2), `fill` (`filled` phase shading or `hollow` outline), optional `color` |
| `orbital_shapes` | `at`, `hybridisation` (`sp3`, `sp2`, `sp`, `unequal`; alias `kind`), `size`, `width`, `lobe_sizes` (one full major-axis length per hybrid lobe), `fill`, `positive_color`, `negative_color`, `show_axes`, `show_angle`, `title`. sp2 adds one p pair and sp adds two p pairs; unequal defaults to a CH{sub:3}Cl example |
| `orbital_overlap` | `at`, `kind` (`sigma`, `pi`, or default `both`), `size`, `width`, `separation`, `fill`, `positive_color`, `negative_color`; draws the dashed internuclear axis and solid overlap regions |
| `interaction` | `from`, `to`, optional `label` (e.g. `"2.8 Å"`), `color`, `style` (dashed non-covalent H-bond / $\pi$-stacking line) |
| `text` | `at`, `text` (markup), optional `size`, `align` (`Left`/`Center`/`Right`), `bold`, `color` |
| `arrow` | `from`, `to`, optional `kind`: `forward`, `resonance` (double-headed), `equilibrium` (two half arrows), `retro` (open double shaft), `dashed`, `failed` (crossed out), `line` (no head); `color` |
| `curved_arrow` | `from`, `to` and `bend` (points the arc bows to the left of its direction; negative bows right; emits native editable ChemDraw arc `<arrow>` with `AngularSize` and `Center3D`), or four explicit Bezier `points` for an S-curve (emits 12-number `<curve CurveType="8"\|"32">`); `electrons`: 2 (full head) or 1 (fishhook); `color` |
| `line` | `from`, `to`, optional `dashed`, `color` |
| `circle` | `at`, `radius`, optional `fill` (solid disc), `color`, `dashed` |
| `symbol` | `at`, `symbol` (`LonePair`, `Electron`, `RadicalCation`, `RadicalAnion`, `CirclePlus`, `CircleMinus`, `Dagger`, `DoubleDagger`, `Plus`, `Minus`), `size`, `color` |
| `box` | `from`, `to` corners, optional `round`, `dashed`, `color` |
| `label_box` | `at`, `text`, optional `width`: bold Arial code in a rounded box |

## JACS / Angew palette, organometallics & 3D conformers

`acs_builder.py` (and the MCP tool `build_acs_figure`) includes `JACS_PALETTE` pastel colors (`blue`, `red`, `green`, `amber`, `purple`, `teal`, `rose`, `slate`) and top-journal primitives:

- **`ring_fills` & `atom_halos`:** shade aromatic or aliphatic rings (`"ring_fills": [{"atoms": [0,1,2,3,4,5], "color": "blue"}]` or `"ring_index": 0`) and highlight pharmacophore atoms (`"atom_halos": [{"atom": 3, "color": "amber", "radius": 6.5}]`) behind the molecular graph.
- **`multi_attachments` ($\eta^n$ hapticity):** connect a metal atom to a haptic ring centroid (`"multi_attachments": [{"metal_atom": 0, "ring_atoms": [1,2,3,4,5], "style": "dash"}]`) using native CDXML `NodeType="MultiAttachment"`.
- **`ts_bracket`, `orbital`, and `interaction`:** draw transition-state brackets `[...]‡`, frontier molecular orbital lobes (`HOMO`/`LUMO`), and non-covalent interaction distances.
- **`"type": "conformer"`:** generate deterministic 2D coordinates for `chair` (cyclohexane axial/equatorial), `newman` (staggered/eclipsed dihedral), `haworth` (sugar rings), `fischer` (stereocenters), and `norbornane` (`[2.2.1]` bicyclic exo/endo).

## Rules that matter

- **Abbreviations.** Write the substituent as a dummy atom `[*:n]` and map `n` to the label. The node is saved as a real `GenericNickname`, so the label stays editable chemistry. Digits become subscripts automatically. When the bond leaves to the right, the label is reversed (H21C10) so that the attachment atom touches the bond.
- **Markup.** `{i:x}` italic, `{b:x}` bold, `{bi:x}` bold italic, `{sub:x}`, `{sup:x}`. Use the true minus sign `−` in charges.
- **Chinese text.** CJK characters and full-width punctuation are written in SimSun (font 5); Latin text, digits and symbols in the same string stay in Arial. Without the separate font entry ChemDraw renders boxes. In JSON specs, CJK text may be written directly or as `\uXXXX` escapes.
- **Unknown-species codes.** Exam convention: codes such as A, B, X, L in bold Arial. Use `label_box` or `{b:...}`.
- **Stereo.** Wedges come from the SMILES via RDKit; pass `displays` only to match a required depiction, then check readback.
- **Special bonding.** For ylides or resonance forms that RDKit would normalize, use the library API with explicit `coords` and `label_text`, or write the fragment nodes directly, for example a phosphonium ylide drawn as the P⁺–CH⁻ ↔ P=CH resonance pair.
- **Layout.** Leave at least about 25 pt between a molecule's bounding box and condition text. Long abbreviations widen the box. Check the PNG.

## Library use

```python
import sys; sys.path.insert(0, '<skill>/scripts')
from acs_builder import Fig
fig = Fig()
pts = fig.mol('[*:1]C(=O)[O-]', at=(100, 80), labels={1: 'C17H35'})
fig.text(100, 120, '{b:K} (tetraene)')
fig.write('k.cdxml')
```

Run it with `cdx.py py k_figure.py`, then `cdx.py render k.cdxml`.

## Putting figures into Word

Insert the 300 dpi PNG at its native size (width in cm = pixel width / 300 × 2.54). Every figure then shares the same 14.4 pt bond length and 10 pt font, which reads consistently in a printed paper. Keep the CDXML beside the document as the editable source. Re-export the PDF after replacing images and inspect the pages.
