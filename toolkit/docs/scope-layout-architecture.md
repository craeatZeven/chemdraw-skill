# Scope Figure Engine — Architecture & Rule Precedence

`draw_figure(kind="scope")` turns a declarative, coordinate-free chemistry brief into native editable ChemDraw CDXML pages with full roundtrip chemical verification (`validate_fragment` + `document_inventory`). To prevent pose heuristics, highlighting, typography, and page-packing rules from conflicting as new reaction classes are added, the engine is split into four orthogonal layers with explicit precedence contracts.

## 1. Module Boundaries

| Layer | Module | Responsibility |
|---|---|---|
| **1. Single-molecule 2D geometry & stereo** | `cdxml_toolkit/publication/depiction_pose.py` | Abbreviation skeletonization, 2D coordinate generation & Kabsch alignment, mutually exclusive scaffold policy posing (`classify_scaffold_policy`), header/MCS `core_exit` orientation (`orient_core_for_exit`) with `locked_atoms` core protection, elongated achiral substituent horizontalization (`_horizontalize_long_substituents`), fused macrocycle (`9–16` ring) hexagonal-grid zigzag & bridged bicyclo[2.2.1] perspective templates, ring gem-dialkyl outward splay & heteroatom-label misread / rotatable-bond clash resolution, and roundtrip-verified tetrahedral / fused-ring bridgehead stereo `bond_displays`. |
| **2. Shared MCS & partner-cluster analysis** | `cdxml_toolkit/publication/scope_mcs.py` | Single source of truth for colour-cluster partitioning (`partition_color_clusters`), partial-ring pruning (`prune_partial_ring_atoms`), and cluster MCS core discovery (`find_cluster_mcs`) consumed by both highlighting (`figure_scope.py`) and orientation (`layout.py`). |
| **3. Typography, rich text & Markush parsing** | `cdxml_toolkit/publication/caption_format.py` | Arial font metrics, inline rich-text runs (`^a` superscript, `_{N}` subscript, `*italic*`, `{#RRGGBB:...}` color, automatic formula digit subscripts), cell metrics, and `label_group` Markush substituent matching. |
| **4. Header, grid packing & native CDXML assembly** | `cdxml_toolkit/publication/layout.py` & `mcp_runtime/figure_scope.py` | General reaction headers & `sub_schemes` (including `placeholder_style: "dot" | "badge"` and `rgroup_label_style: "superscript" | "formula"`), fixed/variable/tiled-boxed/frame/`centered_rule` grids, wide-band equal-slot row packing & symmetric `±60°` elongated-band rotation (skipped when `core_exit` locks series orientation), `allene_stereo` axial decoration, native bicyclo[2.2.1] `CrossingBonds` + `BondOrdering` CDXML post-pass, `drawn_with` families, `secondary_of` grey by-products, and layout/chemistry page checks. |

`publication/layout.py` re-exports the moved helpers for backward compatibility with existing callers and tests.

## 2. Mutually Exclusive 2D Scaffold Policy (`classify_scaffold_policy`)

Independent 2D depictions pass through a single precedence-ordered classifier so specialized scaffold rules never fight each other on hybrid molecules (for example, a cyclobutyl-substituted allene or a β-lactam carrying an acyclic quaternary stereocenter):

1. **`allene`** — Any molecule with a single acyclic cumulated allene (`C=C=C`): strictly horizontal `0°` backbone with central `=•=` allene dot, more-substituted/carbinol terminus left (`CH(OH)–R` up-left `-120°`, silyl/other down-left `+120°`), secondary `OH` up-right `-60°` with MolBlock-verified stereo hash/wedge, `R` horizontally left `180°` (bulky exocyclic substituents flipped upward away from down-left groups), and right terminus down-right `+60°` (with opt-in `allene_stereo: "H_wedge" | "H_hash"` adding explicit axial-chiral `H`).
2. **`four_ring`** — Any molecule with a 4-membered ring (β-lactam, β-lactone, cyclobutane, and no allene): orthogonal 0°/90° ring edges, C2=O top-right, N1/O1 bottom-right, regular 108° fused 4–5 pentagons, and 4-ring geminal fan-out. Acyclic quaternary regularization is skipped when a 4-ring is present.
3. **`acyclic_quaternary_aryl`** — A single chiral/polar acyclic `sp³` quaternary center bonded to a ring (and no allene or 4-ring): primary aryl/heteroaryl ring straight down (`+90°`, ortho substituents right), Clean-Up-Structure tetrahedral projection (`R'` up-left `-150°` in-plane, carbonyl/ester/amide up-right `-68°`, nitrile/polar right `-5°`), and RDKit MolBlock-verified wedge/hash `bond_displays` on the exterior pair.
4. **`acyclic_carbonyl_or_imine`** — 0-ring single acyclic `C=O` (pointing straight up `-90°`) or `C=N` (horizontal `0°`).
5. **`acyclic_y_hub`** — 0-ring compact `sp³` tertiary Y-hub (e.g. `Me–CH(CO2Et)(CN)` or `[*:2]C([*:3])[*:4]`): upright symmetric 120° Y (`-150°`, `-30°`, `+90°`).
6. **`general`** — Standard RDKit/CoordGen depiction with generic rotatable-ring, zigzag, and crowded terminal-leaf cleanup.

## 3. Shared Highlighting & Orientation Contract

- When `group_colors` defines two or more distinct band accent colours, `partition_color_clusters` partitions primary compounds by band colour once for both `figure_scope._highlight_brief` and `layout._orient_by_varying_site`.
- Multi-varying acyclic hubs attached to a conserved ring (such as a C-nucleophile cluster varying both ester and α-substituent on a quaternary carbon) are pruned cleanly by `find_cluster_mcs(..., prune_multi_varying_hub=True)` so the entire coupling partner highlights in the band colour.
- Partial-ring atoms matched by RDKit `completeRingsOnly=True` are stripped consistently via `prune_partial_ring_atoms`.

## 4. Style, Stroke, Abbreviation & Layout Precedence

- **Stroke & style precedence**: Explicit brief fields (`font_size`, `bond_length`, `line_width`, `bold_width`, `hash_spacing`) > House-style card measured ratios > ChemDraw stock `.cds` preset (pure `style: "acs1996"` = `14.4 / 10.0 / 0.6 / 2.0 / 2.5 / 1.6 / 18` is the default publication baseline).
- **Measured wedge ceiling**: `figure_house.apply_measured_geometry` caps raster-measured `bold_width_over_bond_length` at `0.18` (stock ACS 1996 / Nature / Wiley presets sit at `0.13–0.16`), preventing anti-aliased literature crops from producing overly thick wedges while still honoring explicit brief `bold_width` overrides (`0.8–6.0` pt).
- **Abbreviation priority**: Contractions run in descending SMARTS heavy-atom count, with equal-atom-count ties (e.g. `CO2tBu` vs `Boc`, `COMe` vs `Ac`) broken strictly by the user's declared `abbreviate` list order. `"OMe"` remains ether-only (leaving methyl esters alone unless `"CO2Me"` is listed), while `"MeO"` contracts both ether and methyl-ester methoxy groups (`MeO–C(=O)–`).
- **Orientation & clash-resolver pipeline order (zero-conflict guarantee)**:
  1. **Core template lock (`core_template` > `core_exit` > `depiction_rotation` / `core_mirror` > scaffold policy)**: When `core_exit` (`"left" | "right" | "up" | "down"`) is declared, `orient_core_for_exit` builds a pure-rotation 2D template from `header.products[0]` (primary `[*:1]` exit along `core_exit`, secondary `[*:2]` downward on horizontal exits, conserved small groups upward) and locks every band and the header product to it (disabling per-band `±60°` core rotation).
  2. **Substituent geometry (`locked_atoms`-protected)**: Macrocycle zigzag (`9–16` rings fused to a 5/6-ring) -> bridged bicyclo[2.2.1] perspective template -> geminal/pendant clash pivot -> elongated achiral substituent horizontalization along `core_exit` -> ring gem-dialkyl outward splay & heteroatom-label misread guard -> rotatable-bond clash flip (runs **after** gem-dialkyl splay so printed `Ph`/`Me`/`S` label gaps are evaluated on final positions) -> pendant zigzags -> crowded terminal leaves. Every clash resolver strictly skips moving any atom in `locked_atoms`.
  3. **Stereochemistry & CDXML post-pass (roundtrip-verified)**: Fused-ring bridgehead wedges prefer exocyclic bonds > short 5/6-ring heteroatom bonds (`C–O`, `C–N`) > short 5/6-ring carbon bonds > large-ring edges, verified directly through `_build_fragment` + `MolsFromCDXML`. Bridged bicyclo[2.2.1] cages emit native `CrossingBonds` and clean `Geometry="Tetrahedral"` + `BondOrdering` + `AS` encoding (zero internal cage wedges), also roundtrip-verified.
- **Cross-feature layout combinations**:
  - `sidebar_group` takes precedence over `band_layout="tiled"` (sidebar splits the canvas vertically, so tiled horizontal row-sharing is disabled automatically).
  - `band_layout="tiled"` (under `band_style="boxed"` with fixed `columns`) takes precedence over `row_align="center" | "justify"` so cells stay locked inside their stepped orthogonal box columns.
  - `band_style="centered_rule"` draws full-width `#808080` horizontal rules at `BoldWidth` (`2.0 pt` under ACS 1996) broken cleanly around centered bold band headings plus a single closing bottom rule (no vertical side walls or filled pills); contiguous `span > 1` wide outliers (classified against the fitting-cell median `normal_cws`) whose combined actual width fits within `grid_w` pack together onto one full-width equal-slot row instead of orphaning the last wide compound.
  - `rgroup_label_style="formula"` formats numbered `GenericNickname` atoms (`R1`, `R2`) using native ChemDraw Formula runs (`face="96"`, displaying **R₁/R₂** without Unicode superscripts); default `"superscript"` preserves `R¹/R²` backward compatibility.
  - Reaction `+` signs in headers and `secondary_of` pairs render at `max(1.45 * font_size, 12.0)` pt and sit optically centered between flanking structures.
