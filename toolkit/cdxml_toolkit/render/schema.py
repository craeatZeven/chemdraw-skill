"""
schema.py — Dataclasses for the scheme DSL descriptor.

Represents the parsed content of a YAML scheme file. The LLM specifies
chemistry content and topology; the renderer handles all spatial layout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional


@dataclass
class StructureRef:
    """Reference to a chemical structure — resolved later by the renderer."""
    id: str                          # user-assigned key (e.g. "ArBr")
    smiles: Optional[str] = None     # SMILES string
    name: Optional[str] = None       # compound name (for resolution)
    file: Optional[str] = None       # path to CDXML file
    cdxml_id: Optional[int] = None   # existing fragment ID
    label: Optional[str] = None      # compound number displayed below (e.g. "1")
    orientation: Optional[str] = None  # "flip_horizontal", "flip_vertical" or "rotate_180"
    # Dashed outlines drawn over this structure later, [{atoms (0-based SMILES indices), shape}]:
    # the layout keeps arrows and captions off them.
    overlays: tuple = ()
    conformer: Optional[dict] = None   # deterministic conformer template instead of a SMILES structure
    explicit_hydrogens: tuple = ()     # 0-based heavy-atom indices whose implicit H should be drawn explicitly
    text: Optional[str] = None         # formula-text catalyst/reagent node (e.g. "Ir^{III}", "Ni^{0}L_{n}")
    text_color: Optional[str] = None   # optional #RRGGBB color for a text node
    anchor_atom: Optional[int] = None  # 0-based SMILES index of reacting atom facing a catalytic-cycle arc


@dataclass
class ArrowContent:
    """Content placed above or below an arrow."""
    structures: list[str] = field(default_factory=list)  # refs to StructureRef ids
    text: list[str] = field(default_factory=list)        # condition text lines


@dataclass
class StepDescriptor:
    """A single reaction step."""
    substrates: list[str]            # refs to StructureRef ids
    products: list[str]              # refs to StructureRef ids
    above_arrow: Optional[ArrowContent] = None
    below_arrow: Optional[ArrowContent] = None
    yield_: Optional[str] = None
    number: Optional[int] = None     # for numbered steps
    id: Optional[str] = None
    arrow_style: str = "solid"       # "solid", "dashed", "failed" (X on arrow)
    entry: bool = False              # True for a pre-catalyst activation step entering a catalytic cycle
    off_cycle: bool = False          # True for an off-cycle resting-state / deactivation branch on a cycle
    enter_text: list[str] = field(default_factory=list)  # text-only species peeling into a catalytic cycle arc
    leave_text: list[str] = field(default_factory=list)  # text-only species peeling off a catalytic cycle arc
    on_arc_above: bool = False       # True when a solid step pill sits directly on top of the cycle arc midpoint


@dataclass
class RunArrowEntry:
    """A single run (one scale) of a reaction step."""
    input_label: str         # e.g. "2.15 g"
    output_label: str        # e.g. "1.60 g, 72% yield"
    note: Optional[str] = None  # per-run annotation, e.g. "HATU (1.2 eq)"


@dataclass
class StepRunArrows:
    """Run arrows for a specific step (may have multiple scales)."""
    step: int                # 1-indexed step number
    runs: list[RunArrowEntry] = field(default_factory=list)


VALID_LAYOUTS = frozenset({
    "linear", "sequential", "divergent", "stacked-rows",
    "numbered-parallel", "convergent", "fan",
})

VALID_WRAPS = frozenset({"repeat", "continue", "serpentine", "none"})

VALID_ARROW_STYLES = frozenset({"solid", "dashed", "failed", "reversible", "resonance", "retro"})


@dataclass
class SectionDescriptor:
    """A section in a stacked-rows layout."""
    label: Optional[str] = None          # "(i)", "(a)", etc.
    steps: list[StepDescriptor] = field(default_factory=list)
    layout: str = "linear"               # each section's internal layout


@dataclass
class SchemeDescriptor:
    """Complete scheme description."""
    source: Optional[str] = None     # path to reaction_parser JSON file
    structures: dict[str, StructureRef] = field(default_factory=dict)
    steps: list[StepDescriptor] = field(default_factory=list)
    layout: str = "linear"           # layout pattern keyword
    wrap: str = "repeat"             # "repeat", "continue", "serpentine", "none"
    steps_per_row: Optional[int] = None  # one row if omitted, unless max_row_width is set
    max_row_width: Optional[float] = None  # pt; picks steps_per_row so each row fits
    gap_scale: float = 1.0           # multiplies the gaps between structures and arrows
    substrate_layout: str = "inline"  # "inline" (A + B) or "stacked_plus" (A over B, "+" between)
    title: Optional[str] = None
    run_arrows: list[StepRunArrows] = field(default_factory=list)
    condition_key: Optional[dict[str, str]] = None  # letter conditions: {"a": "..."}
    sections: list[SectionDescriptor] = field(default_factory=list)
    connector_style: str = "straight"               # "straight" or "curved" for catalytic-cycle enter/exit arrows
    cycle_center_text: list[str] = field(default_factory=list)  # centered annotation inside a catalytic cycle
    cycle_direction: str = "cw"                     # "cw" (clockwise) or "ccw" (counter-clockwise) catalytic cycle
    cycle_start_angle: Optional[float] = None       # degrees clockwise from 12 o'clock for first cycle intermediate
    cycle_node_angles: Optional[list[float]] = None # optional explicit clock angles (deg CW from 12 o'clock) per ring intermediate
    cycle_min_radius: Optional[float] = None        # optional minimum circle radius (pt) for visual balance in dual cycles
    orientation_ref: Optional[str] = None           # species id whose 2D scaffold orientation locks MCS alignment
    abbreviate_map: dict[str, list[str]] = field(default_factory=dict)  # species id -> abbreviate groups for pre-abbrev layout
    hub_box_shape: Optional[str] = None             # "circle" or "rect" when a radial hub carries a backdrop box
    has_condition_pill: bool = False                # extra clearance between arrow shaft and reagent pill text
