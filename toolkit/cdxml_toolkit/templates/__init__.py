"""Parametric 2D conformer and perspective projection templates for CDXML."""

from __future__ import annotations

from .chemdraw_library import (
    discover_chemdraw_templates,
    extract_template_structures,
    find_chemdraw_items_dir,
    load_nickname_definition,
    template_page_to_core_template,
)
from .conformers import (
    bicyclic_cage,
    build_conformer_cdxml,
    chair_cyclohexane,
    fischer_projection,
    haworth_pyranose,
    newman_projection,
)

__all__ = [
    "bicyclic_cage",
    "build_conformer_cdxml",
    "chair_cyclohexane",
    "discover_chemdraw_templates",
    "extract_template_structures",
    "find_chemdraw_items_dir",
    "fischer_projection",
    "haworth_pyranose",
    "load_nickname_definition",
    "newman_projection",
    "template_page_to_core_template",
]
