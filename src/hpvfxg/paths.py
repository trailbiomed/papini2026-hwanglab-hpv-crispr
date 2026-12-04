"""Where a generated figure or table is written.

Outputs are filed under the manuscript section that produces them, because the section is the
unit the paper is written in and the unit each change delivers. One flat directory was fine for
one section and unreadable at five.

The section is resolved here rather than at each call site for the reason ``screens.py`` exists:
the authors' earlier analysis notebooks each kept their own copy of a fact that should have had one home, and a path
built from a string literal in every script is the same mistake in a smaller place.
"""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path

from hpvfxg.screens import REPO_ROOT

FIGURE_ROOT = REPO_ROOT / "figures" / "output"
TABLE_ROOT = REPO_ROOT / "tables"


class Section(StrEnum):
    """A results section of the manuscript, and the directory its outputs sit in.

    Four sections, not seven capabilities: ``aim1-mle`` and ``aim2-rra`` both write the hit
    tables the integration section reads side by side, and ``hit-integration`` and ``hit-network``
    both write the integrated view.
    """

    QC = "qc"
    HITS = "hits"
    INTEGRATION = "integration"
    ANNOTATION = "annotation"


def figure_dir(section: Section) -> Path:
    """``figures/output/<section>/``, created if it does not exist."""
    return _ensure(FIGURE_ROOT / section.value)


def table_dir(section: Section) -> Path:
    """``tables/<section>/``, created if it does not exist."""
    return _ensure(TABLE_ROOT / section.value)


def _ensure(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


__all__ = ["FIGURE_ROOT", "TABLE_ROOT", "Section", "figure_dir", "table_dir"]
