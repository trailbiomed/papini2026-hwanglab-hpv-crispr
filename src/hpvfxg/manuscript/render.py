"""Render the caption and methods templates with the repo's values.

``string.Template`` and nothing more: ``$name`` placeholders, filled from
:func:`hpvfxg.manuscript.values.values`. ``substitute`` raises on a missing name, and a value no
template uses raises too, so a typo or a stale value cannot pass quietly. Citations are
``$cite_<key>``, numbered in order of first use across the methods, with the reference list
appended in that order.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path
from string import Template

from hpvfxg.manuscript.references import REFERENCES
from hpvfxg.paths import FIGURE_ROOT, TABLE_ROOT
from hpvfxg.screens import REPO_ROOT

TEMPLATE_DIR = Path(__file__).parent / "templates"
#: Template name to the file it renders to.
DOCUMENTS = {
    "figures": REPO_ROOT / "captions" / "figures.md",
    "tables": REPO_ROOT / "captions" / "tables.md",
    "methods": REPO_ROOT / "methods" / "methods.md",
}
CITE = "cite_"
_ENTRY = re.compile(r"^### (.+)$", re.MULTILINE)
_MARKER = re.compile(r"\[AUTHOR: [^\]]+\]")


def _citations(templates: Mapping[str, str]) -> dict[str, str]:
    """``cite_<key>`` to its number, in order of first use across the documents."""
    numbers: dict[str, str] = {}
    for text in templates.values():
        for name in Template(text).get_identifiers():
            if name.startswith(CITE) and name not in numbers:
                key = name.removeprefix(CITE)
                if key not in REFERENCES:
                    raise ValueError(f"citation of {key!r}, which is not in the reference list")
                numbers[name] = str(len(numbers) + 1)
    # The reference list belongs to the methods; rendering the captions alone owes it nothing.
    uncited = sorted(set(REFERENCES) - {n.removeprefix(CITE) for n in numbers})
    if uncited and "methods" in templates:
        raise ValueError(f"references never cited: {uncited}")
    return numbers


def _reference_list(numbers: Mapping[str, str]) -> str:
    lines = [f"{n}. {REFERENCES[name.removeprefix(CITE)].text()}" for name, n in numbers.items()]
    return "\n## References\n\n" + "\n".join(lines) + "\n"


def render(values: Mapping[str, str], templates: Mapping[str, str] | None = None) -> dict[str, str]:
    """Each document's text. Raises on an unknown placeholder or a value no template uses."""
    if templates is None:
        templates = {name: (TEMPLATE_DIR / f"{name}.md").read_text() for name in DOCUMENTS}
    used = {name for text in templates.values() for name in Template(text).get_identifiers()}
    unused = sorted(set(values) - used)
    if unused:
        raise ValueError(f"values no template uses: {unused}")
    numbers = _citations(templates)
    filled: dict[str, str] = {}
    for name, text in templates.items():
        try:
            filled[name] = Template(text).substitute({**values, **numbers})
        except KeyError as missing:
            raise ValueError(f"{name} template names {missing}, which has no value") from None
        except ValueError as bad:
            raise ValueError(f"{name} template: {bad}") from None
    if "methods" in filled:
        filled["methods"] = filled["methods"].rstrip("\n") + "\n" + _reference_list(numbers)
    return filled


def entries(text: str) -> list[str]:
    """The ``### `` entry headings of a rendered caption document."""
    return _ENTRY.findall(text)


def figure_stems() -> list[str]:
    """Every committed figure, by file stem: one per PDF and PNG pair."""
    return sorted(p.stem for p in FIGURE_ROOT.glob("*/*.pdf"))


def table_paths() -> list[str]:
    return sorted(str(p.relative_to(REPO_ROOT)) for p in TABLE_ROOT.glob("*/*.csv"))


def check_coverage(documents: Mapping[str, str]) -> None:
    """Raise unless the caption entries name exactly the committed figures and tables."""
    for name, expected in (("figures", figure_stems()), ("tables", table_paths())):
        found = entries(documents[name])
        if sorted(found) != expected or len(found) != len(set(found)):
            missing = sorted(set(expected) - set(found))
            extra = sorted(set(found) - set(expected))
            raise ValueError(f"{name} captions do not match the committed files: missing {missing}, extra {extra}")


def markers(text: str) -> list[str]:
    """Every ``[AUTHOR: ...]`` marker in a rendered document, in order."""
    return _MARKER.findall(text)


__all__ = [
    "CITE",
    "DOCUMENTS",
    "TEMPLATE_DIR",
    "check_coverage",
    "entries",
    "figure_stems",
    "markers",
    "render",
    "table_paths",
]
