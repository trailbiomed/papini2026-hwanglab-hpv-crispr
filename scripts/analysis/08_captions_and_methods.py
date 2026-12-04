"""Manuscript text: draft captions for every figure and table, and the computational methods.

Reads the committed tables, the analysis modules' constants, the MAGeCK run logs and ``uv.lock``
through ``hpvfxg.manuscript.values``, fills the templates in ``src/hpvfxg/manuscript/templates/``
and writes ``captions/figures.md``, ``captions/tables.md`` and ``methods/methods.md``. Runs last,
since it reads what the other scripts write.

The captions are written whenever they render and cover exactly the committed figures and tables.
The methods are written only when the full set renders: every placeholder known, every value used,
every reference cited. Until then the script names what is wrong and exits non-zero.

    uv run python scripts/analysis/08_captions_and_methods.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from string import Template

from hpvfxg.manuscript.render import DOCUMENTS, TEMPLATE_DIR, check_coverage, markers, render
from hpvfxg.manuscript.values import values
from hpvfxg.screens import REPO_ROOT

CAPTIONS = ("figures", "tables")


def _write(name: str, text: str) -> None:
    path = DOCUMENTS[name]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")
    print(f"   {path.relative_to(REPO_ROOT)}  ({len(text.splitlines())} lines, {len(markers(text))} author markers)")


def main() -> int:
    registry = values()
    templates = {name: (TEMPLATE_DIR / f"{name}.md").read_text(encoding="utf-8") for name in DOCUMENTS}
    try:
        documents = render(registry, templates)
        failure = None
    except ValueError as error:
        failure = error
        # The captions alone, with the values they name, so a methods draft in progress does not
        # hold them back. Unknown placeholders in the captions still stop the build.
        named = {n for name in CAPTIONS for n in Template(templates[name]).get_identifiers()}
        documents = render({k: v for k, v in registry.items() if k in named}, {n: templates[n] for n in CAPTIONS})
    check_coverage(documents)
    for name in CAPTIONS:
        _write(name, documents[name])
    if failure is not None:
        print(f"methods/methods.md not written: {failure}", file=sys.stderr)
        return 1
    _write("methods", documents["methods"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
