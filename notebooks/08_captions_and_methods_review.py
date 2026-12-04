"""Review of the generated manuscript text: draft captions and the computational methods.

Thin on purpose. The documents are written by `scripts/analysis/08_captions_and_methods.py` from the
templates in `src/hpvfxg/manuscript/templates/`; this notebook only shows them, lists every
`[AUTHOR: ...]` marker, and says why the methods are missing if they did not render.

    uv run marimo edit notebooks/08_captions_and_methods_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="Captions and methods review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import marimo as mo

    from hpvfxg.manuscript.render import DOCUMENTS, markers, render
    from hpvfxg.manuscript.values import values

    texts = {name: path.read_text() if path.exists() else None for name, path in DOCUMENTS.items()}
    return DOCUMENTS, markers, mo, render, texts, values


@app.cell(hide_code=True)
def _(DOCUMENTS, markers, mo, texts):
    _found = [(name, m) for name, text in texts.items() if text for m in markers(text)]
    _rows = "\n".join(f"- **{name}**: {m}" for name, m in _found) or "- none"
    _missing = [str(DOCUMENTS[n].name) for n, t in texts.items() if t is None]
    mo.md(
        f"""
        # Captions and methods

        Draft text generated from the repo: every count from a committed table, every parameter
        from the code that uses it, every reference DOI-checked.

        ## Author markers ({len(_found)})

        Facts no committed file records, left for the author rather than guessed:

        {_rows}

        {"**Not written yet:** " + ", ".join(_missing) if _missing else ""}
        """
    )
    return


@app.cell(hide_code=True)
def _(mo, render, texts, values):
    if texts["methods"] is None:
        try:
            render(values())
            _why = "it renders now; rerun the analysis script to write it."
        except ValueError as error:
            _why = str(error)
        _view = mo.md(f"`methods/methods.md` is not written. The renderer reports:\n\n> {_why}")
    else:
        _view = mo.md(texts["methods"])
    mo.ui.tabs({
        "Methods": _view,
        "Figure captions": mo.md(texts["figures"] or "*not written*"),
        "Table legends": mo.md(texts["tables"] or "*not written*"),
    })
    return


if __name__ == "__main__":
    app.run()
