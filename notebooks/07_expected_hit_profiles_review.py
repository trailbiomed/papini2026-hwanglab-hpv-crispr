"""Review of the expected-hit supplement: five genes HPV biology predicts, in every screen.

Thin on purpose. The tables and figure come from `scripts/analysis/07_expected_hit_profiles.py`
through `hpvfxg.stats.expected` and `hpvfxg.figures.expected_panels`; nothing here re-derives a
value, and the caption is assembled from the control-band table.

    uv run marimo edit notebooks/07_expected_hit_profiles_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="full", app_title="Expected hit profiles review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import marimo as mo
    import pandas as pd

    from hpvfxg.figures.expected_panels import caption
    from hpvfxg.io.local import scored_genes
    from hpvfxg.paths import Section, figure_dir, table_dir
    from hpvfxg.screens import SCREENS
    from hpvfxg.stats.expected import GENES, guide_median_mismatches, not_scored

    tables = table_dir(Section.ANNOTATION)
    aim1 = pd.read_csv(tables / "expected_hits_aim1.csv")
    aim2 = pd.read_csv(tables / "expected_hits_aim2.csv")
    guides = pd.read_csv(tables / "expected_hit_guides_aim2.csv")
    bands = pd.read_csv(tables / "aim2_control_bands.csv")
    figure_path = figure_dir(Section.ANNOTATION) / "expected_hit_profiles.png"
    return (
        GENES,
        SCREENS,
        aim1,
        aim2,
        bands,
        caption,
        figure_path,
        guide_median_mismatches,
        guides,
        mo,
        not_scored,
        scored_genes,
    )


@app.cell(hide_code=True)
def _(GENES, mo):
    mo.md(f"""
    # Expected hit profiles

    {", ".join(GENES)}: host genes HPV16 E6/E7 act through. RB1 and PTPN14 are degraded by E7, ZER1
    is the CUL2 substrate receptor E7 uses to do it, UBE3A is the ligase E6 uses to degrade p53, and
    both oncoproteins drive MYC. The results sections show only hits; this supplement shows how
    every screen scored these five, so a non-hit reads as measured rather than missing.
    """)
    return


@app.cell(hide_code=True)
def _(aim1, mo):
    mo.vstack([
        mo.md("## Aim 1: MAGeCK MLE beta and permutation FDR per time point"),
        mo.ui.table(aim1, selection=None, page_size=20),
    ])
    return


@app.cell(hide_code=True)
def _(aim2, mo):
    mo.vstack([
        mo.md(
            "## Aim 2: MAGeCK RRA gene LFC (total-count), with the FDR of the direction it points"
        ),
        mo.ui.table(aim2, selection=None),
    ])
    return


@app.cell(hide_code=True)
def _(bands, guides, mo):
    mo.vstack([
        mo.md("## Guide-by-replicate-pair LFCs and the negative-control bands"),
        mo.ui.table(guides, selection=None, page_size=10),
        mo.ui.table(bands, selection=None),
    ])
    return


@app.cell(hide_code=True)
def _(aim2, guide_median_mismatches, guides, mo):
    _mismatch = guide_median_mismatches(aim2, guides)
    mo.vstack([
        mo.md(f"""
        ## Gene LFC against the median of its guide rows

        MAGeCK can score a gene on fewer observations than its per-guide file lists (`num`
        against `guide_rows`), so the gene point and its dots can disagree. {len(_mismatch)}
        gene-screen pair(s) differ by more than 0.01; they are listed, not reconciled.
        """),
        mo.ui.table(_mismatch, selection=None),
    ])
    return


@app.cell(hide_code=True)
def _(SCREENS, mo, not_scored, scored_genes):
    _missing = not_scored(SCREENS, {s.screen_id: scored_genes(s) for s in SCREENS})
    _text = ", ".join(f"{g} in {s}" for s, g in _missing) if _missing else "none: every screen scored all five"
    mo.md(f"## Not scored\n\n{_text}.")
    return


@app.cell(hide_code=True)
def _(bands, caption, figure_path, mo):
    mo.vstack([
        mo.md("## Figure"),
        mo.image(src=str(figure_path)),
        mo.md(caption(bands).replace("\n", "\n\n")),
    ])
    return


if __name__ == "__main__":
    app.run()
