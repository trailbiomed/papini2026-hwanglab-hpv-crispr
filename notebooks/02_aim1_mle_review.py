"""Narrative review of the Aim 1 section: the two MAGeCK MLE growth screens.

Thin on purpose. Every number and figure here is read from the committed outputs that
`scripts/analysis/02_aim1_mle.py` produced. Nothing is derived in this file, so the notebook and
the manuscript cannot drift apart.

    uv run marimo edit notebooks/02_aim1_mle_review.py
    uv run marimo run notebooks/02_aim1_mle_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="Aim 1 review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import marimo as mo
    import pandas as pd

    from hpvfxg.paths import Section, figure_dir, table_dir

    tables = table_dir(Section.HITS)
    counts = pd.read_csv(tables / "aim1_hits_per_timepoint.csv")
    union = pd.read_csv(tables / "aim1_union_hits.csv")
    scored = pd.read_csv(tables / "aim1_scored_genes.csv").set_index("scored_by")["genes"]
    return Section, counts, figure_dir, mo, scored, union


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        # Aim 1: growth screens

        CRISPRi (CP-5_2, Dolcetto) and CRISPRa (CP-7_2, Calabrese) in HPV16 E6/E7-immortalized
        primary keratinocytes, passaged continuously to D60 and scored with MAGeCK MLE against a
        D24 baseline. A gene is a hit at a time point when its permutation FDR is below 0.05; its
        selection is the sign of that time point's beta. Control and unassigned features, whose
        names carry an underscore, are counted apart from genes and never labelled.
        """
    )
    return


@app.cell(hide_code=True)
def _(Section, figure_dir, mo, scored):
    mo.image(
        src=str(figure_dir(Section.HITS) / "aim1_mle_panel.png"),
        alt="Aim 1 hits: counts per time point, hit profiles, and paired D60 ranks",
        caption=(
            "Rows 1-2: CRISPRi left, CRISPRa right. Row 1, gene hits per time point by selection, "
            "with the common-essential count as triangles. Row 2, beta over time for every gene "
            "that is a hit at any time point; common essentials dashed. Row 3, each gene's D60 "
            "rank in one screen against its rank in the other, for the directions that mean the "
            "same thing: CRISPRi depletion against CRISPRa enrichment (supports immortalization), "
            "and CRISPRi enrichment against CRISPRa depletion (restricts); CRISPRi hits are "
            "circles, CRISPRa hits triangles, coloured by selection. Row 3 pairs the "
            f"{scored['both']:,} genes both libraries score, controls excluded; "
            f"{scored['CRISPRi only']:,} genes are scored by CRISPRi only and "
            f"{scored['CRISPRa only']:,} by CRISPRa only, and a hit among those has no partner "
            "to pair with."
        ),
        width=900,
    )
    return


@app.cell(hide_code=True)
def _(counts, mo):
    mo.ui.table(counts, selection=None, label="Hits per time point and selection")
    return


@app.cell(hide_code=True)
def _(mo, union):
    mo.ui.table(
        union,
        selection=None,
        label="Union of hits across time points, one row per screen, feature and selection",
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        ## What the panels show

        **CRISPRi recovers the common essentials; CRISPRa does not.** Most CRISPRi depletion hits
        are DepMap common essentials at every time point, which is what a proliferation screen
        should find when it silences genes. Activation does not deplete essentials, and the
        CRISPRa counts carry almost none.

        **No gene is a hit in both screens in a complementary direction at D60.** Neither paired
        panel has a star. That is a result of the screens, not of the plot.
        """
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        ## Composite rank

        The Aim 1 notebook's ranking, per screen and selection, over the time course: hit count
        (more is better), best FDR (lower) and |best beta| (larger), each an average-tied rank
        scaled to 0-100 with 100 best, and `screen_rank` their mean. It sits beside `d60_rank`,
        which ranks every scored gene at D60 alone.

        **Control features are not ranked.** The Aim 1 notebook ranked them with the genes, so its
        numbers differ where a list holds control hits: CRISPRi positive selection (CP-5_2) has 4
        among 42 hits, which moved a component rank by up to 5.8 points when measured against the
        notebook's published output in planning. The other three lists differ only in rounding.
        """
    )
    return


@app.cell(hide_code=True)
def _(mo, union):
    _columns = ["gene", "screen_rank", "hit_count", "hit_count_rank", "best_fdr", "best_fdr_rank",
                "best_beta", "best_beta_rank", "common_essential"]
    _tabs = {}
    for (_screen, _selection), _rows in union.loc[~union["is_control"]].groupby(["screen", "selection"]):
        _top = _rows.sort_values("screen_rank", ascending=False).head(20)[_columns]
        _tabs[f"{_screen} {_selection} ({len(_rows)} genes)"] = mo.ui.table(
            _top.round(2), selection=None, pagination=False
        )
    mo.vstack([mo.md("Top 20 gene hits by `screen_rank`, per screen and selection."), mo.ui.tabs(_tabs)])
    return


if __name__ == "__main__":
    app.run()
