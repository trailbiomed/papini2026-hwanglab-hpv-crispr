"""Narrative review of the Aim 2 section: the three MAGeCK RRA anoikis-resistance comparisons.

Thin on purpose. Every number and figure here is read from the committed outputs that
`scripts/analysis/03_aim2_rra.py` produced. Nothing is derived in this file, so the notebook and
the manuscript cannot drift apart.

    uv run marimo edit notebooks/03_aim2_rra_review.py
    uv run marimo run notebooks/03_aim2_rra_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="Aim 2 review")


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
    counts = pd.read_csv(tables / "aim2_hits_per_screen.csv")
    union = pd.read_csv(tables / "aim2_union_hits.csv")
    scored = pd.read_csv(tables / "aim2_scored_genes.csv").set_index("scored_by")["genes"]
    return Section, counts, figure_dir, mo, scored, union


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        # Aim 2: anoikis-resistance screens

        Three MAGeCK RRA comparisons in HPV16 E6/E7 HFK, each scored on total-count normalization:
        CRISPRi on freshly transduced cells (CP-12_1, fresh D43 vs D26), and CRISPRi and CRISPRa on
        cells frozen from Aim 1 at D60 (CP-13_1, frozen D84/88 vs D70/74; CP-14_1, frozen D84 vs
        D70). A gene is a hit in a direction when that direction's FDR is below 0.05. Control and
        unassigned features, whose names carry an underscore, are counted apart and never drawn.
        """
    )
    return


@app.cell(hide_code=True)
def _(Section, figure_dir, mo, scored):
    mo.image(
        src=str(figure_dir(Section.HITS) / "aim2_rra_panel.png"),
        alt="Aim 2 hits: MAGeCK RRA rank against -log10(FDR) for three comparisons",
        caption=(
            "Rows: CRISPRi fresh, CRISPRi frozen, CRISPRa frozen. Columns: depletion (neg), "
            "enrichment (pos). x is MAGeCK's own RRA rank for that direction, which orders by RRA "
            "score rather than FDR, so -log10(FDR) is not monotone along it, and FDRs tie in flat "
            "runs. Hits (FDR < 0.05) are coloured by selection, common essentials drawn as +, "
            "and the top 10 hits by rank labelled. Both frozen depletion panels have no hits. "
            f"The CRISPRi library scores {scored['CRISPRi only'] + scored['both']:,} genes and "
            f"the CRISPRa library {scored['CRISPRa only'] + scored['both']:,}; "
            f"{scored['both']:,} are scored by both."
        ),
        width=900,
    )
    return


@app.cell(hide_code=True)
def _(counts, mo):
    mo.ui.table(counts, selection=None, label="Hits per screen and direction")
    return


@app.cell(hide_code=True)
def _(mo, union):
    mo.ui.table(
        union,
        selection=None,
        label="Union of hits across the three comparisons; blank where a library does not target the gene",
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        ## What the panels show

        **The fresh CRISPRi screen recovers common essentials in depletion.** Most of CP-12_1's
        depletion hits are DepMap common essentials, as a screen run on freshly transduced cells
        should find. The frozen screens, started from cells already selected through Aim 1,
        call no depletion hits at all.

        **Three genes repeat across the CRISPRi screens.** CHUK, IRF6 and KDF1 are enrichment hits
        in both the fresh and the frozen CRISPRi comparison, and are the only genes called in more
        than one.
        """
    )
    return


if __name__ == "__main__":
    app.run()
