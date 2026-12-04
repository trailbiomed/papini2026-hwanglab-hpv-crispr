"""Narrative review of the screen QC section.

Thin on purpose. Every number and figure here is read from the committed outputs that
`scripts/analysis/01_screen_qc.py` produced, or computed by calling into `hpvfxg`. Nothing is
derived in this file, so the notebook and the manuscript cannot drift apart.

    uv run marimo edit notebooks/01_screen_qc_review.py
    uv run marimo run notebooks/01_screen_qc_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="Screen QC review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import marimo as mo
    import pandas as pd

    from hpvfxg.figures import qc_interactive
    from hpvfxg.io.local import read_qc_counts
    from hpvfxg.paths import Section, figure_dir, table_dir
    from hpvfxg.qc.counts import pca_coordinates
    from hpvfxg.screens import SCREENS, get, standard_label

    table = pd.read_csv(table_dir(Section.QC) / "sample_metrics.csv")
    return (
        SCREENS, Section, figure_dir, get, mo, pd, pca_coordinates, qc_interactive,
        read_qc_counts, standard_label, table,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        # Screen QC

        Five genome-wide CRISPR screens in HPV16 E6/E7-immortalized primary human foreskin
        keratinocytes from two donors. This page reviews library representation, whether the
        selections selected, and how the two donors compare.

        Donors are compared here rather than through a formal concordance analysis, so the counts
        PCA and the metrics table below carry that comparison for the paper.
        """
    )
    return


@app.cell(hide_code=True)
def _(SCREENS, mo, pd):
    mo.ui.table(
        pd.DataFrame(
            [
                {
                    "screen": s.screen_id,
                    "aim": "growth" if s.aim.value == "aim1" else "anoikis",
                    "modality": s.modality.value,
                    "library": s.library_name,
                    "engine": s.engine.value.upper(),
                    "contrast": s.comparison_label or f"{s.baseline} baseline, betas to D60",
                }
                for s in SCREENS
            ]
        ),
        selection=None,
        label="The five screens",
    )
    return


@app.cell(hide_code=True)
def _(mo, table):
    screen_choice = mo.ui.dropdown(
        options=sorted(table["screen"].unique()),
        value="CP-5_2",
        label="Screen",
    )
    screen_choice
    return (screen_choice,)


@app.cell(hide_code=True)
def _(Section, figure_dir, mo, screen_choice):
    mo.image(
        src=str(figure_dir(Section.QC) / f"{screen_choice.value}.png"),
        alt=f"QC panels for {screen_choice.value}",
        caption=(
            f"{screen_choice.value}: counts PCA, Lorenz curves, guide inequality and reads per "
            "guide. Colour is donor throughout; in the PCA, marker shape separates the pDNA "
            "library from selection timepoints."
        ),
        width=900,
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        ### Interactive view

        The same data as the panels above. Hover any point for its sample, and for the source
        label the screen actually used. The print figure labels only the points it can label
        legibly; here every one is identifiable, which is the one thing a static figure cannot do.
        """
    )
    return


@app.cell(hide_code=True)
def _(
    get, pca_coordinates, qc_interactive, read_qc_counts, screen_choice, standard_label, table,
):
    _screen = get(screen_choice.value)
    _coords, _variance = pca_coordinates(read_qc_counts(_screen))
    _coords["label"] = [standard_label(s) for s in _coords["sample"]]
    _rows = table[table["screen"] == screen_choice.value]

    (
        qc_interactive.pca_chart(_coords, screen_choice.value, list(_variance))
        | qc_interactive.metric_chart(_rows, screen_choice.value, "gini_index", "Gini index")
    )
    return


@app.cell(hide_code=True)
def _(mo, screen_choice, table):
    rows = table[table["screen"] == screen_choice.value]
    mo.ui.table(
        rows.drop(columns=["screen", "aim", "modality"]),
        selection=None,
        label=f"{screen_choice.value} per-sample metrics",
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(
        """
        ## What the panels show

        **Selection is visible as a rise in inequality.** On both Aim 1 timecourses the Gini index
        rises from the plasmid pool to the last passage, with small step-to-step reversals, and
        the PCA moves away from the library over the same span. That spread is the screen working,
        not a library problem.

        **The frozen anoikis arms are severely bottlenecked.** By the late timepoint a small
        fraction of guides holds most of the reads, and on three late frozen samples the median
        guide sees fewer than 100 reads despite tens of millions in total. Any hit list from these
        screens has to be read against that.

        **Sequencing depth is not the same as screen power.** The reads-per-guide panel reports
        read depth. The >500x the screens were designed around is cells per sgRNA carried through
        selection, which no counts matrix can measure.
        """
    )
    return


@app.cell(hide_code=True)
def _(qc_interactive, table):
    qc_interactive.cross_screen_chart(table, "gini_index", "Gini index")
    return


@app.cell(hide_code=True)
def _(mo, table):
    timepoints = table[table["role"] == "timepoint"]
    summary = (
        timepoints.groupby("screen")
        .agg(
            samples=("sample", "count"),
            min_median_reads_per_guide=("median_reads_per_guide", "min"),
            max_median_reads_per_guide=("median_reads_per_guide", "max"),
            min_gini=("gini_index", "min"),
            max_gini=("gini_index", "max"),
        )
        .round(2)
        .reset_index()
    )
    mo.ui.table(summary, selection=None, label="Declared timepoints, all screens")
    return


if __name__ == "__main__":
    app.run()
