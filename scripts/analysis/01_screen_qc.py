"""Screen QC: library representation, selection, and the donor comparison.

Reads committed counts only. Writes one figure per screen, three cross-screen figures and one
cross-screen table.

    uv run python scripts/analysis/01_screen_qc.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import matplotlib

matplotlib.use("Agg")

import pandas as pd

from hpvfxg.figures import qc_panels, theme
from hpvfxg.io.local import read_qc_counts, sample_columns, undeclared_sample_columns
from hpvfxg.paths import Section, figure_dir, table_dir
from hpvfxg.qc.counts import qc_metrics
from hpvfxg.screens import REPO_ROOT, SCREENS, Screen

#: Cross-screen views: the file stem, the per-screen builder it composes, its height in inches,
#: and whether it is the view that carries the role-shape key.
CROSS_SCREEN_VIEWS = (
    ("pca", "pca", 5.6, True),
    ("gini_index", "gini", 5.2, False),
    ("lorenz", "lorenz", 5.2, False),
)


def metrics_for(screen: Screen, counts: pd.DataFrame) -> pd.DataFrame:
    """Per-sample metrics for one screen's declared samples, tagged with the screen."""
    frame = qc_metrics(counts)
    frame.insert(0, "screen", screen.screen_id)
    frame.insert(1, "aim", screen.aim.value)
    frame.insert(2, "modality", screen.modality.value)
    return frame


def main() -> int:
    theme.use()
    figures = figure_dir(Section.QC)
    tables = table_dir(Section.QC)

    all_counts: dict[str, pd.DataFrame] = {}
    all_metrics: list[pd.DataFrame] = []

    for screen in SCREENS:
        # mageck_counts.txt, restricted to the samples this screen's metadata declares, less any
        # documented QC exclusion.
        counts = read_qc_counts(screen)
        metrics = metrics_for(screen, counts)
        all_counts[screen.screen_id] = counts
        all_metrics.append(metrics)

        figure = qc_panels.screen_qc_figure(screen, counts, metrics)
        written = theme.save(figure, figures / screen.screen_id)

        timepoints = metrics[metrics["role"] == "timepoint"]
        dropped = undeclared_sample_columns(screen)
        print(
            f"{screen.screen_id:<9} {len(sample_columns(counts)):>2} QC samples, "
            f"{len(dropped):>2} undeclared columns excluded, "
            f"gini {timepoints['gini_index'].min():.2f}-{timepoints['gini_index'].max():.2f}, "
            f"median reads/guide {timepoints['median_reads_per_guide'].min():.0f}-"
            f"{timepoints['median_reads_per_guide'].max():.0f}"
        )
        if screen.qc_excluded:
            print(f"   held out of QC: {', '.join(screen.qc_excluded)}")
            print(f"   reason: {screen.qc_exclusion_reason}")
        for path in written:
            print(f"   {path.relative_to(REPO_ROOT)}")

    table = pd.concat(all_metrics, ignore_index=True)

    # The comparisons the manuscript makes are between screens, which no per-screen figure shows.
    builders = {
        "pca": lambda s, t: qc_panels.pca_plot(s, all_counts[s.screen_id], title=t),
        "gini": lambda s, t: qc_panels.gini_plot(s, table.loc[table["screen"] == s.screen_id], title=t),
        "lorenz": lambda s, t: qc_panels.lorenz_plot(all_counts[s.screen_id], title=t),
    }
    for stem, builder, height, role_key in CROSS_SCREEN_VIEWS:
        figure = qc_panels.cross_screen_figure(
            builders[builder], figure_size=(theme.DOUBLE_WIDTH, height), role_key=role_key
        )
        for path in theme.save(figure, figures / f"across_screens_{stem}"):
            print(f"   {path.relative_to(REPO_ROOT)}")

    # Round floats so a rebuild on another machine is not a diff of trailing bits.
    for column in table.select_dtypes("float").columns:
        table[column] = table[column].round(4)
    out = tables / "sample_metrics.csv"
    table.to_csv(out, index=False, lineterminator="\n")
    print(f"\n{len(table)} samples across {table['screen'].nunique()} screens")
    print(f"   {out.relative_to(REPO_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
