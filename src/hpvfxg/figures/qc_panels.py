"""Print QC panels for the manuscript's screen-description section.

Drawn with plotnine. It renders through matplotlib, so the vector output and the deterministic
bytes are unchanged, and its grammar suits this data: every view is one tidy row per sample, and
the cross-screen comparisons are facets rather than four hand-built subplots.

Every view covers exactly the samples a screen's ``metadata.json`` declares, read from its
``mageck_counts.txt``. One encoding per variable throughout: donor is colour, sample role is
marker shape.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from plotnine import (
    aes,
    coord_equal,
    element_text,
    geom_abline,
    geom_col,
    geom_hline,
    geom_line,
    geom_point,
    geom_text,
    ggplot,
    guide_legend,
    guides,
    labs,
    scale_color_manual,
    scale_fill_manual,
    scale_shape_manual,
    scale_x_continuous,
    scale_x_discrete,
    scale_y_continuous,
    scale_y_log10,
    theme,
)

from hpvfxg.figures import theme as hpvtheme
from hpvfxg.figures.compose import screen_title, titled
from hpvfxg.io.local import qc_samples, sample_columns
from hpvfxg.qc.counts import lorenz_curve, pca_coordinates
from hpvfxg.screens import (
    SCREENS,
    Screen,
    chronological_key,
    donor_label,
    donor_of_sample,
    sample_role,
    standard_label,
)

#: Reads per guide below which a sample is flagged. The upstream report drew this line. It is a
#: sequencing-depth threshold, unrelated to the cells-per-sgRNA the screens were designed around.
LOW_COVERAGE_READS = 100

#: Fixed 0-1 axis for the fractions and the Gini index, so a bar or a curve on one screen is
#: comparable with one on another without reading the ticks.
UNIT_AXIS = {"limits": (0, 1), "breaks": (0, 0.25, 0.5, 0.75, 1), "expand": (0, 0, 0.02, 0)}

#: Fixed log axis for median reads per guide, common to every screen. The lowest median in the
#: corpus is 56 (CP-13_1 D84_1), so a floor of 1 would leave an empty decade under every point.
DEPTH_AXIS = {"limits": (10, 10_000), "breaks": (10, 100, 1_000, 10_000)}

#: Characters of panel title across one row of a cross-screen figure, shared among its panels:
#: 45 each over two panels, 30 over three.
ROW_TITLE_CHARS = 90


def _donor_names(frame: pd.DataFrame) -> pd.Series:
    return pd.Series([donor_label(d) for d in frame["donor"]], index=frame.index)


def _label_order(screen: Screen) -> list[str]:
    """Standard labels for the QC sample set, in time order."""
    return [standard_label(s) for s in sorted(qc_samples(screen), key=chronological_key)]


def _ordered(frame: pd.DataFrame, screen: Screen) -> pd.DataFrame:
    order = _label_order(screen)
    out = frame.copy()
    out["donor_name"] = _donor_names(out)
    out["label"] = pd.Categorical(out["label"], categories=order, ordered=True)
    return out.sort_values("label").reset_index(drop=True)


def _sparse_labels(x: np.ndarray, y: np.ndarray, labels: list[str], *, threshold: float = 0.09):
    """Blank the label on any point that would collide with one already placed.

    Samples that behave alike land on top of each other, which is the projection working and also
    where labels stop being readable. Repulsion was tried and does not help here: with eight
    near-coincident points it only trades overlap for leader lines through the text. The print
    figure shows the structure; the review notebook puts every label on hover.
    """
    span_x = float(np.ptp(x)) or 1.0
    span_y = float(np.ptp(y)) or 1.0
    placed: list[tuple[float, float]] = []
    out: list[str] = []
    for xi, yi, name in zip(x, y, labels, strict=True):
        clear = all(
            abs(px - xi) / span_x > threshold or abs(py - yi) / span_y > threshold
            for px, py in placed
        )
        out.append(name if clear else "")
        if clear:
            placed.append((float(xi), float(yi)))
    return out


def _donor_scales():
    palette = hpvtheme.donor_palette()
    return [
        scale_color_manual(values=palette, name="Donor"),
        scale_fill_manual(values=palette, name="Donor"),
    ]


def pca_plot(screen: Screen, counts: pd.DataFrame, *, title: str = "Counts PCA") -> ggplot:
    """PC1 against PC2 of log10 median-normalized counts, one point per declared sample.

    One unit of PC1 is drawn the same length as one unit of PC2, so a distance on the panel is a
    distance in the projection. Points are not joined. A line between timepoints asserts a path
    through a space whose axes are fitted to this sample set, and on a screen whose samples span
    two arms it would draw one timecourse across two experiments.
    """
    coordinates, variance = pca_coordinates(counts)
    coordinates["label"] = [standard_label(s) for s in coordinates["sample"]]
    frame = _ordered(coordinates, screen)
    frame["text"] = _sparse_labels(
        frame["PC1"].to_numpy(dtype=float),
        frame["PC2"].to_numpy(dtype=float),
        [str(s) for s in frame["label"]],
    )
    return (
        ggplot(frame, aes("PC1", "PC2", color="donor_name", shape="role"))
        + geom_point(size=2.4, stroke=0)
        + geom_text(
            aes(label="text"), size=4.4, color="#5a6570",
            nudge_y=float(np.ptp(frame["PC2"])) * 0.045, show_legend=False,
        )
        + scale_shape_manual(values=hpvtheme.ROLE_SHAPES, name="Role")
        + _donor_scales()[0]
        + coord_equal()
        + guides(color="none")
        + labs(
            x=f"PC1 ({variance[0]:.1f}% variance)",
            y=f"PC2 ({variance[1]:.1f}% variance)" if len(variance) > 1 else "PC2",
            title=title,
        )
        + hpvtheme.paper_theme(figure_size=(3.5, 2.9))
        + theme(legend_position="bottom")
    )


def lorenz_frame(counts: pd.DataFrame) -> pd.DataFrame:
    """Thinned Lorenz curves for every sample, one row per plotted point."""
    rows = []
    for name in sample_columns(counts):
        guide_fraction, read_fraction = lorenz_curve(counts[name])
        # Thin to ~600 points per curve, which is smooth at print size, but always keep the last
        # point. A plain [::step] drops it, and on a bottlenecked sample the last fraction of a
        # percent of guides holds most of the reads: CP-14_1 D84_1's curve stopped at 25% of reads.
        step = max(1, len(guide_fraction) // 600)
        keep = np.unique(np.r_[np.arange(0, len(guide_fraction), step), len(guide_fraction) - 1])
        rows.append(
            pd.DataFrame(
                {
                    "sample": name,
                    "label": standard_label(name),
                    "donor": donor_of_sample(name),
                    "guide_fraction": guide_fraction[keep],
                    "read_fraction": read_fraction[keep],
                }
            )
        )
    frame = pd.concat(rows, ignore_index=True)
    frame["donor_name"] = _donor_names(frame)
    return frame


def lorenz_plot(counts: pd.DataFrame, *, title: str = "Lorenz curves") -> ggplot:
    """Lorenz curves for every declared sample on one square 0-1 panel, coloured by donor."""
    return (
        ggplot(
            lorenz_frame(counts),
            aes("guide_fraction", "read_fraction", color="donor_name", group="label"),
        )
        + geom_abline(slope=1, intercept=0, linetype="dashed", color="#adb5bd", size=0.35)
        + geom_line(size=0.45, alpha=0.85)
        + _donor_scales()[0]
        + scale_x_continuous(**UNIT_AXIS)
        + scale_y_continuous(**UNIT_AXIS)
        + coord_equal()
        + labs(x="Fraction of guides", y="Fraction of reads", title=title)
        + hpvtheme.paper_theme(figure_size=(3.5, 2.9))
    )


def gini_plot(screen: Screen, metrics: pd.DataFrame, *, title: str = "Guide inequality") -> ggplot:
    """Gini index per declared sample, in time order, coloured by donor, on a fixed 0-1 axis."""
    frame = _ordered(metrics, screen)
    return (
        ggplot(frame, aes("label", "gini_index", fill="donor_name"))
        + geom_col(width=0.74)
        + _donor_scales()[1]
        + scale_x_discrete(limits=_label_order(screen))
        + scale_y_continuous(**UNIT_AXIS)
        + labs(x="", y="Gini index", title=title)
        + hpvtheme.paper_theme(figure_size=(3.5, 2.9))
        + theme(axis_text_x=_rotated(), legend_position="bottom", legend_box="horizontal")
    )


def depth_plot(screen: Screen, metrics: pd.DataFrame, *, title: str = "Reads per guide") -> ggplot:
    """Median reads per guide per declared sample, log axis, with the low-depth line marked.

    Dots, not bars. A bar on a log axis has no baseline to grow from - its length depends on
    wherever the axis happens to start - and drawing one from zero asks for log10(0). The dashed
    line needs no caption: it crosses the 100 tick of the axis.
    """
    frame = _ordered(metrics, screen)
    return (
        ggplot(frame, aes("label", "median_reads_per_guide", color="donor_name"))
        + geom_hline(yintercept=LOW_COVERAGE_READS, color="#c1121f", linetype="dashed", size=0.4)
        + geom_point(size=2.4, stroke=0)
        + _donor_scales()[0]
        + scale_x_discrete(limits=_label_order(screen))
        + scale_y_log10(**DEPTH_AXIS)
        + labs(x="", y="Median reads per guide", title=title)
        + hpvtheme.paper_theme(figure_size=(3.5, 2.9))
        + theme(axis_text_x=_rotated())
    )


def _rotated():
    from plotnine import element_text

    return element_text(rotation=90, size=6.5, va="top")


def _no_legend(plot: ggplot) -> ggplot:
    return plot + theme(legend_position="none")


def screen_qc_figure(screen: Screen, counts: pd.DataFrame, metrics: pd.DataFrame) -> Figure:
    """The four QC views for one screen, composed under the screen's standard title.

    ``|`` places plots side by side and ``/`` stacks them. Panels are titled by their metric alone;
    the screen is named once, by the figure title.

    plotnine has no guide collection across a composition, so each key is drawn once, where it
    belongs: marker shape on the PCA, which is the only panel that uses it, and donor colour under
    the Gini panel. A screen whose QC samples are all timepoints has no shape to explain, and its
    PCA carries no key.
    """
    pca = pca_plot(screen, counts)
    if len({sample_role(s) for s in qc_samples(screen)}) < 2:
        pca = _no_legend(pca)
    room = theme(plot_margin_top=0.08)
    top = (pca + room) | (_no_legend(lorenz_plot(counts)) + room)
    bottom = gini_plot(screen, metrics) | _no_legend(depth_plot(screen, metrics))
    return titled(top / bottom, screen_title(screen), (hpvtheme.DOUBLE_WIDTH, 6.6))


#: The cross-screen rows: the two Aim 1 MLE timecourses, then the three Aim 2 RRA screens.
CROSS_SCREEN_ROWS = (("CP-5_2", "CP-7_2"), ("CP-12_1", "CP-13_1", "CP-14_1"))

#: Panels that carry a key in a cross-screen figure. Donor colour goes once, on the last panel;
#: the role shapes are only told apart on the Aim 1 screens, so that key goes on CP-7_2. The PCA
#: builder hides its colour key for the per-screen figure, where it sits under the Gini panel, so
#: the donor key panel turns it back on.
DONOR_KEY_PANEL = "CP-14_1"
ROLE_KEY_PANEL = "CP-7_2"


def cross_screen_figure(
    build: Callable[[Screen, str], ggplot], *, figure_size: tuple[float, float], role_key: bool = False
) -> ggplot:
    """One QC view across the five screens, one panel each, titled by the screen's standard title.

    This is the view the per-screen figures cannot give, and the comparison the manuscript makes.
    ``build(screen, title)`` is one of the per-screen panel builders, partially applied to its
    data by the caller; the rows follow CROSS_SCREEN_ROWS. A facet grid was the first candidate
    and cannot do this: it fills rows in order, so it cannot put two panels over three, and it
    cannot give five PCAs equal units each on its own axes.
    """
    rows = []
    for ids in CROSS_SCREEN_ROWS:
        panels = []
        for screen_id in ids:
            screen = SCREENS[[s.screen_id for s in SCREENS].index(screen_id)]
            # Titled by the experiment, not the id, in plain weight: five bold titles in one
            # figure out-shout the data.
            panel = build(screen, screen_title(screen, ROW_TITLE_CHARS // len(ids))) + theme(
                plot_title=element_text(weight="normal")
            )
            if screen_id == DONOR_KEY_PANEL:
                panel = (
                    panel
                    + guides(color=guide_legend(), fill=guide_legend(), shape="none")
                    + theme(legend_position="bottom")
                )
            elif role_key and screen_id == ROLE_KEY_PANEL:
                panel = panel + guides(color="none") + theme(legend_position="bottom")
            else:
                panel = _no_legend(panel)
            panels.append(panel)
        row = panels[0]
        for panel in panels[1:]:
            row = row | panel
        rows.append(row)
    return (rows[0] / rows[1]) + theme(figure_size=figure_size)
