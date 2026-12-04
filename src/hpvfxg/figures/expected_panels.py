"""The expected-hit supplement: five genes HPV biology predicts, in every screen, hit or not.

Row 1 is the Aim 1 profile row of :mod:`hpvfxg.figures.hit_panels` again, on the same axes and
time-point order, with the five genes drawn over the grey cloud of every Aim 1 hit. Row 2 is one
dot plot per Aim 2 screen. RRA gives no standard error, so a point claims no interval; its guide
observations sit behind it instead. Total-count RRA fold changes sit below zero across the whole
screen, so each panel carries the negative controls' middle half, and a gene reads against that
band rather than against zero alone.

Every layer is drawn from the tables :mod:`hpvfxg.stats.expected` builds, so the figure and the
tables cannot disagree.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from plotnine import (
    aes,
    element_blank,
    element_text,
    facet_wrap,
    geom_line,
    geom_point,
    geom_rect,
    geom_vline,
    ggplot,
    guide_legend,
    guides,
    labs,
    position_jitter,
    scale_color_manual,
    scale_fill_identity,
    scale_size_continuous,
    scale_y_discrete,
    theme,
)

from hpvfxg.figures import theme as hpvtheme
from hpvfxg.figures.compose import screen_title, titled
from hpvfxg.figures.hit_panels import by_screen
from hpvfxg.screens import Screen
from hpvfxg.stats.expected import GENE_COLORS, GENES
from hpvfxg.stats.hits import FDR_THRESHOLD

FIGURE_SIZE = (hpvtheme.DOUBLE_WIDTH, 7.5)
TITLE = "Expected HPV host genes across the five screens"
#: Characters per line of a strip title. The Aim 2 titles wrap as in the Aim 2 figure, where 40
#: left "HFK," on a line of its own.
STRIP_CHARS = 40
AIM2_STRIP_CHARS = 48
#: −log10(FDR) at which point size stops growing. Fixed, so a future hit cannot rescale the rest.
MAX_LOG_FDR = 3.0
#: Vertical jitter of the guide dots. Not 0: plotnine 0.15 tests the seed for truth, so 0 falls
#: back to numpy's unseeded global generator and every rebuild moves the dots.
JITTER_SEED = 1
#: Hollow marker fill: a time point or gene that is not a hit.
HOLLOW = "white"
CAPTION = (
    "Five host genes HPV16 E6/E7 act through (MYC, PTPN14, RB1, UBE3A, ZER1), in every screen.\n"
    "Top: MAGeCK MLE beta over time in CRISPRi (CP-5_2) and CRISPRa (CP-7_2) proliferation, on the "
    "axes of the Aim 1 profile row; grey lines are every Aim 1 hit. A filled marker is a hit at that "
    f"time point (permutation FDR < {FDR_THRESHOLD:g}), a hollow one is not.\n"
    "Bottom: MAGeCK RRA gene log fold change, total-count normalization, in CRISPRi fresh (CP-12_1), "
    "CRISPRi frozen (CP-13_1) and CRISPRa frozen (CP-14_1) anoikis resistance. Point size is "
    "−log10(FDR) for the direction the fold change points; small dots are the gene's "
    "guide-by-replicate-pair fold changes. Total-count fold changes sit below zero across each "
    "screen, so the shaded band is the middle half of the non-targeting and intergenic control "
    "features, its line their median ({medians}); the dashed line is zero. No gene is an Aim 2 hit."
)


def caption(bands: pd.DataFrame) -> str:
    """:data:`CAPTION` with each Aim 2 screen's control median read from ``bands``."""
    medians = "; ".join(f"{s} {m:.2f}" for s, m in zip(bands["screen"], bands["median"], strict=True))
    return CAPTION.format(medians=medians)


def _theme(*, legend: bool, top: bool = False) -> theme:
    # Every panel carries the whole figure's size, as in hit_panels: plotnine lays each plot out at
    # its own size before the composition resizes it.
    return hpvtheme.paper_theme(figure_size=FIGURE_SIZE) + theme(
        legend_position="bottom" if legend else "none",
        strip_text=element_text(weight="normal"),
        strip_background=element_blank(),
        plot_title=element_text(weight="normal"),
        plot_margin_top=0.05 if top else None,
    )


def profile_plot(
    screens: Sequence[Screen],
    aim1: pd.DataFrame,
    calls: Mapping[str, pd.DataFrame],
    union: Mapping[str, pd.DataFrame],
) -> ggplot:
    """Beta over time: the five genes coloured, every Aim 1 hit in grey behind them."""
    strips = {s: screen_title(s, STRIP_CHARS) for s in screens}
    cloud, genes = {}, {}
    for screen in screens:
        hit_genes = set(union[screen.screen_id].loc[lambda u: ~u["is_control"].astype(bool), "gene"])
        frame = calls[screen.screen_id]
        cloud[screen] = frame.loc[frame["gene"].isin(sorted(hit_genes)), ["gene", "timepoint", "beta"]]
        genes[screen] = aim1.loc[aim1["screen"] == screen.screen_id]
    cloud_frame = by_screen(cloud, strips)
    gene_frame = by_screen(genes, strips)
    gene_frame["gene"] = pd.Categorical(gene_frame["gene"], categories=list(GENES))
    gene_frame["fill"] = [GENE_COLORS[g] if h else HOLLOW for g, h in zip(gene_frame["gene"], gene_frame["hit"], strict=True)]
    return (
        ggplot(gene_frame, aes("timepoint", "beta"))
        + geom_line(aes(group="gene"), data=cloud_frame, color=hpvtheme.NOT_A_HIT_COLOR, size=0.25, alpha=0.45)
        + geom_line(aes(group="gene", color="gene"), size=0.7)
        + geom_point(aes(color="gene", fill="fill"), size=1.8, stroke=0.6)
        + facet_wrap("panel", scales="free_x")
        + scale_color_manual(values=GENE_COLORS, limits=list(GENES), name="Gene")
        + scale_fill_identity()
        + labs(x="Time point", y="MAGeCK MLE beta", title="Aim 1: beta over time")
        + _theme(legend=False, top=True)
    )


def forest_plot(
    screens: Sequence[Screen], aim2: pd.DataFrame, guides_frame: pd.DataFrame, bands: pd.DataFrame
) -> ggplot:
    """Gene LFC per Aim 2 screen, sized by −log10(FDR), over guide dots and the control band."""
    strips = {s.screen_id: screen_title(s, AIM2_STRIP_CHARS) for s in screens}
    order = list(strips.values())
    # Top to bottom in GENES order.
    gene_levels = list(reversed(GENES))

    def tidy(frame: pd.DataFrame) -> pd.DataFrame:
        frame = frame.copy()
        frame["panel"] = pd.Categorical([strips[s] for s in frame["screen"]], categories=order)
        if "gene" in frame:
            frame["gene"] = pd.Categorical(frame["gene"], categories=gene_levels)
        return frame

    points = tidy(aim2)
    points["log_fdr"] = np.minimum(-np.log10(points["fdr"].clip(lower=1e-300)), MAX_LOG_FDR)
    points["fill"] = [GENE_COLORS[g] if h else HOLLOW for g, h in zip(points["gene"], points["hit"], strict=True)]
    band = tidy(bands)
    return (
        ggplot(points, aes("lfc", "gene"))
        + geom_rect(
            aes(xmin="q25", xmax="q75"), data=band, inherit_aes=False,
            ymin=-np.inf, ymax=np.inf, fill=hpvtheme.STRIP_FILL, color="none",
        )
        + geom_vline(aes(xintercept="median"), data=band, color=hpvtheme.NOT_A_HIT_COLOR, size=0.6)
        + geom_vline(xintercept=0, linetype="dashed", color=hpvtheme.SUBTITLE_COLOR, size=0.4)
        + geom_point(
            aes(color="gene"), data=tidy(guides_frame), size=0.6, alpha=0.55,
            position=position_jitter(width=0, height=0.15, random_state=JITTER_SEED),
        )
        + geom_point(aes(color="gene", fill="fill", size="log_fdr"), stroke=0.8)
        + facet_wrap("panel", nrow=1)
        + scale_color_manual(values=GENE_COLORS, limits=list(GENES), name="Gene")
        + scale_fill_identity()
        + scale_size_continuous(limits=(0, MAX_LOG_FDR), range=(1.5, 4.5), name="−log10(FDR)")
        + scale_y_discrete(limits=gene_levels)
        + guides(color=guide_legend(order=1), size=guide_legend(order=2))
        + labs(x="MAGeCK RRA gene log fold change", y="", title="Aim 2: gene fold change against negative controls")
        + _theme(legend=True)
    )


def expected_figure(
    aim1_screens: Sequence[Screen],
    aim2_screens: Sequence[Screen],
    aim1: pd.DataFrame,
    aim2: pd.DataFrame,
    guides_frame: pd.DataFrame,
    bands: pd.DataFrame,
    calls: Mapping[str, pd.DataFrame],
    union: Mapping[str, pd.DataFrame],
) -> Figure:
    """Row 1 over row 2, titled."""
    top = profile_plot(aim1_screens, aim1, calls, union)
    bottom = forest_plot(aim2_screens, aim2, guides_frame, bands)
    return titled(top / bottom, TITLE, FIGURE_SIZE)


__all__ = ["CAPTION", "FIGURE_SIZE", "caption", "expected_figure", "forest_plot", "profile_plot"]
