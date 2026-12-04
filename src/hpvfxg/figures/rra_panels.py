"""The Aim 2 figure: the three anoikis-resistance comparisons, ranked as MAGeCK RRA ranks them.

Three rows (CRISPRi fresh, CRISPRi frozen, CRISPRa frozen) by two columns (depletion, enrichment),
drawn as one faceted plot so all six panels share the y axis and one legend sits centred beneath.
Each panel plots a gene's MAGeCK RRA rank for its direction against −log10(FDR). The rank orders
by RRA score, not by FDR, so the points do not fall on a monotone curve; that is how the engine
scores, not a plotting error. Every panel is a view of :func:`hpvfxg.stats.rra.calls`, so the
figure and the tables cannot disagree about what a hit is. Control features are never drawn.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from plotnine import (
    aes,
    element_blank,
    element_text,
    facet_wrap,
    geom_point,
    geom_text,
    ggplot,
    labs,
    scale_color_manual,
    scale_shape_manual,
    scale_size_manual,
    scale_x_log10,
    scale_y_continuous,
    theme,
)

from hpvfxg.figures import theme as hpvtheme
from hpvfxg.figures.compose import label_room, screen_title
from hpvfxg.screens import Screen
from hpvfxg.stats.hits import FDR_THRESHOLD, NEG, POS
from hpvfxg.stats.rra import SELECTIONS

#: Hits of each panel labelled.
TOP_LABELLED = 10
#: Characters per strip line: two panels share the double-column width.
STRIP_CHARS = 48
FIGURE_SIZE = (hpvtheme.DOUBLE_WIDTH, 9.0)

DIRECTION_WORDS = {NEG: "Depletion", POS: "Enrichment"}
NOT_A_HIT = "Not a hit"
HIT_LABELS = {NEG: "Depletion hit", POS: "Enrichment hit"}
STATUS_COLORS = {
    NOT_A_HIT: hpvtheme.NOT_A_HIT_COLOR,
    HIT_LABELS[NEG]: hpvtheme.SELECTION_COLORS[NEG],
    HIT_LABELS[POS]: hpvtheme.SELECTION_COLORS[POS],
}
ESSENTIAL, OTHER = "Common essential", "Other gene"


def _panel_frame(screens: tuple[Screen, ...], calls: dict[str, pd.DataFrame]) -> pd.DataFrame:
    frames, panels = [], []
    for screen in screens:
        frame = calls[screen.screen_id]
        frame = frame.loc[~frame["is_control"].astype(bool)].copy()
        head = screen_title(screen, STRIP_CHARS)
        for sel in SELECTIONS:
            at = frame.loc[frame["selection"] == sel].copy()
            n = int(np.asarray(at["hit"], dtype=bool).sum())
            panels.append(f"{head}\n{screen.comparison_label} · {DIRECTION_WORDS[sel]} (n={n})")
            at["panel"] = panels[-1]
            frames.append(at)
    out = pd.concat(frames, ignore_index=True)
    out["panel"] = pd.Categorical(out["panel"], categories=panels, ordered=True)
    hit = np.asarray(out["hit"], dtype=bool)
    out["status"] = pd.Categorical(
        [HIT_LABELS[str(s)] if h else NOT_A_HIT for s, h in zip(out["selection"], hit, strict=True)],
        categories=list(STATUS_COLORS),
        ordered=True,
    )
    out["essential"] = pd.Categorical(
        [ESSENTIAL if e else OTHER for e in np.asarray(out["common_essential"], dtype=bool)],
        categories=[OTHER, ESSENTIAL],
        ordered=True,
    )
    # RRA's FDR floor is a permutation p-value, never 0, but an FDR of 0 would otherwise be inf.
    fdr = np.asarray(out["fdr"], dtype=float)
    out["neglog10_fdr"] = -np.log10(np.clip(fdr, fdr[fdr > 0].min(), None))
    # Drawn in status order, so a hit is never under a non-hit.
    return out.sort_values(["panel", "status"]).reset_index(drop=True)


def rank_plot(screens: tuple[Screen, ...], calls: dict[str, pd.DataFrame]) -> ggplot:
    """Six panels: MAGeCK RRA rank against −log10(FDR), hits coloured, common essentials as +."""
    frame = _panel_frame(screens, calls)
    hits = frame.loc[np.asarray(frame["hit"], dtype=bool)]
    labels = hits.sort_values(["panel", "rank"]).groupby("panel", observed=True).head(TOP_LABELLED)

    # Room for labels: up and to the left of rank 1, where the top hits sit.
    decades = float(np.log10(frame["rank"].max()))
    x_limits = (10 ** (-0.5), 10 ** (decades + 0.15))
    y_limits = (0.0, float(np.asarray(frame["neglog10_fdr"], dtype=float).max()) * 1.35)
    corners = pd.DataFrame(
        {"rank": label_room(*x_limits, log=True), "neglog10_fdr": label_room(*y_limits)}
    )

    return (
        ggplot(frame, aes("rank", "neglog10_fdr", color="status", shape="essential", size="essential"))
        + geom_point(aes("rank", "neglog10_fdr"), data=corners, inherit_aes=False, alpha=0)
        + geom_point(stroke=0.4)
        + geom_text(
            aes("rank", "neglog10_fdr", label="gene"),
            data=labels,
            inherit_aes=False,
            size=5,
            color=hpvtheme.TEXT_COLOR,
            # Repelled like ggrepel with a leader line to every point; a fixed iteration count
            # rather than adjustText's time limit, so the layout and the bytes are reproducible.
            adjust_text={
                "iter_lim": 1000,
                "expand": (1.6, 2.0),
                "force_text": (1.0, 1.5),
                "force_static": (0.3, 0.5),
                "min_arrow_len": 0,
                "arrowprops": {"arrowstyle": "-", "color": "#7a8591", "lw": 0.3},
            },
        )
        + facet_wrap("panel", ncol=2)
        + scale_color_manual(values=STATUS_COLORS, name=f"FDR < {FDR_THRESHOLD:g}")
        + scale_shape_manual(values={OTHER: "o", ESSENTIAL: "+"}, name="Gene")
        # A + of a dot's size is a speck; it needs about twice the size to read as a cross.
        + scale_size_manual(values={OTHER: 0.6, ESSENTIAL: 1.8}, name="Gene")
        + scale_x_log10(limits=x_limits, expand=(0, 0))
        + scale_y_continuous(limits=y_limits, expand=(0, 0))
        # The x title is per column, written by column_titles after the draw: one plot has one
        # x title, and the two columns rank different directions.
        + labs(x=" ", y="−log10(FDR)")
        + hpvtheme.paper_theme(figure_size=FIGURE_SIZE)
        + theme(
            legend_position="bottom",
            strip_background=element_blank(),
            strip_text=element_text(weight="normal"),
            panel_spacing_x=0.06,
        )
    )


def column_titles(figure: Figure) -> Figure:
    """Title the bottom panel of each column with its own x axis, MAGeCK RRA rank (neg|pos)."""
    for ax, sel in zip(figure.axes[-2:], SELECTIONS, strict=True):
        ax.set_xlabel(f"MAGeCK RRA rank ({sel})", fontsize=7.5, color=hpvtheme.TEXT_COLOR)
    return figure


def aim2_figure(screens: tuple[Screen, ...], calls: dict[str, pd.DataFrame]) -> Figure:
    return column_titles(rank_plot(screens, calls).draw())


__all__ = ["aim2_figure", "column_titles", "rank_plot"]
