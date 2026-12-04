"""The Aim 1 figure: the CRISPRi and CRISPRa growth screens, three rows.

1. Hits per time point, as dots by selection, with the common-essential count beside each.
2. Hit profiles: beta over time for every union-of-hits gene, common essentials dashed.
3. Complementary directions at D60: each gene's rank in one screen against its rank in the other,
   for the pair of directions that mean the same thing biologically.

Rows 1 and 2 are facet rows, CRISPRi on the left and CRISPRa on the right. Row 3 holds both screens in each
panel. Every row is a view of :func:`hpvfxg.stats.mle.calls`, so the figure and the tables cannot
disagree about what a hit is. Control and unassigned features are counted in the tables and never
drawn in row 3, whose comparison is gene by gene.
"""

from __future__ import annotations

import io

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
    geom_text,
    ggplot,
    guide_legend,
    guides,
    labs,
    position_dodge,
    scale_color_identity,
    scale_color_manual,
    scale_linetype_manual,
    scale_shape_manual,
    scale_size_manual,
    scale_x_log10,
    scale_y_log10,
    theme,
)

from hpvfxg.figures import theme as hpvtheme
from hpvfxg.figures.compose import label_room, screen_title
from hpvfxg.screens import Screen
from hpvfxg.stats.hits import FDR_THRESHOLD, NEG, POS
from hpvfxg.stats.mle import paired_ranks

SELECTION_LABELS = {POS: "Positive selection", NEG: "Negative selection"}
COUNT_KINDS = ("All gene hits", "Common essentials")
#: Hits of each screen labelled per paired panel.
TOP_LABELLED = 5
#: Characters per line of a column title: two columns share the double-column width.
COLUMN_TITLE_CHARS = 45

DIRECTION_WORDS = {POS: "enrichment", NEG: "depletion"}
BOTH = "Hit in both"
#: The whole figure. Row 3 is squared by aspect_ratio, which plotnine honours for one faceted
#: plot in a composition but not for two plots side by side (one comes out half width);
#: drawn_square checks the result after layout.
FIGURE_SIZE = (hpvtheme.DOUBLE_WIDTH, 9.4)


def _selection_scale():
    values = {SELECTION_LABELS[k]: v for k, v in hpvtheme.SELECTION_COLORS.items()}
    return scale_color_manual(values=values, name="Selection")


def _panel(plot: ggplot, *, legend: bool) -> ggplot:
    # Every panel carries the whole figure's size. plotnine lays each plot out at its own size
    # before the composition resizes it, and at a panel's size the margins of a plot nested a
    # third of the way down overrun its slot and the layout fails.
    return plot + hpvtheme.paper_theme(figure_size=FIGURE_SIZE) + theme(
        legend_position="bottom" if legend else "none",
        plot_title=element_text(weight="normal"),
        strip_text=element_text(weight="normal"),
        strip_background=element_blank(),
    )


def by_screen(frames: dict[Screen, pd.DataFrame], strips: dict[Screen, str]) -> pd.DataFrame:
    """One frame for a CRISPRi | CRISPRa facet row, time points in day order.

    A row of two facets rather than two plots side by side: a composition cannot share a legend,
    and a facet row draws one key, centred under both screens.
    """
    frame = pd.concat(
        [f.assign(panel=strips[screen]) for screen, f in frames.items()], ignore_index=True
    )
    frame["panel"] = pd.Categorical(frame["panel"], categories=list(strips.values()), ordered=True)
    days = sorted({t for screen in frames for t in screen.betas}, key=lambda t: int(t.lstrip("D")))
    frame["timepoint"] = pd.Categorical(frame["timepoint"], categories=days, ordered=True)
    return frame


def hits_per_timepoint_plot(screens: tuple[Screen, Screen], counts: dict[str, pd.DataFrame]) -> ggplot:
    """Gene hits per time point by selection, and how many of them are common essentials."""
    frames = {}
    for screen in screens:
        rows = []
        for record in counts[screen.screen_id].to_dict("records"):
            for kind, column in zip(COUNT_KINDS, ("gene_hits", "common_essential_hits"), strict=True):
                rows.append(
                    {
                        "timepoint": record["timepoint"],
                        "selection": SELECTION_LABELS[str(record["selection"])],
                        "kind": kind,
                        "hits": record[column],
                    }
                )
        frames[screen] = pd.DataFrame(rows)
    frame = by_screen(frames, {s: screen_title(s, COLUMN_TITLE_CHARS) for s in screens})
    return _panel(
        ggplot(frame, aes("timepoint", "hits", color="selection", shape="kind", group="selection"))
        + geom_point(size=2.2, stroke=0.4, position=position_dodge(width=0.55))
        + facet_wrap("panel", scales="free")
        + _selection_scale()
        + scale_shape_manual(values={"All gene hits": "o", "Common essentials": "^"}, name="Count")
        + labs(x="Time point", y="Gene hits", title=f"Hits per time point, FDR < {FDR_THRESHOLD:g}"),
        legend=True,
    )


def _profile_frame(calls: pd.DataFrame, union: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """Every time point of every union-of-hits gene, and the gene count per selection."""
    genes = union.loc[~union["is_control"].astype(bool)]
    selection_of = dict(zip(genes["gene"], genes["selection"], strict=True))
    n = {s: sum(v == s for v in selection_of.values()) for s in (POS, NEG)}
    frame = calls.loc[calls["gene"].isin(list(selection_of))].copy()
    frame["selection"] = [SELECTION_LABELS[selection_of[g]] for g in frame["gene"]]
    return frame, n


def hit_profile_plot(
    screens: tuple[Screen, Screen], calls: dict[str, pd.DataFrame], union: dict[str, pd.DataFrame]
) -> ggplot:
    """Beta over time for every gene that is a hit at any time point, on one beta scale.

    Each screen's strip counts the genes drawn in it.
    """
    frames, strips = {}, {}
    for screen in screens:
        frames[screen], n = _profile_frame(calls[screen.screen_id], union[screen.screen_id])
        strips[screen] = f"{screen_title(screen, COLUMN_TITLE_CHARS)}\n(pos={n[POS]}, neg={n[NEG]})"
    frame = by_screen(frames, strips)
    frame["essential"] = ["Common essential" if e else "Other gene" for e in frame["common_essential"]]
    return _panel(
        ggplot(frame, aes("timepoint", "beta", group="gene", color="selection", linetype="essential"))
        + geom_line(size=0.3, alpha=0.45)
        + facet_wrap("panel", scales="free_x")
        + _selection_scale()
        + scale_linetype_manual(values={"Common essential": "dashed", "Other gene": "solid"}, name="Gene")
        + labs(x="Time point", y="MAGeCK MLE beta", title="Score Profiles for Hits Over Time"),
        legend=True,
    )


#: Row 3's two panels: the CRISPRi and CRISPRa selections that mean the same thing biologically.
PAIRED_PANELS = (("Supports immortalization", NEG, POS), ("Restricts immortalization", POS, NEG))
NOT_A_HIT = "Not a hit"
#: Status to marker. The key names the screen by shape, not colour: colour is the selection, as in
#: rows 1 and 2, and the same screen's hits are orange in one panel and blue in the other.
STATUS_SHAPES = {NOT_A_HIT: "o", "CRISPRi hit": "o", "CRISPRa hit": "^", BOTH: "*"}
STATUS_SIZES = {NOT_A_HIT: 0.4, "CRISPRi hit": 1.1, "CRISPRa hit": 1.3, BOTH: 3.0}


def _gene_hits(calls: pd.DataFrame, selection: str, timepoint: str) -> int:
    at = (
        (np.asarray(calls["timepoint"], dtype=str) == timepoint)
        & (np.asarray(calls["selection"], dtype=str) == selection)
        & np.asarray(calls["hit"], dtype=bool)
        & ~np.asarray(calls["is_control"], dtype=bool)
    )
    return int(np.count_nonzero(at))


def paired_rank_plot(crispri: pd.DataFrame, crispra: pd.DataFrame, *, last: str) -> ggplot:
    """Each gene's CRISPRi rank in one direction against its CRISPRa rank in the other.

    One facet per pair of complementary directions, with one key centred under both. Rank 1 is
    the best hit on both axes, so the strongest hits of both screens lie toward the origin. Hits
    are coloured by their selection, blue for enrichment and orange for depletion, and shaped by
    screen. A gene that is a hit in both is a black star and is named; it enters the key only
    when one exists. Otherwise the top-ranked hits of each screen are named, so a panel with no
    shared hit still shows which genes lead each axis.
    """
    frames, labelled = [], []
    for title, i_selection, a_selection in PAIRED_PANELS:
        paired = paired_ranks(crispri, crispra, i_selection, a_selection, last)
        i_hit = paired["i_hit"].to_numpy(dtype=bool)
        a_hit = paired["a_hit"].to_numpy(dtype=bool)
        paired["status"] = [
            BOTH if i and a else "CRISPRi hit" if i else "CRISPRa hit" if a else NOT_A_HIT
            for i, a in zip(i_hit, a_hit, strict=True)
        ]
        colors = {
            NOT_A_HIT: hpvtheme.NOT_A_HIT_COLOR,
            "CRISPRi hit": hpvtheme.SELECTION_COLORS[i_selection],
            "CRISPRa hit": hpvtheme.SELECTION_COLORS[a_selection],
            BOTH: hpvtheme.TEXT_COLOR,
        }
        paired["color"] = [colors[s] for s in paired["status"]]
        # n counts every gene hit at the last time point, as the counts table does, not only the
        # ones drawn: a hit the other library does not target has no partner to plot against.
        n_i, n_a = _gene_hits(crispri, i_selection, last), _gene_hits(crispra, a_selection, last)
        paired["panel"] = (
            f"{title}\nCRISPRi {DIRECTION_WORDS[i_selection]} (n={n_i}) vs "
            f"CRISPRa {DIRECTION_WORDS[a_selection]} (n={n_a})"
        )
        frames.append(paired)
        labelled += [
            paired.loc[paired["status"] == BOTH],
            paired.loc[paired["status"] == "CRISPRi hit"].sort_values("i_rank").head(TOP_LABELLED),
            paired.loc[paired["status"] == "CRISPRa hit"].sort_values("a_rank").head(TOP_LABELLED),
        ]
    frame = pd.concat(frames, ignore_index=True)
    panels = list(dict.fromkeys(frame["panel"]))
    frame["panel"] = pd.Categorical(frame["panel"], categories=panels, ordered=True)
    present = [s for s in STATUS_SHAPES if s in set(frame["status"])]
    # Drawn in status order, so a hit is never under a non-hit.
    frame["status"] = pd.Categorical(frame["status"], categories=present, ordered=True)
    frame = frame.sort_values(["panel", "status"]).reset_index(drop=True)
    labels = pd.concat(labelled, ignore_index=True)
    labels["panel"] = pd.Categorical(labels["panel"], categories=panels, ordered=True)

    # One range on both axes, so a rank reads the same distance from the origin whichever screen
    # it belongs to. The margin for labels is two invisible corner points; see label_room.
    decades = float(np.log10(max(frame["i_rank"].max(), frame["a_rank"].max())))
    limits = (10 ** (-0.3 * decades), 10 ** (1.3 * decades))
    corners = pd.DataFrame({"i_rank": label_room(*limits, log=True)})
    corners["a_rank"] = corners["i_rank"]

    key_colors = [hpvtheme.NOT_A_HIT_COLOR if s == NOT_A_HIT else hpvtheme.TEXT_COLOR for s in present]
    return _panel(
        ggplot(frame, aes("i_rank", "a_rank", color="color", shape="status", size="status"))
        + geom_point(aes("i_rank", "a_rank"), data=corners, inherit_aes=False, alpha=0)
        + geom_point(stroke=0)
        + geom_text(
            aes("i_rank", "a_rank", label="gene"),
            data=labels,
            inherit_aes=False,
            size=5,
            color=hpvtheme.TEXT_COLOR,
            # Repelled like ggrepel, in both directions, with a leader line back to every point.
            # A fixed iteration count, not adjustText's default one-second time limit, which made
            # the layout depend on how busy the machine was and broke the byte-identical rebuild.
            adjust_text={
                "iter_lim": 1000,
                "expand": (2.0, 2.8),
                "force_text": (1.5, 2.5),
                "force_static": (0.4, 0.6),
                "min_arrow_len": 0,
                "arrowprops": {"arrowstyle": "-", "color": "#7a8591", "lw": 0.3},
            },
        )
        + facet_wrap("panel")
        + scale_color_identity()
        + scale_shape_manual(values=STATUS_SHAPES, limits=present, name=last)
        + scale_size_manual(values=STATUS_SIZES, limits=present, name=last)
        + guides(shape=guide_legend(override_aes={"color": key_colors, "size": 1.6}))
        + scale_x_log10(limits=limits, expand=(0, 0))
        + scale_y_log10(limits=limits, expand=(0, 0))
        + labs(x=f"CRISPRi rank at {last}", y=f"CRISPRa rank at {last}"),
        legend=True,
    ) + theme(aspect_ratio=1, panel_spacing_x=0.12)


def aim1_figure(
    screens: tuple[Screen, Screen],
    calls: dict[str, pd.DataFrame],
    counts: dict[str, pd.DataFrame],
    union: dict[str, pd.DataFrame],
):
    """The three rows, each one plot faceted in two with one key centred under both."""
    crispri, crispra = screens
    top = hits_per_timepoint_plot(screens, counts)
    middle = hit_profile_plot(screens, calls, union)
    bottom = paired_rank_plot(calls[crispri.screen_id], calls[crispra.screen_id], last=crispri.betas[-1])
    return (top / middle / bottom) + theme(figure_size=FIGURE_SIZE)


def drawn_square(figure: Figure, *, tolerance: float = 0.02) -> Figure:
    """Raise unless row 3's panels, the last two axes of the figure, are square once laid out.

    Found by position, not by scale: plotnine applies a log10 transform to the data and draws on
    linear matplotlib axes, so no axis reports itself as log.
    """
    # Laid out as savefig lays it out; a bare canvas draw places the panels differently.
    figure.savefig(io.BytesIO(), format="png")
    for ax in figure.axes[-2:]:
        box = ax.get_window_extent()
        if abs(box.width / box.height - 1) > tolerance:
            raise RuntimeError(
                f"rank panel is {box.width:.0f} x {box.height:.0f} px, not 1:1; "
                "retune FIGURE_SIZE in hit_panels"
            )
    return figure


__all__ = ["aim1_figure", "by_screen", "drawn_square", "hit_profile_plot", "hits_per_timepoint_plot", "paired_rank_plot"]
