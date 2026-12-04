"""Titling a composed figure, shared by every section's panels."""

from __future__ import annotations

import textwrap

import numpy as np
from matplotlib.figure import Figure
from plotnine import theme

from hpvfxg.figures import theme as hpvtheme
from hpvfxg.screens import Screen


def screen_title(screen: Screen, width: int | None = None) -> str:
    """The screen's standard title, broken after its comma, each part wrapped to ``width``.

    A screen whose modality and aim name it on their own has no comma and stays on one line.
    """
    head, _, clause = screen.title.partition(", ")
    # The comma belongs to the line it ends, and only where a clause follows it.
    parts = [f"{head},", clause] if clause else [head]
    if width:
        parts = [textwrap.fill(part, width) for part in parts]
    return "\n".join(parts)


def titled(composition, title: str, figure_size: tuple[float, float]) -> Figure:
    """Draw a composition and set ``title`` over it.

    plotnine's composition has no title of its own, and a trailing `labs` lands on its last panel.
    Moving the axes after drawing does not work either, because plotnine places panel titles as
    figure-level text that stays put. So the top-row panels reserve a margin, through
    ``plot_margin_top`` set by the caller, and the title is written into it here.
    """
    figure = (composition + theme(figure_size=figure_size)).draw()
    figure.text(
        0.0, 0.995, title, ha="left", va="top", weight="bold",
        size=hpvtheme.RC["axes.titlesize"], color=hpvtheme.TEXT_COLOR,
    )
    return figure


def label_room(low: float, high: float, *, log: bool = False) -> np.ndarray:
    """Two coordinates that, drawn as invisible points, make adjustText use [low, high].

    plotnine runs adjustText against the axes' autoscaled data range, before any scale expansion
    applies, so a label cannot be pushed into an expansion margin: only drawn data makes room.
    matplotlib also pads that autoscaled range by 5% each side, which plotnine later trims, and a
    label adjustText puts in the pad is clipped. So the points sit that pad inside the limits.
    """
    lo, hi = (np.log10(low), np.log10(high)) if log else (low, high)
    inset = (hi - lo) * 0.05 / 1.1
    room = np.array([lo + inset, hi - inset])
    return 10**room if log else room


__all__ = ["label_room", "screen_title", "titled"]
