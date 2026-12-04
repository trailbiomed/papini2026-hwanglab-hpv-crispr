"""Interactive QC views for the review notebook.

Altair, not matplotlib, and only here. The committed print figures stay matplotlib: it gives exact
control over typography, vector output and deterministic bytes, which is what a preprint needs.
What Altair is better at is the thing a static figure cannot do at all, which is let a reader
identify a point that overlaps three others. The print PCA therefore labels only the points it can
label legibly; this view puts every label on hover.

Both read the same committed table, so the two cannot disagree.
"""

from __future__ import annotations

import altair as alt
import pandas as pd

from hpvfxg.figures import theme
from hpvfxg.screens import donor_label

#: One encoding per variable, matching the print figures: donor is colour, role is shape.
DONOR_SCALE = alt.Scale(
    domain=list(theme.donor_palette()), range=list(theme.donor_palette().values())
)
ROLE_SCALE = alt.Scale(
    domain=["timepoint", "pDNA library"], range=["circle", "diamond"]
)


def _with_donor_label(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out["donor_name"] = [donor_label(d) for d in out["donor"]]
    return out


def pca_chart(coordinates: pd.DataFrame, screen_id: str, variance: list[float]) -> alt.Chart:
    """PC1 against PC2, every sample identifiable on hover."""
    frame = _with_donor_label(coordinates)
    return (
        alt.Chart(frame, title=f"{screen_id} counts PCA")
        .mark_point(size=110, filled=True, opacity=0.9, strokeWidth=0)
        .encode(
            x=alt.X("PC1:Q", title=f"PC1 ({variance[0]:.1f}% variance)"),
            y=alt.Y("PC2:Q", title=f"PC2 ({variance[1]:.1f}% variance)"),
            color=alt.Color("donor_name:N", scale=DONOR_SCALE, title="Donor"),
            shape=alt.Shape("role:N", scale=ROLE_SCALE, title="Role"),
            tooltip=[
                alt.Tooltip("label:N", title="Sample"),
                alt.Tooltip("sample:N", title="Source label"),
                alt.Tooltip("donor_name:N", title="Donor"),
                alt.Tooltip("role:N", title="Role"),
                alt.Tooltip("PC1:Q", format=".1f"),
                alt.Tooltip("PC2:Q", format=".1f"),
            ],
        )
        .properties(width=420, height=320)
        .interactive()
    )


def metric_chart(table: pd.DataFrame, screen_id: str, column: str, title: str) -> alt.Chart:
    """One metric per sample as bars, in declaration order, coloured by donor."""
    frame = _with_donor_label(table)
    order = list(frame["label"])
    return (
        alt.Chart(frame, title=f"{screen_id} {title}")
        .mark_bar()
        .encode(
            x=alt.X("label:N", sort=order, title=None, axis=alt.Axis(labelAngle=-90)),
            y=alt.Y(f"{column}:Q", title=title),
            color=alt.Color("donor_name:N", scale=DONOR_SCALE, title="Donor"),
            tooltip=[
                alt.Tooltip("label:N", title="Sample"),
                alt.Tooltip("sample:N", title="Source label"),
                alt.Tooltip("role:N", title="Role"),
                alt.Tooltip(f"{column}:Q", format=".3f", title=title),
            ],
        )
        .properties(width=420, height=220)
    )


def cross_screen_chart(table: pd.DataFrame, column: str, title: str) -> alt.Chart:
    """The same metric across all five screens, which no single print panel shows."""
    frame = _with_donor_label(table.loc[table["role"] == "timepoint"])
    return (
        alt.Chart(frame, title=f"{title}, declared timepoints")
        .mark_point(size=80, filled=True, opacity=0.85)
        .encode(
            x=alt.X("screen:N", title=None),
            y=alt.Y(f"{column}:Q", title=title),
            color=alt.Color("donor_name:N", scale=DONOR_SCALE, title="Donor"),
            xOffset=alt.XOffset("donor_name:N"),
            tooltip=[
                alt.Tooltip("screen:N"),
                alt.Tooltip("label:N", title="Sample"),
                alt.Tooltip("donor_name:N", title="Donor"),
                alt.Tooltip(f"{column}:Q", format=".3f", title=title),
            ],
        )
        .properties(width=520, height=260)
    )
