"""The 2D UMAP layout of the embedded hits, and the two-panel figure drawn on it.

UMAP is for display only: the clusters are found on the full similarity, never on these
coordinates. It runs on the same concatenated gene vectors with cosine distance, as the Aim 1
notebook did, so the picture and the clusters come from one representation. Its 15 neighbours are fixed so the picture stays legible whatever neighbour count the
clusters settle on. Coordinates are rounded because the last digits move with the CPU.
"""

from __future__ import annotations

import textwrap

import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull

from hpvfxg.figures import theme as hpvtheme
from hpvfxg.screens import SCREENS, Aim

#: The Aim 1 notebook's UMAP settings.
N_NEIGHBORS = 15
MIN_DIST = 0.1
UMAP_SEED = 42
DECIMALS = 4


def umap_layout(genes: list[str], vectors: np.ndarray) -> pd.DataFrame:
    """Each gene's 2D coordinates from its concatenated vector, as ``gene``, ``umap_x``, ``umap_y``."""
    import umap

    reducer = umap.UMAP(
        n_neighbors=N_NEIGHBORS, min_dist=MIN_DIST, metric="cosine", random_state=UMAP_SEED, n_jobs=1
    )
    coords = np.asarray(reducer.fit_transform(vectors))
    return pd.DataFrame(
        {"gene": genes, "umap_x": coords[:, 0].round(DECIMALS), "umap_y": coords[:, 1].round(DECIMALS)}
    )


#: Hit phenotype from the five screen columns: Aim 1 is growth, Aim 2 anoikis resistance. Every
#: combination seen among the embedded hits, and no gene supports one and restricts the other.
#: Blues support and oranges restrict, darker where a gene is a hit in both aims. The hit panels use
#: blue and orange for enrichment and depletion instead, so a CRISPRi depletion hit, orange there,
#: is a blue "supports" point here; the caption says so. Ordered so the legend's two rows are the
#: two families.
PHENOTYPE_COLORS = {
    "supports growth": "#9ecae1",
    "restricts growth": "#fdae6b",
    "supports anoikis": "#3182bd",
    "restricts anoikis": "#e6550d",
    "supports growth and anoikis": "#08306b",
    "restricts growth and anoikis": "#7f2704",
}
OTHER, ESSENTIAL = "other", "common essential"
#: A cluster at least this large is outlined and named on the figures.
REGION_MIN_SIZE = 8
#: Share of a cluster's genes, nearest its median position, that its outline encloses.
REGION_CORE = 0.8
#: A core reaching further from its centre than this share of the layout's diagonal is spread out
#: in two dimensions and is named without an outline. Every compact cluster's core stayed within
#: 0.032; the two spread ones reached 0.12 and 0.21.
REGION_SPREAD = 0.06
#: The figures' caption, kept off the figures themselves: the manuscript and the review notebook
#: carry it, built from the same threshold the figures use.
CAPTION = (
    "Colour gives a hit's biological direction, not its enrichment or depletion: blues support the "
    "phenotype and oranges restrict it, darker where a gene is a hit for both growth and anoikis.\n"
    "Ringed: a hit in a frozen anoikis-resistance screen (CP-13_1, CP-14_1).\n"
    f"Named: clusters of {REGION_MIN_SIZE}+ genes, by their most over-represented GO biological process "
    "term, and by their two most over-represented terms on the figures without common-essential "
    "clusters; a term a larger cluster shows is not repeated. Shaded where compact in this layout."
)
MAIN_SIZE = (hpvtheme.DOUBLE_WIDTH, 6.2)
SUPPLEMENT_SIZE = (30.0, 26.0)
_PHENOTYPE = {"growth": Aim.GROWTH, "anoikis": Aim.ANOIKIS}


def hit_phenotypes(network: pd.DataFrame) -> pd.DataFrame:
    """Each gene's phenotype label and whether it is a hit in a frozen anoikis screen."""
    rows = []
    for row in network.to_dict("records"):
        parts = []
        for name, aim in _PHENOTYPE.items():
            calls = {row[s.short_title] for s in SCREENS if s.aim is aim} & {"supports", "restricts"}
            if calls:
                parts.append((" and ".join(sorted(calls)), name))
        if len(parts) == 2 and parts[0][0] == parts[1][0]:
            label = f"{parts[0][0]} growth and anoikis"
        else:
            label = " / ".join(f"{d} {n}" for d, n in parts)
        frozen = any(
            row[s.short_title] in ("supports", "restricts")
            for s in SCREENS
            if s.aim is Aim.ANOIKIS and s.cell_source == "frozen"
        )
        rows.append({"gene": row["gene"], "phenotype": label, "frozen_anoikis": frozen})
    return pd.DataFrame(rows)


def region_name(top_bp: str, top_complex: str, used: set[str], width: int = 24, n_terms: int = 1) -> str:
    """A cluster's name: its ``n_terms`` most over-represented biological process terms.

    Biological process is one of the fields the network is built from; complex terms are not, so
    they name a region only when its genes share no process term. A name a larger cluster already
    took gives way to the cluster's next term, so neighbouring clusters are not given one name; a
    cluster with fewer unused terms than asked shows what is left. Each term is wrapped on its own
    lines, so where one ends stays visible.
    """
    terms = [t for t in (top_bp.split("; ") + top_complex.split("; ")) if t]
    names = [t for t in terms if t not in used][:n_terms] or terms[:1]
    used.update(names)
    return "\n".join(textwrap.fill(name, width) for name in names)


def regions(points: pd.DataFrame, profile: pd.DataFrame, n_terms: int = 1) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Outline polygons and name positions for each cluster of ``REGION_MIN_SIZE`` or more genes.

    The outline encloses the ``REGION_CORE`` share of a cluster's genes nearest its median position,
    so a gene the layout placed far away does not stretch it. A cluster is found in the full
    similarity, not in two dimensions, so its core can still be spread across the layout; it is then
    named but not outlined, since an outline would claim a region that is not there. Names sit just
    above the core, clear of the genes labelled inside it.
    """
    xy = points[["umap_x", "umap_y"]].to_numpy()
    diagonal = float(np.linalg.norm(xy.max(axis=0) - xy.min(axis=0)))
    top = float(xy[:, 1].max())
    hulls, names, used = [], [], set()
    for row in profile.loc[profile["size"] >= REGION_MIN_SIZE].sort_values("size", ascending=False).itertuples():
        pts = points.loc[points["cluster"] == row.cluster, ["umap_x", "umap_y"]].to_numpy()
        if len(pts) == 0:
            continue
        centre = np.median(pts, axis=0)
        distance = np.linalg.norm(pts - centre, axis=1)
        core = pts[distance <= np.quantile(distance, REGION_CORE)]
        compact = float(np.linalg.norm(core - centre, axis=1).max()) <= REGION_SPREAD * diagonal
        if compact and len(core) >= 3:
            for x, y in core[ConvexHull(core).vertices]:
                hulls.append({"cluster": row.cluster, "umap_x": x, "umap_y": y})
        names.append(
            {
                "cluster": row.cluster,
                "umap_x": centre[0],
                # Just above the core, unless that would leave the frame.
                "umap_y": min(float(core[:, 1].max()) + 0.01 * diagonal, top - 0.04 * diagonal),
                "name": region_name(row.top_bp, row.top_complex, used, n_terms=n_terms),
            }
        )
    return pd.DataFrame(hulls, columns=["cluster", "umap_x", "umap_y"]), pd.DataFrame(
        names, columns=["cluster", "umap_x", "umap_y", "name"]
    )


def network_figure(
    points: pd.DataFrame,
    profile: pd.DataFrame,
    limits: tuple[tuple[float, float], tuple[float, float]],
    title: str,
    *,
    label_all: bool,
    n_terms: int = 1,
):
    """One UMAP figure: colour is phenotype, a cross a common essential, a ring a frozen anoikis hit.

    ``points`` has ``gene``, ``umap_x``, ``umap_y``, ``cluster``, ``phenotype``, ``essential`` and
    ``frozen_anoikis``. The main figures label the frozen anoikis hits; a supplement labels every
    gene. Returns the drawn matplotlib figure, since the labels are spread after drawing.
    """
    from plotnine import (
        aes,
        element_blank,
        geom_point,
        geom_polygon,
        geom_text,
        ggplot,
        labs,
        scale_color_manual,
        scale_shape_manual,
        scale_size_manual,
        scale_x_continuous,
        scale_y_continuous,
        theme,
    )

    order = list(PHENOTYPE_COLORS)
    frame = points.assign(
        phenotype=pd.Categorical(points["phenotype"], categories=order),
        rank=[-order.index(p) for p in points["phenotype"]],
    ).sort_values("rank", kind="stable")
    hulls, names = regions(points, profile, n_terms)
    size = SUPPLEMENT_SIZE if label_all else MAIN_SIZE
    # Region names sit just above their cluster, gene labels just above their point. On a main
    # figure both are then spread apart in one pass after drawing (below), so a gene label and a
    # region name avoid each other; two separately repelled layers overlapped. A supplement has room
    # and is left unspread: repelling all 646 labels took over ten minutes.
    region_labels = geom_text(
        aes(label="name"),
        data=names,
        size=10 if label_all else 5,
        color="#4a5560",
        fontweight="bold",
        lineheight=0.9,
        va="bottom",
    )
    gene_labels = geom_text(
        aes(label="gene"),
        data=frame if label_all else frame.loc[frame["frozen_anoikis"]],
        size=3.2 if label_all else 6,
        color=hpvtheme.TEXT_COLOR,
        va="bottom",
        nudge_y=0.04,
    )
    plot = (
        ggplot(frame, aes("umap_x", "umap_y"))
        + geom_polygon(
            aes(group="cluster"), data=hulls, fill="#e9edf1", color="#b6bfc8", size=0.25, alpha=0.6
        )
        + geom_point(
            aes(color="phenotype", shape="essential", size="essential"), stroke=0.35, alpha=0.9
        )
        + geom_point(data=frame.loc[frame["frozen_anoikis"]], shape="o", fill="none", color="#1a1a1a", size=3.2, stroke=0.5)
        + region_labels
        + gene_labels
        + scale_color_manual(values=PHENOTYPE_COLORS, name="Hit phenotype", drop=False)
        # A + of a dot's size is a speck; it needs about twice the size to read as a cross.
        + scale_shape_manual(values={OTHER: "o", ESSENTIAL: "+"}, name="DepMap 24Q4")
        + scale_size_manual(values={OTHER: 1.1, ESSENTIAL: 2.2}, name="DepMap 24Q4")
        + scale_x_continuous(limits=limits[0], expand=(0, 0))
        + scale_y_continuous(limits=limits[1], expand=(0, 0))
        + labs(title=title, x=None, y=None)
        + hpvtheme.paper_theme(figure_size=size, base_size=14 if label_all else 8)
        + theme(
            axis_text=element_blank(),
            axis_title=element_blank(),
            panel_grid_major=element_blank(),
            legend_position="bottom",
            legend_box="vertical",
        )
    )
    figure = plot.draw()
    if not label_all:
        from adjustText import adjust_text

        axes = figure.axes[0]
        # A fixed iteration count rather than a time limit, so the layout and the bytes reproduce.
        adjust_text(
            list(axes.texts),
            x=frame["umap_x"].to_numpy(),
            y=frame["umap_y"].to_numpy(),
            ax=axes,
            iter_lim=1000,
            expand=(1.15, 1.3),
            force_text=(0.5, 0.7),
            force_static=(0.15, 0.25),
            min_arrow_len=6,
            arrowprops={"arrowstyle": "-", "color": "#9aa4ae", "lw": 0.3},
        )
    return figure


def layout_limits(layout: pd.DataFrame, pad: float = 0.04) -> tuple[tuple[float, float], tuple[float, float]]:
    """Axis limits from the full layout, so a gene keeps its place in every figure of a version."""
    out = []
    for column in ("umap_x", "umap_y"):
        values = np.asarray(layout[column], dtype=float)
        low, high = float(values.min()), float(values.max())
        margin = pad * (high - low)
        out.append((low - margin, high + margin))
    return out[0], out[1]


__all__ = [
    "CAPTION",
    "DECIMALS",
    "ESSENTIAL",
    "MIN_DIST",
    "N_NEIGHBORS",
    "OTHER",
    "PHENOTYPE_COLORS",
    "REGION_CORE",
    "REGION_MIN_SIZE",
    "REGION_SPREAD",
    "UMAP_SEED",
    "hit_phenotypes",
    "layout_limits",
    "network_figure",
    "region_name",
    "regions",
    "umap_layout",
]
