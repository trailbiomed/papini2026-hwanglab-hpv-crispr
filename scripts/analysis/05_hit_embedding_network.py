"""Integration: the functional network of hits, from embeddings of their annotation.

Reads the committed node table and the committed annotation embeddings. For each version it builds
the gene similarity, sweeps the neighbour count and the Leiden resolution, and lays the genes out
with UMAP. It writes ``hit_nodes_network.csv``: the node table plus, per version, each gene's
nearest neighbours and, once the version's setting is settled in ``clusters.SETTING``, its
cluster. ``hit_nodes.csv`` itself is left alone: it is the embedding script's recorded input.

    uv run python scripts/analysis/05_hit_embedding_network.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import pandas as pd

from hpvfxg.figures import theme
from hpvfxg.network import clusters
from hpvfxg.network.graph import KS, knn_graph
from hpvfxg.network.similarity import (
    VERSIONS,
    complex_pairs,
    embedded_nodes,
    families,
    gene_vectors,
    label_terms,
    nearest,
)
from hpvfxg.network.umap_figure import (
    ESSENTIAL,
    OTHER,
    hit_phenotypes,
    layout_limits,
    network_figure,
    umap_layout,
)
from hpvfxg.paths import Section, figure_dir, table_dir
from hpvfxg.screens import REPO_ROOT

TABLES = table_dir(Section.INTEGRATION)


def _write(table: pd.DataFrame, path: Path) -> None:
    table.to_csv(path, index=False, lineterminator="\n")
    print(f"   {path.relative_to(REPO_ROOT)}  ({len(table)} rows)")


def _figures(version: str, layout: pd.DataFrame, network: pd.DataFrame, profile: pd.DataFrame) -> None:
    """The version's two main figures and their labelled supplements, on one layout.

    The full figure's frame is the whole layout. The without-common-essential figure keeps the same
    coordinates but is cropped to the genes that remain, so the two read against each other.
    """
    points = layout[["gene", "umap_x", "umap_y", "cluster", "ce_cluster"]].merge(
        hit_phenotypes(network.loc[network["gene"].isin(layout["gene"])]), on="gene"
    )
    essential = dict(zip(network["gene"], network["common_essential"].astype(str) == "True", strict=True))
    points["essential"] = [ESSENTIAL if essential[g] else OTHER for g in points["gene"]]
    kept = points.loc[~points["ce_cluster"].astype(bool)]
    k, resolution = clusters.SETTING[version]
    title = f"Functional network of hits ({version}, k {k}, resolution {resolution:g})"
    # The without-common-essential figures have room to name each region by its top two terms.
    panels = {
        f"embedding_umap_{version}": (points, profile, layout_limits(points), title, 1),
        f"embedding_umap_{version}_without_ce": (
            kept,
            profile.loc[~profile["ce_cluster"]],
            layout_limits(kept),
            f"{title}, without common-essential clusters",
            2,
        ),
    }
    for name, (frame, regions, limits, heading, n_terms) in panels.items():
        for suffix, label_all in (("", False), ("_labelled", True)):
            plot = network_figure(frame, regions, limits, heading, label_all=label_all, n_terms=n_terms)
            for path in theme.save(plot, figure_dir(Section.INTEGRATION) / f"{name}{suffix}"):
                print(f"   {path.relative_to(REPO_ROOT)}")


def main() -> int:
    theme.use()
    nodes = pd.read_csv(TABLES / "hit_nodes.csv", keep_default_na=False)
    essential = dict(zip(nodes["gene"], nodes["common_essential"].astype(str) == "True", strict=True))
    pairs = complex_pairs(nodes)
    embedded = set(embedded_nodes(nodes)["gene"])
    network = nodes.copy()
    network["embedded"] = network["gene"].isin(sorted(embedded))
    labels, family = label_terms(nodes), families(nodes)
    sweeps, layouts, profiles = [], [], []
    for version in VERSIONS:
        genes, vectors = gene_vectors(nodes, version)
        similarity = vectors @ vectors.T
        settled = clusters.SETTING.get(version)
        for k in KS:
            graph = knn_graph(genes, similarity, k)
            table = clusters.sweep(graph, essential, pairs)
            table.insert(0, "version", version)
            table.insert(1, "k", k)
            table["chosen"] = [(k, r) == settled for r in table["resolution"]]
            sweeps.append(table)
            default = clusters.default_resolution(table)
            print(f"{version} k={k:2}: {graph.ecount()} edges; default rule picks {default}")

        cluster_of: dict[str, int] = {}
        ce: set[int] = set()
        if settled is not None:
            cluster_of = clusters.leiden(knn_graph(genes, similarity, settled[0]), settled[1])
            ce = clusters.ce_clusters(cluster_of, essential)
            profile = clusters.profile(cluster_of, essential, labels, family)
            profile.insert(0, "version", version)
            profiles.append(profile)
        neighbours = nearest(genes, similarity)
        network[f"cluster_{version}"] = pd.array([cluster_of.get(g) for g in network["gene"]], dtype="Int64")
        network[f"ce_cluster_{version}"] = pd.array(
            [cluster_of[g] in ce if g in cluster_of else None for g in network["gene"]], dtype="boolean"
        )
        network[f"neighbours_{version}"] = [neighbours.get(g, "") for g in network["gene"]]

        layout = umap_layout(genes, vectors)
        layout.insert(0, "version", version)
        layout.insert(2, "cluster", pd.array([cluster_of.get(g) for g in layout["gene"]], dtype="Int64"))
        layout.insert(
            3,
            "ce_cluster",
            pd.array([cluster_of[g] in ce if g in cluster_of else None for g in layout["gene"]], dtype="boolean"),
        )
        layouts.append(layout)

    _write(network, TABLES / "hit_nodes_network.csv")
    if profiles:
        _write(pd.concat(profiles, ignore_index=True), TABLES / "embedding_clusters.csv")
    _write(pd.concat(sweeps, ignore_index=True), TABLES / "embedding_resolution_sweep.csv")
    _write(pd.concat(layouts, ignore_index=True), TABLES / "embedding_umap.csv")
    for profile in profiles:
        version = str(profile["version"].iloc[0])
        layout = pd.concat(layouts, ignore_index=True)
        _figures(version, layout.loc[layout["version"] == version], network, profile.drop(columns="version"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
