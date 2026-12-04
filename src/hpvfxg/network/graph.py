"""The nearest-neighbour graph the clusters and the UMAP layout share.

Each gene links to its ``k`` most similar genes; the graph is the symmetric union of those links,
weighted by similarity. Nearest neighbours rather than a global threshold keep every gene locally
connected and let density adapt across annotation space, where a threshold would strand sparsely
annotated genes and merge dense regions.
"""

from __future__ import annotations

import igraph as ig
import numpy as np

#: Neighbour counts the sweep tries. A complex of three hits can only be denser inside than out
#: when each gene links to few others; with 15, CHUK spent most of its links on other kinases.
KS = (5, 8, 10, 15)
K = 15


def knn_graph(genes: list[str], similarity: np.ndarray, k: int = K) -> ig.Graph:
    """Undirected graph over ``genes``, an edge from each gene to its ``k`` nearest, weighted."""
    masked = similarity.copy()
    np.fill_diagonal(masked, -np.inf)
    # A stable sort on the negated similarity breaks ties by gene order, so the graph is
    # deterministic even where two neighbours are equally close.
    nearest = np.argsort(-masked, axis=1, kind="stable")[:, :k]
    pairs = {(min(i, j), max(i, j)) for i in range(len(genes)) for j in nearest[i]}
    edges = sorted(pairs)
    graph = ig.Graph(n=len(genes), edges=edges)
    graph.vs["name"] = genes
    graph.es["weight"] = [float(similarity[i, j]) for i, j in edges]
    return graph


__all__ = ["KS", "K", "knn_graph"]
