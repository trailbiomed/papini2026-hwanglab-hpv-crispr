"""Leiden communities on the similarity graph, and which of them are mostly common essential.

igraph's Leiden is randomized and draws from Python's ``random`` module, so it is seeded before
each run. Its community ids are arbitrary, so they are renumbered by size, largest first, then by
the alphabetically first member, which makes an id a stable label across rebuilds.

The objective is CPM on similarity-weighted edges. CPM keeps a group together only where its
internal edge weight per pair of genes exceeds the resolution, so the resolution acts as a minimum
tightness; modularity instead merges small groups into larger ones. The neighbour count and
resolution are chosen from a sweep, recorded in the sweep table, and settled per version in
``SETTING``.
"""

from __future__ import annotations

import random
from collections.abc import Mapping, Sequence

import igraph as ig
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import adjusted_rand_score

SEED = 0
#: Seeds a sweep runs at each resolution, to measure how stable the partition is.
SWEEP_SEEDS = tuple(range(10))
RESOLUTIONS = tuple(round(r, 2) for r in np.arange(0.05, 0.6001, 0.05))
#: A cluster is a common-essential cluster when at least this share of its genes are.
CE_SHARE = 0.5
#: The default rule's floors: partitions this stable across seeds, clusters at least this large.
MIN_SEED_AGREEMENT = 0.9
MIN_MEDIAN_SIZE = 3
#: The settled (neighbour count, resolution) per version, confirmed by the author from the sweep.
SETTING: dict[str, tuple[int, float]] = {"bp_string": (8, 0.20)}
#: How many over-represented terms describe a cluster, per field.
TOP_TERMS = 3


def leiden(graph: ig.Graph, resolution: float, seed: int = SEED) -> dict[str, int]:
    """Gene to cluster id: CPM Leiden on the weighted graph, iterated to convergence."""
    random.seed(seed)
    partition = graph.community_leiden(
        objective_function="CPM", weights="weight", resolution=resolution, n_iterations=-1
    )
    members = [sorted(graph.vs[i]["name"] for i in community) for community in partition]
    members.sort(key=lambda genes: (-len(genes), genes[0]))
    return {gene: cid for cid, genes in enumerate(members, start=1) for gene in genes}


def ce_clusters(cluster_of: Mapping[str, int], essential: Mapping[str, bool]) -> set[int]:
    """Clusters at least ``CE_SHARE`` common essential, so a pair with one essential counts."""
    totals: dict[int, list[int]] = {}
    for gene, cid in cluster_of.items():
        counts = totals.setdefault(cid, [0, 0])
        counts[0] += int(essential[gene])
        counts[1] += 1
    return {cid for cid, (ce, n) in totals.items() if ce / n >= CE_SHARE}


def agreement(a: Mapping[str, int], b: Mapping[str, int]) -> float:
    """Adjusted Rand index between two partitions, over the genes both assign."""
    genes = sorted(set(a) & set(b))
    return float(adjusted_rand_score([a[g] for g in genes], [b[g] for g in genes]))


def pairs_together(cluster_of: Mapping[str, int], pairs: Sequence[tuple[str, str]]) -> float:
    """Share of ``pairs`` whose two genes share a cluster."""
    return sum(cluster_of[a] == cluster_of[b] for a, b in pairs) / len(pairs) if pairs else float("nan")


def sweep(
    graph: ig.Graph,
    essential: Mapping[str, bool],
    complex_pairs: Sequence[tuple[str, str]] = (),
    resolutions: Sequence[float] = RESOLUTIONS,
    seeds: Sequence[int] = SWEEP_SEEDS,
) -> pd.DataFrame:
    """Partition summaries at each resolution: size, singletons, CE share, stability, complexes.

    ``complex_pairs_together`` is a consistency check, not evidence: complex terms are an input to
    the similarity, so it is reported beside the default rule and never used by it.
    """
    rows = []
    for resolution in resolutions:
        partitions = [leiden(graph, resolution, seed) for seed in seeds]
        base = partitions[0]
        sizes = pd.Series(base).value_counts()
        ce = ce_clusters(base, essential)
        rows.append(
            {
                "resolution": resolution,
                "n_clusters": len(sizes),
                "median_cluster_size": float(sizes.median()),
                "n_singletons": int((sizes == 1).sum()),
                "share_in_ce_clusters": round(sum(base[g] in ce for g in base) / len(base), 4),
                "seed_agreement": round(float(np.mean([agreement(base, p) for p in partitions[1:]])), 4),
                "complex_pairs_together": round(pairs_together(base, complex_pairs), 4),
            }
        )
    return pd.DataFrame(rows)


def default_resolution(table: pd.DataFrame) -> float | None:
    """The largest resolution still stable across seeds and not mostly singletons, if any."""
    ok = table.loc[
        (table["seed_agreement"] >= MIN_SEED_AGREEMENT) & (table["median_cluster_size"] >= MIN_MEDIAN_SIZE)
    ]
    return float(ok["resolution"].max()) if len(ok) else None


def top_terms(members: Sequence[str], terms_of: Mapping[str, Sequence[str]], n: int = TOP_TERMS) -> list[str]:
    """The terms most over-represented among ``members`` relative to every gene in ``terms_of``.

    Ranked by the hypergeometric probability of seeing at least that many members with the term,
    given how many genes carry it overall. A term must be on two members, or one in a cluster of
    one or two. This ranks terms for reading a cluster; it is not a significance test.
    """
    population = len(terms_of)
    carriers: dict[str, int] = {}
    for terms in terms_of.values():
        for term in set(terms):
            carriers[term] = carriers.get(term, 0) + 1
    hits: dict[str, int] = {}
    for gene in members:
        for term in set(terms_of[gene]):
            hits[term] = hits.get(term, 0) + 1
    floor = 1 if len(members) <= 2 else 2
    scored = [
        (float(hypergeom.sf(k - 1, population, carriers[t], len(members))), t)
        for t, k in hits.items()
        if k >= floor
    ]
    return [t for _, t in sorted(scored)[:n]]


def _common_family(genes: Sequence[str], family: Mapping[str, str]) -> str:
    """The most common family among ``genes`` that have one, with its count, or empty."""
    counts = pd.Series([family.get(g, "") for g in genes]).replace("", np.nan).dropna().value_counts()
    return f"{counts.index[0]} ({counts.iloc[0]}/{len(genes)})" if len(counts) else ""


def profile(
    cluster_of: Mapping[str, int],
    essential: Mapping[str, bool],
    labels: Mapping[str, Mapping[str, Sequence[str]]],
    family: Mapping[str, str],
) -> pd.DataFrame:
    """One row per cluster: size, common essentials, CE flag, members, per-field labels, family.

    ``labels`` maps each label column to every gene's terms in that field; each is ranked on its
    own, so a broad term in one field cannot crowd out another field's.
    """
    ce = ce_clusters(cluster_of, essential)
    members: dict[int, list[str]] = {}
    for gene, cid in cluster_of.items():
        members.setdefault(cid, []).append(gene)
    rows = []
    for cid in sorted(members):
        genes = sorted(members[cid])
        n_ce = sum(essential[g] for g in genes)
        rows.append(
            {
                "cluster": cid,
                "size": len(genes),
                "n_common_essential": n_ce,
                "ce_share": round(n_ce / len(genes), 4),
                "ce_cluster": cid in ce,
                "members": "; ".join(genes),
                **{column: "; ".join(top_terms(genes, terms_of)) for column, terms_of in labels.items()},
                "family": _common_family(genes, family),
            }
        )
    return pd.DataFrame(rows)


__all__ = [
    "CE_SHARE",
    "MIN_MEDIAN_SIZE",
    "MIN_SEED_AGREEMENT",
    "RESOLUTIONS",
    "SEED",
    "SETTING",
    "SWEEP_SEEDS",
    "TOP_TERMS",
    "agreement",
    "ce_clusters",
    "default_resolution",
    "leiden",
    "pairs_together",
    "profile",
    "sweep",
    "top_terms",
]
