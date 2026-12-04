"""The physical-network field: how alike two hits' neighbourhoods are in STRING's physical network.

Annotation says what a gene does; the physical network says what it binds. Annotation keeps the
Hippo core apart, because LATS2 reads as a kinase, NF2 as a junction protein and WWTR1 as a
transcription factor, while STRING 12.5 physical links NF2 to LATS2 at 998 and to AMOTL1 at 999.

Each hit's profile is a random walk with restart from it over the genome-wide physical network at
medium confidence (combined score 400 or above), so links through proteins that are not hits count.
Profiles are log-transformed as in Mashup (Cho, Peng and Berger, Cell Systems 2016), and two hits'
field similarity is the cosine of their profiles. Mashup then compresses the profiles to a few
hundred dimensions; that step is for storing many genes compactly and is not needed to compare
646. The walk is deterministic, so the field rebuilds exactly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from hpvfxg.annotate.hgnc import hgnc
from hpvfxg.annotate.string import aliases, edges

SOURCE = "string_physical_links"
#: STRING's medium-confidence threshold. The walk spreads over many paths, which damps any one
#: noisy link, and at 700 KDF1 and IRF6, two frozen anoikis hits, have no physical link at all
#: (CHUK-KDF1 scores 457).
CUTOFF = 400
#: Probability of returning to the start at each step, Mashup's default.
RESTART = 0.5
TOLERANCE = 1e-10
MAX_STEPS = 200


def string_proteins() -> dict[str, str]:
    """HGNC ID to STRING protein, through STRING's own HGNC symbols resolved to IDs.

    A few STRING symbols name more than one protein; the lowest protein id is kept, so the map is
    one-to-one and stable.
    """
    resolver = hgnc()
    table = aliases().sort_values("protein")
    proteins: dict[str, str] = {}
    for protein, symbol in zip(table["protein"], table["symbol"], strict=True):
        resolved = resolver.resolve(str(symbol))
        if resolved is not None:
            proteins.setdefault(resolved.hgnc_id, str(protein))
    return proteins


def restart_profiles(adjacency: sparse.csr_matrix | sparse.csr_array, seeds: list[int]) -> np.ndarray:
    """Stationary random-walk-with-restart distribution from each seed, one row per seed."""
    degree = np.asarray(adjacency.sum(axis=0)).ravel()
    transition = adjacency @ sparse.diags(1.0 / np.where(degree > 0, degree, 1.0))
    start = np.zeros((degree.shape[0], len(seeds)))
    start[seeds, np.arange(len(seeds))] = 1.0
    profile = start.copy()
    for _ in range(MAX_STEPS):
        step = RESTART * start + (1 - RESTART) * (transition @ profile)
        if np.abs(step - profile).max() < TOLERANCE:
            profile = step
            break
        profile = step
    return profile.T


def physical_field(nodes: pd.DataFrame, genes: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Each gene's unit-length, log-transformed restart profile, and whether it has one.

    ``genes`` are the embedded genes in order. A gene whose protein has no physical link at the
    cutoff gets a zero row and ``False``, and the field is left out of its comparisons.
    """
    table = edges(SOURCE, CUTOFF)
    proteins = sorted(set(table["protein1"]) | set(table["protein2"]))
    index = {p: i for i, p in enumerate(proteins)}
    rows = np.array([index[p] for p in table["protein1"]])
    cols = np.array([index[p] for p in table["protein2"]])
    weight = np.asarray(table["combined_score"], dtype=np.float64) / 1000.0
    n = len(proteins)
    adjacency = sparse.coo_matrix(
        (np.concatenate([weight, weight]), (np.concatenate([rows, cols]), np.concatenate([cols, rows]))),
        shape=(n, n),
    ).tocsr()

    hgnc_of = dict(zip(nodes["gene"].astype(str), nodes["hgnc_id"].astype(str), strict=True))
    protein_of = string_proteins()
    seed_of = {g: index.get(protein_of.get(hgnc_of.get(g, ""), "")) for g in genes}
    present = np.array([seed_of[g] is not None for g in genes])
    seeds = [s for s in seed_of.values() if s is not None]

    out = np.zeros((len(genes), n))
    profiles = np.log(restart_profiles(adjacency, seeds) + 1.0 / n) - np.log(1.0 / n)
    out[present] = profiles / np.linalg.norm(profiles, axis=1, keepdims=True)
    return out, present


__all__ = ["CUTOFF", "RESTART", "SOURCE", "physical_field", "restart_profiles", "string_proteins"]
