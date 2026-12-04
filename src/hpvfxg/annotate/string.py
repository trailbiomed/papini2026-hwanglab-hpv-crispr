"""STRING 12.5, committed as filtered copies of the pinned downloads.

The full human files are about 90 MB gzipped. The networks need only pairs of proteins that carry
an HGNC symbol, at combined score 400 or above, so that is what is committed: about a fifth of the
size, and independent of which genes are hits. The fetch verifies each raw file against its pin
before filtering, and the provenance record names the raw digest and the filter.
"""

from __future__ import annotations

import io

import numpy as np
import pandas as pd

from hpvfxg.annotate.sources import BY_ID, reference_path
from hpvfxg.io.provenance import read_gz

#: Lowest combined score committed. 400 is STRING's medium confidence; 700, high, is a subset.
MIN_SCORE = 400
ALIAS_SOURCE = "Ensembl_HGNC_symbol"


def filter_aliases(raw: bytes) -> bytes:
    """Keep the ``Ensembl_HGNC_symbol`` rows, as ``protein`` and ``symbol``, sorted."""
    table = pd.read_csv(io.BytesIO(raw), sep="\t", header=0, names=["protein", "alias", "source"])
    kept = table.loc[table["source"] == ALIAS_SOURCE, ["protein", "alias"]]
    kept = kept.rename(columns={"alias": "symbol"}).sort_values(["protein", "symbol"])
    return kept.to_csv(sep="\t", index=False, lineterminator="\n").encode()


def filter_edges(raw: bytes) -> bytes:
    """Keep HGNC-mapped pairs at ``MIN_SCORE`` or above, once each (``protein1 < protein2``)."""
    proteins = set(aliases()["protein"])
    table = pd.read_csv(io.BytesIO(raw), sep=" ", dtype={"combined_score": np.int32})
    p1 = np.asarray(table["protein1"], dtype=str)
    p2 = np.asarray(table["protein2"], dtype=str)
    score = np.asarray(table["combined_score"], dtype=np.int32)
    mapped = np.isin(p1, list(proteins)) & np.isin(p2, list(proteins))
    keep = mapped & (score >= MIN_SCORE) & (p1 < p2)
    kept = table.loc[keep].sort_values(["protein1", "protein2"])
    return kept.to_csv(sep=" ", index=False, lineterminator="\n").encode()


FILTERS = {"hgnc_aliases": filter_aliases, "hgnc_edges": filter_edges}

TRANSFORMS = {
    "hgnc_aliases": f"rows whose source is {ALIAS_SOURCE}, as protein and symbol, sorted",
    "hgnc_edges": (
        f"pairs whose proteins both have an {ALIAS_SOURCE} alias and combined_score >= "
        f"{MIN_SCORE}, one row per pair (protein1 < protein2), sorted"
    ),
}


def aliases() -> pd.DataFrame:
    """STRING protein id to HGNC symbol, from the committed filtered aliases."""
    return pd.read_csv(io.BytesIO(read_gz(reference_path(BY_ID["string_aliases"]))), sep="\t")


def edges(source_id: str, cutoff: int) -> pd.DataFrame:
    """One source's committed pairs at ``cutoff`` or above."""
    if cutoff < MIN_SCORE:
        raise ValueError(f"only pairs at {MIN_SCORE} or above are committed, not {cutoff}")
    table = pd.read_csv(io.BytesIO(read_gz(reference_path(BY_ID[source_id]))), sep=" ")
    return table.loc[np.asarray(table["combined_score"]) >= cutoff].reset_index(drop=True)


__all__ = ["FILTERS", "MIN_SCORE", "TRANSFORMS", "aliases", "edges", "filter_aliases", "filter_edges"]
