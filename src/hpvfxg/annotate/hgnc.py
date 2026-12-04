"""HGNC symbol resolution against the pinned 2026-08-07 complete set.

The screen libraries' symbols and the DepMap list come from older releases than this HGNC set, so
a gene can carry a name HGNC has since retired: the screens call TSLIG3B FAM98B. Each symbol is
resolved to an HGNC ID here, and sources meet on the ID rather than the symbol.

The precedence is the one the authors' screening pipeline uses: an approved symbol
first, then a previous symbol that belongs to exactly one approved record, then an alias that
does. A symbol two records share as a previous symbol or alias is ambiguous and resolves to
nothing, because picking one would be a guess.
"""

from __future__ import annotations

import io
from functools import cache
from typing import NamedTuple

import pandas as pd

from hpvfxg.annotate.sources import BY_ID, reference_path
from hpvfxg.io.provenance import read_gz, sha256_bytes


class Resolution(NamedTuple):
    hgnc_id: str
    symbol: str
    #: How the symbol was matched: ``approved``, ``previous`` or ``alias``.
    match: str


class HGNC:
    """Approved HGNC records, indexed for resolution."""

    def __init__(self, table: pd.DataFrame) -> None:
        approved = table.loc[table["status"] == "Approved"]
        self._symbol_of = dict(zip(approved["hgnc_id"], approved["symbol"], strict=True))
        self._ensembl_of = dict(zip(approved["hgnc_id"], approved["ensembl_gene_id"].fillna(""), strict=True))
        self._locus_group_of = dict(zip(approved["hgnc_id"], approved["locus_group"].fillna(""), strict=True))
        self._entrez_of = dict(zip(approved["hgnc_id"], approved["entrez_id"].fillna(""), strict=True))
        self._approved = dict(zip(approved["symbol"], approved["hgnc_id"], strict=True))
        self._previous = _index(approved, "prev_symbol")
        self._alias = _index(approved, "alias_symbol")

    def resolve(self, symbol: str) -> Resolution | None:
        if symbol in self._approved:
            hgnc_id = self._approved[symbol]
            return Resolution(hgnc_id, symbol, "approved")
        for match, index in (("previous", self._previous), ("alias", self._alias)):
            ids = index.get(symbol, ())
            if len(ids) == 1:
                hgnc_id = next(iter(ids))
                return Resolution(hgnc_id, self._symbol_of[hgnc_id], match)
        return None

    def ensembl(self, hgnc_id: str) -> str:
        """The record's Ensembl gene ID, or empty where HGNC lists none."""
        return self._ensembl_of.get(hgnc_id, "")

    def locus_group(self, hgnc_id: str) -> str:
        """The record's locus group, such as ``protein-coding gene`` or ``non-coding RNA``."""
        return self._locus_group_of.get(hgnc_id, "")

    def entrez(self, hgnc_id: str) -> str:
        """The record's NCBI Gene (Entrez) ID, which BioGRID keys on, or empty where HGNC lists none."""
        return self._entrez_of.get(hgnc_id, "")


def _index(table: pd.DataFrame, column: str) -> dict[str, set[str]]:
    index: dict[str, set[str]] = {}
    for hgnc_id, value in zip(table["hgnc_id"], table[column].fillna(""), strict=True):
        for symbol in str(value).split("|"):
            if symbol:
                index.setdefault(symbol, set()).add(hgnc_id)
    return index


@cache
def hgnc() -> HGNC:
    """The pinned HGNC set, verified against its digest before use."""
    source = BY_ID["hgnc"]
    data = read_gz(reference_path(source))
    if source.sha256 and sha256_bytes(data) != source.sha256:
        raise ValueError(f"{reference_path(source)} does not match the pinned digest")
    columns = ["hgnc_id", "symbol", "status", "prev_symbol", "alias_symbol", "ensembl_gene_id", "locus_group", "entrez_id"]
    table = pd.read_csv(io.BytesIO(data), sep="\t", dtype=str, usecols=columns)
    return HGNC(table)


__all__ = ["HGNC", "Resolution", "hgnc"]
