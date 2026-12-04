"""Known HPV E6 and E7 interactions, from the BioGRID HPV project release 5.0.262.

The project archive holds interactions, chemicals, PTMs and a gene index, for HPV and for unrelated
viruses the project also curates, SARS-CoV-2 and HIV among them. It bundles no BioGRID ORCS or
other CRISPR screen data. Only the interactions file's rows pairing an HPV E6 or E7 protein with a
human protein are committed, for every human gene rather than only the hits, so the copy does not
move when the hit set does.

A row lists its viral protein on either side, A or B, so each row is oriented before it is read.
The HPV type is the organism name's parenthesis, which is not always a number: "6b", "1a".
"""

from __future__ import annotations

import io
import re
import zipfile
from collections.abc import Iterable
from functools import cache

import pandas as pd

from hpvfxg.annotate.sources import BY_ID, reference_path
from hpvfxg.io.provenance import read_gz

HUMAN = "9606"
VIRAL_PROTEINS = ("E6", "E7")
#: IARC Group 1 types, plus 68, which IARC places in Group 2A and the author includes as high risk.
HIGH_RISK = frozenset({"16", "18", "31", "33", "35", "39", "45", "51", "52", "56", "58", "59", "68"})
#: Joins the types and PubMed IDs in one cell.
SEP = "; "
_MEMBER = "INTERACTIONS"
_KEPT = [
    "#BioGRID Interaction ID",
    "Entrez Gene Interactor A",
    "Entrez Gene Interactor B",
    "Official Symbol Interactor A",
    "Official Symbol Interactor B",
    "Experimental System",
    "Experimental System Type",
    "Throughput",
    "Publication Source",
    "Organism ID Interactor A",
    "Organism ID Interactor B",
    "Organism Name Interactor A",
    "Organism Name Interactor B",
]


def _viral_side(table: pd.DataFrame, side: str, other: str) -> pd.Series:
    """Rows whose ``side`` interactor is HPV E6 or E7 and whose ``other`` interactor is human."""
    return (
        table[f"Organism Name Interactor {side}"].str.contains("papillomavirus", case=False)
        & table[f"Official Symbol Interactor {side}"].isin(VIRAL_PROTEINS)
        & (table[f"Organism ID Interactor {other}"] == HUMAN)
    )


def filter_interactions(raw: bytes) -> bytes:
    """The archive's E6/E7–human interaction rows, in the kept columns, sorted by interaction ID."""
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        (member,) = [n for n in archive.namelist() if f"-{_MEMBER}-" in n]
        table = pd.read_csv(archive.open(member), sep="\t", dtype=str, keep_default_na=False)
    kept = table.loc[_viral_side(table, "A", "B") | _viral_side(table, "B", "A"), _KEPT]
    kept = kept.sort_values("#BioGRID Interaction ID", key=lambda ids: ids.astype(int))
    return kept.to_csv(sep="\t", index=False, lineterminator="\n").encode()


FILTERS = {"hpv_e6e7_human": filter_interactions}

TRANSFORMS = {
    "hpv_e6e7_human": (
        f"rows of the {_MEMBER} tab3 file where one interactor is an HPV (organism name contains "
        f"'papillomavirus') E6 or E7 protein and the other has organism ID {HUMAN}; columns "
        f"{', '.join(_KEPT)}; sorted by interaction ID"
    ),
}


@cache
def interactions() -> pd.DataFrame:
    """Physical E6/E7–human interactions, oriented: ``entrez``, ``hpv_type``, ``protein``,
    ``low_throughput`` and ``pmid``, one row per committed interaction."""
    path = reference_path(BY_ID["biogrid_hpv"])
    table = pd.read_csv(io.BytesIO(read_gz(path)), sep="\t", dtype=str, keep_default_na=False)
    table = table.loc[table["Experimental System Type"] == "physical"]
    parts = []
    for side, other in (("A", "B"), ("B", "A")):
        rows = table.loc[_viral_side(table, side, other)]
        parts.append(
            pd.DataFrame(
                {
                    "entrez": rows[f"Entrez Gene Interactor {other}"],
                    "hpv_type": rows[f"Organism Name Interactor {side}"].str.extract(r"\(([^)]+)\)")[0],
                    "protein": rows[f"Official Symbol Interactor {side}"],
                    # "High Throughput|Low Throughput" has a low-throughput experiment behind it.
                    "low_throughput": rows["Throughput"].str.contains("Low Throughput"),
                    "pmid": rows["Publication Source"].str.removeprefix("PUBMED:"),
                }
            )
        )
    return pd.concat(parts, ignore_index=True)


def _type_order(hpv_type: str) -> tuple[int, str]:
    """Numeric order, so 6b sits between 5 and 7 rather than after 58."""
    number = re.match(r"\d+", hpv_type)
    return (int(number[0]) if number else 0, hpv_type)


def _types(values: Iterable[str]) -> str:
    return SEP.join(sorted(set(values), key=_type_order))


def gene_interactions() -> pd.DataFrame:
    """One row per human Entrez ID with any E6 or E7 interaction, in the table's BioGRID columns."""
    rows = []
    for entrez, group in interactions().groupby("entrez", sort=True):
        risky = group.loc[group["hpv_type"].isin(sorted(HIGH_RISK))]
        hpv16 = group.loc[group["hpv_type"] == "16", "protein"]
        rows.append(
            {
                "entrez": entrez,
                "biogrid_hpv16_e6": bool((hpv16 == "E6").any()),
                "biogrid_hpv16_e7": bool((hpv16 == "E7").any()),
                "biogrid_hr_e6_types": _types(risky.loc[risky["protein"] == "E6", "hpv_type"]),
                "biogrid_hr_e7_types": _types(risky.loc[risky["protein"] == "E7", "hpv_type"]),
                "biogrid_e6e7_types": _types(group["hpv_type"]),
                "biogrid_hr_low_throughput": bool(risky["low_throughput"].any()),
                "biogrid_hr_n_pubs": risky["pmid"].nunique(),
                "biogrid_hr_pmids": SEP.join(sorted(set(risky["pmid"]), key=int)),
            }
        )
    return pd.DataFrame(rows).set_index("entrez")


__all__ = [
    "FILTERS",
    "HIGH_RISK",
    "SEP",
    "TRANSFORMS",
    "filter_interactions",
    "gene_interactions",
    "interactions",
]
