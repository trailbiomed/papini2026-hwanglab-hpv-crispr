"""Functional annotation from the OpenTargets 25.09 target tractability release.

The release stores its list fields as Python literals: GO biological process and molecular
function as lists of term names, with repeats, and GO cellular component split across two fields
of ``(term, evidence code)`` pairs, high confidence (IDA, IPI, TAS) and medium (IBA, IEA, ISS).
Some medium-confidence entries instead hold one string in UniProt's ``term [GO:id]; ...`` form,
which is split into its terms; left whole, "extracellular region [GO:0005576]" would never match
"extracellular region". Fields are parsed with ``ast.literal_eval``. The Aim 1 notebook split the
strings on commas, which cuts a term like "DNA-binding transcription factor activity, RNA
polymerase II-specific" in two and still looks like a list of terms.
"""

from __future__ import annotations

import ast
import io
import re
from functools import cache

import pandas as pd

from hpvfxg.annotate.sources import BY_ID, reference_path
from hpvfxg.io.provenance import read_gz

#: Joins a gene's terms in one cell. No GO term in the release contains it.
TERM_SEP = "; "
_GO_ID = re.compile(r"\s*\[GO:\d+\]$")
_COLUMNS = {
    "ensembl_gene_id": "ensembl_gene_id",
    "accession": "uniprot_id",
    "Protein names": "protein_names",
    "GO_BioProcess": "go_bp",
    "GO_MolFunction": "go_mf",
    "GO_high_conf_loc": "go_cc_high",
    "GO_med_conf_loc": "go_cc_med",
    "IDG_family": "family",
}


def terms(field: object) -> list[str]:
    """Distinct term names in one literal list field, sorted, evidence codes dropped."""
    if not isinstance(field, str) or field in ("", "[]"):
        return []
    names: set[str] = set()
    for entry in ast.literal_eval(field):
        if isinstance(entry, tuple):
            names.add(entry[0])
        elif _GO_ID.search(entry):
            names.update(_GO_ID.sub("", part) for part in entry.split(TERM_SEP))
        else:
            names.add(entry)
    return sorted(names)


@cache
def target_annotation() -> pd.DataFrame:
    """One row per Ensembl gene in the release: UniProt accession, names, GO term lists, family.

    ``go_bp``, ``go_mf`` and ``go_cc`` hold lists of term names; ``go_cc`` is the union of the
    release's high- and medium-confidence GO location terms.
    """
    path = reference_path(BY_ID["opentargets_tractability"])
    table = pd.read_csv(io.BytesIO(read_gz(path)), sep="\t", dtype=str, usecols=list(_COLUMNS))
    table = table.rename(columns=_COLUMNS)
    for column in ("go_bp", "go_mf", "go_cc_high", "go_cc_med"):
        table[column] = table[column].map(terms)
    table["go_cc"] = [
        sorted(set(high) | set(med)) for high, med in zip(table["go_cc_high"], table["go_cc_med"], strict=True)
    ]
    table["protein_names"] = table["protein_names"].fillna("")
    table["family"] = table["family"].fillna("")
    columns = ["ensembl_gene_id", "uniprot_id", "protein_names", "go_bp", "go_mf", "go_cc", "family"]
    return table[columns].set_index("ensembl_gene_id")


_TRACTABILITY = {
    "ensembl_gene_id": "ensembl_gene_id",
    "IDG_tdl": "target_development_level",
    "Top_bucket_sm": "sm_top_bucket",
    "Category_sm": "sm_category",
    "Top_bucket_ab": "ab_top_bucket",
    "Category_ab": "ab_category",
    "Top_bucket_PROTAC": "protac_top_bucket",
    "Category_PROTAC": "protac_category",
    "drug_names_sm": "sm_drugs",
}


def drug_names(field: object) -> str:
    """A literal list of drug names as one ``"; "``-joined cell, in the release's order, deduplicated.

    The release writes ``['']`` for a target with no drug, which becomes an empty cell.
    """
    if not isinstance(field, str) or field in ("", "[]"):
        return ""
    names = [n for n in ast.literal_eval(field) if n]
    return TERM_SEP.join(dict.fromkeys(names))


@cache
def tractability() -> pd.DataFrame:
    """Per Ensembl gene ID: the IDG target development level, the top bucket and category for small
    molecule, antibody and PROTAC, and the small-molecule drug names.

    Buckets and categories are as published. Bucket 10 and category ``Unknown`` are the release's
    own "no evidence in this modality", not a missing gene.
    """
    path = reference_path(BY_ID["opentargets_tractability"])
    table = pd.read_csv(io.BytesIO(read_gz(path)), sep="\t", dtype=str, usecols=list(_TRACTABILITY))
    table = table.rename(columns=_TRACTABILITY)
    table["sm_drugs"] = table["sm_drugs"].map(drug_names)
    return table[list(_TRACTABILITY.values())].fillna("").set_index("ensembl_gene_id")


__all__ = ["TERM_SEP", "drug_names", "target_annotation", "terms", "tractability"]
